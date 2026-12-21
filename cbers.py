"""
Leitura de imagens CBERS-4A (câmera WPM) do catálogo STAC do INPE.

Fase 1 da etapa de confirmação (ver docs/plano_confirmacao_cbers4a.md):
  - busca de cenas cujo contorno CONTÉM a área de interesse (não basta tocar);
  - agrupamento do fusionado de 2 m e do L4 (PAN + 4 bandas) da mesma aquisição;
  - leitura de recortes reprojetados para SIRGAS 2000 / UTM 21S (EPSG:31981), a mesma
    projeção usada na triagem Sentinel-2;
  - cache em disco por recorte e novas tentativas em falhas temporárias de rede.

Sem Streamlit: o módulo é testável isoladamente (tests/test_cbers.py).
"""
from __future__ import annotations

import hashlib
import math
import os
import re
import tempfile
from dataclasses import dataclass, field
from datetime import date, datetime
from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import Affine
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform_bounds
from shapely.geometry import box, shape

import analise_obras as ao

STAC_INPE = "https://data.inpe.br/bdc/stac/v1/"
COLECAO_FUSIONADA = "CB4A-WPM-PCA-FUSED-1"   # RGB 2 m (fusão PCA), COG, uint8
COLECAO_L4 = "CB4A-WPM-L4-DN-1"              # PAN 2 m + B/G/R/NIR 8 m, DN 10 bits, GeoTIFF em faixas
ASSET_FUSIONADO = "tci"
BANDAS_L4 = {"pan": "BAND0", "blue": "BAND1", "green": "BAND2", "red": "BAND3", "nir": "BAND4"}
RESOLUCAO_NATIVA = {"fusionado": 2.0, "pan": 2.0, "blue": 8.0, "green": 8.0, "red": 8.0, "nir": 8.0}

EPSG_SAIDA = 31981        # SIRGAS 2000 / UTM 21S, igual ao app
MARGEM_M = 100.0
GRADE_BASE_M = 40.0       # bordas das grades em múltiplos de 40 m (comum a 2, 8 e 10 m)          # margem em volta da mancha ao buscar cenas (plano, seção 3)
NODATA_ORIGEM = 0         # 0 = fora da cena nos dois produtos

# GDAL lendo arquivos remotos: não listar diretórios e só baixar os blocos necessários
AMBIENTE_GDAL = dict(
    GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
    CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif,.TIF,.tiff",
    GDAL_HTTP_MULTIRANGE="YES",
    GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
    GDAL_HTTP_MAX_RETRY="2",
    GDAL_HTTP_RETRY_DELAY="2",
)

_RE_PATH_ROW = re.compile(r"_(\d{8})_(\d{3})_(\d{3})")


# ------------------------------------------------------------------ modelos --
@dataclass
class Aquisicao:
    """Uma passagem do satélite (data + órbita), com os produtos disponíveis dela."""
    data: date
    path: str
    row: str
    geometria: object                                  # shapely, contorno útil comum aos produtos
    fusionado: str | None = None                       # href do RGB fusionado de 2 m
    l4: dict[str, str] = field(default_factory=dict)   # nome da banda -> href
    ids: list[str] = field(default_factory=list)

    @property
    def chave(self) -> tuple:
        return (self.data, self.path, self.row)


@dataclass
class Recorte:
    """Recorte reprojetado: dados (bandas, linhas, colunas) em float32, NaN onde não há dado."""
    dados: np.ndarray
    transform: Affine
    epsg: int
    resolucao: float
    fracao_sem_dado: float
    fonte: str


# ---------------------------------------------------------------- geometria --
def bbox_com_margem(bbox: tuple[float, float, float, float], margem_m: float = MARGEM_M):
    """Amplia um bbox (lon/lat) em `margem_m` metros para cada lado."""
    lon_min, lat_min, lon_max, lat_max = bbox
    lat_c = (lat_min + lat_max) / 2.0
    d_lat = margem_m / 111_320.0
    d_lon = margem_m / (111_320.0 * math.cos(math.radians(lat_c)))
    return (lon_min - d_lon, lat_min - d_lat, lon_max + d_lon, lat_max + d_lat)


def grade_saida(bbox, resolucao: float, epsg: int = EPSG_SAIDA):
    """
    Grade de saída com bordas em múltiplos de 40 m (GRADE_BASE_M): recortes de datas
    diferentes caem nos mesmos pixels, e as grades de 2, 8 e 10 m do mesmo bbox têm a mesma
    origem (1 pixel de 10 m = 5×5 pixels de 2 m). Retorna (transform, largura, altura).
    """
    passo = GRADE_BASE_M
    if (passo / resolucao) % 1:
        raise ValueError(f"resolução {resolucao} m não divide {passo} m")
    xmin, ymin, xmax, ymax = transform_bounds("EPSG:4326", f"EPSG:{epsg}", *bbox, densify_pts=21)
    xmin = math.floor(xmin / passo) * passo
    ymin = math.floor(ymin / passo) * passo
    xmax = math.ceil(xmax / passo) * passo
    ymax = math.ceil(ymax / passo) * passo
    largura = int(round((xmax - xmin) / resolucao))
    altura = int(round((ymax - ymin) / resolucao))
    return Affine(resolucao, 0.0, xmin, 0.0, -resolucao, ymax), largura, altura


# -------------------------------------------------------------------- busca --
def _item_dict(item) -> dict:
    return item if isinstance(item, dict) else item.to_dict()


def path_row_data(item) -> tuple[date, str, str]:
    """Data e órbita (path/row). O fusionado não traz path/row nas propriedades: vem do id."""
    d = _item_dict(item)
    props = d.get("properties", {})
    m = _RE_PATH_ROW.search(d["id"])
    if m:
        data = datetime.strptime(m.group(1), "%Y%m%d").date()
        path, row = m.group(2), m.group(3)
    else:
        data = datetime.fromisoformat(props["datetime"].replace("Z", "+00:00")).date()
        path, row = props.get("path"), props.get("row")
    path = str(props.get("path", path)).zfill(3)
    row = str(props.get("row", row)).zfill(3)
    return data, path, row


def cobre(item, bbox) -> bool:
    """True se o contorno da cena contém o bbox inteiro (só tocar não serve)."""
    geom = _item_dict(item).get("geometry")
    return bool(geom) and shape(geom).contains(box(*bbox))


def agrupar_aquisicoes(items, bbox) -> list[Aquisicao]:
    """Junta fusionado e L4 da mesma data/órbita, descartando cenas que não cobrem o bbox."""
    grupos: dict[tuple, Aquisicao] = {}
    for item in items:
        d = _item_dict(item)
        if not cobre(d, bbox):
            continue
        data, path, row = path_row_data(d)
        geom = shape(d["geometry"])
        chave = (data, path, row)
        aq = grupos.get(chave)
        if aq is None:
            aq = grupos[chave] = Aquisicao(data=data, path=path, row=row, geometria=geom)
        else:
            aq.geometria = aq.geometria.intersection(geom)
        aq.ids.append(d["id"])
        assets = d.get("assets", {})
        if d.get("collection") == COLECAO_FUSIONADA and ASSET_FUSIONADO in assets:
            aq.fusionado = assets[ASSET_FUSIONADO]["href"]
        elif d.get("collection") == COLECAO_L4:
            for nome, chave_asset in BANDAS_L4.items():
                if chave_asset in assets:
                    aq.l4[nome] = assets[chave_asset]["href"]
    return sorted(grupos.values(), key=lambda a: (a.data, a.path, a.row))


def abrir_catalogo():
    from pystac_client import Client
    return Client.open(STAC_INPE)


def buscar_aquisicoes(bbox, inicio: str, fim: str, margem_m: float = MARGEM_M,
                      colecoes=(COLECAO_FUSIONADA, COLECAO_L4), catalogo=None,
                      dormir=None) -> list[Aquisicao]:
    """
    Aquisições CBERS-4A entre `inicio` e `fim` (AAAA-MM-DD) cujo contorno contém o bbox
    (lon/lat) ampliado em `margem_m`. Ordenadas da mais antiga para a mais recente.
    """
    area = bbox_com_margem(bbox, margem_m)

    def consultar():
        cat = catalogo if catalogo is not None else abrir_catalogo()
        busca = cat.search(collections=list(colecoes), bbox=list(area),
                           datetime=f"{inicio}/{fim}", max_items=1000,
                           method="GET")   # o catálogo do INPE só anuncia GET
        return [_item_dict(i) for i in busca.items()]

    extras = {} if dormir is None else {"dormir": dormir}
    items = ao.com_tentativas(consultar, **extras)
    return agrupar_aquisicoes(items, area)


# ------------------------------------------------------------------ leitura --
def _chave_cache(href: str, bbox, resolucao: float, epsg: int, metodo: str) -> str:
    # a grade entra na chave: se a regra da grade mudar, o cache antigo não é reaproveitado
    transform, largura, altura = grade_saida(bbox, resolucao, epsg)
    grade = f"{tuple(transform)[:6]}|{largura}x{altura}"
    texto = f"{href}|{','.join(f'{v:.6f}' for v in bbox)}|{resolucao}|{epsg}|{metodo}|{grade}"
    return hashlib.sha1(texto.encode()).hexdigest()


def diretorio_cache() -> Path:
    return Path(os.environ.get("MONITOR_OBRAS_CACHE", Path.home() / ".cache" / "monitor_obras")) / "cbers"


def ler_recorte(href: str, bbox, resolucao: float, epsg: int = EPSG_SAIDA,
                reamostragem: Resampling = Resampling.bilinear, cache_dir: Path | None = None,
                dormir=None) -> Recorte:
    """
    Lê o recorte do bbox (lon/lat) de um GeoTIFF local ou remoto, reprojetado para `epsg`
    na `resolucao` (m). Só os blocos/faixas necessários são lidos. Pixels sem dado = NaN.
    Com `cache_dir`, o recorte é guardado em disco e não é baixado de novo.
    """
    transform, largura, altura = grade_saida(bbox, resolucao, epsg)
    if largura <= 0 or altura <= 0:
        raise ValueError("bbox vazio")

    arquivo = None
    if cache_dir is not None:
        arquivo = Path(cache_dir) / f"{_chave_cache(href, bbox, resolucao, epsg, reamostragem.name)}.npz"
        if arquivo.exists():
            z = np.load(arquivo)
            dados = z["dados"]
            return Recorte(dados, transform, epsg, resolucao, _fracao_sem_dado(dados), href)

    def ler():
        with rasterio.Env(**AMBIENTE_GDAL), rasterio.open(href) as src:
            nodata = src.nodata if src.nodata is not None else NODATA_ORIGEM
            with WarpedVRT(src, crs=f"EPSG:{epsg}", transform=transform, width=largura,
                           height=altura, resampling=reamostragem, src_nodata=nodata,
                           nodata=nodata) as vrt:
                bruto = vrt.read()
        dados = bruto.astype(np.float32)
        dados[bruto == nodata] = np.nan
        return dados

    extras = {} if dormir is None else {"dormir": dormir}
    dados = ao.com_tentativas(ler, **extras)

    if arquivo is not None:
        arquivo.parent.mkdir(parents=True, exist_ok=True)
        # nome temporário único: duas threads (ou duas sessões do app) podem ler o mesmo recorte
        # ao mesmo tempo; com um nome fixo, uma apagava o temporário da outra
        fd, tmp = tempfile.mkstemp(suffix=".npz", prefix=arquivo.stem + ".", dir=arquivo.parent)
        try:
            with os.fdopen(fd, "wb") as fh:
                np.savez_compressed(fh, dados=dados)
            os.replace(tmp, arquivo)
        except BaseException:
            Path(tmp).unlink(missing_ok=True)
            raise
    return Recorte(dados, transform, epsg, resolucao, _fracao_sem_dado(dados), href)


def _fracao_sem_dado(dados: np.ndarray) -> float:
    """Fração de pixels sem dado em alguma banda (borda da cena)."""
    return float(np.mean(np.any(np.isnan(dados), axis=0)))


def ler_fusionado(aq: Aquisicao, bbox, resolucao: float = 2.0, **kw) -> Recorte:
    """RGB fusionado de 2 m (bandas: vermelho, verde, azul; valores 1–255)."""
    if not aq.fusionado:
        raise LookupError(f"aquisição {aq.data} {aq.path}/{aq.row} sem produto fusionado")
    return ler_recorte(aq.fusionado, bbox, resolucao, **kw)


def ler_l4(aq: Aquisicao, bbox, bandas=("red", "nir"), resolucao: float | None = None, **kw) -> Recorte:
    """
    Bandas do L4 (DN de 10 bits), empilhadas na ordem pedida. Sem `resolucao`, usa a mais
    fina entre as bandas pedidas (PAN = 2 m; demais = 8 m). O PAN é lento (~2,5 min por
    recorte, arquivo em faixas): peça-o só quando não houver fusionado.
    """
    faltando = [b for b in bandas if b not in aq.l4]
    if faltando:
        raise LookupError(f"aquisição {aq.data} {aq.path}/{aq.row} sem bandas L4: {faltando}")
    if resolucao is None:
        resolucao = min(RESOLUCAO_NATIVA[b] for b in bandas)
    recortes = [ler_recorte(aq.l4[b], bbox, resolucao, **kw) for b in bandas]
    dados = np.concatenate([r.dados for r in recortes], axis=0)
    r0 = recortes[0]
    return Recorte(dados, r0.transform, r0.epsg, resolucao, _fracao_sem_dado(dados),
                   ";".join(aq.l4[b] for b in bandas))


def rgb_visual(recorte: Recorte, p_baixo: float = 2, p_alto: float = 98) -> np.ndarray:
    """Imagem (linhas, colunas, 3) em 0–1 para exibir, com esticamento por percentis."""
    rgb = np.moveaxis(recorte.dados[:3], 0, -1)
    validos = rgb[~np.isnan(rgb).any(axis=-1)]
    if validos.size == 0:
        return np.zeros(rgb.shape, dtype=np.float32)
    lo, hi = np.percentile(validos, (p_baixo, p_alto))
    saida = np.clip((rgb - lo) / max(hi - lo, 1e-6), 0, 1)
    return np.nan_to_num(saida, nan=0.0).astype(np.float32)


# ------------------------------------------------- referência Sentinel-2 --
@dataclass
class ReferenciaS2:
    """Sentinel-2 L2A limpo de data próxima, na grade de 10 m do bbox (B04, B03, B02, B08)."""
    dados: np.ndarray          # (4, linhas, colunas): vermelho, verde, azul, NIR (reflectância)
    data: date
    transform: Affine
    valido: np.ndarray | None = None   # pixels sem nuvem/sombra (mesma máscara da triagem)


def ler_referencia_s2(bbox, data_alvo: date, max_dias: int = 20, min_limpo: float = 0.90,
                      max_cenas: int = 6, dormir=None) -> ReferenciaS2 | None:
    """
    Sentinel-2 mais próximo de `data_alvo` (até `max_dias`) com pelo menos `min_limpo` do
    bbox sem nuvem/sombra (SCL + teste de manchas claras no azul, como na triagem). Serve de referência para verificar nuvens e medir o
    deslocamento do CBERS. Retorna None se não houver cena limpa.
    """
    from datetime import timedelta

    import planetary_computer
    import stackstac
    from pystac_client import Client

    transform, largura, altura = grade_saida(bbox, 10.0)
    limites = (transform.c, transform.f - altura * 10.0, transform.c + largura * 10.0, transform.f)
    ini, fim = data_alvo - timedelta(days=max_dias), data_alvo + timedelta(days=max_dias)

    def buscar():
        cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",
                          modifier=planetary_computer.sign_inplace)
        return list(cat.search(collections=["sentinel-2-l2a"], bbox=list(bbox),
                               datetime=f"{ini}/{fim}", query={"eo:cloud_cover": {"lt": 60}}).items())

    extras = {} if dormir is None else {"dormir": dormir}
    items = ao.com_tentativas(buscar, **extras)
    items.sort(key=lambda it: abs((it.datetime.date() - data_alvo).days))
    for it in items[:max_cenas]:
        def ler(it=it):
            return stackstac.stack(
                [it], assets=["B04", "B03", "B02", "B08", "SCL"], bounds=limites, epsg=EPSG_SAIDA,
                resolution=10, rescale=False, dtype="float32", fill_value=np.float32(np.nan),
                snap_bounds=False,
            ).compute().values[0]
        arr = ao.com_tentativas(ler, **extras)
        if arr.shape[1:] != (altura, largura):
            raise RuntimeError(f"grade do Sentinel-2 {arr.shape[1:]} difere da esperada {(altura, largura)}")
        pb = it.properties.get("s2:processing_baseline")
        refl = ao.reflectancia(arr[:4], pb)
        valido = ao.mascara_valida(arr[4], refl[2])
        if valido.mean() >= min_limpo:
            return ReferenciaS2(refl, it.datetime.date(), transform, valido)
    return None
