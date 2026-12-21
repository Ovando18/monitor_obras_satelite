"""
Detecção de alvos por lote (indícios de obra) numa série de até 8 cenas Sentinel-2.

Diferente da triagem por bairro (analise_obras.analisar_alteracao_obras, que compara 2 cenas
"antes" com 2 "depois" e só conta lotes que eram vegetados), aqui:

* a série inteira é usada e o ponto de corte antes/depois é testado em todas as posições
  (>= 2 cenas de cada lado), o que também estima QUANDO a mudança apareceu;
* além de supressão de vegetação / solo exposto, detecta NOVA COBERTURA (telhado) em área
  já urbanizada: o pixel fica bem mais claro e continua claro em todas as cenas seguintes;
* a área mínima cai para 3 pixels (300 m²), o tamanho de uma edificação média a 10 m/pixel.

Cada alvo traz um recorte de todas as datas para o painel "antes/depois" e a curva de
brilho/NDVI do lote ao longo do período.
"""
from __future__ import annotations

import warnings
from datetime import date, timedelta

import numpy as np
from scipy import ndimage

import analise_obras as ao

# --------------------------------------------------------------------------- limiares --
MIN_CENAS = 4                 # 2 antes + 2 depois
MIN_LADO = 2                  # cenas de cada lado do corte
LIMIAR_TELHADO = 0.06         # aumento de brilho visível (reflectância) em TODAS as cenas depois
RAZAO_TELHADO = 1.3           # ...e o pixel ficou >= 30% mais claro que antes
AREA_MIN_PX = 3               # 300 m²
FATOR_FRACO = 0.5             # crescimento do lote: vizinho com metade do aumento de brilho...
RAZAO_FRACA = 1.15            # ...e >= 15% mais claro nas 2 últimas cenas entra no mesmo alvo
MIN_PX_FORTES = 2             # um alvo precisa de >= 2 pixels com mudança forte
ALCANCE_FRACO_PX = 2          # pixel fraco só entra se estiver a até 20 m de um pixel forte
UNIR_LACUNA_PX = 1            # pedaços FORTES separados por até 1 pixel (10 m) formam o mesmo alvo
MARGEM_NUVEM_PX = 10          # 100 m em volta de nuvem/sombra também são descartados (bordas e névoa)
AREA_MAX_M2 = 30000.0         # mancha maior que 3 ha nesta escala é nuvem/névoa, não obra de lote
JANELA_RECORTE_PX = 16        # meia-janela do recorte de cada alvo (160 m para cada lado)
SCORE_FORTE = 1.2             # score = área (centenas de m²) x intensidade média da mudança
SCORE_MODERADO = 0.5          # ~300 m² que clareou 0,17 (exemplo da R. Guiratinga: 400–800 m², 0,58–1,2)
AREA_FORTE_M2 = 1000.0

TIPO_VEGETACAO = "Supressão de vegetação / solo exposto"
TIPO_TELHADO = "Nova cobertura / edificação"
BANDAS = ("red", "green", "blue", "nir")


def _ndvi(red, nir):
    """NDVI limitado a [-1, 1]: depois da normalização, red + nir pode ficar perto de zero (água,
    sombra, borda de cena) e o NDVI explodiria (ex.: +399), inflando a intensidade e o score."""
    with np.errstate(invalid="ignore"):
        return np.clip(ao.ndvi(red, nir), -1.0, 1.0)


def criterio_telhado(brilho_a, brilho_d, ndvi_d):
    """Pixel que ficou claro e não vegetado: telhado, laje ou estrutura nova."""
    with np.errstate(invalid="ignore"):
        return ((brilho_d - brilho_a) > LIMIAR_TELHADO) & (brilho_d > RAZAO_TELHADO * brilho_a) \
            & (ndvi_d < ao.NDVI_MAX_DEPOIS)


def _referencia(cenas: list[dict]) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return {b: np.nanmedian(np.stack([np.where(c["valido"], c[b], np.nan) for c in cenas]), axis=0)
                for b in BANDAS}


def mapa_mudancas(cenas: list[dict], com_intensidade: bool = False):
    """
    Para cada pixel: tipo de mudança (0 nenhuma, 1 vegetação/solo, 2 telhado) e o índice k da
    primeira cena "depois" (a mudança apareceu entre cenas[k-1] e cenas[k]); -1 sem mudança.
    A mudança precisa valer em TODAS as cenas depois em que o pixel está sem nuvem, e o pixel
    precisa estar sem nuvem em pelo menos MIN_LADO cenas antes e MIN_LADO depois.
    Com com_intensidade=True devolve também a intensidade por pixel (aumento médio de brilho
    para telhado, queda média de NDVI para vegetação), medida no corte k do pixel.
    """
    T = len(cenas)
    forma = cenas[0]["red"].shape
    quando = np.full(forma, -1, dtype=int)
    tipo = np.zeros(forma, dtype=np.uint8)
    intens = np.zeros(forma, dtype=np.float32)
    if T < MIN_CENAS:
        return (tipo, quando, intens) if com_intensidade else (tipo, quando)
    for k in range(MIN_LADO, T - MIN_LADO + 1):
        antes = cenas[:k]
        ref = _referencia(antes)
        n_antes = np.sum([c["valido"] for c in antes], axis=0)
        ndvi_a = _ndvi(ref["red"], ref["nir"])
        brilho_a = ao.brilho_visivel(ref["red"], ref["green"], ref["blue"])
        base = np.isfinite(ndvi_a) & np.isfinite(brilho_a) & (n_antes >= MIN_LADO)
        n_val = np.zeros(forma, dtype=int)
        n_veg = np.zeros(forma, dtype=int)
        n_tel = np.zeros(forma, dtype=int)
        s_dbri = np.zeros(forma, dtype=np.float32)
        s_dndvi = np.zeros(forma, dtype=np.float32)
        for c in cenas[k:]:
            v = c["valido"] & base
            n = {b: ao._normalizar_radiometria(c[b], ref[b], v) for b in BANDAS}
            ndvi_d = _ndvi(n["red"], n["nir"])
            brilho_d = ao.brilho_visivel(n["red"], n["green"], n["blue"])
            sup, exp = ao.criterios_mudanca(ndvi_a, brilho_a, ndvi_d, brilho_d)
            n_val += v
            n_veg += v & (sup | exp)
            n_tel += v & criterio_telhado(brilho_a, brilho_d, ndvi_d)
            s_dbri += np.where(v, np.nan_to_num(brilho_d - brilho_a), 0)
            s_dndvi += np.where(v, np.nan_to_num(ndvi_a - ndvi_d), 0)
        ok = base & (n_val >= MIN_LADO)
        veg = ok & (n_veg == n_val)
        tel = ok & (n_tel == n_val)
        livre = quando < 0
        for m, t, soma in ((veg, 1, s_dndvi), (tel & ~veg, 2, s_dbri)):
            sel = livre & m
            quando[sel] = k
            tipo[sel] = t
            intens[sel] = soma[sel] / np.maximum(n_val[sel], 1)
    # vegetação: abertura 2x2 tira pixels isolados de borda; telhado fica como está (já é pequeno)
    veg_limpa = ndimage.binary_opening(tipo == 1, structure=np.ones((2, 2), dtype=bool))
    tipo[(tipo == 1) & ~veg_limpa] = 0
    quando[tipo == 0] = -1
    intens[tipo == 0] = 0
    return (tipo, quando, intens) if com_intensidade else (tipo, quando)


def com_margem_de_nuvem(cenas: list[dict], margem_px: int = None) -> list[dict]:
    """Cópias rasas das cenas com 'valido' encolhido: tira margem_px em volta do que é inválido."""
    margem_px = MARGEM_NUVEM_PX if margem_px is None else margem_px
    if not margem_px:
        return cenas
    saida = []
    for c in cenas:
        invalido = ~c["valido"]
        if invalido.any() and not invalido.all():
            invalido = ndimage.binary_dilation(invalido, iterations=margem_px)
        saida.append({**c, "valido": c["valido"] & ~invalido})
    return saida


def mapa_fraco(cenas: list[dict]) -> np.ndarray:
    """
    Mudança fraca e persistente: as MIN_LADO últimas cenas (normalizadas) contra a mediana das
    MIN_LADO primeiras, com metade dos limiares. Serve só para crescer um alvo já detectado
    (histerese): obra em andamento clareia aos poucos e pixels mistos de borda mudam menos.
    """
    if len(cenas) < MIN_CENAS:
        return np.zeros(cenas[0]["red"].shape, dtype=bool)
    ref = _referencia(cenas[:MIN_LADO])
    ndvi_a = _ndvi(ref["red"], ref["nir"])
    brilho_a = ao.brilho_visivel(ref["red"], ref["green"], ref["blue"])
    fraco = np.isfinite(brilho_a)
    n_val = np.zeros(fraco.shape, dtype=int)
    for c in cenas[-MIN_LADO:]:
        v = c["valido"] & fraco
        n = {b: ao._normalizar_radiometria(c[b], ref[b], v) for b in BANDAS}
        brilho_d = ao.brilho_visivel(n["red"], n["green"], n["blue"])
        ndvi_d = _ndvi(n["red"], n["nir"])
        with np.errstate(invalid="ignore"):
            ok = ((brilho_d - brilho_a) > FATOR_FRACO * LIMIAR_TELHADO) & (brilho_d > RAZAO_FRACA * brilho_a) \
                & (ndvi_d < ao.NDVI_MAX_DEPOIS) | ((ndvi_a - ndvi_d) > FATOR_FRACO * ao.LIMIAR_QUEDA_NDVI)
        fraco &= v & ok
        n_val += v
    return fraco


def _media_pontas(serie, fim: bool, n: int = MIN_LADO) -> float:
    vals = [v for v in serie if np.isfinite(v)]
    vals = vals[-n:] if fim else vals[:n]
    return float(np.mean(vals)) if vals else float("nan")


def forca(score: float, area_m2: float) -> str:
    if score >= SCORE_FORTE or area_m2 >= AREA_FORTE_M2:
        return "Forte"
    if score >= SCORE_MODERADO:
        return "Moderado"
    return "Fraco"


def detectar_alvos(cenas: list[dict], transform, epsg: int = 31981, origem: str = "") -> list[dict]:
    """
    cenas: em ordem cronológica, com red/green/blue/nir (reflectância), valido e data (dd/mm/aaaa).
    transform: Affine da grade (pixel -> coordenada projetada).
    Retorna os alvos ordenados do mais forte para o mais fraco.
    """
    from pyproj import Transformer

    cenas = com_margem_de_nuvem(cenas)
    tipo, quando, intens = mapa_mudancas(cenas, com_intensidade=True)
    forte = tipo > 0
    if not forte.any():
        return []
    # histerese: componentes de (forte | fraco) que contêm pelo menos um pixel forte
    perto = ndimage.binary_dilation(forte, iterations=ALCANCE_FRACO_PX)
    candidato = forte | (mapa_fraco(cenas) & perto)
    grupos = candidato | (ndimage.binary_dilation(forte, iterations=UNIR_LACUNA_PX) if UNIR_LACUNA_PX else forte)
    rot, n = ndimage.label(grupos, structure=np.ones((3, 3), dtype=bool))
    rot[~candidato] = 0
    n_fortes = np.bincount(rot[forte], minlength=n + 1)
    n_fortes[0] = 0
    rot[n_fortes[rot] < MIN_PX_FORTES] = 0
    para_geo = Transformer.from_crs(epsg, 4326, always_xy=True)
    brilhos = [ao.brilho_visivel(c["red"], c["green"], c["blue"]) for c in cenas]
    ndvis = [_ndvi(c["red"], c["nir"]) for c in cenas]
    validos = [c["valido"] for c in cenas]
    H, W = tipo.shape
    alvos = []
    for i, fatia in enumerate(ndimage.find_objects(rot), start=1):
        m = rot[fatia] == i
        npx = int(m.sum())
        if npx < AREA_MIN_PX or npx * ao.PIXEL_M2 > AREA_MAX_M2:
            continue
        # tudo é calculado na caixa do alvo (fatia), não na grade inteira: memória e tempo
        mascara = m
        nucleo = mascara & forte[fatia]
        k = int(np.bincount(quando[fatia][nucleo]).argmax())        # corte mais votado no lote
        t = int(np.bincount(tipo[fatia][nucleo]).argmax())
        brilho = [float(np.nanmean(b[fatia][mascara & v[fatia]])) if (mascara & v[fatia]).any() else np.nan
                  for b, v in zip(brilhos, validos)]
        ndvi = [float(np.nanmean(n[fatia][mascara & v[fatia]])) if (mascara & v[fatia]).any() else np.nan
                for n, v in zip(ndvis, validos)]
        # variação total do lote no período: últimas 2 cenas contra as 2 primeiras (obra em
        # andamento muda aos poucos, então a diferença no corte k subestima a mudança)
        if t == 2:
            total = _media_pontas(brilho, fim=True) - _media_pontas(brilho, fim=False)
        else:
            total = _media_pontas(ndvi, fim=False) - _media_pontas(ndvi, fim=True)
        intensidade = float(max(np.mean(intens[fatia][nucleo]), total if np.isfinite(total) else 0.0))
        area_m2 = npx * ao.PIXEL_M2
        score = round(area_m2 / 100.0 * max(intensidade, 0.0), 2)
        lin, col = ndimage.center_of_mass(mascara)
        lin += fatia[0].start
        col += fatia[1].start
        x, y = transform @ (col + 0.5, lin + 0.5)
        lon, lat = para_geo.transform(x, y)
        l0 = int(np.clip(round(lin) - JANELA_RECORTE_PX, 0, max(H - 2 * JANELA_RECORTE_PX, 0)))
        c0 = int(np.clip(round(col) - JANELA_RECORTE_PX, 0, max(W - 2 * JANELA_RECORTE_PX, 0)))
        jan = np.s_[l0:l0 + 2 * JANELA_RECORTE_PX, c0:c0 + 2 * JANELA_RECORTE_PX]
        alvos.append(dict(
            tipo=TIPO_TELHADO if t == 2 else TIPO_VEGETACAO,
            area_m2=float(area_m2),
            intensidade=round(intensidade, 3),
            score=score,
            forca=forca(score, area_m2),
            lat=float(lat), lon=float(lon),
            k=k,
            data_antes=cenas[k - 1]["data"], data_depois=cenas[k]["data"],
            datas=[c["data"] for c in cenas],
            serie_brilho=brilho, serie_ndvi=ndvi,
            recorte=np.stack([np.stack([c[b][jan] for b in ("red", "green", "blue")], axis=-1)
                              for c in cenas]).astype(np.float32),
            recorte_valido=np.stack([c["valido"][jan] for c in cenas]),
            recorte_mascara=rot[jan] == i,
            janela=(l0, c0),
            transform=tuple(transform)[:6], epsg=epsg,
            ultima_limpa=max((j for j, v in enumerate(validos) if v[fatia][mascara].mean() >= 0.8),
                             default=len(cenas) - 1),
            origem=origem,
        ))
        compactar_recorte(alvos[-1])
    alvos.sort(key=lambda a: -a["score"])
    return alvos


# sazonal: a mudança deste ano não supera a do ano anterior, na mesma época, por pelo menos:
EXCESSO_MIN_TELHADO = LIMIAR_TELHADO          # 0,06 de brilho
EXCESSO_MIN_VEGETACAO = ao.LIMIAR_QUEDA_NDVI  # 0,15 de NDVI


def marcar_sazonais(alvos: list[dict], cenas_ano_anterior: list[dict], transform, epsg: int = 31981) -> list[dict]:
    """
    Compara cada alvo com a MESMA época do ano anterior (mesma grade). Telhados metálicos
    clareiam no verão (sol mais alto) e pasto seca/rebrota todo ano: se a variação do lote
    neste ano não passa da variação do ano anterior por EXCESSO_MIN_*, é sazonal, não obra.
    Uma casa nova ao lado de um telhado que clareia todo verão continua sendo obra, porque a
    mudança dela é bem maior que a sazonal.
    Marca a['sazonal'] = True/False (None sem cenas do ano anterior) e a['variacao_ano_anterior'].
    """
    if len(cenas_ano_anterior) < MIN_CENAS:
        for a in alvos:
            a["sazonal"] = None
            a["variacao_ano_anterior"] = None
        return alvos
    dbri, dndvi = variacao_total(com_margem_de_nuvem(cenas_ano_anterior))
    for a in alvos:
        telhado = a["tipo"] == TIPO_TELHADO
        l0, c0 = a["janela"]
        m = a["recorte_mascara"]
        jan = np.s_[l0:l0 + m.shape[0], c0:c0 + m.shape[1]]
        vals = (dbri if telhado else dndvi)[jan][m]
        vals = vals[np.isfinite(vals)]
        if vals.size == 0:
            a["sazonal"] = None
            a["variacao_ano_anterior"] = None
            continue
        anterior = float(np.mean(vals))
        a["variacao_ano_anterior"] = round(anterior, 3)
        a["sazonal"] = bool(a["intensidade"] - anterior < (EXCESSO_MIN_TELHADO if telhado else EXCESSO_MIN_VEGETACAO))
    return alvos


def variacao_total(cenas: list[dict]) -> tuple[np.ndarray, np.ndarray]:
    """Por pixel: aumento de brilho e queda de NDVI das MIN_LADO últimas cenas contra as MIN_LADO primeiras."""
    ref = _referencia(cenas[:MIN_LADO])
    ndvi_a = _ndvi(ref["red"], ref["nir"])
    brilho_a = ao.brilho_visivel(ref["red"], ref["green"], ref["blue"])
    fim = []
    for c in cenas[-MIN_LADO:]:
        n = {b: ao._normalizar_radiometria(c[b], ref[b], c["valido"]) for b in BANDAS}
        fim.append({b: np.where(c["valido"], n[b], np.nan) for b in BANDAS})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        med = {b: np.nanmean(np.stack([f[b] for f in fim]), axis=0) for b in BANDAS}
    return (ao.brilho_visivel(med["red"], med["green"], med["blue"]) - brilho_a,
            ndvi_a - _ndvi(med["red"], med["nir"]))


def deduplicar(alvos: list[dict], dist_m: float = 30.0) -> list[dict]:
    """Remove alvos repetidos (sobreposição entre recortes vizinhos), mantendo o de maior score."""
    finais: list[dict] = []
    for a in sorted(alvos, key=lambda a: -a["score"]):
        if any(_dist_m(a, b) < dist_m for b in finais):
            continue
        finais.append(a)
    return finais


def _dist_m(a, b):
    dlat = (a["lat"] - b["lat"]) * 111_320.0
    dlon = (a["lon"] - b["lon"]) * 111_320.0 * np.cos(np.radians(a["lat"]))
    return float(np.hypot(dlat, dlon))


# --------------------------------------------------------------------------- dados --
MAX_DIAS_PERIODO = 10       # dias candidatos baixados dentro do período pedido
MAX_DIAS_CONTEXTO = 6       # dias candidatos baixados antes do período ("antes" de referência)
CONTEXTO_MESES = 8          # quanto recuar para o contexto; período (4) + 8 = 12 meses, o máximo da regra
MAX_NUVEM_LOCAL = 60.0      # % de nuvem sobre o recorte; o resto é tratado pixel a pixel
MARGEM_NEVOA = 0.03         # só descarta névoa/fumaça muito forte (a normalização cuida do resto)


def _buscar_itens(bbox, inicio: str, fim: str):
    import planetary_computer
    from pystac_client import Client
    catalogo = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",
                           modifier=planetary_computer.sign_inplace)
    return sorted(catalogo.search(collections=["sentinel-2-l2a"], bbox=list(bbox), datetime=f"{inicio}/{fim}",
                                  query={"eo:cloud_cover": {"lt": 60}}).items(), key=lambda x: x.datetime)


def escolher_cenas(candidatas: list[dict], inicio_periodo, n: int = 8,
                   max_nuvem_local: float = MAX_NUVEM_LOCAL) -> list[dict]:
    """
    candidatas: de preparar_cena(), com 'dia' (date), em ordem cronológica.
    Prioriza cenas DENTRO do período (até n-2, espaçadas) e completa com as mais recentes
    de antes do período, para ter pelo menos 2 cenas de referência "antes".
    """
    ao._mascarar_sombras(candidatas)
    boas = [c for c in candidatas if c["limpo"] >= 1 - max_nuvem_local / 100.0]
    if boas:
        ref = min(c["nevoa"] for c in boas)
        boas = [c for c in boas if c["nevoa"] <= ref + MARGEM_NEVOA]
    dentro = [c for c in boas if c["dia"] >= inicio_periodo]
    fora = [c for c in boas if c["dia"] < inicio_periodo]
    n_fora = min(len(fora), max(MIN_LADO, n - len(dentro)))
    n_dentro = min(len(dentro), n - n_fora)
    sel_d = [dentro[i] for i in ao.selecionar_indices_espacados(len(dentro), n_dentro)] if n_dentro else []
    sel_f = fora[len(fora) - n_fora:] if n_fora else []
    return sel_f + sel_d


def carregar_serie(bbox, data_inicio: str, data_fim: str, n: int = 8, contexto_meses: int = CONTEXTO_MESES):
    """
    Baixa a série Sentinel-2 L2A (Planetary Computer) do bbox [lon0, lat0, lon1, lat1].
    Usa as cenas do período e, como referência "antes", cenas de até contexto_meses antes do
    início (janela total <= 12 meses). Junta tiles/órbitas da mesma data num mosaico.
    Retorna (cenas, transform).
    """
    from datetime import date, timedelta

    import stackstac
    from affine import Affine

    ini = date.fromisoformat(data_inicio)
    fim = date.fromisoformat(data_fim)
    ini_ctx = max(ini - timedelta(days=round(30.4 * contexto_meses)), fim - timedelta(days=366))
    itens = _buscar_itens(bbox, ini_ctx.isoformat(), data_fim)
    por_dia: dict = {}
    for it in itens:
        por_dia.setdefault(it.datetime.date(), []).append(it)
    dias_d = [d for d in sorted(por_dia) if d >= ini]
    dias_f = [d for d in sorted(por_dia) if d < ini]
    def nuvem(d):
        return min(it.properties.get("eo:cloud_cover", 100) for it in por_dia[d])
    # os dias menos nublados no tile (o filtro fino de nuvem é feito no recorte, depois)
    dias_d = sorted(sorted(dias_d, key=nuvem)[:MAX_DIAS_PERIODO])
    dias_f = sorted(sorted(dias_f[-3 * MAX_DIAS_CONTEXTO:], key=nuvem)[:MAX_DIAS_CONTEXTO])
    dias = dias_f + dias_d
    if len(dias) < MIN_CENAS:
        return [], None
    escolhidos = [it for d in dias for it in por_dia[d]]
    dados = stackstac.stack(escolhidos, assets=["B04", "B03", "B02", "B08", "SCL"], bounds_latlon=list(bbox),
                            resolution=10, epsg=31981, rescale=False, dtype="uint16",
                            fill_value=np.uint16(0)).compute()     # uint16: metade da memória do float32
    arr = dados.values
    transform = dados.attrs.get("transform") or Affine(10, 0, float(dados.x[0]), 0, -10, float(dados.y[0]))
    candidatas = []
    pos = 0
    for d in dias:
        k = len(por_dia[d])
        mosaico = arr[pos].copy()
        for j in range(pos + 1, pos + k):
            vazio = mosaico[4] == 0                    # SCL 0 = sem dado
            mosaico[:, vazio] = arr[j][:, vazio]
        mosaico = mosaico.astype(np.float32)
        mosaico[:, mosaico[4] == 0] = np.nan           # fora da cena: NaN, como antes
        pos += k
        it0 = por_dia[d][0]
        cena = ao.preparar_cena(mosaico, it0.properties.get("s2:processing_baseline"),
                                it0.datetime.strftime("%d/%m/%Y"))
        cena["dia"] = d
        candidatas.append(cena)
    del arr, dados        # libera o cubo baixado (memória do Streamlit Cloud)
    return escolher_cenas(candidatas, ini, n=n), transform


def um_ano_antes(data_iso: str) -> str:
    d = date.fromisoformat(data_iso)
    try:
        return d.replace(year=d.year - 1).isoformat()
    except ValueError:                       # 29/02
        return (d - timedelta(days=365)).isoformat()


def analisar_area(bbox, data_inicio: str, data_fim: str, origem: str = "", comparar_ano_anterior: bool = True):
    """
    Série do período -> alvos com a mudança dentro do período -> teste sazonal contra a mesma
    época do ano anterior. Retorna (alvos, datas_usadas, datas_ano_anterior).
    """
    cenas, transform = carregar_serie(bbox, data_inicio, data_fim)
    datas = [c["data"] for c in cenas]
    if len(cenas) < MIN_CENAS:
        return [], datas, []
    alvos = [compactar_recorte(a) for a in detectar_alvos(cenas, transform, origem=origem)
             if depois_do_inicio(a, data_inicio)]
    del cenas
    datas_ant = []
    if comparar_ano_anterior and alvos:
        ant, tr_ant = carregar_serie(bbox, um_ano_antes(data_inicio), um_ano_antes(data_fim))
        datas_ant = [c["data"] for c in ant]
        if tr_ant is not None and tuple(tr_ant)[:6] != tuple(transform)[:6]:
            ant = []                          # grade diferente: não dá para comparar pixel a pixel
        marcar_sazonais(alvos, ant, transform)
    else:
        for a in alvos:
            a["sazonal"] = None
            a["variacao_ano_anterior"] = None
    return alvos, datas, datas_ant


def compactar_recorte(alvo: dict) -> dict:
    """Recorte em uint8 com o MESMO contraste em todas as datas (1/4 da memória do float32)."""
    r = alvo.get("recorte")
    if r is None or r.dtype == np.uint8:
        return alvo
    ok = np.isfinite(r)
    lo, hi = np.nanpercentile(r[ok], (2, 98)) if ok.any() else (0.0, 0.3)
    alvo["recorte"] = (np.clip((np.nan_to_num(r) - lo) / (hi - lo + 1e-6), 0, 1) * 255).astype(np.uint8)
    return alvo


def depois_do_inicio(alvo: dict, data_inicio: str) -> bool:
    """A mudança apareceu dentro do período pedido (a 1ª imagem "depois" é posterior ao início)."""
    from datetime import date, datetime
    d = datetime.strptime(alvo["data_depois"], "%d/%m/%Y").date()
    return d >= date.fromisoformat(data_inicio)


# --------------------------------------------------------------------------- grade --
# área urbana de Campo Grande/MS (aprox.), em graus
BBOX_CIDADE = (-54.745, -20.585, -54.500, -20.375)   # (lon_min, lat_min, lon_max, lat_max)


def grade(bbox=BBOX_CIDADE, lado_km: float = 5.0, sobreposicao_m: float = 100.0) -> list[tuple]:
    """Divide o bbox em quadrados de ~lado_km, com pequena sobreposição para não cortar lotes."""
    lon0, lat0, lon1, lat1 = bbox
    dlat = lado_km / 111.32
    dlon = lado_km / (111.32 * np.cos(np.radians((lat0 + lat1) / 2)))
    mlat = sobreposicao_m / 111_320.0
    mlon = sobreposicao_m / (111_320.0 * np.cos(np.radians((lat0 + lat1) / 2)))
    celulas = []
    lat = lat0
    while lat < lat1 - 1e-9:
        lon = lon0
        while lon < lon1 - 1e-9:
            celulas.append((round(lon - mlon, 6), round(lat - mlat, 6),
                            round(min(lon + dlon, lon1) + mlon, 6), round(min(lat + dlat, lat1) + mlat, 6)))
            lon += dlon
        lat += dlat
    return celulas


def bbox_raio(lat: float, lon: float, raio_m: float) -> list[float]:
    dlat = raio_m / 111_320.0
    dlon = raio_m / (111_320.0 * np.cos(np.radians(lat)))
    return [lon - dlon, lat - dlat, lon + dlon, lat + dlat]


# --------------------------------------------------------------------------- figura --
def figura_alvo(alvo: dict, titulo: str = ""):
    """Faixa com o recorte (320 m) de todas as datas + curva de brilho/NDVI do lote."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rec = alvo["recorte"]
    if rec.dtype == np.uint8:
        rec = rec.astype(np.float32) / 255.0
    T = rec.shape[0]
    # contraste fixo para TODAS as datas (comparável entre elas)
    valid = np.isfinite(rec)
    lo, hi = np.nanpercentile(rec[valid], (2, 99.5)) if valid.any() else (0, 0.3)
    fig = plt.figure(figsize=(max(2.1 * T, 10), 5.4))
    gs = fig.add_gridspec(2, T, height_ratios=[1.25, 1])
    for t in range(T):
        ax = fig.add_subplot(gs[0, t])
        img = np.clip((np.nan_to_num(rec[t]) - lo) / (hi - lo + 1e-6), 0, 1)
        ax.imshow(img, interpolation="nearest")
        ax.contour(alvo["recorte_mascara"], [0.5], colors="cyan" if t < alvo["k"] else "red", linewidths=1.2)
        cor = "#B22222" if t == alvo["k"] else "black"
        ax.set_title(("DEPOIS\n" if t == alvo["k"] else "\n") + alvo["datas"][t], fontsize=8, color=cor)
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_edgecolor(cor); s.set_linewidth(2 if t == alvo["k"] else 0.5)
        if t < len(alvo["recorte_valido"]) and alvo["recorte_valido"][t][alvo["recorte_mascara"]].mean() < 0.5:
            ax.text(0.5, 0.05, "nuvem", transform=ax.transAxes, ha="center", fontsize=7, color="yellow")
    ax = fig.add_subplot(gs[1, :])
    x = np.arange(T)
    ax.plot(x, alvo["serie_brilho"], "o-", color="#C0392B", label="Brilho visível (telhado/solo ↑)")
    ax.set_ylabel("Brilho", color="#C0392B")
    ax2 = ax.twinx()
    ax2.plot(x, alvo["serie_ndvi"], "s--", color="#1E8449", label="NDVI (vegetação ↓)")
    ax2.set_ylabel("NDVI", color="#1E8449")
    ax.axvspan(alvo["k"] - 1, alvo["k"], color="#F5B041", alpha=0.3, label="mudança apareceu aqui")
    ax.set_xticks(x, alvo["datas"], fontsize=8)
    ax.grid(alpha=0.3)
    linhas = ax.get_legend_handles_labels(); linhas2 = ax2.get_legend_handles_labels()
    ax.legend(linhas[0] + linhas2[0], linhas[1] + linhas2[1], fontsize=8, loc="upper left")
    fig.suptitle(titulo or f"{alvo['tipo']} — {alvo['area_m2']:.0f} m² — entre {alvo['data_antes']} e "
                 f"{alvo['data_depois']}", fontsize=11, fontweight="bold")
    fig.tight_layout()
    return fig
