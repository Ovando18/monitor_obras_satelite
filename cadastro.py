"""
Cadastro territorial de imóveis da Prefeitura de Campo Grande (SISGRAN / PLANURB).

O SISGRAN não libera a extração do cadastro inteiro ("Camada não habilitada para extração
integral") e limita cada identificação a 8 imóveis. Por isso este módulo faz exatamente o que
um usuário faz no portal: clica em alguns pontos DO ALVO (no máximo MAX_PONTOS), um por vez,
com intervalo entre as consultas, e anota o lote de cada ponto.

Com isso cada alvo ganha: inscrição, endereço oficial, quadra/lote, área do terreno, área
edificada cadastrada e uso; e um indício comparando a área da mudança com o cadastro.
"""
from __future__ import annotations

import threading
import time

import numpy as np

URL_WMS = "https://sisgranmaps.campogrande.ms.gov.br/sisgran/api/v1/maps/wms"
CAMADA = "sisgran:vw_infra_imoveis"
MAX_PONTOS = 12               # consultas por alvo
INTERVALO_S = 0.5             # entre consultas (o portal é público; não sobrecarregar)
MEIA_JANELA_GRAUS = 0.0007    # "tela" de ~150 m em volta do ponto, como um clique no zoom 18
MAX_FEATURES = 8              # limite do SISGRAN por identificação
MARGEM_PIXEL_M2 = 100.0       # 1 pixel Sentinel-2: tolerância ao comparar com a área cadastrada
AREA_RELEVANTE_M2 = 200.0     # lote com só 1 ponto da mudança pode ser pixel misto de borda
USER_AGENT = "monitor-obras-campo-grande/1.0 (consulta pontual ao cadastro)"

INDICIO_SEM_EDIFICACAO = "🔴 Obra em lote sem área edificada no cadastro"
INDICIO_MAIOR = "🟠 Mudança maior que a área edificada cadastrada"
INDICIO_COMPATIVEL = "🟢 Lote já tem área edificada cadastrada compatível"
INDICIO_SEM_LOTE = "⚪ Fora de lote cadastrado (rua, área pública ou loteamento novo)"
ORDEM_INDICIO = [INDICIO_SEM_EDIFICACAO, INDICIO_MAIOR, INDICIO_SEM_LOTE, INDICIO_COMPATIVEL]

_trava = threading.Lock()
_ultima = [0.0]


def parametros_ponto(lat: float, lon: float) -> dict:
    d = MEIA_JANELA_GRAUS
    return {
        "SERVICE": "WMS", "VERSION": "1.3.0", "REQUEST": "GetFeatureInfo",
        "FORMAT": "image/png", "TRANSPARENT": "true", "STYLES": "",
        "LAYERS": CAMADA, "QUERY_LAYERS": CAMADA, "CRS": "EPSG:4326",
        # WMS 1.3.0 com EPSG:4326: eixo latitude primeiro
        "BBOX": f"{lat - d:.7f},{lon - d:.7f},{lat + d:.7f},{lon + d:.7f}",
        "WIDTH": "256", "HEIGHT": "256", "I": "128", "J": "128",
        "INFO_FORMAT": "application/json", "FEATURE_COUNT": str(MAX_FEATURES),
    }


def consultar_ponto(lat: float, lon: float, sessao=None, dormir=time.sleep) -> list[dict]:
    """Imóveis no ponto (como um clique no SISGRAN). Respeita INTERVALO_S entre consultas."""
    import requests

    with _trava:
        espera = INTERVALO_S - (time.monotonic() - _ultima[0])
        if espera > 0:
            dormir(espera)
        _ultima[0] = time.monotonic()
    s = sessao or requests
    r = s.get(URL_WMS, params=parametros_ponto(lat, lon), timeout=20, headers={"User-Agent": USER_AGENT})
    r.raise_for_status()
    return r.json().get("features", [])


def _contem(feature: dict, lat: float, lon: float) -> bool:
    """Contém o ponto? (a geometria vem arredondada a 4 casas, ~10 m; serve para desempatar)."""
    from shapely.geometry import Point, shape
    try:
        return shape(feature["geometry"]).buffer(0.00005).contains(Point(lon, lat))
    except Exception:  # noqa: BLE001 — geometria inválida: não desempata
        return False


def lote_do_ponto(features: list[dict], lat: float, lon: float) -> dict | None:
    """O SISGRAN devolve os imóveis perto do clique; fica com o que contém o ponto (ou o 1º)."""
    if not features:
        return None
    for f in features:
        if _contem(f, lat, lon):
            return f
    return features[0]


def pontos_do_alvo(alvo: dict, max_pontos: int = MAX_PONTOS) -> list[tuple[float, float]]:
    """Centros dos pixels do alvo (amostra espaçada, no máximo max_pontos); senão o centroide."""
    m = alvo.get("recorte_mascara")
    tr = alvo.get("transform")
    if m is None or tr is None or "janela" not in alvo:
        return [(alvo["lat"], alvo["lon"])]
    from affine import Affine
    from pyproj import Transformer

    transform = Affine(*tr)
    para_geo = Transformer.from_crs(alvo.get("epsg", 31981), 4326, always_xy=True)
    l0, c0 = alvo["janela"]
    lins, cols = np.nonzero(m)
    idx = np.unique(np.linspace(0, len(lins) - 1, min(max_pontos, len(lins))).round().astype(int))
    pontos = []
    for i in idx:
        x, y = transform @ (c0 + cols[i] + 0.5, l0 + lins[i] + 0.5)
        lon, lat = para_geo.transform(x, y)
        pontos.append((round(float(lat), 7), round(float(lon), 7)))
    return pontos


def lotes_do_alvo(pontos, area_alvo_m2: float, consultar=consultar_ponto) -> list[dict]:
    """
    Consulta cada ponto e agrega por lote. A área da mudança em cada lote é a fração dos pontos
    que caíram nele vezes a área do alvo. Pontos fora de qualquer lote entram como lote None.
    """
    contagem: dict = {}
    dados: dict = {}
    for lat, lon in pontos:
        f = lote_do_ponto(consultar(lat, lon), lat, lon)
        chave = None if f is None else f["properties"].get("codlote") or f.get("id")
        contagem[chave] = contagem.get(chave, 0) + 1
        if f is not None:
            dados[chave] = f["properties"]
    n = max(len(pontos), 1)
    saida = []
    for chave, k in sorted(contagem.items(), key=lambda kv: -kv[1]):
        area = round(area_alvo_m2 * k / n)
        if chave is None:
            saida.append(dict(codlote=None, area_mudanca_m2=area, pontos=k))
            continue
        p = dados[chave]
        saida.append(dict(
            codlote=p.get("codlote"),
            endereco=formatar_endereco(p),
            parcelamento=(p.get("parcelamen") or "").strip(),
            quadra=_sem_zeros(p.get("quadra")), lote=_sem_zeros(p.get("lote")),
            bairro=(p.get("nomebairro") or "").strip(),
            area_terreno_m2=_num(p.get("areaterren")),
            area_edificada_m2=_num(p.get("areaedific")),
            uso=(p.get("usoimovel") or "").strip(),
            data_referencia=(p.get("data_referencia") or "").rstrip("Z"),
            area_mudanca_m2=area, pontos=k,
        ))
    return saida


def indicio_do_lote(lote: dict, tipo_telhado: bool) -> str:
    if lote.get("codlote") is None:
        return INDICIO_SEM_LOTE
    edif = lote.get("area_edificada_m2")
    if not edif:
        return INDICIO_SEM_EDIFICACAO
    if tipo_telhado and lote["area_mudanca_m2"] > edif + MARGEM_PIXEL_M2:
        return INDICIO_MAIOR
    return INDICIO_COMPATIVEL


def avaliar(alvo: dict, lotes: list[dict]) -> dict:
    """Indício de cada lote e o do alvo (o mais grave entre os lotes com mudança relevante)."""
    telhado = alvo["tipo"].startswith("Nova cobertura")
    for l in lotes:
        l["indicio"] = indicio_do_lote(l, telhado)
    relevantes = [l for l in lotes if l["area_mudanca_m2"] >= AREA_RELEVANTE_M2] or lotes
    pior = min((l["indicio"] for l in relevantes), key=ORDEM_INDICIO.index, default=INDICIO_SEM_LOTE)
    datas = sorted({l["data_referencia"] for l in lotes if l.get("data_referencia")})
    return dict(indicio=pior, lotes=lotes, data_cadastro=datas[-1] if datas else None,
                inscricoes=", ".join(l["codlote"] for l in lotes if l.get("codlote")),
                endereco=next((l["endereco"] for l in lotes if l.get("endereco")), None))


def formatar_endereco(p: dict) -> str:
    rua = " ".join(x for x in ((p.get("tipoloc") or "").strip().title(), (p.get("ruaimo") or "").strip().title()) if x)
    num = (p.get("nrporta") or "").strip()
    comp = (p.get("complement") or "").strip()
    bairro = (p.get("nomebairro") or "").strip().title()
    return ", ".join(x for x in (rua + (f", {num}" if num else ""), comp, bairro) if x)


def _sem_zeros(v):
    v = (v or "").strip()
    return v.lstrip("0") or v


def _num(v):
    try:
        return float(v) if v is not None else None
    except (TypeError, ValueError):
        return None
