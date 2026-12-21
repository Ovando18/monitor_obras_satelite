"""
Lógica de detecção de alterações (sem dependência do Streamlit, para permitir testes).

Metodologia:
1. Reflectância física: Sentinel-2 L2A com processing baseline >= 04.00 tem offset de -1000 DN
   (reflectância = (DN - 1000) / 10000). Isso torna as datas comparáveis entre si, sem a
   normalização por percentil de cada cena (que inventava diferenças).
2. Máscara de nuvem/sombra local via banda SCL (Scene Classification Layer). O filtro
   eo:cloud_cover do catálogo vale para o tile inteiro (~110 km), não para o bairro.
3. Comparação "antes" x "depois": composição mediana das cenas iniciais contra cada cena final.
   Um pixel só é marcado se a mudança persistir em TODAS as cenas finais (elimina sombras,
   veículos, nuvens residuais e ruído de uma única data).
4. Compensação sazonal/radiométrica: subtrai-se a mediana da diferença do recorte inteiro.
5. Limpeza morfológica: descartam-se manchas menores que AREA_MINIMA_M2.
"""
from __future__ import annotations

import time

import numpy as np
from scipy import ndimage

# Classes SCL consideradas "visíveis": 2 áreas escuras, 4 vegetação, 5 solo exposto/urbano,
# 6 água, 7 não classificado. Excluídas: 0 sem dado, 1 saturado, 3 sombra de nuvem,
# 8/9 nuvem, 10 cirrus, 11 neve.
SCL_VALIDOS = (2, 4, 5, 6, 7)

PIXEL_M2 = 100.0  # 10 m x 10 m

# Limiares de detecção por pixel (calibrados com cenas reais de Campo Grande, ago-dez/2026)
LIMIAR_QUEDA_NDVI = 0.15        # queda de NDVI (já descontada a variação geral do recorte)
NDVI_VEGETADO_ANTES = 0.30      # o pixel precisa ter sido vegetado para contar "supressão"
LIMIAR_AUMENTO_BRILHO = 0.035   # aumento de reflectância visível média (solo exposto / cobertura nova)
NDVI_MAX_DEPOIS = 0.25          # depois: superfície não vegetada (solo exposto / cobertura)
LIMIAR_ESCURECIMENTO = -0.015   # escureceu mais que isso = queimada / sombra, não obra
NDVI_LOTE_ANTES = 0.20          # ...e ter sido lote com alguma vegetação antes (não telhado)
LIMIAR_QUEDA_NDVI_EXPOSICAO = 0.08
AREA_MINIMA_M2 = 1000.0         # mancha mínima (0,1 ha) para ser considerada obra

# Classificação de prioridade para vistoria (recorte de ~1,7 km²):
#   ALTA  -> área total alterada >= AREA_ALTA_HA OU alguma mancha >= MANCHA_ALTA_M2
#            (porte de condomínio, galpão ou terraplanagem grande)
#   MÉDIA -> ao menos uma mancha persistente >= AREA_MINIMA_M2 (obra de porte médio)
#   BAIXA -> nenhum indício persistente
AREA_ALTA_HA = 1.0
MANCHA_ALTA_M2 = 3500.0

# Seleção de cenas / máscara de nuvem
FRACAO_LIMPA_MIN = 0.90
LIMIAR_AZUL_NUVEM = 0.16        # reflectância B02 acima disso = nuvem fina / névoa
AREA_MIN_NUVEM_PX = 300         # mancha clara contínua >= 3 ha é tratada como nuvem
DILATACAO_NUVEM_PX = 3          # 30 m de margem em torno de nuvens
FATOR_SOMBRA_NIR = 0.60         # sombra: NIR < 60% da mediana temporal do pixel...
FATOR_SOMBRA_RED = 0.70         # ...e vermelho < 70% (escurece todas as bandas)
AREA_MIN_SOMBRA_PX = 30         # mancha escura contínua >= 0,3 ha
LIMIAR_NEVOA = 0.007            # névoa: percentil 10 do azul acima do mínimo do período + isto


# Erros de programação ou de versão de biblioteca: repetir não adianta.
ERROS_DEFINITIVOS = (TypeError, AttributeError, NameError, ImportError, KeyError, IndexError, NotImplementedError)


def erro_temporario(erro: BaseException) -> bool:
    """True para falhas que podem passar sozinhas (rede, serviço fora do ar), False para bugs."""
    return not isinstance(erro, ERROS_DEFINITIVOS)


def com_tentativas(funcao, tentativas: int = 3, espera_inicial: float = 3.0, dormir=time.sleep):
    """
    Executa funcao() com novas tentativas e espera crescente (3 s, 6 s, ...). Serviços públicos
    como o Planetary Computer às vezes respondem "Service is unavailable" por alguns segundos.
    Erros definitivos (ex.: TypeError por incompatibilidade de versões) são repassados na hora.
    Se todas as tentativas falharem, a última exceção é repassada.
    """
    for i in range(tentativas):
        try:
            return funcao()
        except Exception as erro:
            if i == tentativas - 1 or not erro_temporario(erro):
                raise
            dormir(espera_inicial * (2 ** i))


def reflectancia(dn: np.ndarray, processing_baseline: str | None) -> np.ndarray:
    """Converte DN em reflectância de superfície, aplicando o offset do baseline >= 04.00."""
    offset = 0.0
    try:
        if processing_baseline is not None and float(processing_baseline) >= 4.0:
            offset = -1000.0
    except (TypeError, ValueError):
        pass
    return (dn.astype("float32") + offset) / 10000.0


def mascara_valida(scl: np.ndarray, blue: np.ndarray | None = None) -> np.ndarray:
    """
    Pixel válido = classe SCL visível E (se informado) azul abaixo do limiar de nuvem/névoa.
    A área inválida é dilatada em DILATACAO_NUVEM_PX pixels para cobrir bordas de nuvem e
    sombras que a SCL costuma deixar passar.
    """
    valido = np.isin(np.nan_to_num(scl, nan=0).astype(int), SCL_VALIDOS)
    if blue is not None:
        # Telhados claros também passam do limiar de azul, mas em manchas pequenas;
        # nuvens não detectadas pela SCL formam manchas contínuas grandes.
        claro = valido & (np.nan_to_num(blue, nan=0.0) > LIMIAR_AZUL_NUVEM)
        rot, n = ndimage.label(claro, structure=np.ones((3, 3), dtype=bool))
        if n:
            tam = ndimage.sum(claro, rot, index=np.arange(1, n + 1))
            nuvem = np.zeros(n + 1, dtype=bool)
            nuvem[1:] = tam >= AREA_MIN_NUVEM_PX
            valido &= ~nuvem[rot]
    if DILATACAO_NUVEM_PX > 0 and not valido.all():
        invalido = ndimage.binary_dilation(~valido, iterations=DILATACAO_NUVEM_PX)
        valido = ~invalido
    return valido


def fracao_limpa(scl: np.ndarray, blue: np.ndarray | None = None) -> float:
    return float(mascara_valida(scl, blue).mean())


def ndvi(red: np.ndarray, nir: np.ndarray) -> np.ndarray:
    with np.errstate(invalid="ignore", divide="ignore"):
        return (nir - red) / (nir + red)


def brilho_visivel(red, green, blue):
    return (red + green + blue) / 3.0


def rgb_visual(red, green, blue, ganho_max: float = 0.30) -> np.ndarray:
    """Composição RGB com estiramento FIXO (0 a 0,30 de reflectância) para todas as datas."""
    rgb = np.stack([red, green, blue], axis=-1)
    rgb = np.clip(rgb / ganho_max, 0, 1)
    rgb = rgb ** (1 / 1.4)  # leve correção gama para visualização
    return np.nan_to_num(rgb, nan=0.0)


def preparar_cena(bandas_dn: np.ndarray, processing_baseline, data: str) -> dict:
    """bandas_dn: array (5, H, W) com B04, B03, B02, B08, SCL em DN. Retorna a cena em reflectância."""
    red, green, blue, nir = (reflectancia(bandas_dn[k], processing_baseline) for k in range(4))
    valido = mascara_valida(bandas_dn[4], blue)
    azul_valido = blue[valido & np.isfinite(blue)]
    nevoa = float(np.percentile(azul_valido, 10)) if azul_valido.size > 100 else np.inf
    return dict(red=red, green=green, blue=blue, nir=nir, valido=valido,
                limpo=float(valido.mean()), nevoa=nevoa, data=data)


def _mascarar_sombras(candidatas: list[dict]) -> None:
    """
    Teste temporal de sombra de nuvem (a SCL deixa passar sombras de nuvens fora do recorte):
    pixel muito mais escuro que a mediana das outras datas no NIR e no vermelho, em mancha
    contínua grande. Atualiza 'valido' e 'limpo' de cada cena no lugar.
    """
    refs = [c for c in candidatas if c["limpo"] >= 0.5]
    if len(refs) < 3:
        return
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        med_nir = np.nanmedian(np.stack([np.where(c["valido"], c["nir"], np.nan) for c in refs]), axis=0)
        med_red = np.nanmedian(np.stack([np.where(c["valido"], c["red"], np.nan) for c in refs]), axis=0)
    estrutura = np.ones((3, 3), dtype=bool)
    for c in candidatas:
        with np.errstate(invalid="ignore"):
            escuro = c["valido"] & (c["nir"] < FATOR_SOMBRA_NIR * med_nir) & (c["red"] < FATOR_SOMBRA_RED * med_red)
        rot, n = ndimage.label(escuro, structure=estrutura)
        if not n:
            continue
        tam = ndimage.sum(escuro, rot, index=np.arange(1, n + 1))
        grande = np.zeros(n + 1, dtype=bool)
        grande[1:] = tam >= AREA_MIN_SOMBRA_PX
        sombra = grande[rot]
        if sombra.any():
            sombra = ndimage.binary_dilation(sombra, iterations=DILATACAO_NUVEM_PX)
            c["valido"] = c["valido"] & ~sombra
            c["limpo"] = float(c["valido"].mean())


def selecionar_cenas(candidatas: list[dict], max_nuvem_local_pct: float = 10.0, n: int = 4) -> list[dict]:
    """
    candidatas: cenas de preparar_cena(), em ordem cronológica, com 'dia' (date) para deduplicar.
    1. Descarta cenas com mais nuvem que o limite SOBRE O RECORTE.
    2. Remove duplicatas da mesma data (tiles/órbitas sobrepostos), mantendo a mais limpa.
    3. Descarta cenas com névoa/fumaça (percentil 10 do azul acima do mínimo do período +
       LIMIAR_NEVOA), desde que sobrem ao menos 3 cenas limpas.
    4. Escolhe até n cenas bem distribuídas no período.
    """
    fracao_min = 1.0 - max_nuvem_local_pct / 100.0
    _mascarar_sombras(candidatas)
    por_dia: dict = {}
    for c in candidatas:
        if c["limpo"] < fracao_min:
            continue
        d = c.get("dia", c["data"])
        if d in por_dia and por_dia[d]["limpo"] >= c["limpo"]:
            continue
        por_dia[d] = c
    limpas = [por_dia[d] for d in sorted(por_dia)]
    if limpas:
        ref = min(c["nevoa"] for c in limpas)
        sem_nevoa = [c for c in limpas if c["nevoa"] <= ref + LIMIAR_NEVOA]
        if len(sem_nevoa) >= 3:
            limpas = sem_nevoa
    return [limpas[i] for i in selecionar_indices_espacados(len(limpas), n)]


def selecionar_indices_espacados(n_total: int, n: int = 4) -> list[int]:
    if n_total <= n:
        return list(range(n_total))
    return sorted(set(np.linspace(0, n_total - 1, n).round().astype(int).tolist()))


def _remover_manchas_pequenas(mascara: np.ndarray, area_min_m2: float) -> tuple[np.ndarray, int, float]:
    estrutura = np.ones((3, 3), dtype=bool)  # conectividade-8
    rotulos, n = ndimage.label(mascara, structure=estrutura)
    if n == 0:
        return np.zeros_like(mascara), 0, 0.0
    tamanhos = ndimage.sum(mascara, rotulos, index=np.arange(1, n + 1)) * PIXEL_M2
    manter = np.zeros(n + 1, dtype=bool)
    manter[1:] = tamanhos >= area_min_m2
    limpa = manter[rotulos]
    n_manchas = int(manter.sum())
    maior = float(tamanhos[manter[1:]].max()) if n_manchas else 0.0
    return limpa, n_manchas, maior


def _normalizar_radiometria(alvo: np.ndarray, ref: np.ndarray, valido: np.ndarray) -> np.ndarray:
    """
    Normalização radiométrica relativa: ajusta alvo ~ a*ref + b (regressão linear) sobre os pixels
    válidos e devolve o alvo na "escala" da referência. Remove diferenças GLOBAIS entre datas
    (ângulo solar, névoa/fumaça, umidade) sem apagar mudanças locais, que são minoria dos pixels.
    """
    m = valido & np.isfinite(alvo) & np.isfinite(ref)
    if m.sum() < 100:
        return alvo
    x, y = ref[m], alvo[m]
    # ajuste em duas passadas: a segunda descarta os 5% de maior resíduo (as próprias mudanças)
    a, b = np.polyfit(x, y, 1)
    res = np.abs(y - (a * x + b))
    keep = res <= np.percentile(res, 95)
    a, b = np.polyfit(x[keep], y[keep], 1)
    if not np.isfinite(a) or a <= 0.2:
        return alvo
    return (alvo - b) / a


def criterios_mudanca(ndvi_a, brilho_a, ndvi_d, brilho_d) -> tuple[np.ndarray, np.ndarray]:
    """
    Critérios de mudança por pixel entre "antes" e "depois" (reflectâncias comparáveis).
    Usados pela triagem Sentinel-2 e pela confirmação CBERS-4A (mesma regra nos dois).
    """
    d_ndvi = ndvi_a - ndvi_d
    d_brilho = brilho_d - brilho_a
    with np.errstate(invalid="ignore"):
        # (1) Supressão de vegetação: era vegetado, perdeu vigor de forma marcante e TERMINOU
        #     como superfície não vegetada (solo/cobertura). Capim seco, pasto na estiagem e
        #     árvores sem folha ficam acima de NDVI_MAX_DEPOIS; cicatriz de queimada escurece.
        supressao = (
            (d_ndvi > LIMIAR_QUEDA_NDVI)
            & (ndvi_a > NDVI_VEGETADO_ANTES)
            & (ndvi_d < NDVI_MAX_DEPOIS)
            & (d_brilho > LIMIAR_ESCURECIMENTO)
        )
        # (2) Exposição de solo / nova cobertura: lote com alguma vegetação (terreno vago,
        #     gramado) que ficou claro e sem vegetação. Telhados já existentes (NDVI baixo
        #     antes) não entram: variação de brilho deles é efeito de sol/sombra, não obra.
        exposicao = (
            (d_brilho > LIMIAR_AUMENTO_BRILHO)
            & (ndvi_d < NDVI_MAX_DEPOIS)
            & (ndvi_a >= NDVI_LOTE_ANTES)
            & (d_ndvi > LIMIAR_QUEDA_NDVI_EXPOSICAO)
        )
    return supressao, exposicao


def analisar_alteracao_obras(cenas: list[dict]) -> dict:
    """
    cenas: lista cronológica de dicionários com reflectâncias 'red','green','blue','nir'
           e 'valido' (máscara booleana de pixel sem nuvem).
    """
    if len(cenas) < 2:
        raise ValueError("São necessárias ao menos 2 cenas.")

    n = len(cenas)
    n_antes = n // 2  # 4 cenas -> 2 antes, 2 depois; 3 -> 1 antes, 2 depois; 2 -> 1 e 1
    antes, depois = cenas[:n_antes], cenas[n_antes:]
    bandas = ("red", "green", "blue", "nir")

    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        ref = {
            k: np.nanmedian(np.stack([np.where(c["valido"], c[k], np.nan) for c in antes]), axis=0)
            for k in bandas
        }
    ndvi_a = ndvi(ref["red"], ref["nir"])
    brilho_a = brilho_visivel(ref["red"], ref["green"], ref["blue"])
    observado = np.isfinite(ndvi_a)

    supressao = np.ones(ndvi_a.shape, dtype=bool)
    exposicao = np.ones(ndvi_a.shape, dtype=bool)
    ndvis_depois = []

    for c in depois:
        v = c["valido"] & observado
        observado &= v
        norm = {k: _normalizar_radiometria(c[k], ref[k], v) for k in bandas}
        ndvi_d = ndvi(norm["red"], norm["nir"])
        ndvis_depois.append(np.where(v, ndvi_d, np.nan))
        brilho_d = brilho_visivel(norm["red"], norm["green"], norm["blue"])

        sup, exp = criterios_mudanca(ndvi_a, brilho_a, ndvi_d, brilho_d)
        supressao &= v & sup
        exposicao &= v & exp

    bruto = (supressao | exposicao) & observado
    # Abertura morfológica 3x3: elimina faixas de 1-2 px nas bordas entre vegetação e área
    # construída (desalinhamento sub-pixel entre datas), preservando lotes compactos >= 30x30 m.
    bruto = ndimage.binary_opening(bruto, structure=np.ones((3, 3), dtype=bool))
    mascara, n_manchas, maior_m2 = _remover_manchas_pequenas(bruto, AREA_MINIMA_M2)

    area_ha = float(mascara.sum() * PIXEL_M2 / 10000.0)
    area_obs = max(int(observado.sum()), 1)
    pct = float(mascara.sum() / area_obs * 100.0)

    if area_ha >= AREA_ALTA_HA or maior_m2 >= MANCHA_ALTA_M2:
        prioridade, icone = "ALTA (Crítica)", "🔴"
    elif n_manchas >= 1:
        prioridade, icone = "MÉDIA", "🟡"
    else:
        prioridade, icone = "BAIXA", "🟢"

    ha_sup = float((mascara & supressao).sum() * PIXEL_M2 / 10000.0)
    ha_exp = float((mascara & exposicao & ~supressao).sum() * PIXEL_M2 / 10000.0)
    indicios = []
    if ha_sup >= 0.1:
        indicios.append(f"Supressão de vegetação / limpeza de terreno ({ha_sup:.2f} ha)")
    if ha_exp >= 0.1:
        indicios.append(f"Solo exposto, terraplanagem ou nova cobertura ({ha_exp:.2f} ha)")
    if not indicios:
        indicios.append("Sem alteração relevante persistente (apenas variações pontuais/sazonais)")

    return {
        "pct_alterado": round(pct, 2),
        "area_ha": round(area_ha, 2),
        "n_manchas": n_manchas,
        "maior_mancha_m2": round(maior_m2),
        "pct_observado": round(float(observado.mean() * 100.0), 1),
        "prioridade": prioridade,
        "icone": icone,
        "indicio": "; ".join(indicios),
        "mascara": mascara,
        # para a confirmação com CBERS-4A (extrair_manchas)
        "ndvi_antes": ndvi_a,
        "ndvi_depois": _mediana_sem_aviso(ndvis_depois),
        "indice_primeira_depois": n_antes,
    }


def _mediana_sem_aviso(arrays):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(np.stack(arrays), axis=0)


def _data_da_cena(cena: dict):
    """Data (datetime.date) de uma cena: campo 'dia', se houver, ou 'data' em dd/mm/aaaa."""
    from datetime import datetime
    if cena.get("dia") is not None:
        return cena["dia"]
    return datetime.strptime(cena["data"], "%d/%m/%Y").date()


def extrair_manchas(analise: dict, cenas: list[dict], transform, epsg: int = 31981) -> list[dict]:
    """
    Separa a máscara da análise em manchas (conectividade-8), da maior para a menor. Cada
    mancha traz o contorno (shapely, na projeção `epsg`), o bbox em lon/lat, a área, a
    última data Sentinel-2 ainda sem a mudança, a primeira já com ela e o NDVI mediano
    antes e depois. `transform` é o Affine da grade das cenas.
    """
    from rasterio.features import shapes
    from rasterio.warp import transform_bounds
    from shapely.geometry import shape
    from shapely.ops import unary_union

    rotulos, n = ndimage.label(analise["mascara"], structure=np.ones((3, 3), dtype=bool))
    k = analise["indice_primeira_depois"]
    ultima_antes, primeira_depois = _data_da_cena(cenas[k - 1]), _data_da_cena(cenas[k])
    manchas = []
    for i in range(1, n + 1):
        sel = rotulos == i
        geom = unary_union([shape(g) for g, v in shapes(sel.astype(np.uint8), mask=sel, transform=transform) if v == 1])
        manchas.append({
            "geometria": geom,
            "bbox": transform_bounds(f"EPSG:{epsg}", "EPSG:4326", *geom.bounds),
            "area_m2": float(sel.sum() * PIXEL_M2),
            "ultima_antes": ultima_antes,
            "primeira_depois": primeira_depois,
            "ndvi_antes": float(np.nanmedian(analise["ndvi_antes"][sel])),
            "ndvi_depois": float(np.nanmedian(analise["ndvi_depois"][sel])),
        })
    return sorted(manchas, key=lambda m: -m["area_m2"])
