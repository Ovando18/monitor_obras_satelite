"""
Confirmação com CBERS-4A — Fase 2: regra da janela de tempo e controle de qualidade.

Regra da janela (docs/plano_confirmacao_cbers4a.md, seção 4):
  - padrão de 4 meses, o mesmo da triagem Sentinel-2;
  - ampliação só para a mancha em dúvida, em degraus 4 → 6 → 9 → 12 meses, parando no
    primeiro degrau que resolve; nunca passa de 12 meses e o "depois" nunca vai além de hoje.

Controle de qualidade de cada recorte (o catálogo do INPE não informa nuvens):
  - sem dado (borda da cena) acima de 5% na região da mancha → reprovado;
  - co-registro contra o Sentinel-2 limpo de data próxima (correlação de fase): acima de
    10 m o recorte é corrigido; medida pouco confiável → recorte "incerto";
  - nuvem, sombra e névoa: o CBERS é previsto a partir do Sentinel-2 (mediana por faixa de
    brilho) e o que sobra muito mais claro/escuro, em manchas contínuas, é nuvem/sombra.

Sem Streamlit e sem rede nas funções de regra: testável isoladamente (tests/test_confirmacao.py).
"""
from __future__ import annotations

import calendar
import warnings
from dataclasses import dataclass, field
from datetime import date, timedelta
from typing import Callable

import numpy as np
from rasterio.transform import Affine
from scipy import ndimage as ndi

import cbers

# ------------------------------------------------------------------ janela --
DEGRAUS_MESES = (4, 6, 9, 12)
MAX_MESES = 12

# D2 — limítrofe: área a ±20% de um limiar de prioridade, ou NDVI final entre 0,20 e 0,30
LIMIARES_AREA_M2 = (1000.0, 3500.0, 10000.0)
TOLERANCIA_LIMITROFE = 0.20
NDVI_LIMITROFE = (0.20, 0.30)
# D3 — sazonal: mudança começou na estiagem, sobre pasto ou terreno vago
MESES_ESTIAGEM = (6, 7, 8, 9, 10)
NDVI_PASTO = (0.20, 0.60)          # NDVI "antes" de pasto/capim (árvores ficam acima)
TOLERANCIA_SAZONAL_DIAS = 45       # referência sazonal: mesma data do ano anterior ± 45 dias
# D2 — "mais datas": total de datas aprovadas (antes + depois) para ver a tendência
MIN_DATAS_LIMITROFE = 3

DESCRICAO_DUVIDA = {
    "D1": "sem imagem CBERS limpa de antes ou de depois na janela",
    "D2": "valor limítrofe (área ou NDVI perto de um limiar)",
    "D3": "possível efeito sazonal (estiagem sobre pasto ou terreno vago)",
    "D4": "Sentinel-2 e CBERS divergem",
    "D5": "recortes disponíveis com nuvem, borda ou posição incerta",
}


def subtrair_meses(d: date, meses: int) -> date:
    """d menos `meses` meses de calendário (31/12 - 6 meses = 30/06)."""
    total = d.year * 12 + (d.month - 1) - meses
    ano, mes = divmod(total, 12)
    mes += 1
    return date(ano, mes, min(d.day, calendar.monthrange(ano, mes)[1]))


def janela(fim: date, meses: int, hoje: date) -> tuple[date, date]:
    """Janela [início, fim] de `meses` meses terminando em `fim`, sem passar de hoje."""
    if meses > MAX_MESES:
        raise ValueError(f"janela de {meses} meses passa do limite de {MAX_MESES}")
    if meses < 1:
        raise ValueError("janela precisa de pelo menos 1 mês")
    fim_efetivo = min(fim, hoje)
    return subtrair_meses(fim_efetivo, meses), fim_efetivo


@dataclass
class Mancha:
    """Mancha detectada pela triagem Sentinel-2."""
    bbox: tuple[float, float, float, float]   # lon/lat
    area_m2: float
    ultima_antes: date        # última data Sentinel-2 ainda sem a mudança
    primeira_depois: date     # primeira data Sentinel-2 já com a mudança
    ndvi_antes: float | None = None
    ndvi_depois: float | None = None
    rotulo: str = ""
    geometria: object = None   # contorno shapely em EPSG:31981 (sem ele, usa o bbox)

    def __post_init__(self):
        if self.primeira_depois <= self.ultima_antes:
            raise ValueError("primeira_depois precisa ser posterior a ultima_antes")


def duvidas_da_triagem(m: Mancha) -> list[str]:
    """Dúvidas que já vêm da triagem: D2 (limítrofe) e D3 (sazonal)."""
    duvidas = []
    perto = any(abs(m.area_m2 - lim) <= TOLERANCIA_LIMITROFE * lim for lim in LIMIARES_AREA_M2)
    ndvi_lim = m.ndvi_depois is not None and NDVI_LIMITROFE[0] <= m.ndvi_depois <= NDVI_LIMITROFE[1]
    if perto or ndvi_lim:
        duvidas.append("D2")
    # a mudança começou entre ultima_antes e primeira_depois: basta um dia na estiagem
    meses = set()
    d = m.ultima_antes
    while d <= m.primeira_depois:
        meses.add(d.month)
        d = (d.replace(day=1) + timedelta(days=32)).replace(day=1)
    meses.add(m.primeira_depois.month)
    pasto = m.ndvi_antes is not None and NDVI_PASTO[0] <= m.ndvi_antes <= NDVI_PASTO[1]
    if pasto and meses & set(MESES_ESTIAGEM):
        duvidas.append("D3")
    return duvidas


def papel(aq_data: date, m: Mancha) -> str | None:
    """'antes', 'depois' ou None (entre as duas datas Sentinel-2: não se sabe de que lado está)."""
    if aq_data <= m.ultima_antes:
        return "antes"
    if aq_data >= m.primeira_depois:
        return "depois"
    return None


# --------------------------------------------------------------- qualidade --
MAX_SEM_DADO = 0.05             # fração sem dado tolerada na região da mancha
MAX_NUVEM_SOMBRA = 0.10         # fração de nuvem + sombra tolerada na região da mancha
LIMIAR_NUVEM = 0.35             # resíduo (em unidades de P90-P10 do CBERS) acima = nuvem
LIMIAR_SOMBRA = 0.30            # resíduo abaixo de -limiar = sombra
AREA_MIN_NUVEM_PX = 10          # manchas de nuvem/sombra ≥ 10 pixels de 10 m (1.000 m²): telhados não chegam lá
MIN_REFERENCIA_VALIDA = 0.50    # na região, ao menos metade dos pixels do Sentinel-2 sem nuvem
MAX_DESLOCAMENTO_M = 10.0       # acima disso o recorte é corrigido
DESLOCAMENTO_IMPLAUSIVEL_M = 40.0
PICO_MIN = 0.15                 # pico da correlação de fase abaixo disso: medida não confiável
CONCORDANCIA_METADES_M = 10.0   # metades norte e sul precisam concordar até 10 m


@dataclass
class Qualidade:
    situacao: str                        # "aprovada", "incerta" ou "reprovada"
    motivos: list[str] = field(default_factory=list)
    ressalvas: list[str] = field(default_factory=list)
    fracao_sem_dado: float = 0.0
    fracao_nuvem: float = 0.0
    fracao_sombra: float = 0.0
    deslocamento_m: tuple[float, float] | None = None   # (norte, leste) a aplicar no CBERS
    deslocamento_confiavel: bool = False
    corrigido: bool = False
    data_referencia: date | None = None
    recorte: cbers.Recorte | None = None                # recorte já corrigido, se aprovado/incerto
    referencia: cbers.ReferenciaS2 | None = None        # Sentinel-2 usado na verificação
    mascara_suja: np.ndarray | None = None              # nuvem|sombra na grade de 10 m da referência

    @property
    def aprovada(self) -> bool:
        return self.situacao == "aprovada"

    @property
    def utilizavel(self) -> bool:
        return self.situacao in ("aprovada", "incerta")


def correlacao_fase(ref: np.ndarray, mov: np.ndarray) -> tuple[float, float, float]:
    """
    Deslocamento (dy, dx), em pixels e com precisão subpixel, que aplicado a `mov`
    (scipy.ndimage.shift) o alinha a `ref`; e o pico normalizado da correlação (0–1).
    """
    a = (ref - ref.mean()) / (ref.std() + 1e-9)
    b = (mov - mov.mean()) / (mov.std() + 1e-9)
    janela_hann = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    fa, fb = np.fft.fft2(a * janela_hann), np.fft.fft2(b * janela_hann)
    cruz = fa * np.conj(fb)
    c = np.real(np.fft.ifft2(cruz / (np.abs(cruz) + 1e-9)))
    i, j = np.unravel_index(np.argmax(c), c.shape)
    h, w = c.shape

    def parabola(cm, c0, cp):
        den = cm - 2 * c0 + cp
        return 0.0 if den == 0 else 0.5 * (cm - cp) / den

    dy = i + parabola(c[i - 1, j], c[i, j], c[(i + 1) % h, j])
    dx = j + parabola(c[i, j - 1], c[i, j], c[i, (j + 1) % w])
    if dy > h / 2:
        dy -= h
    if dx > w / 2:
        dx -= w
    return float(dy), float(dx), float(c[i, j])


def para_10m(recorte: cbers.Recorte) -> np.ndarray:
    """Média em blocos para a grade de 10 m (o recorte precisa estar na grade de 40 m)."""
    fator = 10.0 / recorte.resolucao
    if fator < 1 or fator % 1:
        raise ValueError(f"resolução {recorte.resolucao} m não agrega para 10 m")
    f = int(fator)
    b, h, w = recorte.dados.shape
    if f == 1:
        return recorte.dados
    if h % f or w % f:
        raise ValueError("recorte fora da grade de 40 m")
    with np.errstate(invalid="ignore"):
        return np.nanmean(recorte.dados.reshape(b, h // f, f, w // f, f), axis=(2, 4))


def _preencher(x: np.ndarray) -> np.ndarray:
    return np.where(np.isfinite(x), x, np.nanmedian(x))


def _prever_por_faixa(x: np.ndarray, y: np.ndarray, valido: np.ndarray, faixas: int = 24) -> np.ndarray:
    """Mediana de y por faixa de x (curva monótona), interpolada para todos os pixels."""
    qs = np.percentile(x[valido], np.linspace(0.5, 99.5, faixas + 1))
    idx = np.clip(np.digitize(x, qs) - 1, 0, faixas - 1)
    xc, yc = [], []
    for k in range(faixas):
        sel = valido & (idx == k)
        if sel.sum() >= 20:
            xc.append(np.median(x[sel]))
            yc.append(np.median(y[sel]))
    if len(xc) < 2:
        return np.full_like(x, np.median(y[valido]))
    xc, yc = np.array(xc), np.maximum.accumulate(np.array(yc))
    previsto = np.interp(x, xc, yc)
    # além das pontas (telhados raros muito claros, água muito escura) não há como prever:
    # devolve o próprio valor observado, para não acusar nuvem nem sombra ali
    return np.where((x < xc[0]) | (x > xc[-1]), y, previsto)


def _manchas(mascara: np.ndarray, area_min_px: int) -> np.ndarray:
    mascara = ndi.binary_opening(mascara, np.ones((2, 2), bool))
    rotulos, n = ndi.label(mascara)
    if n == 0:
        return mascara
    tamanhos = ndi.sum(mascara, rotulos, range(1, n + 1))
    return np.isin(rotulos, 1 + np.flatnonzero(tamanhos >= area_min_px))


def mascaras_nuvem_sombra(cinza_cb: np.ndarray, cinza_s2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Nuvem e sombra no CBERS por comparação com o Sentinel-2 limpo (mesma grade de 10 m,
    já co-registrados). Telhados claros aparecem claros nos dois e não são marcados.
    """
    valido = np.isfinite(cinza_cb) & np.isfinite(cinza_s2)
    cb = ndi.gaussian_filter(_preencher(cinza_cb), 1.0)
    s2 = ndi.gaussian_filter(_preencher(cinza_s2), 1.0)
    previsto = _prever_por_faixa(s2, cb, valido)
    escala = np.percentile(cb[valido], 90) - np.percentile(cb[valido], 10)
    residuo = (cb - previsto) / max(escala, 1e-6)
    nuvem = _manchas((residuo > LIMIAR_NUVEM) & valido, AREA_MIN_NUVEM_PX)
    sombra = _manchas((residuo < -LIMIAR_SOMBRA) & valido, AREA_MIN_NUVEM_PX)
    # bordas difusas: amplia 1 pixel (10 m)
    return ndi.binary_dilation(nuvem), ndi.binary_dilation(sombra) & ~ndi.binary_dilation(nuvem)


def deslocar(recorte: cbers.Recorte, norte_m: float, leste_m: float) -> cbers.Recorte:
    """Desloca o recorte em pixels inteiros (erro ≤ meia resolução); bordas viram NaN."""
    di = int(round(-norte_m / recorte.resolucao))   # linha cresce para o sul
    dj = int(round(leste_m / recorte.resolucao))
    dados = np.full_like(recorte.dados, np.nan)
    _, h, w = dados.shape
    src_i = slice(max(0, -di), min(h, h - di))
    dst_i = slice(max(0, di), min(h, h + di))
    src_j = slice(max(0, -dj), min(w, w - dj))
    dst_j = slice(max(0, dj), min(w, w + dj))
    dados[:, dst_i, dst_j] = recorte.dados[:, src_i, src_j]
    return cbers.Recorte(dados, recorte.transform, recorte.epsg, recorte.resolucao,
                         cbers._fracao_sem_dado(dados), recorte.fonte)


def _janela_regiao(transform, forma, regiao_bbox) -> tuple[slice, slice]:
    """Linhas/colunas da grade (transform, forma) que cobrem o bbox lon/lat da região."""
    from rasterio.warp import transform_bounds
    xmin, ymin, xmax, ymax = transform_bounds("EPSG:4326", f"EPSG:{cbers.EPSG_SAIDA}", *regiao_bbox)
    res = transform.a
    c0 = max(0, int(np.floor((xmin - transform.c) / res)))
    c1 = min(forma[1], int(np.ceil((xmax - transform.c) / res)))
    l0 = max(0, int(np.floor((transform.f - ymax) / res)))
    l1 = min(forma[0], int(np.ceil((transform.f - ymin) / res)))
    if c1 <= c0 or l1 <= l0:
        raise ValueError("região fora do recorte")
    return slice(l0, l1), slice(c0, c1)


def medir_deslocamento(cinza_s2: np.ndarray, cinza_cb: np.ndarray) -> tuple[float, float, bool, float]:
    """
    (norte_m, leste_m, confiável, pico): deslocamento a aplicar no CBERS para casar com o S2.
    Confiável = pico ≥ PICO_MIN, valor plausível e metades norte/sul concordando.
    """
    ref, mov = _preencher(cinza_s2), _preencher(cinza_cb)
    dy, dx, pico = correlacao_fase(ref, mov)
    h = ref.shape[0] // 2
    dy1, dx1, _ = correlacao_fase(ref[:h], mov[:h])
    dy2, dx2, _ = correlacao_fase(ref[h:], mov[h:])
    concordam = np.hypot(dy1 - dy2, dx1 - dx2) * 10.0 <= CONCORDANCIA_METADES_M
    norte, leste = -dy * 10.0, dx * 10.0
    plausivel = np.hypot(norte, leste) <= DESLOCAMENTO_IMPLAUSIVEL_M
    return norte, leste, bool(pico >= PICO_MIN and plausivel and concordam), pico


def avaliar_qualidade(recorte: cbers.Recorte, referencia: cbers.ReferenciaS2 | None,
                      regiao_bbox) -> Qualidade:
    """
    Avalia um recorte CBERS (na grade de 40 m, 2 ou 10 m) contra o Sentinel-2 de referência
    (mesmo bbox, 10 m). `regiao_bbox` (lon/lat) é a mancha mais a margem: as frações de
    sem dado, nuvem e sombra são medidas só ali; o co-registro usa o recorte inteiro.
    """
    q = Qualidade("aprovada")
    li, cj = _janela_regiao(recorte.transform, recorte.dados.shape[1:], regiao_bbox)
    sem_dado = np.any(np.isnan(recorte.dados[:, li, cj]), axis=0)
    q.fracao_sem_dado = float(sem_dado.mean())
    if q.fracao_sem_dado > MAX_SEM_DADO:
        q.situacao = "reprovada"
        q.motivos.append(f"sem dado em {q.fracao_sem_dado:.0%} da região (borda da cena)")
        return q

    if referencia is None:
        q.situacao = "incerta"
        q.motivos.append("sem Sentinel-2 limpo em até 20 dias para checar nuvens e posição")
        q.recorte = recorte
        return q
    q.data_referencia = referencia.data
    q.referencia = referencia

    s2 = np.nanmean(referencia.dados[:3], axis=0)
    if referencia.valido is not None:
        s2 = np.where(referencia.valido, s2, np.nan)
    li10, cj10 = _janela_regiao(referencia.transform, s2.shape, regiao_bbox)
    ref_ok = np.isfinite(s2[li10, cj10])
    if ref_ok.mean() < MIN_REFERENCIA_VALIDA or np.isfinite(s2).mean() < MIN_REFERENCIA_VALIDA:
        q.situacao = "incerta"
        q.motivos.append("Sentinel-2 de referência encoberto na região da mancha")
        q.recorte = recorte
        return q
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # colunas fora da cena: NaN
        cb10 = np.nanmean(para_10m(recorte), axis=0)
    if cb10.shape != s2.shape:
        raise ValueError(f"grades diferentes: CBERS {cb10.shape} × Sentinel-2 {s2.shape}")

    # 1ª estimativa do deslocamento, máscara de nuvem, e 2ª estimativa sem as nuvens
    norte, leste, confiavel, _ = medir_deslocamento(s2, cb10)
    for _ in range(2):
        cb_alinhado = ndi.shift(_preencher(cb10), (-norte / 10.0, leste / 10.0), order=1, mode="nearest")
        cb_alinhado[~np.isfinite(ndi.shift(cb10, (-norte / 10.0, leste / 10.0), order=0, cval=np.nan))] = np.nan
        nuvem, sombra = mascaras_nuvem_sombra(cb_alinhado, s2)
        sujo = nuvem | sombra
        if not sujo.any():
            break
        valido = np.isfinite(cb_alinhado)
        previsto = _prever_por_faixa(_preencher(s2), _preencher(cb_alinhado), valido & ~sujo)
        limpo = np.where(sujo, ndi.shift(previsto, (norte / 10.0, -leste / 10.0), order=1, mode="nearest"), cb10)
        norte, leste, confiavel, _ = medir_deslocamento(s2, limpo)

    q.mascara_suja = nuvem | sombra
    q.deslocamento_m = (round(norte, 1), round(leste, 1))
    q.deslocamento_confiavel = confiavel
    q.fracao_nuvem = float(nuvem[li10, cj10][ref_ok].mean())
    q.fracao_sombra = float(sombra[li10, cj10][ref_ok].mean())
    if q.fracao_nuvem + q.fracao_sombra > MAX_NUVEM_SOMBRA:
        q.situacao = "reprovada"
        q.motivos.append(f"nuvem {q.fracao_nuvem:.0%} e sombra {q.fracao_sombra:.0%} na região")
        return q

    if not confiavel:
        q.situacao = "incerta"
        q.motivos.append("posição não pôde ser verificada contra o Sentinel-2")
        q.recorte = recorte
        return q
    if np.hypot(norte, leste) > MAX_DESLOCAMENTO_M:
        recorte = deslocar(recorte, norte, leste)
        q.corrigido = True
        q.ressalvas.append(f"posição corrigida em {np.hypot(norte, leste):.0f} m")
        li, cj = _janela_regiao(recorte.transform, recorte.dados.shape[1:], regiao_bbox)
        q.fracao_sem_dado = float(np.any(np.isnan(recorte.dados[:, li, cj]), axis=0).mean())
        if q.fracao_sem_dado > MAX_SEM_DADO:
            q.situacao = "reprovada"
            q.motivos.append(f"sem dado em {q.fracao_sem_dado:.0%} da região após a correção")
            return q
    q.recorte = recorte
    return q


# --------------------------------------------------- resolução da janela --
@dataclass
class Candidata:
    aquisicao: cbers.Aquisicao
    papel: str
    qualidade: Qualidade

    @property
    def data(self) -> date:
        return self.aquisicao.data


@dataclass
class ResultadoJanela:
    meses: int
    inicio: date
    fim: date
    duvidas: list[str]                  # todas as dúvidas que apareceram (triagem + CBERS)
    pendentes: list[str]                # as que continuaram sem resposta no último degrau
    antes: Candidata | None
    depois: Candidata | None
    referencia_sazonal: Candidata | None
    avaliadas: list[Candidata]
    historico: list[tuple[int, list[str]]]   # (meses, dúvidas pendentes naquele degrau)

    @property
    def resolvida(self) -> bool:
        return not self.pendentes

    def resumo(self) -> str:
        datas = lambda c: c.data.strftime("%d/%m/%Y") if c else "—"  # noqa: E731
        texto = (f"janela de {self.meses} meses ({self.inicio:%d/%m/%Y} a {self.fim:%d/%m/%Y}); "
                 f"antes {datas(self.antes)}, depois {datas(self.depois)}")
        if self.duvidas:
            texto += "; dúvidas " + ", ".join(self.duvidas)
        if self.pendentes:
            texto += "; sem resposta: " + ", ".join(self.pendentes)
        return texto


def resolver_janela(mancha: Mancha, aquisicoes: list[cbers.Aquisicao], fim: date, hoje: date,
                    avaliar: Callable[[cbers.Aquisicao], Qualidade],
                    duvidas_extras: tuple[str, ...] = ()) -> ResultadoJanela:
    """
    Aplica a regra da janela à mancha. `aquisicoes` são as do CBERS nos últimos 12 meses
    (uma busca só; os degraus filtram localmente). `avaliar` faz o controle de qualidade de
    uma aquisição e só é chamado quando necessário, uma vez por aquisição.
    """
    memo: dict[tuple, Qualidade] = {}

    def qual(aq) -> Qualidade:
        if aq.chave not in memo:
            memo[aq.chave] = avaliar(aq)
        return memo[aq.chave]

    def aprovadas(lista, quantas):
        """Avalia da mais recente para a mais antiga até achar `quantas` aprovadas."""
        achadas = []
        for aq in sorted(lista, key=lambda a: a.data, reverse=True):
            if qual(aq).aprovada:
                achadas.append(aq)
                if len(achadas) >= quantas:
                    break
        return achadas

    duvidas = list(dict.fromkeys(list(duvidas_da_triagem(mancha)) + list(duvidas_extras)))
    historico = []
    fim_efetivo = min(fim, hoje)
    for meses in DEGRAUS_MESES:
        inicio, fim_ef = janela(fim_efetivo, meses, hoje)
        na_janela = [a for a in aquisicoes if inicio <= a.data <= fim_ef]
        lado = {"antes": [], "depois": []}
        for a in na_janela:
            p = papel(a.data, mancha)
            if p:
                lado[p].append(a)

        pendentes = []
        precisa_depois = 2 if ("D4" in duvidas) else 1
        antes_ok = aprovadas(lado["antes"], 1)
        depois_ok = aprovadas(lado["depois"], precisa_depois)
        for nome in ("antes", "depois"):
            ok = antes_ok if nome == "antes" else depois_ok
            if not ok:
                cod = "D5" if lado[nome] else "D1"
                pendentes.append(cod)
                if cod not in duvidas:
                    duvidas.append(cod)
        if "D2" in duvidas:
            extras = aprovadas(lado["antes"], MIN_DATAS_LIMITROFE)
            mais = aprovadas(lado["depois"], MIN_DATAS_LIMITROFE)
            if not (antes_ok and depois_ok and len(extras) + len(mais) >= MIN_DATAS_LIMITROFE):
                pendentes.append("D2")
        ref_sazonal = None
        if "D3" in duvidas:
            alvo = (depois_ok[0].data if depois_ok else mancha.primeira_depois) - timedelta(days=365)
            perto = [a for a in lado["antes"] if abs((a.data - alvo).days) <= TOLERANCIA_SAZONAL_DIAS]
            achou = aprovadas(perto, 1)
            if achou:
                ref_sazonal = achou[0]
            else:
                pendentes.append("D3")
        if "D4" in duvidas and len(depois_ok) < 2:
            pendentes.append("D4")
        pendentes = list(dict.fromkeys(pendentes))
        historico.append((meses, pendentes))
        if not pendentes:
            break

    def cand(aq, p):
        return None if aq is None else Candidata(aq, p, memo[aq.chave])

    # mesmo sem resolver, devolve o melhor par utilizável (aprovado; senão incerto)
    def melhor(lista, p):
        ordem = sorted(lista, key=lambda a: a.data, reverse=True)
        for criterio in ("aprovada", "incerta"):
            for a in ordem:
                if a.chave in memo and memo[a.chave].situacao == criterio:
                    return cand(a, p)
        return None

    avaliadas = [Candidata(a, papel(a.data, mancha) or "intermediária", memo[a.chave])
                 for a in sorted(aquisicoes, key=lambda a: a.data) if a.chave in memo]
    return ResultadoJanela(
        meses=meses, inicio=inicio, fim=fim_ef, duvidas=duvidas, pendentes=pendentes,
        antes=melhor(lado["antes"], "antes"), depois=melhor(lado["depois"], "depois"),
        referencia_sazonal=cand(ref_sazonal, "referência sazonal"),
        avaliadas=avaliadas, historico=historico,
    )


# ------------------------------------------------------ avaliador com rede --
CONTEXTO_M = 600.0     # co-registro e nuvens medidos num recorte de ~1,2 km em volta da mancha


def contexto_da_mancha(mancha: Mancha, contexto_m: float = CONTEXTO_M):
    lon_c = (mancha.bbox[0] + mancha.bbox[2]) / 2
    lat_c = (mancha.bbox[1] + mancha.bbox[3]) / 2
    # cobre ao menos a mancha inteira mais a margem (manchas grandes ampliam o contexto)
    meia_x = (mancha.bbox[2] - mancha.bbox[0]) * 111_320 * np.cos(np.radians(lat_c)) / 2
    meia_y = (mancha.bbox[3] - mancha.bbox[1]) * 111_320 / 2
    meia = max(contexto_m, max(meia_x, meia_y) + cbers.MARGEM_M)
    return cbers.bbox_com_margem((lon_c, lat_c, lon_c, lat_c), meia)


L4_MEDICAO = ("red", "green", "blue", "nir")


def criar_avaliador(mancha: Mancha, contexto_m: float = CONTEXTO_M, cache_dir=None,
                    leitor_referencia=None, exigir_l4: bool = False) -> Callable[[cbers.Aquisicao], Qualidade]:
    """
    Avaliador real para resolver_janela: lê o recorte de contexto da aquisição (fusionado de
    2 m; sem fusionado, vermelho/verde/azul do L4 a 10 m), o Sentinel-2 limpo mais próximo
    e aplica avaliar_qualidade na região da mancha mais a margem de 100 m.
    Com `exigir_l4`, aquisição sem as 4 bandas do L4 (necessárias para medir) fica no máximo
    "incerta": serve de imagem, mas a regra da janela continua procurando uma com L4.
    """
    contexto = contexto_da_mancha(mancha, contexto_m)
    regiao = cbers.bbox_com_margem(mancha.bbox, cbers.MARGEM_M)
    ler_ref = leitor_referencia or cbers.ler_referencia_s2

    def avaliar(aq: cbers.Aquisicao) -> Qualidade:
        if aq.fusionado:
            recorte = cbers.ler_fusionado(aq, contexto, cache_dir=cache_dir)
        elif all(b in aq.l4 for b in ("red", "green", "blue")):
            recorte = cbers.ler_l4(aq, contexto, bandas=("red", "green", "blue"), resolucao=10.0,
                                   cache_dir=cache_dir)
        else:
            return Qualidade("reprovada", motivos=["aquisição sem bandas visíveis"])
        q = avaliar_qualidade(recorte, ler_ref(contexto, aq.data), regiao)
        if exigir_l4 and q.aprovada and not all(b in aq.l4 for b in L4_MEDICAO):
            q.situacao = "incerta"
            q.motivos.append("sem as bandas do L4 para medir vegetação e solo")
        return q

    return avaliar


# ======================================================================
# Fase 3 — medição, status da confirmação e painel visual
# ======================================================================
LIMIAR_CONFIRMA = 0.50          # mudança CBERS em ≥ 50% da mancha → CONFIRMADO
LIMIAR_NAO_CONFIRMA = 0.20      # ≤ 20% → CBERS não vê a mudança
MIN_OBSERVADO = 0.50            # pelo menos metade da mancha observável nas duas datas
MIN_PIXELS_CALIBRACAO = 300
# Fase 4: teste sazonal com o arquivo Sentinel-2. Na validação de 2025, a maioria das manchas
# da estiagem era lote roçado, queimado ou seco que já tinha o mesmo aspecto na mesma época
# de um ou dois anos antes (e voltava a ficar verde nas chuvas).
ANOS_SAZONAIS = (1, 2)
TOLERANCIA_SAZONAL_S2_DIAS = 25
MIN_LIMPO_SAZONAL = 0.60     # pixels limpos fora da mancha para calibrar o L4 contra o S2

STATUS_ICONE = {"CONFIRMADO": "✅", "NÃO CONFIRMADO": "❌", "INCONCLUSIVO": "⚠️", "PENDENTE": "⏳"}


@dataclass
class Medicao:
    """L4 de uma data em reflectância calibrada contra o Sentinel-2 do mesmo dia (grade de 10 m)."""
    data: date
    bandas: dict                 # red, green, blue, nir
    valido: np.ndarray           # sem dado, nuvem e sombra excluídos
    transform: Affine | None = None
    deslocamento_m: tuple[float, float] | None = None


def geometria_utm(mancha: Mancha):
    """Contorno da mancha em EPSG:31981 (o bbox, se a mancha não tiver contorno)."""
    if mancha.geometria is not None:
        return mancha.geometria
    from rasterio.warp import transform_bounds
    from shapely.geometry import box
    return box(*transform_bounds("EPSG:4326", f"EPSG:{cbers.EPSG_SAIDA}", *mancha.bbox))


def mascara_da_mancha(mancha: Mancha, transform, forma) -> np.ndarray:
    """Pixels da grade cujo centro cai dentro da mancha."""
    from rasterio.features import rasterize
    return rasterize([(geometria_utm(mancha), 1)], out_shape=forma, transform=transform,
                     fill=0, dtype="uint8").astype(bool)


def calibrar_l4(l4: cbers.Recorte, referencia: cbers.ReferenciaS2, mascara_suja=None,
                excluir=None, data: date | None = None) -> Medicao | None:
    """
    Converte o L4 (DN de 10 bits, sem calibração) em reflectância comparável ao Sentinel-2:
    co-registra ao S2 do mesmo dia e ajusta cada banda por regressão sobre os pixels limpos
    fora da mancha (`excluir`). Assim a medição dentro da mancha é independente do S2.
    """
    if l4.dados.shape[0] != 4 or referencia.dados.shape[0] < 4:
        raise ValueError("calibração precisa de vermelho, verde, azul e NIR nos dois sensores")
    if l4.dados.shape[1:] != referencia.dados.shape[1:]:
        raise ValueError("L4 e Sentinel-2 em grades diferentes")
    ref_ok = referencia.valido if referencia.valido is not None else np.ones(l4.dados.shape[1:], bool)
    norte, leste, confiavel, _ = medir_deslocamento(np.where(ref_ok, referencia.dados[0], np.nan), l4.dados[0])
    dados = l4.dados
    if confiavel and np.hypot(norte, leste) > 0.5:
        desl = (-norte / 10.0, leste / 10.0)
        dados = np.stack([ndi.shift(_preencher(b), desl, order=1, mode="nearest") for b in l4.dados])
        fora = ndi.shift(np.isfinite(l4.dados).all(axis=0).astype(float), desl, order=0, cval=0.0) < 0.5
        dados[:, fora] = np.nan
    valido = np.isfinite(dados).all(axis=0) & ref_ok
    if mascara_suja is not None:
        valido &= ~mascara_suja
    calib = valido & (~excluir if excluir is not None else True)
    if calib.sum() < MIN_PIXELS_CALIBRACAO:
        return None
    bandas = {}
    for i, nome in enumerate(L4_MEDICAO):
        alvo = dados[i]
        conv = cbers.ao._normalizar_radiometria(alvo, referencia.dados[i], calib)
        if conv is alvo:            # regressão não convergiu
            return None
        bandas[nome] = conv
    return Medicao(data or referencia.data, bandas, valido, l4.transform,
                   (round(norte, 1), round(leste, 1)) if confiavel else None)


def medir_mudanca(antes: Medicao, depois: Medicao, mascara: np.ndarray) -> tuple[float, float]:
    """
    (fração da mancha com mudança, fração da mancha observável nas duas datas), pelos mesmos
    critérios da triagem (supressão de vegetação ou exposição de solo / cobertura nova).
    """
    ao = cbers.ao
    a, d = antes.bandas, depois.bandas
    sup, exp = ao.criterios_mudanca(
        ao.ndvi(a["red"], a["nir"]), ao.brilho_visivel(a["red"], a["green"], a["blue"]),
        ao.ndvi(d["red"], d["nir"]), ao.brilho_visivel(d["red"], d["green"], d["blue"]))
    obs = mascara & antes.valido & depois.valido
    n_mancha = max(int(mascara.sum()), 1)
    if not obs.any():
        return 0.0, 0.0
    return float((sup | exp)[obs].mean()), float(obs.sum() / n_mancha)


def decidir_status(tem_antes: bool, tem_depois: bool, fracao: float | None,
                   fracao_observada: float = 1.0, incerta: bool = False,
                   d3_pendente: bool = False, fracao_sazonal: float | None = None,
                   fracao_segunda: float | None = None, motivo_sem_medida: str = "",
                   sazonal_s2: float | None = None, data_sazonal_s2: date | None = None) -> tuple[str, str]:
    """
    Status e motivo (docs/plano_confirmacao_cbers4a.md, seção 5). Função pura.
    `fracao_segunda` é a medição numa imagem "depois" MAIS ANTIGA que a principal.
    `sazonal_s2`: mudança na mancha entre a mesma época de um ou dois anos antes e agora,
    no Sentinel-2 (≤ 20% = a área já era assim: efeito sazonal, decide sozinho).
    """
    pct = lambda x: f"{x:.0%}"  # noqa: E731
    if sazonal_s2 is not None and sazonal_s2 <= LIMIAR_NAO_CONFIRMA:
        quando = f" ({data_sazonal_s2:%d/%m/%Y})" if data_sazonal_s2 else ""
        return "NÃO CONFIRMADO", (f"efeito sazonal: na mesma época de um ano anterior{quando} o "
                                  "Sentinel-2 já mostrava a área com esse aspecto (roçada, queimada ou seca)")
    if not tem_depois:
        return "PENDENTE", "ainda não há imagem CBERS-4A limpa depois da mudança (até 12 meses)"
    if not tem_antes:
        return "INCONCLUSIVO", "não há imagem CBERS-4A limpa antes da mudança em até 12 meses"
    if fracao is None:
        return "INCONCLUSIVO", motivo_sem_medida or "não foi possível medir a mancha no CBERS-4A"
    if fracao_observada < MIN_OBSERVADO:
        return "INCONCLUSIVO", f"só {pct(fracao_observada)} da mancha visível nas duas imagens"
    if incerta:
        return "INCONCLUSIVO", (f"mudança em {pct(fracao)} da mancha, mas a posição ou a referência "
                                "de uma das imagens não pôde ser verificada")
    if fracao >= LIMIAR_CONFIRMA:
        if fracao_sazonal is not None and fracao_sazonal <= LIMIAR_NAO_CONFIRMA:
            return "NÃO CONFIRMADO", ("a área já tinha esse aspecto na mesma estação do ano anterior "
                                      "(efeito sazonal, não obra)")
        if d3_pendente:
            return "INCONCLUSIVO", (f"mudança em {pct(fracao)} da mancha, mas sem imagem da mesma "
                                    "estação do ano anterior para descartar efeito sazonal")
        return "CONFIRMADO", f"o CBERS-4A também vê a mudança, em {pct(fracao)} da mancha"
    if fracao <= LIMIAR_NAO_CONFIRMA:
        if fracao_segunda is None:
            return "INCONCLUSIVO", (f"o CBERS-4A vê mudança em só {pct(fracao)} da mancha e não há "
                                    "outra imagem depois para desempatar com o Sentinel-2")
        if fracao_segunda >= LIMIAR_CONFIRMA:
            return "NÃO CONFIRMADO", (f"mudança temporária: o CBERS-4A viu a mudança antes ({pct(fracao_segunda)} "
                                      f"da mancha), mas na imagem mais recente a área voltou ao que era "
                                      f"({pct(fracao)}); obra não desfaz")
        if fracao_segunda <= LIMIAR_NAO_CONFIRMA:
            return "NÃO CONFIRMADO", ("duas imagens CBERS-4A depois da data não mostram a mudança "
                                      f"({pct(fracao)} e {pct(fracao_segunda)} da mancha)")
        return "INCONCLUSIVO", (f"as imagens CBERS-4A depois discordam ({pct(fracao)} e "
                                f"{pct(fracao_segunda)} da mancha)")
    return "INCONCLUSIVO", f"mudança em {pct(fracao)} da mancha (entre 20% e 50%)"


ORDEM_PRIORIDADE = ["BAIXA", "MÉDIA", "ALTA (Crítica)"]
ICONE_PRIORIDADE = {"BAIXA": "🟢", "MÉDIA": "🟡", "ALTA (Crítica)": "🔴"}


def prioridade_final(prioridade: str, status: str) -> tuple[str, str, str]:
    """
    (prioridade, ícone, anotação). NÃO CONFIRMADO cai um nível; CONFIRMADO ganha a marca
    "confirmado pelo CBERS-4A"; PENDENTE e INCONCLUSIVO não mudam a prioridade da triagem.
    """
    if prioridade not in ORDEM_PRIORIDADE:
        raise ValueError(f"prioridade desconhecida: {prioridade}")
    if status == "NÃO CONFIRMADO" and prioridade != "BAIXA":
        nova = ORDEM_PRIORIDADE[ORDEM_PRIORIDADE.index(prioridade) - 1]
        return nova, ICONE_PRIORIDADE[nova], f"rebaixada de {prioridade}: CBERS-4A não confirmou"
    if status == "CONFIRMADO":
        return prioridade, ICONE_PRIORIDADE[prioridade], "confirmado pelo CBERS-4A"
    return prioridade, ICONE_PRIORIDADE[prioridade], ""


@dataclass
class Confirmacao:
    status: str
    motivo: str
    janela: ResultadoJanela
    fracao_mudanca: float | None = None
    fracao_observada: float | None = None
    fracao_sazonal: float | None = None
    fracao_segunda: float | None = None
    segunda_depois: Candidata | None = None
    medicoes: dict = field(default_factory=dict)       # data -> Medicao
    mascara: np.ndarray | None = None                  # mancha na grade de 10 m do contexto
    transform: Affine | None = None
    referencia_depois: cbers.ReferenciaS2 | None = None   # Sentinel-2 mostrado no painel
    fracao_sazonal_s2: float | None = None
    data_sazonal_s2: date | None = None

    @property
    def icone(self) -> str:
        return STATUS_ICONE[self.status]

    def linha_relatorio(self) -> dict:
        """Colunas do relatório CSV/HTML."""
        d = lambda c: c.data.strftime("%d/%m/%Y") if c else ""  # noqa: E731
        return {
            "Status CBERS": f"{self.icone} {self.status}",
            "Motivo CBERS": self.motivo,
            "Data antes (CBERS)": d(self.janela.antes),
            "Data depois (CBERS)": d(self.janela.depois),
            "Janela (meses)": self.janela.meses,
            "Dúvida": ", ".join(self.janela.duvidas),
            "Mudança CBERS (%)": None if self.fracao_mudanca is None else round(100 * self.fracao_mudanca),
            "Mudança vs. ano anterior (S2, %)": (None if self.fracao_sazonal_s2 is None
                                                 else round(100 * self.fracao_sazonal_s2)),
        }


def medir_aquisicao(aq: cbers.Aquisicao, q: Qualidade, contexto, excluir, cache_dir=None) -> Medicao | None:
    """Lê as 4 bandas do L4 a 10 m no contexto e calibra contra o S2 do controle de qualidade."""
    if q.referencia is None or not all(b in aq.l4 for b in L4_MEDICAO):
        return None
    l4 = cbers.ler_l4(aq, contexto, bandas=L4_MEDICAO, resolucao=10.0, cache_dir=cache_dir)
    return calibrar_l4(l4, q.referencia, q.mascara_suja, excluir, data=aq.data)


def medicao_s2(ref: cbers.ReferenciaS2) -> Medicao:
    d = ref.dados
    valido = ref.valido if ref.valido is not None else np.isfinite(d).all(axis=0)
    return Medicao(ref.data, {"red": d[0], "green": d[1], "blue": d[2], "nir": d[3]}, valido, ref.transform)


def _ler_s2_padrao(contexto, data, max_dias, min_limpo):
    return cbers.ler_referencia_s2(contexto, data, max_dias=max_dias, min_limpo=min_limpo)


def medir_sazonal_s2(mancha: Mancha, contexto, leitor=None) -> tuple[float | None, date | None]:
    """
    Mudança na mancha entre a mesma época de 1 e 2 anos antes e a primeira data "depois",
    no Sentinel-2. Devolve a MENOR delas e a data da cena usada; (None, None) sem cenas.
    `leitor(contexto, data, max_dias, min_limpo) -> ReferenciaS2` (lança erro se não houver).
    """
    leitor = leitor or _ler_s2_padrao
    try:
        depois = leitor(contexto, mancha.primeira_depois, 3, MIN_LIMPO_SAZONAL)
    except Exception:  # noqa: BLE001 - sem cena, o teste sazonal simplesmente não opina
        return None, None
    mascara = mascara_da_mancha(mancha, depois.transform, depois.dados.shape[1:])
    melhor = (None, None)
    for anos in ANOS_SAZONAIS:
        alvo = mancha.primeira_depois - timedelta(days=round(365.25 * anos))
        try:
            ant = leitor(contexto, alvo, TOLERANCIA_SAZONAL_S2_DIAS, MIN_LIMPO_SAZONAL)
        except Exception:  # noqa: BLE001
            continue
        if ant.dados.shape != depois.dados.shape:
            continue
        f, obs = medir_mudanca(medicao_s2(ant), medicao_s2(depois), mascara)
        if obs >= MIN_OBSERVADO and (melhor[0] is None or f < melhor[0]):
            melhor = (f, ant.data)
    return melhor


def confirmar(mancha: Mancha, fim: date, hoje: date, aquisicoes=None, avaliador=None,
              medidor=None, cache_dir=None, leitor_referencia=None, leitor_sazonal=None) -> Confirmacao:
    """
    Confirmação completa de uma mancha: regra da janela, medição antes/depois e status.
    `avaliador(aq) -> Qualidade` e `medidor(aq, qualidade) -> Medicao | None` podem ser
    trocados (testes); por padrão leem o INPE e o Planetary Computer.
    """
    contexto = contexto_da_mancha(mancha)
    transform, largura, altura = cbers.grade_saida(contexto, 10.0)
    mascara = mascara_da_mancha(mancha, transform, (altura, largura))
    excluir = ndi.binary_dilation(mascara, iterations=3)
    saz_s2, data_saz = medir_sazonal_s2(mancha, contexto, leitor_sazonal)
    saz = {"sazonal_s2": saz_s2, "data_sazonal_s2": data_saz}
    if aquisicoes is None:
        fim_ef = min(fim, hoje)
        aquisicoes = cbers.buscar_aquisicoes(mancha.bbox, subtrair_meses(fim_ef, MAX_MESES).isoformat(),
                                             fim_ef.isoformat())
    base = avaliador or criar_avaliador(mancha, cache_dir=cache_dir, exigir_l4=True)
    cache_q: dict = {}

    def avaliar(aq):
        if aq.chave not in cache_q:
            cache_q[aq.chave] = base(aq)
        return cache_q[aq.chave]

    medir_base = medidor or (lambda aq, q: medir_aquisicao(aq, q, contexto, excluir, cache_dir))
    cache_m: dict = {}

    def medir(c: Candidata):
        if c.aquisicao.chave not in cache_m:
            cache_m[c.aquisicao.chave] = medir_base(c.aquisicao, c.qualidade)
        return cache_m[c.aquisicao.chave]

    r = resolver_janela(mancha, aquisicoes, fim, hoje, avaliar)
    conf = Confirmacao("PENDENTE", "", r, mascara=mascara, transform=transform,
                       fracao_sazonal_s2=saz_s2, data_sazonal_s2=data_saz)

    def fechar(status, motivo):
        conf.status, conf.motivo = status, motivo
        conf.medicoes = {k[0]: m for k, m in cache_m.items() if m is not None}
        if r.depois is not None:
            conf.referencia_depois = r.depois.qualidade.referencia
        else:   # sem CBERS depois: o painel mostra o Sentinel-2 em que a mudança apareceu
            try:
                ler = leitor_referencia or cbers.ler_referencia_s2
                conf.referencia_depois = ler(contexto, mancha.primeira_depois)
            except Exception:  # noqa: BLE001 - o painel é acessório; o status já está decidido
                conf.referencia_depois = None
        return conf

    if r.depois is None or r.antes is None:
        return fechar(*decidir_status(r.antes is not None, r.depois is not None, None, **saz))
    m_antes, m_depois = medir(r.antes), medir(r.depois)
    if m_antes is None or m_depois is None:
        return fechar(*decidir_status(True, True, None, motivo_sem_medida=(
            "sem L4 ou sem Sentinel-2 limpo para medir vegetação e solo; só há a imagem para conferência visual"),
            **saz))
    f, obs = medir_mudanca(m_antes, m_depois, mascara)
    conf.fracao_mudanca, conf.fracao_observada = f, obs
    incerta = not (r.antes.qualidade.aprovada and r.depois.qualidade.aprovada)

    # D3: comparar com a mesma estação do ano anterior
    if r.referencia_sazonal is not None:
        m_saz = medir(r.referencia_sazonal)
        if m_saz is not None:
            conf.fracao_sazonal = medir_mudanca(m_saz, m_depois, mascara)[0]
    d3_pendente = "D3" in r.pendentes

    # D4: o CBERS não vê a mudança que o Sentinel-2 viu → buscar outra imagem depois
    if not incerta and obs >= MIN_OBSERVADO and f <= LIMIAR_NAO_CONFIRMA:
        r2 = resolver_janela(mancha, aquisicoes, fim, hoje, avaliar, duvidas_extras=("D4",))
        outras = [c for c in r2.avaliadas if c.papel == "depois" and c.qualidade.aprovada
                  and c.data != r.depois.data]
        conf.janela = r2
        if outras:
            seg = max(outras, key=lambda c: c.data)
            assert seg.data < r.depois.data   # r.depois é sempre a imagem depois mais recente
            m_seg = medir(seg)
            if m_seg is not None:
                conf.segunda_depois = seg
                conf.fracao_segunda = medir_mudanca(m_antes, m_seg, mascara)[0]

    return fechar(*decidir_status(True, True, f, obs, incerta, d3_pendente,
                                  conf.fracao_sazonal, conf.fracao_segunda, **saz))


# ------------------------------------------------------------ painel visual --
ZOOM_MIN_M = 240.0
MARGEM_ZOOM_M = 60.0


def _janela_zoom(transform, forma, limites):
    xmin, ymin, xmax, ymax = limites
    res = transform.a
    c0 = max(0, int(np.floor((xmin - transform.c) / res)))
    c1 = min(forma[1], int(np.ceil((xmax - transform.c) / res)))
    l0 = max(0, int(np.floor((transform.f - ymax) / res)))
    l1 = min(forma[0], int(np.ceil((transform.f - ymin) / res)))
    return slice(l0, l1), slice(c0, c1), (transform.c + c0 * res, transform.f - l0 * res, res)


def _desenhar_contorno(ax, geom, origem):
    x0, y0, res = origem
    partes = getattr(geom, "geoms", [geom])
    for p in partes:
        xs, ys = p.exterior.xy
        ax.plot([(x - x0) / res - 0.5 for x in xs], [(y0 - y) / res - 0.5 for y in ys],
                color="#ffd400", linewidth=1.6)


def figura_confirmacao(conf: Confirmacao, mancha: Mancha):
    """
    Painel: CBERS-4A antes | CBERS-4A depois | Sentinel-2 da data do "depois", todos com o
    contorno da mancha e o mesmo enquadramento (mancha + 60 m, no mínimo 240 × 240 m).
    """
    import matplotlib.pyplot as plt

    geom = geometria_utm(mancha)
    xmin, ymin, xmax, ymax = geom.bounds
    cx, cy = (xmin + xmax) / 2, (ymin + ymax) / 2
    meia = max(ZOOM_MIN_M, max(xmax - xmin, ymax - ymin) + 2 * MARGEM_ZOOM_M) / 2
    limites = (cx - meia, cy - meia, cx + meia, cy + meia)

    r = conf.janela
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.9))
    titulo = f"CBERS-4A: {conf.status} — {conf.motivo}"   # sem emoji: a fonte do matplotlib não tem
    fig.suptitle(titulo, fontsize=11, fontweight="bold", wrap=True)

    def painel_cbers(ax, cand, rotulo):
        ax.axis("off")
        med = conf.medicoes.get(cand.data) if cand is not None else None
        if (cand is not None and med is not None and conf.transform is not None
                and (cand.qualidade.recorte is None or cand.qualidade.recorte.resolucao > 2)):
            # só L4 (10 m): mostra a reflectância calibrada, com as cores do Sentinel-2
            b = med.bandas
            rgb = cbers.ao.rgb_visual(b["red"], b["green"], b["blue"])
            li, cj, origem = _janela_zoom(conf.transform, rgb.shape[:2], limites)
            ax.imshow(rgb[li, cj], interpolation="nearest")
            _desenhar_contorno(ax, geom, origem)
            ax.set_title(f"CBERS-4A {rotulo}: {cand.data:%d/%m/%Y} (L4, 10 m)", fontsize=10)
            return
        if cand is None or cand.qualidade.recorte is None:
            ax.text(0.5, 0.5, f"sem imagem CBERS-4A {rotulo}\n(até 12 meses)", ha="center",
                    va="center", fontsize=10, color="#555")
            ax.set_title(f"CBERS-4A {rotulo}", fontsize=10)
            return
        rec = cand.qualidade.recorte
        rgb = cbers.rgb_visual(rec)
        li, cj, origem = _janela_zoom(rec.transform, rec.dados.shape[1:], limites)
        ax.imshow(rgb[li, cj], interpolation="nearest")
        _desenhar_contorno(ax, geom, origem)
        tipo = "2 m" if rec.resolucao <= 2 else f"{rec.resolucao:.0f} m (L4)"
        sit = "" if cand.qualidade.aprovada else f" — {cand.qualidade.situacao}"
        ax.set_title(f"CBERS-4A {rotulo}: {cand.data:%d/%m/%Y} ({tipo}){sit}", fontsize=10)

    painel_cbers(axes[0], r.antes, "antes")
    painel_cbers(axes[1], r.depois, "depois")

    ax = axes[2]
    ax.axis("off")
    ref = conf.referencia_depois
    if ref is not None:
        rgb = cbers.ao.rgb_visual(ref.dados[0], ref.dados[1], ref.dados[2])
        li, cj, origem = _janela_zoom(ref.transform, ref.dados.shape[1:], limites)
        ax.imshow(rgb[li, cj], interpolation="nearest")
        _desenhar_contorno(ax, geom, origem)
        ax.set_title(f"Sentinel-2 {ref.data:%d/%m/%Y} (10 m) e a mancha", fontsize=10)
    else:
        ax.text(0.5, 0.5, "sem Sentinel-2 de referência", ha="center", va="center", color="#555")

    rodape = r.resumo()
    if conf.fracao_mudanca is not None:
        rodape += f" | mudança CBERS: {conf.fracao_mudanca:.0%} da mancha"
    fig.text(0.5, 0.02, rodape, ha="center", fontsize=8.5, color="#333", wrap=True)
    fig.tight_layout(rect=(0, 0.05, 1, 0.93))
    return fig


# ------------------------------------------------------- integração no app --
MAX_MANCHAS_CONFIRMAR = 3        # por bairro: as maiores; o resto fica "não verificado"
NOME_STATUS = {"CONFIRMADO": "confirmada", "NÃO CONFIRMADO": "não confirmada",
               "INCONCLUSIVO": "inconclusiva", "PENDENTE": "pendente"}


def mancha_da_triagem(d: dict, rotulo: str = "") -> Mancha:
    """Dicionário de analise_obras.extrair_manchas -> Mancha."""
    return Mancha(tuple(d["bbox"]), d["area_m2"], d["ultima_antes"], d["primeira_depois"],
                  d.get("ndvi_antes"), d.get("ndvi_depois"), rotulo, d.get("geometria"))


def chave_mancha(d: dict) -> tuple:
    """Chave estável (para cache) de uma mancha da triagem."""
    g = d.get("geometria")
    return (tuple(round(x, 6) for x in d["bbox"]), round(d["area_m2"]), d["ultima_antes"],
            d["primeira_depois"], g.wkt if g is not None else "")


def figura_png(conf: Confirmacao, mancha: Mancha, dpi: int = 90) -> bytes:
    import io
    import matplotlib.pyplot as plt
    fig = figura_confirmacao(conf, mancha)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


def confirmar_para_relatorio(d: dict, rotulo: str, fim: date, hoje: date, **kw) -> dict:
    """
    Confirma uma mancha da triagem e devolve só o que a tela e o relatório usam (sem arrays):
    status, ícone, motivo, colunas do relatório, centro (lat, lon) e o painel em PNG.
    `kw` vai para `confirmar` (cache_dir, ou leitores falsos nos testes).
    """
    m = mancha_da_triagem(d, rotulo)
    conf = confirmar(m, fim, hoje, **kw)
    lon_min, lat_min, lon_max, lat_max = m.bbox
    return {
        "rotulo": rotulo,
        "status": conf.status,
        "icone": conf.icone,
        "motivo": conf.motivo,
        "area_m2": round(m.area_m2),
        "centro": ((lat_min + lat_max) / 2, (lon_min + lon_max) / 2),
        "s2": (m.ultima_antes, m.primeira_depois),
        "linha": conf.linha_relatorio(),
        "png": figura_png(conf, m),
    }


def resumo_bairro(prioridade: str, status: list[str], n_manchas: int) -> dict:
    """
    Prioridade final do bairro a partir das manchas verificadas:
    - alguma CONFIRMADO: mantém e anota "confirmado pelo CBERS-4A";
    - todas as manchas do bairro verificadas e NÃO CONFIRMADO: cai um nível;
    - nos outros casos (pendente, inconclusiva, mancha não verificada): mantém.
    """
    if prioridade not in ORDEM_PRIORIDADE:
        raise ValueError(f"prioridade desconhecida: {prioridade}")
    contagem = {s: status.count(s) for s in STATUS_ICONE if s in status}
    texto = ", ".join(f"{STATUS_ICONE[s]} {n} {NOME_STATUS[s]}" for s, n in contagem.items())
    nao_verif = n_manchas - len(status)
    if nao_verif > 0 and status:
        texto += f" · {nao_verif} não verificada(s)"
    if not status:
        texto = "não verificado"
    if "CONFIRMADO" in status:
        nova, icone, anot = prioridade_final(prioridade, "CONFIRMADO")
    elif status and nao_verif == 0 and all(s == "NÃO CONFIRMADO" for s in status):
        nova, icone, anot = prioridade_final(prioridade, "NÃO CONFIRMADO")
    else:
        nova, icone, anot = prioridade, ICONE_PRIORIDADE[prioridade], ""
    return {"prioridade": nova, "icone": icone, "anotacao": anot, "resumo": texto}
