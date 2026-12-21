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


def criar_avaliador(mancha: Mancha, contexto_m: float = CONTEXTO_M, cache_dir=None,
                    leitor_referencia=None) -> Callable[[cbers.Aquisicao], Qualidade]:
    """
    Avaliador real para resolver_janela: lê o recorte de contexto da aquisição (fusionado de
    2 m; sem fusionado, vermelho/verde/azul do L4 a 10 m), o Sentinel-2 limpo mais próximo
    e aplica avaliar_qualidade na região da mancha mais a margem de 100 m.
    """
    lon_c = (mancha.bbox[0] + mancha.bbox[2]) / 2
    lat_c = (mancha.bbox[1] + mancha.bbox[3]) / 2
    contexto = cbers.bbox_com_margem((lon_c, lat_c, lon_c, lat_c), contexto_m)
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
        return avaliar_qualidade(recorte, ler_ref(contexto, aq.data), regiao)

    return avaliar
