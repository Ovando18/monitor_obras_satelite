"""
Testes da Fase 3 do CBERS-4A: manchas da triagem, calibração e medição do L4, status da
confirmação (CONFIRMADO, NÃO CONFIRMADO, INCONCLUSIVO, PENDENTE), prioridade final,
orquestração completa com avaliador/medidor falsos e o painel visual. Sem rede.
"""
import sys
from datetime import date
from pathlib import Path

import matplotlib
import numpy as np
import pytest
from rasterio.transform import Affine
from scipy import ndimage as ndi
from shapely.geometry import box

matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analise_obras as ao  # noqa: E402
import cbers  # noqa: E402
import confirmacao as cf  # noqa: E402

HOJE = date(2026, 12, 21)
FIM = date(2026, 12, 20)


# ================================================ manchas da triagem ==
def _cena(dia, red, nir, green=None, blue=None):
    green = red if green is None else green
    blue = red * 0.8 if blue is None else blue
    return {"red": red, "green": green, "blue": blue, "nir": nir, "valido": np.ones(red.shape, bool),
            "data": dia.strftime("%d/%m/%Y"), "dia": dia}


def test_extrair_manchas_da_triagem_real_pipeline():
    """Duas obras sintéticas detectadas pela triagem viram duas manchas com contorno e datas."""
    h = w = 60
    rng = np.random.default_rng(0)
    base_red = 0.05 + 0.01 * rng.random((h, w))
    base_nir = 0.35 + 0.02 * rng.random((h, w))
    obra_red, obra_nir = base_red.copy(), base_nir.copy()
    obra_red[10:20, 10:22], obra_nir[10:20, 10:22] = 0.20, 0.22     # 120 px = 1,2 ha
    obra_red[40:48, 40:45], obra_nir[40:48, 40:45] = 0.20, 0.22     # 40 px = 4.000 m²
    dias = [date(2026, 8, 25), date(2026, 9, 20), date(2026, 10, 30), date(2026, 12, 5)]
    cenas = [_cena(dias[0], base_red, base_nir), _cena(dias[1], base_red, base_nir),
             _cena(dias[2], obra_red, obra_nir), _cena(dias[3], obra_red, obra_nir)]
    an = ao.analisar_alteracao_obras(cenas)
    assert an["n_manchas"] == 2 and an["indice_primeira_depois"] == 2
    t = Affine(10, 0, 750000, 0, -10, 7740000)
    ms = ao.extrair_manchas(an, cenas, t)
    assert [round(m["area_m2"]) for m in ms] == [12000, 4000]
    m = ms[0]
    assert m["ultima_antes"] == dias[1] and m["primeira_depois"] == dias[2]
    assert m["geometria"].area == pytest.approx(12000)
    assert m["geometria"].bounds == (750100, 7740000 - 200, 750220, 7740000 - 100)
    assert m["ndvi_antes"] > 0.6 and m["ndvi_depois"] < 0.1
    lon_min, lat_min, lon_max, lat_max = m["bbox"]
    assert -55 < lon_min < lon_max < -54 and -21 < lat_min < lat_max < -20
    # a mancha vira uma Mancha da confirmação sem conversões
    mc = cf.Mancha(m["bbox"], m["area_m2"], m["ultima_antes"], m["primeira_depois"],
                   m["ndvi_antes"], m["ndvi_depois"], "teste", m["geometria"])
    mask = cf.mascara_da_mancha(mc, t, (h, w))
    assert mask.sum() == 120 and mask[10:20, 10:22].all()


def test_criterios_mudanca_compartilhados():
    sup, exp = ao.criterios_mudanca(np.array([0.7, 0.25, 0.1, 0.5, 0.7]),
                                    np.array([0.05, 0.08, 0.20, 0.06, 0.06]),
                                    np.array([0.1, 0.1, 0.05, 0.45, 0.1]),
                                    np.array([0.06, 0.14, 0.30, 0.06, 0.02]))
    # vegetação → solo; lote ralo → solo claro; telhado clareou; pasto mal mudou; queimada
    assert [bool(x) for x in sup] == [True, False, False, False, False]
    assert [bool(x) for x in exp] == [False, True, False, False, False]


# ========================================================= calibração ==
def _ref(h=80, w=80, seed=0):
    rng = np.random.default_rng(seed)
    tex = ndi.gaussian_filter(rng.random((h, w)), 1.2)
    veg = ndi.gaussian_filter(rng.random((h, w)), 4) > 0.5
    red = np.where(veg, 0.04, 0.12) + 0.05 * tex
    nir = np.where(veg, 0.40, 0.20) + 0.05 * tex
    green, blue = red * 0.9 + 0.01, red * 0.7 + 0.01
    t = Affine(10, 0, 750000, 0, -10, 7740000)
    return cbers.ReferenciaS2(np.stack([red, green, blue, nir]).astype(np.float32), date(2026, 9, 1), t,
                              np.ones((h, w), bool))


def _l4_de(ref, ganhos=(900, 1000, 1100, 1300), offsets=(40, 30, 20, 50), desloc_px=(0, 0)):
    dn = np.stack([g * b + o for g, b, o in zip(ganhos, ref.dados, offsets)])
    dn = np.stack([ndi.shift(b, desloc_px, order=3, mode="nearest") for b in dn]).astype(np.float32)
    return cbers.Recorte(dn, ref.transform, 31981, 10.0, 0.0, "l4")


def test_calibrar_l4_recupera_reflectancia_e_ignora_a_mancha():
    ref = _ref()
    mancha = np.zeros(ref.dados.shape[1:], bool)
    mancha[10:60, 10:60] = True                             # obra grande: 39% do recorte
    l4 = _l4_de(ref)
    l4.dados[:, mancha] = l4.dados[:, mancha] * 1.8        # dentro da mancha o L4 vê outra coisa
    med = cf.calibrar_l4(l4, ref, excluir=ndi.binary_dilation(mancha, iterations=3))
    for i, b in enumerate(cf.L4_MEDICAO):
        fora = ~ndi.binary_dilation(mancha, iterations=3)
        np.testing.assert_allclose(med.bandas[b][fora], ref.dados[i][fora], atol=2e-3)
        # dentro: a calibração não "copia" o Sentinel-2
        assert np.abs(med.bandas[b][mancha] - ref.dados[i][mancha]).mean() > 0.02


def test_calibrar_l4_corrige_deslocamento_e_respeita_nuvem():
    ref = _ref(seed=1)
    l4 = _l4_de(ref, desloc_px=(2, -1))                   # L4 20 m ao sul e 10 m a oeste
    suja = np.zeros(ref.dados.shape[1:], bool)
    suja[5:15, 5:15] = True
    med = cf.calibrar_l4(l4, ref, mascara_suja=suja)
    # correção aplicada (norte, leste): o L4 veio 20 m ao sul e 10 m a oeste
    assert med.deslocamento_m == pytest.approx((20, 10), abs=2)
    interior = np.s_[10:-10, 10:-10]
    assert np.abs(med.bandas["red"][interior] - ref.dados[0][interior]).mean() < 0.004
    assert not med.valido[5:15, 5:15].any()


def test_calibrar_l4_sem_pixels_limpos_devolve_none():
    ref = _ref()
    tudo = np.ones(ref.dados.shape[1:], bool)
    assert cf.calibrar_l4(_l4_de(ref), ref, mascara_suja=tudo) is None
    quase = tudo.copy()
    quase[:10, :20] = False                                  # 200 px limpos: poucos para calibrar
    assert cf.calibrar_l4(_l4_de(ref), ref, mascara_suja=quase) is None
    quase[:20, :20] = False                                  # 400 px: suficiente
    assert cf.calibrar_l4(_l4_de(ref), ref, mascara_suja=quase) is not None
    with pytest.raises(ValueError):
        cf.calibrar_l4(cbers.Recorte(np.zeros((3, 80, 80), np.float32), ref.transform, 31981, 10, 0, ""), ref)


# =========================================================== medição ==
def _med(dia, red, nir, valido=None):
    return cf.Medicao(dia, {"red": red, "green": red, "blue": red * 0.8, "nir": nir},
                      np.ones(red.shape, bool) if valido is None else valido)


def test_medir_mudanca_fracao_e_observado():
    h = w = 20
    mask = np.zeros((h, w), bool)
    mask[5:15, 5:15] = True
    red_a, nir_a = np.full((h, w), 0.04), np.full((h, w), 0.40)       # vegetação
    red_d, nir_d = red_a.copy(), nir_a.copy()
    red_d[5:15, 5:11], nir_d[5:15, 5:11] = 0.15, 0.18                 # 60% da mancha virou solo
    f, obs = cf.medir_mudanca(_med(date(2026, 9, 1), red_a, nir_a), _med(date(2026, 11, 1), red_d, nir_d), mask)
    assert f == pytest.approx(0.6) and obs == 1.0
    nuvem = np.ones((h, w), bool)
    nuvem[5:15, 5:10] = False                                         # metade da mancha encoberta
    f, obs = cf.medir_mudanca(_med(date(2026, 9, 1), red_a, nir_a),
                              _med(date(2026, 11, 1), red_d, nir_d, nuvem), mask)
    assert obs == pytest.approx(0.5) and f == pytest.approx(0.2)
    # lote ralo (NDVI ~0,25, não conta como "vegetado") que virou solo claro: exposição
    red_a, nir_a = np.full((h, w), 0.08), np.full((h, w), 0.135)
    red_d, nir_d = red_a.copy(), nir_a.copy()
    red_d[mask], nir_d[mask] = 0.20, 0.24
    f, _ = cf.medir_mudanca(_med(date(2026, 9, 1), red_a, nir_a), _med(date(2026, 11, 1), red_d, nir_d), mask)
    assert f == pytest.approx(1.0)


# ============================================================ status ==
@pytest.mark.parametrize("kw,status,trecho", [
    (dict(tem_antes=True, tem_depois=False, fracao=None), "PENDENTE", "depois"),
    (dict(tem_antes=False, tem_depois=True, fracao=None), "INCONCLUSIVO", "antes"),
    (dict(tem_antes=True, tem_depois=True, fracao=None, motivo_sem_medida="sem L4"), "INCONCLUSIVO", "sem L4"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, fracao_observada=0.4), "INCONCLUSIVO", "40%"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, incerta=True), "INCONCLUSIVO", "posição"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.5), "CONFIRMADO", "50%"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, fracao_sazonal=0.1), "NÃO CONFIRMADO", "sazonal"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, fracao_sazonal=0.8), "CONFIRMADO", ""),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, d3_pendente=True), "INCONCLUSIVO", "estação"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.1), "INCONCLUSIVO", "desempatar"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.1, fracao_segunda=0.15), "NÃO CONFIRMADO", "duas imagens"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.2, fracao_segunda=0.2), "NÃO CONFIRMADO", ""),
    (dict(tem_antes=True, tem_depois=True, fracao=0.1, fracao_segunda=0.7), "NÃO CONFIRMADO", "temporária"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.1, fracao_segunda=0.35), "INCONCLUSIVO", "discordam"),
    # teste sazonal do Sentinel-2 decide sozinho, até sem imagem CBERS
    (dict(tem_antes=True, tem_depois=False, fracao=None, sazonal_s2=0.1, data_sazonal_s2=date(2024, 7, 21)),
     "NÃO CONFIRMADO", "21/07/2024"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, sazonal_s2=0.2), "NÃO CONFIRMADO", "sazonal"),
    (dict(tem_antes=True, tem_depois=True, fracao=0.9, sazonal_s2=0.25), "CONFIRMADO", ""),
    (dict(tem_antes=True, tem_depois=False, fracao=None, sazonal_s2=0.9), "PENDENTE", ""),
    (dict(tem_antes=True, tem_depois=True, fracao=0.35), "INCONCLUSIVO", "35%"),
])
def test_decidir_status(kw, status, trecho):
    st, motivo = cf.decidir_status(**kw)
    assert st == status and trecho in motivo


def test_prioridade_final():
    assert cf.prioridade_final("ALTA (Crítica)", "NÃO CONFIRMADO")[:2] == ("MÉDIA", "🟡")
    assert cf.prioridade_final("MÉDIA", "NÃO CONFIRMADO")[:2] == ("BAIXA", "🟢")
    assert cf.prioridade_final("BAIXA", "NÃO CONFIRMADO")[:2] == ("BAIXA", "🟢")
    assert cf.prioridade_final("MÉDIA", "CONFIRMADO") == ("MÉDIA", "🟡", "confirmado pelo CBERS-4A")
    for st in ("PENDENTE", "INCONCLUSIVO"):
        assert cf.prioridade_final("ALTA (Crítica)", st) == ("ALTA (Crítica)", "🔴", "")
    with pytest.raises(ValueError):
        cf.prioridade_final("URGENTE", "CONFIRMADO")


# ====================================================== orquestração ==
BBOX = (-54.6240, -20.4165, -54.6210, -20.4135)


def _mancha(**kw):
    base = dict(antes=date(2026, 10, 1), depois=date(2026, 10, 20), ndvi_a=0.70, ndvi_d=0.10, area=2000)
    base.update(kw)
    return cf.Mancha(BBOX, base["area"], base["antes"], base["depois"], base["ndvi_a"], base["ndvi_d"])


def _aq(d):
    return cbers.Aquisicao(d, "213", "139", None, fusionado=f"{d}.tif", l4={b: f"{d}_{b}" for b in cf.L4_MEDICAO})


class Mundo:
    """Avaliador e medidor falsos: cada data tem uma situação e uma fração de solo na mancha."""

    def __init__(self, solo: dict, situacao: dict | None = None):
        self.solo, self.situacao = solo, situacao or {}
        self.medidas = []

    def avaliar(self, aq):
        return cf.Qualidade(self.situacao.get(aq.data, "aprovada"))

    def medir(self, aq, q):
        self.medidas.append(aq.data)
        if self.solo.get(aq.data) is None:
            return None
        return cf.Medicao(aq.data, *self._bandas(self.solo[aq.data]))

    def _bandas(self, fr):
        transform, w, h = cbers.grade_saida(cf.contexto_da_mancha(_mancha()), 10.0)
        mask = cf.mascara_da_mancha(_mancha(), transform, (h, w))
        red, nir = np.full((h, w), 0.04), np.full((h, w), 0.40)
        idx = np.argwhere(mask)
        k = int(round(fr * len(idx)))
        for i, j in idx[:k]:
            red[i, j], nir[i, j] = 0.15, 0.18
        return {"red": red, "green": red, "blue": red * 0.8, "nir": nir}, np.ones((h, w), bool)


def sem_s2(*a):
    raise LookupError("sem cena Sentinel-2 (teste)")


def _confirmar(m, aqs, mundo, **kw):
    kw.setdefault("leitor_sazonal", sem_s2)
    return cf.confirmar(m, FIM, HOJE, aquisicoes=aqs, avaliador=mundo.avaliar, medidor=mundo.medir,
                        leitor_referencia=lambda b, d: None, **kw)


def test_confirmado():
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 11, 15))]
    c = _confirmar(_mancha(), aqs, Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.9}))
    assert c.status == "CONFIRMADO" and c.fracao_mudanca == pytest.approx(0.9, abs=0.05)
    linha = c.linha_relatorio()
    assert linha["Status CBERS"] == "✅ CONFIRMADO" and linha["Data antes (CBERS)"] == "20/09/2026"
    assert linha["Data depois (CBERS)"] == "15/11/2026" and linha["Janela (meses)"] == 4
    assert linha["Mudança CBERS (%)"] == 90 and linha["Dúvida"] == ""
    assert set(c.medicoes) == {date(2026, 9, 20), date(2026, 11, 15)}   # o painel usa estas medições


def test_pendente_sem_imagem_depois_mostra_s2_da_mudanca():
    vistos = []
    m = _mancha()
    c = cf.confirmar(m, FIM, HOJE, aquisicoes=[_aq(date(2026, 1, 15))], avaliador=Mundo({}).avaliar,
                     medidor=Mundo({}).medir, leitor_referencia=lambda b, d: vistos.append(d),
                     leitor_sazonal=sem_s2)
    assert c.status == "PENDENTE" and c.janela.meses == 12 and c.fracao_mudanca is None
    assert vistos == [m.primeira_depois]
    assert c.linha_relatorio()["Dúvida"] == "D1"


def test_nao_confirmado_exige_duas_imagens_depois():
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 11, 15))]
    mundo = Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.05})
    c = _confirmar(_mancha(), aqs, mundo)
    assert c.status == "INCONCLUSIVO" and "D4" in c.janela.duvidas and "D4" in c.janela.pendentes

    aqs.append(_aq(date(2026, 12, 10)))
    mundo = Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.05, date(2026, 12, 10): 0.1})
    c = _confirmar(_mancha(), aqs, mundo)
    # a mais recente (10/12) é o "depois"; a segunda (15/11) desempata
    assert c.status == "NÃO CONFIRMADO" and c.segunda_depois.data == date(2026, 11, 15)
    assert c.janela.depois.data == date(2026, 12, 10) and c.fracao_segunda == pytest.approx(0.05, abs=0.05)

    # o CBERS viu a mudança em 01/12, mas em 10/12 a área voltou ao que era: temporária
    aqs.append(_aq(date(2026, 12, 1)))
    mundo = Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.05, date(2026, 12, 1): 0.6,
                   date(2026, 12, 10): 0.1})
    c = _confirmar(_mancha(), aqs, mundo)
    assert c.segunda_depois.data == date(2026, 12, 1) and c.status == "NÃO CONFIRMADO"
    assert "temporária" in c.motivo


def test_sazonal_nao_confirmado():
    m = _mancha(antes=date(2026, 8, 1), depois=date(2026, 8, 20), ndvi_a=0.40)
    # janela máxima: 20/09/2025 a 20/09/2026; alvo sazonal = 05/09/2025 ± 45 dias
    aqs = [_aq(date(2025, 10, 10)), _aq(date(2026, 7, 25)), _aq(date(2026, 9, 5))]
    # ano passado, na mesma estação, a área já estava "sem vegetação" como agora
    mundo = Mundo({date(2025, 10, 10): 0.9, date(2026, 7, 25): 0.0, date(2026, 9, 5): 0.9})
    mundo._bandas_orig = mundo._bandas

    def bandas(fr, mundo=mundo):
        return mundo._bandas_orig(fr)
    c = cf.confirmar(m, date(2026, 9, 20), HOJE, aquisicoes=aqs, avaliador=mundo.avaliar,
                     medidor=lambda aq, q: (cf.Medicao(aq.data, *bandas(0.9)) if aq.data != date(2026, 7, 25)
                                            else cf.Medicao(aq.data, *bandas(0.0))),
                     leitor_referencia=lambda b, d: None, leitor_sazonal=sem_s2)
    assert "D3" in c.janela.duvidas and c.janela.referencia_sazonal.data == date(2025, 10, 10)
    assert c.fracao_sazonal == pytest.approx(0.0) and c.status == "NÃO CONFIRMADO"
    assert "sazonal" in c.motivo


def test_imagem_incerta_ou_sem_l4_fica_inconclusivo():
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 11, 15))]
    solo = {date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.9}
    c = _confirmar(_mancha(), aqs, Mundo(solo, {date(2026, 9, 20): "incerta"}))
    assert c.status == "INCONCLUSIVO" and "posição" in c.motivo and c.fracao_mudanca == pytest.approx(0.9, abs=0.05)
    c = _confirmar(_mancha(), aqs, Mundo({date(2026, 9, 20): None, date(2026, 11, 15): 0.9}))
    assert c.status == "INCONCLUSIVO" and "L4" in c.motivo


def test_medidor_e_avaliador_chamados_uma_vez_por_data():
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 11, 15)), _aq(date(2026, 12, 10))]
    chamadas = []
    mundo = Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.05, date(2026, 12, 10): 0.1})
    original = mundo.avaliar
    mundo.avaliar = lambda aq: (chamadas.append(aq.data), original(aq))[1]
    _confirmar(_mancha(), aqs, mundo)                       # passa pelo D4 (2ª resolução da janela)
    assert len(chamadas) == len(set(chamadas))
    assert len(mundo.medidas) == len(set(mundo.medidas))


def test_avaliador_exige_l4_para_aprovar():
    m = _mancha()
    fus = str(Path(__file__).resolve().parent / "fixtures" / "cbers" / "fusionado_20260115.tif")

    class Ref:
        pass
    q_aprovada = cf.Qualidade("aprovada")
    orig = cf.avaliar_qualidade
    try:
        cf.avaliar_qualidade = lambda rec, ref, reg: cf.Qualidade("aprovada")
        av = cf.criar_avaliador(m, contexto_m=100, leitor_referencia=lambda b, d: None, exigir_l4=True)
        so_fus = cbers.Aquisicao(date(2026, 1, 15), "213", "139", None, fusionado=fus)
        q = av(so_fus)
        assert q.situacao == "incerta" and "L4" in q.motivos[0]
        av2 = cf.criar_avaliador(m, contexto_m=100, leitor_referencia=lambda b, d: None, exigir_l4=False)
        assert av2(so_fus).situacao == "aprovada"
    finally:
        cf.avaliar_qualidade = orig
    assert q_aprovada.aprovada


# ============================================================= painel ==
def _qualidade_com_recorte(dia, contexto, res=2.0):
    t, w, h = cbers.grade_saida(contexto, res)
    rng = np.random.default_rng(dia.toordinal())
    rec = cbers.Recorte((50 + 150 * rng.random((3, h, w))).astype(np.float32), t, 31981, res, 0.0, "")
    t10, w10, h10 = cbers.grade_saida(contexto, 10.0)
    ref = cbers.ReferenciaS2(0.1 * np.ones((4, h10, w10), np.float32), dia, t10, np.ones((h10, w10), bool))
    return cf.Qualidade("aprovada", recorte=rec, referencia=ref)


@pytest.mark.parametrize("com_depois", [True, False])
def test_figura_confirmacao_gera_tres_paineis(com_depois):
    m = _mancha()
    m.geometria = cf.geometria_utm(m)
    ctx = cf.contexto_da_mancha(m)
    antes = cf.Candidata(_aq(date(2026, 9, 20)), "antes", _qualidade_com_recorte(date(2026, 9, 20), ctx))
    depois = cf.Candidata(_aq(date(2026, 11, 15)), "depois", _qualidade_com_recorte(date(2026, 11, 15), ctx)) if com_depois else None
    r = cf.ResultadoJanela(4, date(2026, 8, 20), FIM, [], [], antes, depois, None, [], [(4, [])])
    st = "CONFIRMADO" if com_depois else "PENDENTE"
    c = cf.Confirmacao(st, "teste", r, fracao_mudanca=0.9 if com_depois else None,
                       referencia_depois=depois.qualidade.referencia if depois else None)
    fig = cf.figura_confirmacao(c, m)
    axes = fig.axes
    assert len(axes) == 3
    assert "20/09/2026" in axes[0].get_title()
    if com_depois:
        assert "15/11/2026" in axes[1].get_title() and axes[2].images
        assert len(axes[0].lines) == 1                    # contorno da mancha desenhado
        assert axes[0].images[0].get_array().shape[0] >= cf.ZOOM_MIN_M / 2    # zoom ≥ 240 m em pixels de 2 m
    else:
        assert "sem imagem" in axes[1].texts[0].get_text()
    assert st in fig.texts[0].get_text() or st in fig._suptitle.get_text()
    import matplotlib.pyplot as plt
    plt.close(fig)


# ================================================ sazonal (Sentinel-2) ==
class ArquivoS2:
    """Leitor Sentinel-2 falso: fração de solo exposto na mancha por data (None = sem cena)."""

    def __init__(self, solo: dict, nuvem: dict | None = None):
        self.solo, self.nuvem, self.pedidos = solo, nuvem or {}, []

    def __call__(self, contexto, data, max_dias, min_limpo):
        self.pedidos.append((data, max_dias))
        perto = [d for d in self.solo if abs((d - data).days) <= max_dias]
        if not perto:
            raise LookupError("sem cena")
        d = min(perto, key=lambda x: abs((x - data).days))
        transform, w, h = cbers.grade_saida(contexto, 10.0)
        mask = cf.mascara_da_mancha(_mancha(), transform, (h, w))
        red, nir = np.full((h, w), 0.04), np.full((h, w), 0.40)
        idx = np.argwhere(mask)
        for i, j in idx[:int(round(self.solo[d] * len(idx)))]:
            red[i, j], nir[i, j] = 0.15, 0.18
        dados = np.stack([red, red, red * 0.8, nir]).astype(np.float32)
        valido = np.ones((h, w), bool)
        if self.nuvem.get(d):
            valido[mask] = False
        return cbers.ReferenciaS2(dados, d, transform, valido)


DEPOIS = date(2026, 10, 20)


def test_sazonal_s2_lote_que_ja_era_assim():
    # agora 90% solo; há um ano (±dias) já era 85% solo: mudança ano anterior → agora ≈ 5%
    arq = ArquivoS2({DEPOIS: 0.9, date(2025, 10, 12): 0.85, date(2024, 10, 25): 0.0})
    f, d = cf.medir_sazonal_s2(_mancha(), cf.contexto_da_mancha(_mancha()), arq)
    assert f <= 0.1 and d == date(2025, 10, 12)
    assert arq.pedidos[0] == (DEPOIS, 3)                         # a cena "depois" é a da triagem


def test_sazonal_s2_usa_o_menor_entre_os_dois_anos():
    arq = ArquivoS2({DEPOIS: 0.9, date(2025, 10, 20): 0.0, date(2024, 10, 20): 0.9})
    f, d = cf.medir_sazonal_s2(_mancha(), cf.contexto_da_mancha(_mancha()), arq)
    assert f == pytest.approx(0.0, abs=0.05) and d == date(2024, 10, 20)


def test_sazonal_s2_obra_nova_nao_e_sazonal():
    arq = ArquivoS2({DEPOIS: 0.9, date(2025, 10, 20): 0.0, date(2024, 10, 20): 0.0})
    f, _ = cf.medir_sazonal_s2(_mancha(), cf.contexto_da_mancha(_mancha()), arq)
    assert f == pytest.approx(0.9, abs=0.05)


def test_sazonal_s2_sem_cena_ou_nublado_nao_opina():
    ctx = cf.contexto_da_mancha(_mancha())
    assert cf.medir_sazonal_s2(_mancha(), ctx, ArquivoS2({})) == (None, None)
    assert cf.medir_sazonal_s2(_mancha(), ctx, ArquivoS2({DEPOIS: 0.9})) == (None, None)
    # cena do ano anterior fora da tolerância de 25 dias
    assert cf.medir_sazonal_s2(_mancha(), ctx, ArquivoS2({DEPOIS: 0.9, date(2025, 9, 1): 0.9})) == (None, None)
    # cena do ano anterior com a mancha encoberta
    nub = ArquivoS2({DEPOIS: 0.9, date(2025, 10, 20): 0.9}, nuvem={date(2025, 10, 20): True})
    assert cf.medir_sazonal_s2(_mancha(), ctx, nub) == (None, None)


def test_confirmar_sazonal_decide_mesmo_sem_cbers_depois():
    arq = ArquivoS2({DEPOIS: 0.9, date(2025, 10, 20): 0.9})
    c = _confirmar(_mancha(), [_aq(date(2026, 9, 20))], Mundo({date(2026, 9, 20): 0.0}), leitor_sazonal=arq)
    assert c.status == "NÃO CONFIRMADO" and "sazonal" in c.motivo and "20/10/2025" in c.motivo
    assert c.linha_relatorio()["Mudança vs. ano anterior (S2, %)"] == 0
    assert cf.prioridade_final("ALTA (Crítica)", c.status)[0] == "MÉDIA"


def test_confirmar_obra_nova_segue_confirmada():
    arq = ArquivoS2({DEPOIS: 0.9, date(2025, 10, 20): 0.0, date(2024, 10, 20): 0.0})
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 11, 15))]
    c = _confirmar(_mancha(), aqs, Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.9}), leitor_sazonal=arq)
    assert c.status == "CONFIRMADO" and c.fracao_sazonal_s2 == pytest.approx(0.9, abs=0.05)


# ================================================== rede (Fase 4, real) ==
@pytest.mark.skipif(__import__("os").environ.get("CBERS_REDE") != "1",
                    reason="defina CBERS_REDE=1 para testar contra o Planetary Computer")
def test_sazonal_s2_real_lote_da_vila_nasser_e_obra_de_moreninhas():
    """Validação de 2025: o lote da Vila Nasser fica marrom toda estiagem; Moreninhas é obra."""
    from shapely import wkt
    vila = cf.Mancha((-54.62091, -20.409718, -54.620521, -20.409352), 1500, date(2025, 6, 11), date(2025, 7, 21),
                     0.74, 0.21, "Vila Nasser", wkt.loads(
                         "POLYGON ((748280 7741420, 748280 7741410, 748270 7741410, 748270 7741380, "
                         "748310 7741380, 748310 7741420, 748280 7741420))"))
    obra = cf.Mancha((-54.594505, -20.549052, -54.594211, -20.548596), 1500, date(2025, 5, 17), date(2025, 5, 24),
                     0.49, 0.18, "Moreninhas", wkt.loads(
                         "POLYGON ((750800 7725960, 750800 7725910, 750830 7725910, 750830 7725960, 750800 7725960))"))
    f, d = cf.medir_sazonal_s2(vila, cf.contexto_da_mancha(vila))
    assert f is not None and f <= cf.LIMIAR_NAO_CONFIRMA and d.year in (2023, 2024)
    f, _ = cf.medir_sazonal_s2(obra, cf.contexto_da_mancha(obra))
    assert f is not None and f >= cf.LIMIAR_CONFIRMA


# ================================================ integração no app ==
def test_resumo_bairro():
    r = cf.resumo_bairro("ALTA (Crítica)", ["NÃO CONFIRMADO", "NÃO CONFIRMADO"], 2)
    assert r["prioridade"] == "MÉDIA" and "rebaixada" in r["anotacao"] and r["resumo"] == "❌ 2 não confirmada"
    # uma mancha não verificada impede o rebaixamento
    r = cf.resumo_bairro("ALTA (Crítica)", ["NÃO CONFIRMADO", "NÃO CONFIRMADO"], 3)
    assert r["prioridade"] == "ALTA (Crítica)" and "1 não verificada" in r["resumo"]
    r = cf.resumo_bairro("MÉDIA", ["NÃO CONFIRMADO", "CONFIRMADO"], 2)
    assert r["prioridade"] == "MÉDIA" and r["anotacao"] == "confirmado pelo CBERS-4A"
    assert r["resumo"] == "✅ 1 confirmada, ❌ 1 não confirmada"
    r = cf.resumo_bairro("MÉDIA", ["NÃO CONFIRMADO", "PENDENTE"], 2)
    assert r["prioridade"] == "MÉDIA" and r["anotacao"] == ""
    assert cf.resumo_bairro("MÉDIA", [], 2)["resumo"] == "não verificado"
    with pytest.raises(ValueError):
        cf.resumo_bairro("ALTA", [], 1)


def test_confirmar_para_relatorio_sem_arrays():
    import pickle
    from shapely import wkt
    m = _mancha()
    d = {"bbox": m.bbox, "area_m2": 2000.0, "ultima_antes": m.ultima_antes, "primeira_depois": m.primeira_depois,
         "ndvi_antes": 0.7, "ndvi_depois": 0.1, "geometria": cf.geometria_utm(m)}
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 11, 15))]
    mundo = Mundo({date(2026, 9, 20): 0.0, date(2026, 11, 15): 0.9})
    r = cf.confirmar_para_relatorio(d, "Vila Nasser #1", FIM, HOJE, aquisicoes=aqs, avaliador=mundo.avaliar,
                                    medidor=mundo.medir, leitor_referencia=lambda b, dd: None, leitor_sazonal=sem_s2)
    assert r["status"] == "CONFIRMADO" and r["png"][:4] == b"\x89PNG"
    assert -20.42 < r["centro"][0] < -20.41 and -54.63 < r["centro"][1] < -54.62
    assert r["linha"]["Status CBERS"] == "✅ CONFIRMADO"
    assert len(pickle.dumps(r)) < 400_000                      # leve para o session_state
    assert cf.chave_mancha(d) == cf.chave_mancha(dict(d)) and wkt.loads(cf.chave_mancha(d)[4]).area > 0
