"""
Testes da Fase 2 do CBERS-4A: regra da janela (4 → 6 → 9 → 12 meses, dúvidas D1–D5) e
controle de qualidade dos recortes (borda, co-registro, nuvem, sombra, névoa).

Sem rede. Os casos reais de qualidade estão em tests/fixtures/qualidade, já na grade de 10 m:
recortes CBERS-4A fusionados de 2025–2026 e o Sentinel-2 limpo mais próximo de cada um.
"""
import json
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pytest
from rasterio.transform import Affine
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cbers  # noqa: E402
import confirmacao as cf  # noqa: E402

FIX = Path(__file__).resolve().parent / "fixtures" / "qualidade"
CASOS = json.loads((FIX / "casos.json").read_text())
BBOX = (-54.6285, -20.4210, -54.6165, -20.4090)
HOJE = date(2026, 12, 21)


# ======================================================== janela de tempo ==
def test_subtrair_meses_respeita_fim_de_mes():
    assert cf.subtrair_meses(date(2026, 12, 31), 6) == date(2026, 6, 30)
    assert cf.subtrair_meses(date(2026, 3, 31), 1) == date(2026, 2, 28)
    assert cf.subtrair_meses(date(2028, 3, 29), 1) == date(2028, 2, 29)
    assert cf.subtrair_meses(date(2026, 1, 15), 12) == date(2025, 1, 15)
    assert cf.subtrair_meses(date(2026, 2, 10), 4) == date(2025, 10, 10)


def test_janela_nunca_passa_de_12_meses_nem_de_hoje():
    assert cf.janela(date(2026, 12, 20), 4, HOJE) == (date(2026, 8, 20), date(2026, 12, 20))
    assert cf.janela(date(2027, 3, 1), 4, HOJE) == (date(2026, 8, 21), HOJE)   # "depois" ≤ hoje
    assert cf.janela(date(2026, 12, 20), 12, HOJE)[0] == date(2025, 12, 20)
    with pytest.raises(ValueError):
        cf.janela(date(2026, 12, 20), 13, HOJE)
    assert max(cf.DEGRAUS_MESES) == cf.MAX_MESES == 12
    assert list(cf.DEGRAUS_MESES) == sorted(cf.DEGRAUS_MESES) and cf.DEGRAUS_MESES[0] == 4


def _mancha(area=2000.0, antes=date(2026, 10, 1), depois=date(2026, 10, 20), ndvi_a=None, ndvi_d=0.10):
    return cf.Mancha(BBOX, area, antes, depois, ndvi_antes=ndvi_a, ndvi_depois=ndvi_d)


@pytest.mark.parametrize("area,ndvi_d,espera", [
    (2000, 0.10, False),     # longe de 1.000, 3.500 e 10.000 m²
    (900, 0.10, True),       # 1.000 - 10%
    (1150, 0.10, True),      # 1.000 + 15%
    (4100, 0.10, True),      # 3.500 + 17%
    (8200, 0.10, True),      # 1 ha - 18%
    (5000, 0.10, False),
    (2000, 0.25, True),      # NDVI final entre 0,20 e 0,30
    (2000, 0.31, False),
])
def test_d2_limitrofe(area, ndvi_d, espera):
    assert ("D2" in cf.duvidas_da_triagem(_mancha(area=area, ndvi_d=ndvi_d))) == espera


def test_d3_sazonal_so_em_pasto_na_estiagem():
    seca = dict(antes=date(2026, 8, 1), depois=date(2026, 8, 20))
    assert "D3" in cf.duvidas_da_triagem(_mancha(ndvi_a=0.40, **seca))          # pasto
    assert "D3" not in cf.duvidas_da_triagem(_mancha(ndvi_a=0.75, **seca))      # árvores
    assert "D3" not in cf.duvidas_da_triagem(_mancha(ndvi_a=None, **seca))      # sem informação
    chuva = dict(antes=date(2026, 12, 1), depois=date(2026, 12, 15))
    assert "D3" not in cf.duvidas_da_triagem(_mancha(ndvi_a=0.40, **chuva))
    # mudança entre maio e julho: o intervalo toca a estiagem (junho)
    assert "D3" in cf.duvidas_da_triagem(_mancha(ndvi_a=0.40, antes=date(2026, 5, 20), depois=date(2026, 7, 2)))


def test_papel_antes_depois_e_intervalo_ignorado():
    m = _mancha()
    assert cf.papel(date(2026, 9, 1), m) == "antes"
    assert cf.papel(date(2026, 10, 1), m) == "antes"
    assert cf.papel(date(2026, 10, 10), m) is None        # entre as datas Sentinel-2
    assert cf.papel(date(2026, 10, 20), m) == "depois"
    with pytest.raises(ValueError):
        cf.Mancha(BBOX, 1, date(2026, 10, 20), date(2026, 10, 1))


# ---------------------------------------------------- resolver a janela --
def _aq(d: date, path="213"):
    return cbers.Aquisicao(d, path, "139", None, fusionado=f"fus_{d}.tif")


class Avaliador:
    """Qualidade falsa por data; conta as chamadas (cada uma é uma leitura de rede de verdade)."""

    def __init__(self, situacoes=None, padrao="aprovada"):
        self.situacoes, self.padrao, self.chamadas = situacoes or {}, padrao, []

    def __call__(self, aq):
        self.chamadas.append(aq.data)
        return cf.Qualidade(self.situacoes.get(aq.data, self.padrao))


FIM = date(2026, 12, 20)


def test_caso_simples_resolve_em_4_meses_com_poucas_leituras():
    m = _mancha()
    aqs = [_aq(date(2026, 9, 5)), _aq(date(2026, 9, 25)), _aq(date(2026, 11, 3)), _aq(date(2026, 12, 4))]
    av = Avaliador()
    r = cf.resolver_janela(m, aqs, FIM, HOJE, av)
    assert r.meses == 4 and r.resolvida and r.duvidas == []
    assert r.antes.data == date(2026, 9, 25) and r.depois.data == date(2026, 12, 4)   # as mais próximas/recentes
    assert sorted(av.chamadas) == [date(2026, 9, 25), date(2026, 12, 4)]              # só o necessário
    assert r.historico == [(4, [])]


def test_d1_sem_antes_amplia_ate_achar():
    m = _mancha(antes=date(2026, 9, 1), depois=date(2026, 9, 20))
    aqs = [_aq(date(2026, 7, 10)), _aq(date(2026, 11, 1))]       # antes só com 6 meses
    r = cf.resolver_janela(m, aqs, FIM, HOJE, Avaliador())
    assert r.meses == 6 and r.resolvida
    assert r.duvidas == ["D1"]
    assert r.historico == [(4, ["D1"]), (6, [])]
    assert r.inicio == date(2026, 6, 20)


def test_d5_antes_reprovado_amplia_para_outra_data():
    m = _mancha(antes=date(2026, 9, 1), depois=date(2026, 9, 20))
    aqs = [_aq(date(2026, 8, 25)), _aq(date(2026, 5, 2)), _aq(date(2026, 3, 30)), _aq(date(2026, 11, 1))]
    av = Avaliador({date(2026, 8, 25): "reprovada"})
    r = cf.resolver_janela(m, aqs, FIM, HOJE, av)
    assert r.meses == 9 and r.duvidas == ["D5"] and r.antes.data == date(2026, 5, 2)
    assert [p for _, p in r.historico] == [["D5"], ["D5"], []]
    assert av.chamadas.count(date(2026, 8, 25)) == 1             # memorizado entre degraus


def test_sem_depois_vai_a_12_meses_e_fica_pendente():
    """A situação atual de 2026: há "antes" (15/01) mas nenhuma cena depois da mudança."""
    m = _mancha(antes=date(2026, 9, 1), depois=date(2026, 9, 20))
    r = cf.resolver_janela(m, [_aq(date(2026, 1, 15))], FIM, HOJE, Avaliador())
    assert r.meses == 12 and not r.resolvida
    assert r.pendentes == ["D1"] and r.depois is None and r.antes.data == date(2026, 1, 15)
    assert [k for k, _ in r.historico] == [4, 6, 9, 12]
    assert "janela de 12 meses" in r.resumo() and "sem resposta: D1" in r.resumo()


def test_nao_usa_cena_futura_nem_cena_entre_as_datas_sentinel():
    m = _mancha(antes=date(2026, 10, 1), depois=date(2026, 10, 20))
    aqs = [_aq(date(2026, 9, 20)), _aq(date(2026, 10, 10)), _aq(date(2026, 12, 25))]
    av = Avaliador()
    r = cf.resolver_janela(m, aqs, date(2027, 1, 31), HOJE, av)
    assert r.depois is None and r.fim == HOJE
    assert date(2026, 10, 10) not in av.chamadas and date(2026, 12, 25) not in av.chamadas


def test_nunca_passa_de_12_meses_mesmo_com_cena_mais_antiga():
    m = _mancha(antes=date(2026, 9, 1), depois=date(2026, 9, 20))
    aqs = [_aq(date(2025, 11, 1)), _aq(date(2026, 11, 1))]      # "antes" só a 13+ meses
    r = cf.resolver_janela(m, aqs, FIM, HOJE, Avaliador())
    assert r.meses == 12 and r.antes is None and "D1" in r.pendentes
    assert r.inicio == date(2025, 12, 20)


def test_d3_busca_mesma_estacao_do_ano_anterior():
    m = _mancha(antes=date(2026, 8, 1), depois=date(2026, 8, 20), ndvi_a=0.40)
    base = [_aq(date(2026, 7, 20)), _aq(date(2026, 9, 10))]
    r = cf.resolver_janela(m, base, FIM, HOJE, Avaliador())
    assert "D3" in r.duvidas and r.pendentes == ["D3"] and r.meses == 12

    # 12 meses antes do "depois" (10/09/2026) ± 45 dias: 01/10/2025 serve, mas só se couber na janela
    fim = date(2026, 9, 30)
    r = cf.resolver_janela(m, base + [_aq(date(2025, 10, 1))], fim, HOJE, Avaliador())
    assert r.resolvida and r.meses == 12 and r.referencia_sazonal.data == date(2025, 10, 1)
    assert r.referencia_sazonal.papel == "referência sazonal"


def test_d2_pede_mais_datas():
    m = _mancha(area=1100, antes=date(2026, 10, 1), depois=date(2026, 10, 20))
    aqs = [_aq(date(2026, 9, 25)), _aq(date(2026, 11, 20)), _aq(date(2026, 6, 1))]
    r = cf.resolver_janela(m, aqs, FIM, HOJE, Avaliador())
    assert r.duvidas == ["D2"] and r.meses == 9 and r.resolvida   # 3ª data aprovada só com 9 meses


def test_d4_pede_segunda_cena_depois():
    m = _mancha(antes=date(2026, 10, 1), depois=date(2026, 10, 20))
    aqs = [_aq(date(2026, 9, 25)), _aq(date(2026, 11, 20))]
    r = cf.resolver_janela(m, aqs, FIM, HOJE, Avaliador(), duvidas_extras=("D4",))
    assert r.pendentes == ["D4"] and r.meses == 12
    r = cf.resolver_janela(m, aqs + [_aq(date(2026, 12, 10))], FIM, HOJE, Avaliador(), duvidas_extras=("D4",))
    assert r.resolvida and r.meses == 4


def test_so_recorte_incerto_fica_pendente_mas_e_devolvido():
    m = _mancha(antes=date(2026, 10, 1), depois=date(2026, 10, 20))
    aqs = [_aq(date(2026, 9, 25)), _aq(date(2026, 11, 20))]
    r = cf.resolver_janela(m, aqs, FIM, HOJE, Avaliador({date(2026, 9, 25): "incerta"}))
    assert r.pendentes == ["D5"] and r.meses == 12
    assert r.antes.data == date(2026, 9, 25) and r.antes.qualidade.situacao == "incerta"


# ================================================== controle de qualidade ==
def _textura(h=120, w=120, seed=0):
    rng = np.random.default_rng(seed)
    return ndi.gaussian_filter(rng.random((h, w)), 1.5)


def test_correlacao_fase_recupera_deslocamento_subpixel():
    ref = _textura()
    mov = ndi.shift(ref, (-3.4, 2.2), order=3, mode="wrap")
    dy, dx, pico = cf.correlacao_fase(ref, mov)
    assert abs(dy - 3.4) < 0.15 and abs(dx + 2.2) < 0.15 and pico > 0.3
    # convenção: aplicar (dy, dx) em mov com ndi.shift o alinha a ref
    alinhado = ndi.shift(mov, (dy, dx), order=3, mode="wrap")
    assert np.abs(alinhado - ref)[10:-10, 10:-10].mean() < np.abs(mov - ref)[10:-10, 10:-10].mean() / 4


def test_medir_deslocamento_em_metros_e_confiabilidade():
    ref = _textura(seed=1)
    mov = ndi.shift(ref, (2.0, -1.5), order=3, mode="wrap")     # CBERS 20 m ao sul e 15 m a oeste
    norte, leste, ok, _ = cf.medir_deslocamento(ref, mov)
    assert abs(norte - 20) < 2 and abs(leste - 15) < 2 and ok
    ruido = np.random.default_rng(5).random(ref.shape)          # nada em comum com a referência
    assert not cf.medir_deslocamento(ref, ruido)[2]


def test_deslocar_move_e_preenche_borda_com_nan():
    t = Affine(2, 0, 0, 0, -2, 100)
    dados = np.arange(100, dtype=np.float32).reshape(1, 10, 10)
    r = cf.deslocar(cbers.Recorte(dados, t, 31981, 2.0, 0.0, ""), norte_m=4.0, leste_m=-2.0)
    assert np.isnan(r.dados[0, -2:, :]).all() and np.isnan(r.dados[0, :, -1:]).all()
    assert r.dados[0, 0, 0] == dados[0, 2, 1]                   # 2 linhas acima, 1 coluna à direita
    assert r.fracao_sem_dado > 0


def test_para_10m_agrega_2m_e_recusa_8m():
    t = Affine(2, 0, 0, 0, -2, 0)
    dados = np.arange(2 * 10 * 20, dtype=np.float32).reshape(2, 10, 20)
    r10 = cf.para_10m(cbers.Recorte(dados, t, 31981, 2.0, 0.0, ""))
    assert r10.shape == (2, 2, 4) and r10[0, 0, 0] == dados[0, :5, :5].mean()
    with pytest.raises(ValueError):
        cf.para_10m(cbers.Recorte(dados, t, 31981, 8.0, 0.0, ""))


def test_mascaras_acham_nuvem_e_sombra_mas_nao_telhado():
    s2 = 0.05 + 0.10 * _textura(seed=2)
    telhados = np.zeros_like(s2, bool)
    for i, j in [(20, 20), (60, 90), (95, 30), (40, 60)]:
        telhados[i:i + 2, j:j + 2] = True                         # telhados de 20×20 m
    s2[telhados] = 0.35
    cb = 255 * (s2 / 0.4) ** 0.7                                 # outro sensor: curva não linear
    yy, xx = np.mgrid[:120, :120]
    nuvem = (yy - 30) ** 2 + (xx - 90) ** 2 < 12 ** 2
    sombra = (yy - 90) ** 2 + (xx - 80) ** 2 < 9 ** 2
    cb = np.where(nuvem, 245.0, cb)
    cb = np.where(sombra, cb * 0.35, cb)
    m_nuv, m_som = cf.mascaras_nuvem_sombra(cb, s2)
    assert m_nuv[nuvem].mean() > 0.9 and m_som[sombra].mean() > 0.8
    assert not m_nuv[telhados].any() and not m_som[telhados].any()
    longe = ~ndi.binary_dilation(nuvem | sombra, iterations=3)
    assert (m_nuv | m_som)[longe].mean() < 0.01


# ---------------------------------------------------- casos reais (10 m) --
def _caso(nome):
    m = CASOS[nome]
    z = np.load(FIX / f"{nome}.npz")
    forma = tuple(z["forma"])
    valido = np.unpackbits(z["valido"])[: int(np.prod(forma))].reshape(forma).astype(bool)
    t = Affine(*m["transform"])
    rec = cbers.Recorte(z["cb10"].astype(np.float32), t, 31981, 10.0, 0.0, nome)
    ref = cbers.ReferenciaS2(z["s2"] / 600.0, date.fromisoformat(m["ref_data"]), t, valido)
    return rec, ref, m


@pytest.mark.parametrize("nome,situacao", [
    ("limpa", "aprovada"),               # Vila Nasser 08/07/2025
    ("cumulos", "reprovada"),            # Vila Nasser 13/09/2025
    ("nuvem_grande", "reprovada"),       # Moreninhas 15/01/2026
    ("nevoa", "reprovada"),              # Vila Nasser 07/06/2025
    ("sombras", "reprovada"),            # Nova Lima 13/09/2025 (só sombras de nuvem)
    ("referencia_nublada", "aprovada"),  # Jardim dos Estados 15/01/2026 (nuvem estava no S2)
])
def test_casos_reais(nome, situacao):
    rec, ref, m = _caso(nome)
    q = cf.avaliar_qualidade(rec, ref, m["regiao"])
    assert q.situacao == situacao, q.motivos
    assert q.deslocamento_confiavel and q.data_referencia == ref.data
    if situacao == "aprovada":
        assert q.fracao_nuvem + q.fracao_sombra < cf.MAX_NUVEM_SOMBRA and q.recorte is not None
    else:
        assert "nuvem" in q.motivos[0]
    assert q.fracao_nuvem == pytest.approx(m["nuvem"], abs=0.01)
    assert q.fracao_sombra == pytest.approx(m["sombra"], abs=0.01)


def test_tipos_de_reprovacao_reais():
    _, _, m = _caso("sombras")
    assert m["nuvem"] == 0 and m["sombra"] > cf.MAX_NUVEM_SOMBRA
    _, _, m = _caso("nuvem_grande")
    assert m["nuvem"] > 0.2


def test_mascara_da_referencia_evita_falsa_sombra():
    rec, ref, m = _caso("referencia_nublada")
    com = cf.avaliar_qualidade(rec, ref, m["regiao"])
    sem = cf.avaliar_qualidade(rec, cbers.ReferenciaS2(ref.dados, ref.data, ref.transform, None), m["regiao"])
    assert sem.fracao_sombra > com.fracao_sombra


def test_deslocamento_real_tipico_nao_e_corrigido_e_grande_e():
    rec, ref, m = _caso("limpa")
    q = cf.avaliar_qualidade(rec, ref, m["regiao"])
    assert 5 < np.hypot(*q.deslocamento_m) < cf.MAX_DESLOCAMENTO_M and not q.corrigido   # ~9 m medidos
    # o mesmo recorte 20 m mais a leste: passa de 10 m e é corrigido
    deslocado = cbers.Recorte(np.roll(rec.dados, 2, axis=2), rec.transform, 31981, 10.0, 0.0, "")
    deslocado.dados[:, :, :2] = np.nan
    q2 = cf.avaliar_qualidade(deslocado, ref, m["regiao"])
    assert q2.situacao == "aprovada" and q2.corrigido
    assert q2.deslocamento_m[1] == pytest.approx(q.deslocamento_m[1] - 20, abs=3)
    assert any("corrigida" in r for r in q2.ressalvas)
    # o recorte corrigido é o original deslocado só pelo resíduo (~9 m arredondado a 1 pixel)
    esperado = cf.deslocar(rec, q2.deslocamento_m[0], q2.deslocamento_m[1] + 20)
    np.testing.assert_allclose(q2.recorte.dados[:, 20:-20, 20:-20], esperado.dados[:, 20:-20, 20:-20])


def test_sem_referencia_borda_e_referencia_encoberta():
    rec, ref, m = _caso("limpa")
    q = cf.avaliar_qualidade(rec, None, m["regiao"])
    assert q.situacao == "incerta" and q.recorte is not None and "Sentinel-2" in q.motivos[0]

    borda = rec.dados.copy()
    borda[:, :, : borda.shape[2] // 3] = np.nan                  # um terço fora da cena
    q = cf.avaliar_qualidade(cbers.Recorte(borda, rec.transform, 31981, 10.0, 0.0, ""), ref, m["regiao"])
    assert q.situacao == "reprovada" and "borda" in q.motivos[0]

    encoberta = cbers.ReferenciaS2(ref.dados, ref.data, ref.transform, np.zeros_like(ref.valido))
    q = cf.avaliar_qualidade(rec, encoberta, m["regiao"])
    assert q.situacao == "incerta" and "encoberto" in q.motivos[0]


def test_posicao_nao_verificavel_fica_incerta():
    rec, ref, m = _caso("limpa")
    ruido = np.random.default_rng(3).random(rec.dados.shape).astype(np.float32) * 200
    q = cf.avaliar_qualidade(cbers.Recorte(ruido, rec.transform, 31981, 10.0, 0.0, ""), ref, m["regiao"])
    assert q.situacao in ("incerta", "reprovada")
    assert not q.aprovada


def test_metades_discordantes_deixam_posicao_incerta():
    """
    Norte 10 m para leste e sul 10 m para oeste: não há um deslocamento único → incerta.
    Com desacordo maior, as bordas desalinhadas já viram nuvem/sombra e a cena é reprovada
    (o lado conservador: a cena não é usada).
    """
    rec, ref, m = _caso("limpa")
    for k, esperado in ((1, "incerta"), (3, "reprovada")):
        dados = rec.dados.copy()
        h = dados.shape[1] // 2
        dados[:, :h] = np.roll(dados[:, :h], k, axis=2)
        dados[:, h:] = np.roll(dados[:, h:], -k, axis=2)
        q = cf.avaliar_qualidade(cbers.Recorte(dados, rec.transform, 31981, 10.0, 0.0, ""), ref, m["regiao"])
        assert not q.deslocamento_confiavel and q.situacao == esperado
        if esperado == "incerta":
            assert "posição" in q.motivos[0] and q.recorte is not None


# --------------------------------------------------------- avaliador real --
FIX_CB = Path(__file__).resolve().parent / "fixtures" / "cbers"
AREA_CB = json.loads((FIX_CB / "area.json").read_text())


def _mancha_fixture():
    lat, lon, d = AREA_CB["lat"], AREA_CB["lon"], 0.0003
    return cf.Mancha((lon - d, lat - d, lon + d, lat + d), 2000, date(2025, 12, 1), date(2026, 2, 1))


def test_criar_avaliador_le_fusionado_e_usa_referencia():
    vistos = []

    def sem_referencia(bbox, data):
        vistos.append((bbox, data))
        return None

    av = cf.criar_avaliador(_mancha_fixture(), contexto_m=150, leitor_referencia=sem_referencia)
    aq = cbers.Aquisicao(date(2026, 1, 15), "213", "139", None, fusionado=str(FIX_CB / "fusionado_20260115.tif"))
    q = av(aq)
    assert vistos and vistos[0][1] == date(2026, 1, 15)
    assert q.situacao == "incerta" and q.recorte.resolucao == 2.0 and q.recorte.fracao_sem_dado == 0.0
    # contexto (bbox passado à referência) é maior que a mancha
    b = vistos[0][0]
    assert b[2] - b[0] > 0.002


def test_criar_avaliador_sem_bandas_visiveis_reprova():
    av = cf.criar_avaliador(_mancha_fixture(), contexto_m=150, leitor_referencia=lambda b, d: None)
    aq = cbers.Aquisicao(date(2026, 1, 15), "213", "139", None,
                         l4={"red": str(FIX_CB / "l4_red_20260115.tif"), "nir": str(FIX_CB / "l4_nir_20260115.tif")})
    q = av(aq)
    assert q.situacao == "reprovada" and "bandas visíveis" in q.motivos[0]


@pytest.mark.skipif(__import__("os").environ.get("CBERS_REDE") != "1", reason="defina CBERS_REDE=1 para testar contra o INPE")
def test_rede_janela_retroativa_2025_vila_nasser():
    """Mancha simulada na Vila Nasser em junho/2025: resolve com 6 meses, pulando a cena nublada."""
    lat, lon, d = -20.4150, -54.6225, 0.0007
    m = cf.Mancha((lon - d, lat - d, lon + d, lat + d), 2000, date(2025, 6, 1), date(2025, 6, 20))
    fim = date(2025, 9, 30)
    aqs = cbers.buscar_aquisicoes(m.bbox, "2024-09-30", "2025-09-30")
    r = cf.resolver_janela(m, aqs, fim, fim, cf.criar_avaliador(m))
    assert r.resolvida and r.meses == 6 and r.duvidas == ["D1"]
    assert r.antes.data == date(2025, 5, 7) and r.depois.data == date(2025, 8, 13)
    nublada = [c for c in r.avaliadas if c.data == date(2025, 9, 13)][0]
    assert nublada.qualidade.situacao == "reprovada"
