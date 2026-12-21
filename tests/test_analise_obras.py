"""Testes da lógica de detecção com cenas sintéticas controladas (rodam sem internet)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analise_obras as ao  # noqa: E402

H = W = 130  # ~ tamanho real do recorte (1,3 km a 10 m)

# Espectros medidos em cenas reais de Campo Grande (reflectância)
GRAMA = dict(red=0.082, green=0.080, blue=0.048, nir=0.250)        # NDVI ~0.5
CAPIM_SECO = dict(red=0.101, green=0.084, blue=0.059, nir=0.196)   # NDVI ~0.32
TELHADO = dict(red=0.20, green=0.20, blue=0.19, nir=0.24)
SOLO_VERMELHO = dict(red=0.206, green=0.137, blue=0.102, nir=0.223)
TELHADO_NOVO = dict(red=0.24, green=0.24, blue=0.23, nir=0.27)


def _mascara_telhados() -> np.ndarray:
    yy, xx = np.mgrid[0:H, 0:W]
    return ((yy // 6 + xx // 6) % 2 == 0) & ~((yy >= 10) & (yy < 50))


def _cena_base(seed: int) -> dict:
    """
    Cena urbana com ruído de 3%: quadras alternando telhados e vegetação, mais uma faixa de
    lotes vagos sem construção (linhas 10 a 49) onde as obras sintéticas são implantadas.
    Na faixa e na vegetação: grama à esquerda, capim seco à direita.
    """
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:H, 0:W]
    urbano = _mascara_telhados()
    cena = {}
    for k in ("red", "green", "blue", "nir"):
        v = np.where(urbano, TELHADO[k], np.where(xx < W // 2, GRAMA[k], CAPIM_SECO[k]))
        cena[k] = (v * (1 + 0.03 * rng.standard_normal((H, W)))).astype("float32")
    cena["valido"] = np.ones((H, W), dtype=bool)
    return cena


def _serie(n=4, seed=0):
    return [_cena_base(seed + i) for i in range(n)]


def _implantar(cenas, alvo, y0, x0, lado, desde, ate=None):
    for c in cenas[desde:ate]:
        for k, v in alvo.items():
            c[k][y0:y0 + lado, x0:x0 + lado] = v
    return cenas


# ---------------------------------------------------------------- sem obra --
def test_sem_mudanca_e_baixa():
    r = ao.analisar_alteracao_obras(_serie())
    assert r["area_ha"] == 0
    assert r["prioridade"] == "BAIXA"


def test_variacao_radiometrica_global_nao_vira_obra():
    """Sol mais alto / fumaça: as cenas finais ficam 30% mais claras + offset. Não é obra."""
    cenas = _serie()
    for c in cenas[2:]:
        for k in ("red", "green", "blue", "nir"):
            c[k] = c[k] * 1.3 + 0.01
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "BAIXA", r
    assert r["area_ha"] < 0.1


def test_telhados_existentes_clareando_nao_viram_obra():
    """Só os telhados clareiam (efeito de sombra/ângulo solar) — caso real do Centro."""
    cenas = _serie()
    urbano = _mascara_telhados()
    for c in cenas[2:]:
        for k in ("red", "green", "blue"):
            c[k] = np.where(urbano, c[k] + 0.08, c[k])
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "BAIXA", r


def test_reverdecimento_sazonal_nao_vira_obra():
    cenas = _serie()
    for c in cenas[2:]:
        c["nir"] = c["nir"] * 1.25
        c["red"] = c["red"] * 0.9
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "BAIXA", r


def test_ruido_pontual_e_removido():
    """Pixels isolados (carros, sombras) abaixo da área mínima não contam."""
    cenas = _serie()
    for y, x in [(10, 10), (40, 90), (100, 20)]:
        _implantar(cenas, SOLO_VERMELHO, y, x, 2, desde=2)  # 4 px = 400 m² < 800 m²
    r = ao.analisar_alteracao_obras(cenas)
    assert r["area_ha"] == 0


def test_mudanca_transitoria_em_uma_so_cena_nao_conta():
    cenas = _serie()
    _implantar(cenas, SOLO_VERMELHO, 20, 20, 15, desde=2, ate=3)  # só na 3ª cena
    r = ao.analisar_alteracao_obras(cenas)
    assert r["area_ha"] == 0


def test_nuvem_mascarada_nao_vira_obra():
    cenas = _serie()
    c = cenas[3]
    for k in ("red", "green", "blue", "nir"):
        c[k][30:80, 30:80] = 0.45
    c["valido"][30:80, 30:80] = False
    r = ao.analisar_alteracao_obras(cenas)
    assert r["area_ha"] == 0
    assert r["pct_observado"] < 100


# ---------------------------------------------------------------- com obra --
@pytest.mark.parametrize("alvo", [SOLO_VERMELHO, TELHADO_NOVO], ids=["solo", "telhado"])
@pytest.mark.parametrize("area_x", [5, 60], ids=["grama", "capim_seco"])
def test_obra_grande_e_alta(alvo, area_x):
    cenas = _implantar(_serie(), alvo, 20, area_x, 16, desde=2)  # 2,56 ha
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "ALTA (Crítica)", r
    assert r["area_ha"] == pytest.approx(2.56, abs=0.3)
    assert r["n_manchas"] >= 1


def test_mancha_grande_unica_e_alta():
    cenas = _implantar(_serie(), SOLO_VERMELHO, 20, 5, 7, desde=2)  # 4.900 m² numa mancha só
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "ALTA (Crítica)", r
    assert r["area_ha"] < ao.AREA_ALTA_HA  # ALTA pelo porte da mancha, não pela área total


def test_varias_manchas_medias_somando_area_e_alta():
    cenas = _serie()
    for x in (2, 30, 58, 86, 112):
        _implantar(cenas, SOLO_VERMELHO, 20, x, 5, desde=2)  # 5 x 2.500 m² = 1,25 ha
    r = ao.analisar_alteracao_obras(cenas)
    assert r["n_manchas"] == 5
    assert r["maior_mancha_m2"] < ao.MANCHA_ALTA_M2
    assert r["prioridade"] == "ALTA (Crítica)", r


def test_obra_media():
    cenas = _implantar(_serie(), SOLO_VERMELHO, 20, 5, 4, desde=2)  # 0,16 ha
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "MÉDIA", r
    assert r["area_ha"] == pytest.approx(0.16, abs=0.05)
    assert "Supressão" in r["indicio"] or "Solo exposto" in r["indicio"]


def test_obra_detectada_mesmo_com_variacao_global():
    cenas = _implantar(_serie(), SOLO_VERMELHO, 20, 5, 16, desde=2)
    for c in cenas[2:]:
        for k in ("red", "green", "blue", "nir"):
            c[k] = c[k] * 1.2 + 0.005
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "ALTA (Crítica)", r


@pytest.mark.parametrize("n", [2, 3])
def test_funciona_com_menos_cenas(n):
    cenas = _implantar(_serie(n), SOLO_VERMELHO, 20, 5, 16, desde=n // 2)
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "ALTA (Crítica)"


def test_menos_de_duas_cenas_gera_erro():
    with pytest.raises(ValueError):
        ao.analisar_alteracao_obras(_serie(1))


# --------------------------------------------------------------- auxiliares --
def test_reflectancia_offset_por_baseline():
    dn = np.array([2000.0])
    assert ao.reflectancia(dn, "05.13")[0] == pytest.approx(0.10)
    assert ao.reflectancia(dn, "03.01")[0] == pytest.approx(0.20)
    assert ao.reflectancia(dn, None)[0] == pytest.approx(0.20)


def test_mascara_scl_e_nuvem_grande():
    scl = np.full((H, W), 5.0)
    scl[0:10, 0:10] = 9  # nuvem detectada pela SCL
    blue = np.full((H, W), 0.05, dtype="float32")
    blue[60:64, 60:64] = 0.25    # telhado claro pequeno -> continua válido
    blue[90:125, 10:60] = 0.25   # nuvem fina grande não detectada pela SCL -> inválido
    v = ao.mascara_valida(scl, blue)
    assert not v[5, 5]
    assert v[61, 61]
    assert not v[100, 30]
    # dilatação cobre a borda da nuvem
    assert not v[12, 5]
    assert v[50, 120]


def test_selecao_espacada():
    assert ao.selecionar_indices_espacados(3) == [0, 1, 2]
    assert ao.selecionar_indices_espacados(9) == [0, 3, 5, 8]
    assert len(ao.selecionar_indices_espacados(5)) == 4


def test_rgb_visual_estiramento_fixo():
    c = _cena_base(0)
    rgb = ao.rgb_visual(c["red"], c["green"], c["blue"])
    assert rgb.shape == (H, W, 3)
    assert 0 <= rgb.min() and rgb.max() <= 1


# ------------------------------------------------------- seleção de cenas --
def _candidata(seed, dia, limpo=1.0, nevoa=0.03):
    c = _cena_base(seed)
    c.update(dia=dia, data=dia, limpo=limpo, nevoa=nevoa)
    if limpo < 1.0:
        n_inval = int(round((1 - limpo) * H))
        c["valido"][:n_inval, :] = False
    return c


def test_selecao_descarta_nuvem_local_e_duplicatas():
    cands = [
        _candidata(0, "2026-08-27"),
        _candidata(1, "2026-08-27", limpo=0.95),   # duplicata menos limpa
        _candidata(2, "2026-09-04", limpo=0.50),   # nublada sobre o bairro
        _candidata(3, "2026-10-19"),
        _candidata(4, "2026-11-13"),
    ]
    sel = ao.selecionar_cenas(cands, max_nuvem_local_pct=10)
    assert [c["dia"] for c in sel] == ["2026-08-27", "2026-10-19", "2026-11-13"]
    assert sel[0]["limpo"] == 1.0


def test_selecao_descarta_nevoa_quando_ha_cenas_suficientes():
    cands = [_candidata(i, f"2026-0{i + 5}-01", nevoa=0.022) for i in range(4)]
    cands.append(_candidata(9, "2026-12-08", nevoa=0.040))  # enevoada
    sel = ao.selecionar_cenas(cands)
    assert "2026-12-08" not in [c["dia"] for c in sel]


def test_selecao_mantem_nevoa_se_sobrariam_poucas_cenas():
    cands = [_candidata(0, "2026-08-27", nevoa=0.02), _candidata(1, "2026-12-08", nevoa=0.05)]
    assert len(ao.selecionar_cenas(cands)) == 2


def test_sombra_de_nuvem_nao_detectada_pela_scl_e_mascarada():
    cands = [_candidata(i, f"2026-0{i + 5}-01") for i in range(4)]
    sombra = cands[3]
    for k in ("red", "green", "blue", "nir"):
        sombra[k][70:100, 70:100] *= 0.3  # 9 ha escurecidos
    sel = ao.selecionar_cenas(cands, max_nuvem_local_pct=30)
    ult = [c for c in sel if c["dia"] == "2026-08-01"][0]
    assert not ult["valido"][85, 85]
    assert not ult["valido"][68, 85]       # borda dilatada
    assert ult["valido"][10, 10]
    assert ult["limpo"] < 1.0
    # a sombra não pode virar "obra"
    r = ao.analisar_alteracao_obras(sel)
    assert r["area_ha"] == 0


def test_preparar_cena_converte_e_mede_nevoa():
    dn = np.zeros((5, H, W), dtype="float32")
    dn[0:4] = 1500.0          # reflectância 0,05 com offset do baseline 05.x
    dn[4] = 4                 # SCL vegetação
    c = ao.preparar_cena(dn, "05.13", "27/08/2026")
    assert c["red"][0, 0] == pytest.approx(0.05)
    assert c["limpo"] == 1.0
    assert c["nevoa"] == pytest.approx(0.05)
    dn[4, :, : W // 2] = 9    # metade nuvem (SCL)
    c = ao.preparar_cena(dn, "05.13", "27/08/2026")
    assert c["limpo"] < 0.5


# ------------------------------------- casos que travam cada proteção ------
def test_nevoa_fumaca_nas_cenas_finais_nao_vira_obra():
    """Névoa/fumaça: soma reflectância no visível e reduz o NIR — derruba o NDVI de tudo."""
    cenas = _serie()
    for c in cenas[2:]:
        for k in ("red", "green", "blue"):
            c[k] = c[k] + 0.04
        c["nir"] = c["nir"] * 0.9
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "BAIXA", r


def test_mudanca_so_na_ultima_cena_nao_conta():
    cenas = _serie()
    _implantar(cenas, SOLO_VERMELHO, 20, 20, 15, desde=3)  # só na 4ª (última) cena
    r = ao.analisar_alteracao_obras(cenas)
    assert r["area_ha"] == 0


def test_parte_dos_telhados_clareando_nao_vira_obra():
    """Um setor de telhados existentes fica bem mais claro (reflexo/pintura): não é obra."""
    cenas = _serie()
    setor = np.zeros((H, W), dtype=bool)
    setor[70:110, 70:110] = True
    alvo = _mascara_telhados() & setor
    for c in cenas[2:]:
        for k in ("red", "green", "blue"):
            c[k] = np.where(alvo, c[k] + 0.10, c[k])
    r = ao.analisar_alteracao_obras(cenas)
    assert r["area_ha"] == 0, r


def test_area_minima():
    cenas = _serie()
    _implantar(cenas, SOLO_VERMELHO, 15, 5, 3, desde=2)    # 900 m²  -> descartada
    _implantar(cenas, SOLO_VERMELHO, 30, 40, 4, desde=2)   # 1600 m² -> mantida
    r = ao.analisar_alteracao_obras(cenas)
    assert r["n_manchas"] == 1
    assert r["area_ha"] == pytest.approx(0.16, abs=0.01)


def test_faixa_fina_de_borda_por_desalinhamento_e_removida():
    """Desalinhamento sub-pixel entre datas gera faixas de 1-2 px ao longo das bordas.
    Uma faixa de 2 px x 60 px (1.200 m², acima da área mínima) não pode virar obra."""
    cenas = _serie()
    _implantar_faixa = lambda c: [c[k].__setitem__((slice(25, 27), slice(2, 62)), v)
                                  for k, v in SOLO_VERMELHO.items()]
    for c in cenas[2:]:
        _implantar_faixa(c)
    r = ao.analisar_alteracao_obras(cenas)
    assert r["area_ha"] == 0, r


# ------------------------------------ falsos positivos da estiagem ---------
CAPIM_MUITO_SECO = dict(red=0.13, green=0.11, blue=0.08, nir=0.24)   # NDVI ~0,30, mais claro
QUEIMADA = dict(red=0.045, green=0.04, blue=0.03, nir=0.065)        # NDVI ~0,18, escuro


def test_capim_seco_na_estiagem_nao_vira_obra():
    cenas = _implantar(_serie(), CAPIM_MUITO_SECO, 15, 5, 25, desde=2)  # 6,25 ha de gramado seco
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "BAIXA", r


def test_queimada_nao_vira_obra():
    cenas = _implantar(_serie(), QUEIMADA, 15, 5, 25, desde=2)
    r = ao.analisar_alteracao_obras(cenas)
    assert r["prioridade"] == "BAIXA", r


# ------------------------------------------------------ novas tentativas ---
def test_com_tentativas_recupera_falha_temporaria():
    chamadas, esperas = [], []

    def instavel():
        chamadas.append(1)
        if len(chamadas) < 3:
            raise RuntimeError('{"error":"Service is unavailable."}')
        return "ok"

    assert ao.com_tentativas(instavel, tentativas=3, espera_inicial=3, dormir=esperas.append) == "ok"
    assert len(chamadas) == 3
    assert esperas == [3, 6]


def test_com_tentativas_repassa_erro_persistente():
    chamadas = []

    def sempre_falha():
        chamadas.append(1)
        raise RuntimeError("fora do ar")

    with pytest.raises(RuntimeError, match="fora do ar"):
        ao.com_tentativas(sempre_falha, tentativas=3, dormir=lambda s: None)
    assert len(chamadas) == 3


def test_com_tentativas_nao_repete_erro_de_programacao():
    """Ex.: pandas 3 + stackstac 0.5.0 -> TypeError; repetir só atrasaria a mensagem."""
    chamadas, esperas = [], []

    def bug():
        chamadas.append(1)
        raise TypeError("to_datetime() got an unexpected keyword argument 'infer_datetime_format'")

    with pytest.raises(TypeError):
        ao.com_tentativas(bug, tentativas=3, dormir=esperas.append)
    assert len(chamadas) == 1 and esperas == []


def test_erro_temporario_classifica():
    assert ao.erro_temporario(RuntimeError("Service is unavailable"))
    assert ao.erro_temporario(ConnectionError("reset"))
    assert ao.erro_temporario(OSError("timeout"))
    assert not ao.erro_temporario(TypeError("x"))
    assert not ao.erro_temporario(AttributeError("x"))


def test_requirements_evita_pandas3_com_stackstac_antigo():
    """O uv do Streamlit Cloud escolhia pandas 3 + stackstac 0.5.0 (quebrado)."""
    from pathlib import Path
    linhas = [l.split("#")[0].strip() for l in
              (Path(__file__).resolve().parents[1] / "requirements.txt").read_text().splitlines()]
    assert "pandas>=2.1,<3" in linhas
    assert "stackstac>=0.5.1" in linhas
