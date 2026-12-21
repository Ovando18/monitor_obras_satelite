"""Testes do detector de alvos por lote (deteccao.py), com cenas sintéticas."""
from datetime import date

import numpy as np
import pytest
from affine import Affine

import deteccao as dt

H = W = 60
TR = Affine(10, 0, 750000, 0, -10, 7740000)   # UTM 21S, perto de Campo Grande
DATAS = ["01/06/2026", "16/06/2026", "01/07/2026", "16/07/2026", "01/08/2026", "16/08/2026", "01/09/2026", "16/09/2026"]


def cenas_base(seed=0, T=8, ruido=0.008):
    """Bairro urbano estável: telhados e solo com textura fixa + ruído pequeno por data."""
    rng = np.random.default_rng(seed)
    red = rng.uniform(0.06, 0.14, (H, W)); green = red * 0.9; blue = red * 0.7
    nir = red * 1.2                      # NDVI ~0,09: área já urbanizada
    out = []
    for t in range(T):
        r = np.random.default_rng(seed * 100 + t)
        f = 1.0 + 0.03 * np.sin(t)          # variação global (sol/atmosfera), a normalização remove
        out.append(dict(red=(red + r.normal(0, ruido, (H, W))) * f, green=(green + r.normal(0, ruido, (H, W))) * f,
                        blue=(blue + r.normal(0, ruido, (H, W))) * f, nir=(nir + r.normal(0, ruido, (H, W))) * f,
                        valido=np.ones((H, W), bool), data=DATAS[t]))
    return out


def telhado(cenas, fatia, desde, ganho=0.25):
    for c in cenas[desde:]:
        for b in ("red", "green", "blue"):
            c[b][fatia] += ganho
        c["nir"][fatia] += ganho * 0.8


def test_estavel_sem_alvos():
    assert dt.detectar_alvos(cenas_base(), TR) == []


def test_telhado_novo_e_quando():
    cenas = cenas_base()
    telhado(cenas, np.s_[20:23, 30:33], desde=4)
    al = dt.detectar_alvos(cenas, TR)
    assert len(al) == 1
    a = al[0]
    assert a["tipo"] == dt.TIPO_TELHADO
    assert a["area_m2"] == 900
    assert (a["data_antes"], a["data_depois"]) == (DATAS[3], DATAS[4])
    assert a["intensidade"] > 0.2
    assert a["recorte"].shape == (8, 2 * dt.JANELA_RECORTE_PX, 2 * dt.JANELA_RECORTE_PX, 3)
    assert a["recorte_mascara"].sum() == 9
    # centro geográfico confere com o pixel (21.5, 31.5)
    from pyproj import Transformer
    x, y = Transformer.from_crs(4326, 31981, always_xy=True).transform(a["lon"], a["lat"])
    col, lin = ~TR @ (x, y)
    assert abs(col - 32) < 0.6 and abs(lin - 22) < 0.6


def test_mudanca_passageira_nao_conta():
    cenas = cenas_base()
    telhado(cenas, np.s_[20:23, 30:33], desde=5)
    for c in cenas[6:]:                       # voltou ao normal: carro, lona, reflexo
        for b in ("red", "green", "blue", "nir"):
            c[b][20:23, 30:33] -= 0.25 if b != "nir" else 0.2
    assert dt.detectar_alvos(cenas, TR) == []


def test_supressao_de_vegetacao():
    cenas = cenas_base()
    for c in cenas:                           # lote vegetado
        c["nir"][10:16, 10:16] = 0.40; c["red"][10:16, 10:16] = 0.05
    for c in cenas[4:]:                       # terraplanagem: solo exposto
        c["nir"][10:16, 10:16] = 0.22; c["red"][10:16, 10:16] = 0.16
        c["green"][10:16, 10:16] = 0.13; c["blue"][10:16, 10:16] = 0.10
    al = dt.detectar_alvos(cenas, TR)
    assert len(al) == 1 and al[0]["tipo"] == dt.TIPO_VEGETACAO and al[0]["area_m2"] >= 3000


def test_nuvem_numa_cena_depois_nao_impede():
    cenas = cenas_base()
    telhado(cenas, np.s_[20:23, 30:33], desde=4)
    cenas[6]["valido"][15:30, 25:40] = False
    for b in ("red", "green", "blue", "nir"):
        cenas[6][b][15:30, 25:40] = 0.6       # nuvem (mascarada)
    al = dt.detectar_alvos(cenas, TR)
    assert len(al) == 1 and al[0]["area_m2"] == 900


def test_borda_de_nuvem_nao_vira_alvo():
    cenas = cenas_base()
    for c in cenas[5:7]:                      # névoa clara junto a uma nuvem mascarada, em 2 cenas
        c["valido"][0:20, 0:20] = False
        for b in ("red", "green", "blue", "nir"):
            c[b][20:24, 5:12] += 0.2
    assert dt.detectar_alvos(cenas, TR) == []
    assert dt.detectar_alvos(cenas, TR) == [] or dt.MARGEM_NUVEM_PX == 0


def test_borda_de_nuvem_detectada_sem_margem(monkeypatch):
    """Controle do teste acima: sem a margem a mesma névoa vira alvo (o teste tem poder)."""
    cenas = cenas_base()
    for c in cenas[5:]:
        c["valido"][0:20, 0:20] = False
        for b in ("red", "green", "blue", "nir"):
            c[b][20:24, 5:12] += 0.2
    assert dt.detectar_alvos(cenas, TR) == []           # com a margem padrão (100 m)
    monkeypatch.setattr(dt, "MARGEM_NUVEM_PX", 0)
    assert len(dt.detectar_alvos(cenas, TR)) == 1


def test_obra_gradual_cresce_pela_vizinhanca():
    cenas = cenas_base()
    telhado(cenas, np.s_[30:32, 30:32], desde=4)               # núcleo forte (4 px)
    for c in cenas[6:]:                                         # vizinhos clareiam pouco, só no fim
        for b in ("red", "green", "blue"):
            c[b][30:32, 32:34] += 0.05
    a = dt.detectar_alvos(cenas, TR)
    assert len(a) == 1 and a[0]["area_m2"] == 800


def test_fraco_longe_do_nucleo_nao_entra():
    cenas = cenas_base()
    telhado(cenas, np.s_[30:32, 30:32], desde=4)
    for c in cenas[6:]:
        for b in ("red", "green", "blue"):
            c[b][30:32, 32:44] += 0.05                          # faixa fraca contínua de 120 m
    a = dt.detectar_alvos(cenas, TR)
    assert len(a) == 1 and a[0]["area_m2"] == 800               # só os 20 m junto ao núcleo


def test_um_pixel_forte_so_nao_basta():
    cenas = cenas_base()
    for c in cenas[6:]:                                         # anel fraco de 3x3...
        for b in ("red", "green", "blue"):
            c[b][29:32, 29:32] += 0.05
    telhado(cenas, np.s_[30:31, 30:31], desde=4)                # ...com 1 só pixel forte
    assert dt.detectar_alvos(cenas, TR) == []
    telhado(cenas, np.s_[30:31, 31:32], desde=4, ganho=0.2)     # 2 pixels fortes: vira alvo
    assert len(dt.detectar_alvos(cenas, TR)) == 1


def test_mancha_gigante_descartada(monkeypatch):
    cenas = cenas_base()
    telhado(cenas, np.s_[5:55, 5:55], desde=4, ganho=0.3)
    monkeypatch.setattr(dt, "AREA_MAX_M2", 10000.0)
    assert dt.detectar_alvos(cenas, TR) == []


def test_poucas_cenas():
    assert dt.detectar_alvos(cenas_base(T=3), TR) == []


def test_forca_e_ordem():
    cenas = cenas_base()
    telhado(cenas, np.s_[10:14, 10:14], desde=3, ganho=0.3)    # 1600 m²
    telhado(cenas, np.s_[40:42, 40:42], desde=5, ganho=0.12)   # 400 m²
    al = dt.detectar_alvos(cenas, TR)
    assert [a["area_m2"] for a in al] == [1600, 400]
    assert al[0]["forca"] == "Forte" and al[0]["score"] > al[1]["score"]
    assert dt.forca(0.1, 300) == "Fraco" and dt.forca(0.55, 300) == "Moderado" and dt.forca(0.1, 1000) == "Forte"


def test_deduplicar_e_distancia():
    a = dict(lat=-20.45, lon=-54.65, score=2.0)
    b = dict(lat=-20.45 + 10 / 111320, lon=-54.65, score=1.0)
    c = dict(lat=-20.46, lon=-54.65, score=0.5)
    assert dt.deduplicar([b, a, c]) == [a, c]
    assert abs(dt._dist_m(a, b) - 10) < 0.1


def test_depois_do_inicio():
    assert dt.depois_do_inicio(dict(data_depois="23/08/2026"), "2026-08-22")
    assert not dt.depois_do_inicio(dict(data_depois="15/08/2026"), "2026-08-22")


def test_grade_cobre_a_cidade():
    g = dt.grade()
    lon0, lat0, lon1, lat1 = dt.BBOX_CIDADE
    assert min(c[0] for c in g) < lon0 and max(c[2] for c in g) > lon1
    assert min(c[1] for c in g) < lat0 and max(c[3] for c in g) > lat1
    assert 20 <= len(g) <= 40


def test_bbox_raio():
    lon0, lat0, lon1, lat1 = dt.bbox_raio(-20.45, -54.65, 1000)
    assert abs((lat1 - lat0) * 111320 - 2000) < 1
    assert abs((lon1 - lon0) * 111320 * np.cos(np.radians(-20.45)) - 2000) < 1


def _cand(dia, limpo=1.0, nevoa=0.04):
    z = np.zeros((4, 4))
    return dict(red=z + .1, green=z + .1, blue=z + .1, nir=z + .2, valido=np.ones((4, 4), bool) if limpo else np.zeros((4, 4), bool),
                limpo=limpo, nevoa=nevoa, data=dia.strftime("%d/%m/%Y"), dia=dia)


def test_escolher_cenas_prioriza_periodo_e_garante_antes():
    ini = date(2026, 8, 22)
    fora = [_cand(date(2026, 6, d)) for d in (1, 10, 20)] + [_cand(date(2026, 8, 1))]
    dentro = [_cand(date(2026, m, d)) for m, d in ((8, 30), (9, 10), (9, 25), (10, 5), (10, 20), (11, 3), (11, 20), (12, 5))]
    sel = dt.escolher_cenas(fora + dentro, ini, n=8)
    dias = [c["dia"] for c in sel]
    assert len(sel) == 8 and dias == sorted(dias)
    assert sum(d < ini for d in dias) == 2 and dias[1] == date(2026, 8, 1)     # as 2 mais recentes antes
    nublada = _cand(date(2026, 9, 1), limpo=0.2)
    assert all(c is not nublada for c in dt.escolher_cenas(fora + dentro + [nublada], ini))
    fumaca = _cand(date(2026, 9, 2), nevoa=0.04 + dt.MARGEM_NEVOA + 0.01)
    assert all(c is not fumaca for c in dt.escolher_cenas(fora + dentro + [fumaca], ini))


def test_figura_alvo():
    cenas = cenas_base()
    telhado(cenas, np.s_[20:23, 30:33], desde=4)
    fig = dt.figura_alvo(dt.detectar_alvos(cenas, TR)[0])
    assert len(fig.axes) == 8 + 2


# ------------------------------------------------------------- página de alvos --
def test_pagina_compactar_e_tabela():
    import pagina_alvos as pa
    cenas = cenas_base()
    telhado(cenas, np.s_[20:23, 30:33], desde=4)
    a = dt.detectar_alvos(cenas, TR, origem="Teste")[0]
    c = pa._compactar(a, True)
    assert c["recorte"].dtype == np.uint8 and c["recorte"].shape == a["recorte"].shape
    s = pa._compactar(a, False)
    assert "recorte" not in s and "recorte_mascara" not in s and s["area_m2"] == 900
    c["id"] = 7
    df = pa.tabela([c])
    assert df.loc[0, "Nº"] == 7 and df.loc[0, "Área (m²)"] == 900 and df.loc[0, "Área de busca"] == "Teste"
    assert df.loc[0, "Google Maps"].startswith(f"https://www.google.com/maps/@{c['lat']:.6f},{c['lon']:.6f}")
    assert len(pa.figura(c)) > 1000           # PNG


def test_pagina_localizar_coordenada():
    import pagina_alvos as pa
    assert pa.localizar("-20.44603, -54.65282")[:2] == (-20.44603, -54.65282)


def test_pagina_areas_da_busca():
    import pagina_alvos as pa
    cat = {"Centro": (-20.4637, -54.6163)}
    a = pa.areas_da_busca(pa.MODO_BAIRROS, ["Centro"], 1.5, None, cat)
    assert a[0][0] == "Centro" and abs((a[0][1][3] - a[0][1][1]) * 111320 - 3000) < 2
    assert len(pa.areas_da_busca(pa.MODO_CIDADE, [], 1, None, cat)) == len(dt.grade())


# ------------------------------------------------------------- teste sazonal --
def _alvo_telhado(ganho=0.25):
    cenas = cenas_base()
    telhado(cenas, np.s_[20:23, 30:33], desde=4, ganho=ganho)
    return dt.detectar_alvos(cenas, TR)


def test_sazonal_quando_ano_anterior_mudou_igual():
    al = _alvo_telhado()
    ant = cenas_base(seed=5)
    telhado(ant, np.s_[20:23, 30:33], desde=4, ganho=0.25)     # mesmo clareamento no ano anterior
    dt.marcar_sazonais(al, ant, TR)
    assert al[0]["sazonal"] is True and al[0]["variacao_ano_anterior"] > 0.2


def test_nao_sazonal_quando_ano_anterior_estavel():
    al = _alvo_telhado()
    dt.marcar_sazonais(al, cenas_base(seed=5), TR)
    assert al[0]["sazonal"] is False and abs(al[0]["variacao_ano_anterior"]) < 0.02


def test_obra_ao_lado_de_telhado_sazonal_continua_obra():
    al = _alvo_telhado(ganho=0.30)
    ant = cenas_base(seed=5)
    telhado(ant, np.s_[20:23, 30:31], desde=4, ganho=0.08)     # 1/3 do lote clareava um pouco todo ano
    dt.marcar_sazonais(al, ant, TR)
    assert al[0]["sazonal"] is False


def test_sazonal_limite_do_excesso():
    al = _alvo_telhado(ganho=0.25)
    ant = cenas_base(seed=5)
    telhado(ant, np.s_[20:23, 30:33], desde=4, ganho=0.21)           # excesso 0,04
    dt.marcar_sazonais(al, ant, TR)
    assert al[0]["sazonal"] is True                            # excesso < 0,06: sazonal
    ant = cenas_base(seed=5)
    telhado(ant, np.s_[20:23, 30:33], desde=4, ganho=0.15)           # excesso 0,10
    dt.marcar_sazonais(al, ant, TR)
    assert al[0]["sazonal"] is False


def test_sazonal_sem_cenas_do_ano_anterior():
    al = _alvo_telhado()
    dt.marcar_sazonais(al, cenas_base(T=3), TR)
    assert al[0]["sazonal"] is None and al[0]["variacao_ano_anterior"] is None


def test_um_ano_antes():
    assert dt.um_ano_antes("2026-08-22") == "2025-08-22"
    assert dt.um_ano_antes("2028-02-29") == "2027-03-01"


def test_ndvi_degenerado_nao_explode_intensidade(monkeypatch):
    """red + nir = 0 num pixel (NDVI infinito) não pode virar intensidade/score absurdos."""
    monkeypatch.setattr(dt.ao, "_normalizar_radiometria", lambda alvo, ref, valido: alvo)
    assert dt._ndvi(np.array([-0.1]), np.array([0.1]))[0] == 1.0      # +inf limitado a 1
    cenas = cenas_base()
    for c in cenas:                                            # lote vegetado...
        c["nir"][10:16, 10:16] = 0.40; c["red"][10:16, 10:16] = 0.05
    for c in cenas[4:]:                                        # ...vira solo exposto
        c["nir"][10:16, 10:16] = 0.22; c["red"][10:16, 10:16] = 0.16
        c["green"][10:16, 10:16] = 0.13; c["blue"][10:16, 10:16] = 0.10
    cenas[6]["red"][12, 12] = -0.1; cenas[6]["nir"][12, 12] = 0.1   # red + nir = 0
    al = dt.detectar_alvos(cenas, TR)
    assert len(al) == 1 and al[0]["intensidade"] <= 2.0
    assert all(-1 <= v <= 1 for v in al[0]["serie_ndvi"] if np.isfinite(v))
