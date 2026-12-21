"""Testes da consulta ao cadastro municipal (SISGRAN), com respostas reais gravadas."""
import json
import os
from pathlib import Path

import numpy as np
import pytest

import cadastro as cd

FIX = json.loads((Path(__file__).parent / "fixtures" / "sisgran_poxoreu.json").read_text(encoding="utf-8"))


def gravado(lat, lon):
    return FIX["respostas"][f"{lat},{lon}"]


def test_parametros_imitam_um_clique_no_portal():
    p = cd.parametros_ponto(-20.4467, -54.6521)
    assert p["BBOX"].startswith("-20.4474")                 # WMS 1.3.0 + EPSG:4326: latitude primeiro
    assert p["FEATURE_COUNT"] == "8" and p["WIDTH"] == p["HEIGHT"] == "256"
    assert (p["I"], p["J"]) == ("128", "128") and p["QUERY_LAYERS"] == cd.CAMADA


def test_alvo_real_da_rua_beirute():
    pontos = [tuple(p) for p in FIX["pontos"]]
    lotes = cd.lotes_do_alvo(pontos, FIX["area_m2"], consultar=gravado)
    assert sum(l["area_mudanca_m2"] for l in lotes) == pytest.approx(900, abs=5)
    l9 = next(l for l in lotes if l["codlote"] == "04160102013")
    assert l9["endereco"] == "Rua Beirute, 36, Santo Amaro"
    assert (l9["quadra"], l9["lote"], l9["uso"], l9["area_edificada_m2"]) == ("34", "9", "TERRITORIAL", 0.0)
    av = cd.avaliar(dict(tipo=FIX["tipo"]), lotes)
    assert av["indicio"] == cd.INDICIO_SEM_EDIFICACAO
    assert av["data_cadastro"] == "2025-01-27" and "04160102013" in av["inscricoes"]


def _lote(cod, edif, area, ref="2025-01-27"):
    return dict(codlote=cod, area_edificada_m2=edif, area_mudanca_m2=area, endereco=f"Rua X, {cod}",
                data_referencia=ref)


@pytest.mark.parametrize("edif,area,tel,esperado", [
    (0.0, 300, True, cd.INDICIO_SEM_EDIFICACAO),
    (None, 300, True, cd.INDICIO_SEM_EDIFICACAO),
    (74.0, 200, True, cd.INDICIO_MAIOR),            # 200 > 74 + 100
    (120.0, 200, True, cd.INDICIO_COMPATIVEL),      # dentro da margem de 1 pixel
    (74.0, 500, False, cd.INDICIO_COMPATIVEL),      # vegetação/solo: não compara com área edificada
])
def test_indicio_do_lote(edif, area, tel, esperado):
    assert cd.indicio_do_lote(_lote("1", edif, area), tel) == esperado


def test_fora_de_lote_e_pixel_de_borda():
    assert cd.indicio_do_lote(dict(codlote=None, area_mudanca_m2=300), True) == cd.INDICIO_SEM_LOTE
    # lote vazio com só 1 ponto (pixel misto de borda) não define o indício do alvo
    av = cd.avaliar(dict(tipo="Nova cobertura / edificação"), [_lote("A", 350.0, 400), _lote("B", 0.0, 100)])
    assert av["indicio"] == cd.INDICIO_COMPATIVEL
    av = cd.avaliar(dict(tipo="Nova cobertura / edificação"), [_lote("A", 350.0, 400), _lote("B", 0.0, 200)])
    assert av["indicio"] == cd.INDICIO_SEM_EDIFICACAO


def test_lote_do_ponto_prefere_o_que_contem_o_ponto():
    quad = lambda x0, cod: dict(id=cod, properties=dict(codlote=cod), geometry=dict(
        type="Polygon", coordinates=[[[x0, -20.0], [x0 + 0.001, -20.0], [x0 + 0.001, -20.001], [x0, -20.001], [x0, -20.0]]]))
    fs = [quad(-54.002, "vizinho"), quad(-54.001, "certo")]
    assert cd.lote_do_ponto(fs, -20.0005, -54.0005)["id"] == "certo"
    assert cd.lote_do_ponto(fs, -21.0, -55.0)["id"] == "vizinho"     # nenhum contém: o 1º
    assert cd.lote_do_ponto([], -20, -54) is None


def test_pontos_do_alvo():
    import deteccao as dt
    from test_deteccao import TR, cenas_base, telhado
    cenas = cenas_base()
    telhado(cenas, np.s_[20:25, 30:35], desde=4)              # 25 pixels
    a = dt.detectar_alvos(cenas, TR)[0]
    pts = cd.pontos_do_alvo(a)
    assert len(pts) == cd.MAX_PONTOS and len(set(pts)) == cd.MAX_PONTOS
    assert max(dt._dist_m(dict(lat=la, lon=lo), a) for la, lo in pts) < 40   # dentro do alvo de 50 x 50 m
    assert cd.pontos_do_alvo(dict(lat=-20.1, lon=-54.2)) == [(-20.1, -54.2)]   # sem máscara: centroide


def test_intervalo_entre_consultas(monkeypatch):
    esperas = []

    class Resp:
        def raise_for_status(self): pass
        def json(self): return {"features": []}

    class Sessao:
        def get(self, url, params, timeout, headers):
            assert url == cd.URL_WMS and "User-Agent" in headers
            return Resp()

    monkeypatch.setattr(cd, "_ultima", [0.0])
    cd.consultar_ponto(-20.4, -54.6, sessao=Sessao(), dormir=esperas.append)
    cd.consultar_ponto(-20.4, -54.6, sessao=Sessao(), dormir=esperas.append)
    assert len(esperas) == 1 and 0 < esperas[0] <= cd.INTERVALO_S


def test_endereco_e_zeros():
    p = dict(tipoloc="RUA", ruaimo="BEIRUTE", nrporta="36", complement=None, nomebairro="SANTO AMARO")
    assert cd.formatar_endereco(p) == "Rua Beirute, 36, Santo Amaro"
    assert cd._sem_zeros("00034") == "34" and cd._sem_zeros("000") == "000"


@pytest.mark.skipif(os.environ.get("SISGRAN_REDE") != "1", reason="consulta real ao SISGRAN (SISGRAN_REDE=1)")
def test_rede_sisgran():
    la, lo = FIX["pontos"][0]
    f = cd.lote_do_ponto(cd.consultar_ponto(la, lo), la, lo)
    assert f is not None and f["properties"]["codlote"] == cd.lote_do_ponto(gravado(la, lo), la, lo)["properties"]["codlote"]
