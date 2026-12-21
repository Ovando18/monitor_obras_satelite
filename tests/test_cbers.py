"""
Testes da Fase 1 do CBERS-4A: busca por contorno, agrupamento, leitura de recortes, cache e
novas tentativas. Rodam sem rede, com recortes reais gravados em tests/fixtures/cbers
(Vila Nasser, 15/01/2026, órbita 213/139). O teste com rede só roda com CBERS_REDE=1.
"""
import copy
import json
import os
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.errors import RasterioIOError
from rasterio.transform import from_origin
from rasterio.warp import transform as transformar_pontos

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cbers  # noqa: E402

FIX = Path(__file__).resolve().parent / "fixtures" / "cbers"
ITEMS = json.loads((FIX / "items.json").read_text())
AREA = json.loads((FIX / "area.json").read_text())
LAT, LON = AREA["lat"], AREA["lon"]
# bbox interno ao recorte gravado (~300 m), para não depender da borda do arquivo
BBOX = (LON - 0.0014, LAT - 0.0014, LON + 0.0014, LAT + 0.0014)
FUS = str(FIX / "fusionado_20260115.tif")
RED = str(FIX / "l4_red_20260115.tif")
NIR = str(FIX / "l4_nir_20260115.tif")


def _sem_espera(_):
    pass


class _Busca:
    def __init__(self, items):
        self._items = items

    def items(self):
        return iter(copy.deepcopy(self._items))


class CatalogoFalso:
    """Imita pystac_client.Client.search(...).items() com itens gravados."""

    def __init__(self, items, falhas=0):
        self.lista, self.falhas, self.chamadas = items, falhas, []

    def search(self, **kw):
        self.chamadas.append(kw)
        if len(self.chamadas) <= self.falhas:
            raise RuntimeError('{"error":"Service is unavailable."}')
        return _Busca(self.lista)


def _item_deslocado(dlon):
    """Cópia do fusionado de 2026 com o contorno deslocado em longitude (só toca a área)."""
    it = copy.deepcopy([i for i in ITEMS if i["id"].startswith("CBERS4A_WPM_PCA_RGB321_20260115")][0])
    it["id"] = "CBERS4A_WPM_PCA_RGB321_20260210_214_138"
    it["geometry"]["coordinates"] = [[[x + dlon, y] for x, y in anel] for anel in it["geometry"]["coordinates"]]
    return it


# ------------------------------------------------------------------- busca --
def test_path_row_data_do_id_e_das_propriedades():
    fus = [i for i in ITEMS if i["collection"] == cbers.COLECAO_FUSIONADA][0]
    l4 = [i for i in ITEMS if i["collection"] == cbers.COLECAO_L4][0]
    assert "path" not in fus["properties"]          # o fusionado não traz path/row
    for it in (fus, l4):
        data, path, row = cbers.path_row_data(it)
        assert isinstance(data, date) and len(path) == 3 and len(row) == 3
    assert cbers.path_row_data(fus)[1:] == cbers.path_row_data(
        [i for i in ITEMS if i["id"] == fus["id"].replace("CBERS4A_WPM_PCA_RGB321", "CBERS_4A_WPM") + "_L4"][0])[1:]


def test_agrupa_fusionado_e_l4_da_mesma_aquisicao_em_ordem():
    aqs = cbers.agrupar_aquisicoes(ITEMS, cbers.bbox_com_margem(BBOX))
    assert [a.data for a in aqs] == [date(2025, 6, 7), date(2026, 1, 15)]
    for a in aqs:
        assert a.fusionado and a.fusionado.endswith(".tif")
        assert sorted(a.l4) == ["blue", "green", "nir", "pan", "red"]
        assert len(a.ids) == 2
    assert (aqs[0].path, aqs[1].path) == ("214", "213")


def test_cena_que_so_toca_a_area_e_descartada():
    """Como a órbita 214/138: o contorno toca o bairro mas não o contém."""
    area = cbers.bbox_com_margem(BBOX)
    base = [i for i in ITEMS if i["id"].startswith("CBERS4A_WPM_PCA_RGB321_20260115")][0]
    xmin_cena = min(x for x, _ in base["geometry"]["coordinates"][0])
    # desloca a cena até a borda oeste dela cair no meio da área
    toca = _item_deslocado((area[0] + area[2]) / 2 - xmin_cena)
    assert not cbers.cobre(toca, area)
    assert cbers.cobre(base, area)
    datas = [a.data for a in cbers.agrupar_aquisicoes(ITEMS + [toca], area)]
    assert date(2026, 2, 10) not in datas


def test_buscar_aquisicoes_usa_margem_periodo_e_repete_falha_temporaria():
    cat = CatalogoFalso(ITEMS, falhas=1)
    aqs = cbers.buscar_aquisicoes(BBOX, "2025-01-01", "2026-12-21", catalogo=cat, dormir=_sem_espera)
    assert len(cat.chamadas) == 2                   # 1 falha temporária + 1 sucesso
    kw = cat.chamadas[-1]
    assert kw["datetime"] == "2025-01-01/2026-12-21"
    assert set(kw["collections"]) == {cbers.COLECAO_FUSIONADA, cbers.COLECAO_L4}
    b = kw["bbox"]
    assert b[0] < BBOX[0] and b[1] < BBOX[1] and b[2] > BBOX[2] and b[3] > BBOX[3]
    # margem de 100 m: ~0,0009° em latitude
    assert abs((BBOX[1] - b[1]) - 100 / 111_320) < 1e-9
    assert len(aqs) == 2


def test_bbox_com_margem_em_metros():
    b = cbers.bbox_com_margem((-54.0, -20.0, -54.0, -20.0), 1000)
    assert abs((b[3] - b[1]) * 111_320 - 2000) < 1
    assert abs((b[2] - b[0]) * 111_320 * np.cos(np.radians(-20)) - 2000) < 1


# ------------------------------------------------------------------- grade --
def test_grade_alinhada_a_resolucao():
    for res in (2.0, 8.0, 10.0):
        t, w, h = cbers.grade_saida(BBOX, res)
        assert t.c % res == 0 and t.f % res == 0
        assert w > 0 and h > 0
    # bboxes diferentes caem na mesma grade (mesmos pixels entre datas)
    t1, _, _ = cbers.grade_saida(BBOX, 2.0)
    t2, _, _ = cbers.grade_saida((BBOX[0] + 0.00003, BBOX[1], BBOX[2], BBOX[3]), 2.0)
    assert (t2.c - t1.c) % 2.0 == 0


# ----------------------------------------------------------------- leitura --
def test_ler_fusionado_gravado():
    r = cbers.ler_recorte(FUS, BBOX, 2.0)
    t, w, h = cbers.grade_saida(BBOX, 2.0)
    assert r.dados.shape == (3, h, w) and r.dados.dtype == np.float32
    assert r.epsg == 31981 and r.transform == t
    assert r.fracao_sem_dado == 0.0
    assert 1 <= np.nanmin(r.dados) and np.nanmax(r.dados) <= 255
    # a reprojeção preserva o conteúdo: média próxima da do recorte nativo
    with rasterio.open(FUS) as src:
        assert abs(np.nanmean(r.dados) - src.read().mean()) < 8


def test_ler_l4_empilha_bandas_e_usa_resolucao_mais_fina():
    aq = cbers.Aquisicao(date(2026, 1, 15), "213", "139", None, l4={"red": RED, "nir": NIR})
    r = cbers.ler_l4(aq, BBOX)
    assert r.resolucao == 8.0 and r.dados.shape[0] == 2
    red, nir = r.dados
    assert np.all((red >= 1) & (red <= 1023)) and np.all((nir >= 1) & (nir <= 1023))
    ndvi = (nir - red) / (nir + red)
    assert -1 <= ndvi.min() and ndvi.max() <= 1 and np.isfinite(ndvi).all()
    with pytest.raises(LookupError):
        cbers.ler_l4(aq, BBOX, bandas=("pan",))
    # com o PAN (2 m) na lista, a grade de saída é a de 2 m (aqui o "PAN" é o vermelho gravado)
    aq_pan = cbers.Aquisicao(date(2026, 1, 15), "213", "139", None, l4={"pan": RED, "red": RED})
    r2 = cbers.ler_l4(aq_pan, BBOX, bandas=("pan", "red"))
    assert r2.resolucao == 2.0 and abs(r2.dados.shape[1] - 4 * r.dados.shape[1]) <= 4
    with pytest.raises(LookupError):
        cbers.ler_fusionado(aq, BBOX)


def test_l4_e_fusionado_alinhados():
    """Vermelho do L4 (8 m) e do fusionado (2 m reamostrado a 8 m) devem coincidir no espaço."""
    fus = cbers.ler_recorte(FUS, BBOX, 8.0).dados[0]
    red = cbers.ler_recorte(RED, BBOX, 8.0).dados[0]
    assert fus.shape == red.shape
    corr = np.corrcoef(fus.ravel(), red.ravel())[0, 1]
    assert corr > 0.6
    # deslocar 2 pixels (16 m) piora a correlação: o alinhamento é real
    corr_desl = np.corrcoef(fus[:, 2:].ravel(), red[:, :-2].ravel())[0, 1]
    assert corr_desl < corr


def test_georreferenciamento_coloca_alvo_no_pixel_certo(tmp_path):
    """Quadrado claro em UTM WGS84 (EPSG:32721) deve aparecer no lugar certo em SIRGAS 2000."""
    x, y = transformar_pontos("EPSG:4326", "EPSG:32721", [LON], [LAT])
    x0, y0 = x[0] - 200, y[0] + 200
    arr = np.full((1, 200, 200), 50, dtype=np.uint8)
    arr[0, 95:105, 95:105] = 250                    # 20×20 m centrado em (LON, LAT)
    caminho = tmp_path / "alvo.tif"
    with rasterio.open(caminho, "w", driver="GTiff", width=200, height=200, count=1, dtype="uint8",
                       crs="EPSG:32721", transform=from_origin(x0, y0, 2.0, 2.0), nodata=0) as dst:
        dst.write(arr)
    r = cbers.ler_recorte(str(caminho), BBOX, 2.0)
    lin, col = np.unravel_index(np.nanargmax(r.dados[0]), r.dados[0].shape)
    xs, ys = transformar_pontos("EPSG:4326", "EPSG:31981", [LON], [LAT])
    col_esperada = (xs[0] - r.transform.c) / 2.0
    lin_esperada = (r.transform.f - ys[0]) / 2.0
    assert abs(col - col_esperada) <= 6 and abs(lin - lin_esperada) <= 6   # ≤ 12 m


def test_fora_da_cena_vira_nan_e_conta_como_sem_dado():
    # metade oeste do bbox fica fora do recorte gravado
    with rasterio.open(FUS) as src:
        from rasterio.warp import transform_bounds
        oeste = transform_bounds(src.crs, "EPSG:4326", *src.bounds)[0]
    bbox = (oeste - 0.002, BBOX[1], oeste + 0.002, BBOX[3])
    r = cbers.ler_recorte(FUS, bbox, 2.0)
    assert 0.35 < r.fracao_sem_dado < 0.65
    assert np.isnan(r.dados[:, :, 0]).all() and not np.isnan(r.dados[:, :, -1]).any()


def test_cache_em_disco_evita_nova_leitura(tmp_path, monkeypatch):
    r1 = cbers.ler_recorte(FUS, BBOX, 2.0, cache_dir=tmp_path)
    assert len(list(tmp_path.glob("*.npz"))) == 1

    def proibido(*a, **k):
        raise AssertionError("não devia abrir o arquivo de novo")

    monkeypatch.setattr(cbers.rasterio, "open", proibido)
    r2 = cbers.ler_recorte(FUS, BBOX, 2.0, cache_dir=tmp_path)
    np.testing.assert_array_equal(r1.dados, r2.dados)
    assert r2.transform == r1.transform and r2.fracao_sem_dado == r1.fracao_sem_dado
    # outra resolução é outra entrada de cache
    monkeypatch.undo()
    cbers.ler_recorte(FUS, BBOX, 8.0, cache_dir=tmp_path)
    assert len(list(tmp_path.glob("*.npz"))) == 2


def test_cache_aguenta_leituras_simultaneas_do_mesmo_recorte(tmp_path):
    """Várias threads lendo o mesmo recorte sem cache: todas terminam e sobra um arquivo só."""
    import concurrent.futures as cf
    import threading
    barreira = threading.Barrier(6)
    original = np.savez_compressed

    def gravar_junto(*a, **k):          # força as gravações a acontecerem ao mesmo tempo
        barreira.wait(timeout=10)
        return original(*a, **k)

    cbers.np.savez_compressed = gravar_junto
    try:
        with cf.ThreadPoolExecutor(6) as ex:
            rs = list(ex.map(lambda _: cbers.ler_recorte(FUS, BBOX, 2.0, cache_dir=tmp_path), range(6)))
    finally:
        cbers.np.savez_compressed = original
    assert all(np.array_equal(rs[0].dados, r.dados, equal_nan=True) for r in rs)
    assert len(list(tmp_path.iterdir())) == 1


def test_leitura_repete_falha_de_rede_temporaria(monkeypatch):
    original, chamadas, esperas = rasterio.open, [], []

    def instavel(*a, **k):
        chamadas.append(1)
        if len(chamadas) == 1:
            raise RasterioIOError("HTTP response code: 503")
        return original(*a, **k)

    monkeypatch.setattr(cbers.rasterio, "open", instavel)
    r = cbers.ler_recorte(FUS, BBOX, 2.0, dormir=esperas.append)
    assert len(chamadas) == 2 and esperas == [3.0] and r.fracao_sem_dado == 0.0


def test_leitura_nao_repete_erro_de_programacao(monkeypatch):
    chamadas = []

    def bug(*a, **k):
        chamadas.append(1)
        raise TypeError("argumento inesperado")

    monkeypatch.setattr(cbers.rasterio, "open", bug)
    with pytest.raises(TypeError):
        cbers.ler_recorte(FUS, BBOX, 2.0, dormir=_sem_espera)
    assert len(chamadas) == 1


def test_rgb_visual():
    img = cbers.rgb_visual(cbers.ler_recorte(FUS, BBOX, 2.0))
    assert img.ndim == 3 and img.shape[-1] == 3 and 0 <= img.min() and img.max() <= 1
    vazio = cbers.Recorte(np.full((3, 4, 4), np.nan, np.float32), None, 31981, 2.0, 1.0, "")
    assert cbers.rgb_visual(vazio).max() == 0


# ------------------------------------------------------- com rede (opcional) --
@pytest.mark.skipif(os.environ.get("CBERS_REDE") != "1", reason="defina CBERS_REDE=1 para testar contra o INPE")
def test_rede_inpe_confere_com_recorte_gravado():
    aqs = cbers.buscar_aquisicoes(BBOX, "2026-01-01", "2026-01-31")
    aq = [a for a in aqs if a.data == date(2026, 1, 15)][0]
    remoto = cbers.ler_fusionado(aq, BBOX).dados
    local = cbers.ler_recorte(FUS, BBOX, 2.0).dados
    assert remoto.shape == local.shape
    np.testing.assert_allclose(remoto, local, atol=1.0)
