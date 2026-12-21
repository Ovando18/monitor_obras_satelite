"""
Página "Alvos por lote": varre uma área (bairros com raio, endereço/coordenada ou a cidade
inteira em grade) e lista cada lote com indício de obra, com a variação entre as imagens.
"""
from __future__ import annotations

import io
import os
import tempfile
from concurrent import futures
from datetime import date, datetime, timedelta
from pathlib import Path

import folium
import numpy as np
import pandas as pd
import streamlit as st
from streamlit_folium import st_folium

import analise_obras as ao
import cadastro as cd
import deteccao as dt

MODO_BAIRROS = "Bairros (com raio)"
MODO_ENDERECO = "Endereço ou coordenada"
MODO_CIDADE = "Cidade inteira (grade de 5 km)"
ORDEM_FORCA = {"Forte": 0, "Moderado": 1, "Fraco": 2}
COR_FORCA = {"Forte": "#C0392B", "Moderado": "#E67E22", "Fraco": "#F1C40F"}
MAX_ALVOS_DETALHE_POR_AREA = 150   # recortes guardados por área (memória do Streamlit Cloud)
MAX_PONTOS_MAPA = 1500
POR_PAGINA = 10
ESRI_URL = "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"
ESRI_ATRIB = "Tiles © Esri — Source: Esri, Maxar, Earthstar Geographics, and the GIS User Community"
CACHE_CBERS = Path(os.path.join(tempfile.gettempdir(), "monitor_obras_cbers"))


# ------------------------------------------------------------------------ dados --
def _compactar(alvo: dict, guardar_recorte: bool) -> dict:
    """Recorte em uint8 (contraste fixo entre datas) para caber na memória; sem recorte além do limite."""
    a = dict(alvo)
    if guardar_recorte:
        a = dt.compactar_recorte(a)
    else:
        for k in ("recorte", "recorte_valido", "recorte_mascara"):
            a.pop(k, None)
    return a


@st.cache_data(ttl=6 * 3600, show_spinner=False, max_entries=64)
def alvos_da_area(bbox: tuple, data_inicio: str, data_fim: str, rotulo: str) -> dict:
    """Baixa a série da área, detecta e devolve os alvos dentro do período (cache de 6 h)."""
    alvos, datas, datas_ant = ao.com_tentativas(lambda: dt.analisar_area(list(bbox), data_inicio, data_fim, rotulo))
    if len(datas) < dt.MIN_CENAS:
        return dict(alvos=[], datas=datas, datas_ant=datas_ant,
                    aviso=f"{rotulo}: só {len(datas)} imagens sem nuvem; são necessárias {dt.MIN_CENAS}.")
    # sazonais primeiro descartam o recorte: a memória fica para os alvos que interessam
    reais = [a for a in alvos if not a["sazonal"]]
    sazonais = [a for a in alvos if a["sazonal"]]
    alvos = [_compactar(a, i < MAX_ALVOS_DETALHE_POR_AREA) for i, a in enumerate(reais)] + \
            [_compactar(a, False) for a in sazonais]
    aviso = None if datas_ant or not alvos else \
        f"{rotulo}: sem imagens da mesma época do ano anterior; o teste sazonal não foi feito."
    return dict(alvos=alvos, datas=datas, datas_ant=datas_ant, aviso=aviso)


def areas_da_busca(modo: str, bairros: list[str], raio_km: float, ponto, catalogo_bairros: dict) -> list[tuple]:
    if modo == MODO_BAIRROS:
        return [(b, tuple(round(v, 6) for v in dt.bbox_raio(*catalogo_bairros[b], raio_km * 1000))) for b in bairros]
    if modo == MODO_ENDERECO:
        return [(ponto[2], tuple(round(v, 6) for v in dt.bbox_raio(ponto[0], ponto[1], raio_km * 1000)))]
    return [(f"Célula {i + 1}", tuple(c)) for i, c in enumerate(dt.grade())]


def localizar(texto: str):
    """'lat, lon' ou endereço (Nominatim, restrito a Campo Grande/MS). Devolve (lat, lon, rótulo)."""
    partes = [p.strip() for p in texto.replace(";", ",").split(",")]
    if len(partes) == 2:
        try:
            lat, lon = float(partes[0]), float(partes[1])
            if -90 <= lat <= 90 and -180 <= lon <= 180:
                return lat, lon, f"{lat:.5f}, {lon:.5f}"
        except ValueError:
            pass
    from geopy.geocoders import Nominatim
    geo = Nominatim(user_agent="monitor_obras_campo_grande_ms")
    loc = geo.geocode(f"{texto}, Campo Grande, MS, Brasil", language="pt-BR", timeout=10)
    if loc is None:
        return None
    return loc.latitude, loc.longitude, loc.address.split(",")[0]


def executar(areas: list[tuple], data_inicio: str, data_fim: str, processos: int = 2) -> dict:
    barra = st.progress(0.0, text="Baixando imagens Sentinel-2...")
    todos, avisos, erros, datas = [], [], [], {}
    feitos = 0
    with futures.ThreadPoolExecutor(max_workers=processos) as ex:   # ~0,35 GB por célula de 5 km em processamento
        tarefas = {ex.submit(alvos_da_area, bbox, data_inicio, data_fim, rot): rot for rot, bbox in areas}
        for f in futures.as_completed(tarefas):
            rot = tarefas[f]
            feitos += 1
            barra.progress(feitos / len(areas), text=f"Analisado: {rot} ({feitos}/{len(areas)})")
            try:
                r = f.result()
            except Exception as e:  # noqa: BLE001 — uma área com falha não derruba as outras
                erros.append(f"{rot}: {type(e).__name__}: {e}")
                continue
            if r["aviso"]:
                avisos.append(r["aviso"])
            datas[rot] = r["datas"]
            todos.extend(r["alvos"])
    barra.empty()
    todos = dt.deduplicar(todos)
    todos.sort(key=lambda a: (ORDEM_FORCA[a["forca"]], -a["score"]))
    for i, a in enumerate(todos, start=1):
        a["id"] = i
    return dict(alvos=todos, avisos=avisos, erros=erros, datas=datas,
                periodo=f"{data_inicio} a {data_fim}", inicio=data_inicio, fim=data_fim)


def tabela(alvos: list[dict], cadastro: dict | None = None) -> pd.DataFrame:
    cadastro = cadastro or {}
    return pd.DataFrame([{
        "Nº": a["id"],
        "Força": a["forca"],
        "Tipo": a["tipo"],
        "Área (m²)": int(a["area_m2"]),
        "Mudança entre": f"{a['data_antes']} e {a['data_depois']}",
        "Intensidade": a["intensidade"],
        "Score": a["score"],
        "Área de busca": a["origem"],
        "Mesma época do ano anterior": ("sazonal (já mudava assim)" if a.get("sazonal")
                                        else "não mudava" if a.get("sazonal") is False else "sem dados"),
        "Latitude": round(a["lat"], 6),
        "Longitude": round(a["lon"], 6),
        "Google Maps": link_google(a),
        "Cadastro (SISGRAN)": cadastro[a.get("id")]["indicio"] if a.get("id") in cadastro else "não consultado",
        "Inscrições": cadastro[a.get("id")]["inscricoes"] if a.get("id") in cadastro else "",
        "Endereço oficial": (cadastro[a.get("id")]["endereco"] or "") if a.get("id") in cadastro else "",
    } for a in alvos])


@st.cache_data(ttl=7 * 24 * 3600, show_spinner=False, max_entries=2000)
def cadastro_dos_pontos(pontos: tuple, area_m2: float) -> list[dict]:
    """Lotes do cadastro municipal sob os pontos do alvo (cache de 7 dias)."""
    return ao.com_tentativas(lambda: cd.lotes_do_alvo(list(pontos), area_m2))


def consultar_cadastro(a: dict) -> dict | None:
    """Consulta (ou devolve da sessão) o cadastro do alvo; None se o SISGRAN falhar."""
    guardado = st.session_state.setdefault("cadastro", {})
    if a["id"] in guardado:
        return guardado[a["id"]]
    try:
        lotes = cadastro_dos_pontos(tuple(cd.pontos_do_alvo(a)), a["area_m2"])
    except Exception as e:  # noqa: BLE001
        st.warning(f"SISGRAN indisponível agora ({type(e).__name__}). Tente de novo em alguns minutos.")
        return None
    guardado[a["id"]] = cd.avaliar(a, [dict(l) for l in lotes])
    return guardado[a["id"]]


def tabela_cadastro(av: dict) -> pd.DataFrame:
    return pd.DataFrame([{
        "Indício": l["indicio"],
        "Inscrição": l.get("codlote") or "—",
        "Endereço": l.get("endereco") or "—",
        "Loteamento / quadra / lote": (f"{l['parcelamento']} / Q{l['quadra']} / L{l['lote']}" if l.get("codlote") else "—"),
        "Terreno (m²)": l.get("area_terreno_m2"),
        "Edificada no cadastro (m²)": l.get("area_edificada_m2"),
        "Uso": l.get("uso") or "—",
        "Mudança detectada no lote (m², aprox.)": l["area_mudanca_m2"],
    } for l in av["lotes"]])


def link_google(a: dict) -> str:
    return f"https://www.google.com/maps/@{a['lat']:.6f},{a['lon']:.6f},19z/data=!3m1!1e3"


# ---------------------------------------------------------------------- visuais --
def mapa(alvos: list[dict], centro=None, zoom=12, destaque: dict | None = None):
    centro = centro or ([destaque["lat"], destaque["lon"]] if destaque else [-20.4697, -54.6201])
    m = folium.Map(location=centro, zoom_start=zoom, max_zoom=20, tiles=None)
    folium.TileLayer(ESRI_URL, attr=ESRI_ATRIB, name="Satélite alta resolução (Esri)", max_zoom=20,
                     max_native_zoom=19).add_to(m)
    folium.TileLayer("OpenStreetMap", name="Ruas (OpenStreetMap)").add_to(m)
    for a in alvos[:MAX_PONTOS_MAPA]:
        folium.CircleMarker(
            [a["lat"], a["lon"]], radius=6 if a["forca"] == "Forte" else 4, color=COR_FORCA[a["forca"]],
            fill=True, fill_opacity=0.85, weight=1,
            tooltip=f"Nº {a['id']} — {a['forca']} — {a['tipo']} — {a['area_m2']:.0f} m²",
            popup=f"<b>Nº {a['id']}</b> ({a['forca']})<br>{a['tipo']}<br>{a['area_m2']:.0f} m²<br>"
                  f"entre {a['data_antes']} e {a['data_depois']}<br>"
                  f"<a href='{link_google(a)}' target='_blank'>Google Maps</a>",
        ).add_to(m)
    if destaque:
        folium.Circle([destaque["lat"], destaque["lon"]], radius=max(25, np.sqrt(destaque["area_m2"]) * 0.8),
                      color="#00FFFF", weight=3, fill=False).add_to(m)
    folium.LayerControl(collapsed=True).add_to(m)
    return m


def figura(a: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = dt.figura_alvo(a, titulo=f"Nº {a['id']} — {a['tipo']} — {a['area_m2']:.0f} m² — "
                                      f"mudança entre {a['data_antes']} e {a['data_depois']}")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


@st.cache_data(ttl=24 * 3600, show_spinner=False, max_entries=200)
def recortes_cbers(lat: float, lon: float, data_antes: str, fim: str):
    """Recortes CBERS-4A de 2 m: o último antes da mudança e o mais recente (até 12 meses)."""
    import cbers
    bbox = dt.bbox_raio(lat, lon, 120)
    fim_d = date.fromisoformat(fim)
    aqs = [q for q in cbers.buscar_aquisicoes(bbox, (fim_d - timedelta(days=366)).isoformat(), fim)
           if q.fusionado]
    if not aqs:
        return []
    antes_d = datetime.strptime(data_antes, "%d/%m/%Y").date()
    escolhidas = []
    pre = [q for q in aqs if q.data <= antes_d]
    if pre:
        escolhidas.append(("antes", pre[-1]))
    if not pre or aqs[-1].data > antes_d:
        escolhidas.append(("mais recente", aqs[-1]))
    saida = []
    for rotulo, q in escolhidas:
        rec = cbers.ler_fusionado(q, bbox, 2.0, cache_dir=CACHE_CBERS)
        img = np.moveaxis(rec.dados[:3], 0, -1)
        ok = np.isfinite(img)
        if not ok.any() or rec.fracao_sem_dado > 0.5:
            continue
        lo, hi = np.nanpercentile(img[ok], (2, 98))
        img = np.clip((np.nan_to_num(img) - lo) / (hi - lo + 1e-6), 0, 1)
        saida.append((f"CBERS-4A 2 m — {rotulo} — {q.data.strftime('%d/%m/%Y')}", (img * 255).astype(np.uint8)))
    return saida


# ----------------------------------------------------------------------- página --
def sidebar(catalogo_bairros: dict) -> dict:
    st.header("🎯 Área de busca")
    modo = st.radio("Onde procurar", [MODO_BAIRROS, MODO_ENDERECO, MODO_CIDADE], index=0)
    opc = dict(modo=modo, bairros=[], raio_km=1.0, texto="")
    if modo == MODO_BAIRROS:
        opc["bairros"] = st.multiselect("Bairros", sorted(catalogo_bairros), default=["Santo Amaro", "Vila Nasser"])
        opc["raio_km"] = st.slider("Raio em volta de cada bairro (km)", 0.5, 3.0, 1.5, 0.5)
    elif modo == MODO_ENDERECO:
        opc["texto"] = st.text_input("Endereço ou 'lat, lon'", value="Rua Guiratinga")
        opc["raio_km"] = st.slider("Raio (km)", 0.3, 3.0, 1.0, 0.1)
    else:
        st.caption(f"{len(dt.grade())} células de 5 km cobrindo a área urbana: cerca de 7 minutos na "
                   "primeira vez (inclui a mesma época do ano anterior); depois fica em cache por 6 horas.")
    opc["forcas"] = st.multiselect("Mostrar força", list(ORDEM_FORCA), default=list(ORDEM_FORCA))
    opc["sazonais"] = st.checkbox(
        "Mostrar também mudanças sazonais", value=False,
        help="Lotes que mudaram do mesmo jeito na mesma época do ano anterior (telhado metálico que clareia "
             "no verão, pasto que seca). Ficam ocultos por padrão porque não são obra.")
    opc["executar"] = st.button("🎯 Buscar alvos", type="primary", width="stretch")
    return opc


def render(opc: dict, data_inicio, data_fim, catalogo_bairros: dict, endereco_de) -> None:
    if opc["executar"]:
        if data_inicio >= data_fim:
            st.warning("A data inicial precisa ser anterior à data final.")
            return
        ponto = None
        if opc["modo"] == MODO_BAIRROS and not opc["bairros"]:
            st.warning("Selecione pelo menos um bairro.")
            return
        if opc["modo"] == MODO_ENDERECO:
            try:
                ponto = localizar(opc["texto"])
            except Exception as e:  # noqa: BLE001
                st.error(f"Não foi possível localizar o endereço: {e}")
                return
            if ponto is None:
                st.warning("Endereço não encontrado em Campo Grande/MS. Tente 'lat, lon'.")
                return
        areas = areas_da_busca(opc["modo"], opc["bairros"], opc["raio_km"], ponto, catalogo_bairros)
        st.session_state["alvos"] = executar(areas, data_inicio.isoformat(), data_fim.isoformat())
        st.session_state["alvos_pagina"] = 1
        st.session_state["cadastro"] = {}
        st.session_state["alvos_centro"] = [ponto[0], ponto[1]] if ponto else None

    res = st.session_state.get("alvos")
    if res is None:
        st.info("👈 Escolha a área de busca e clique em **Buscar alvos**. Cada alvo é um lote em que a "
                "imagem mudou e continuou mudada (telhado novo, laje, terraplanagem, supressão de vegetação).")
        return
    for m in res["avisos"]:
        st.warning(m)
    for m in res["erros"]:
        st.error(f"Falha ao analisar {m}. Provável indisponibilidade temporária do Planetary Computer; tente de novo.")

    n_saz = sum(bool(a.get("sazonal")) for a in res["alvos"])
    alvos = [a for a in res["alvos"] if a["forca"] in opc["forcas"] and (opc["sazonais"] or not a.get("sazonal"))]
    st.markdown(f"**Período:** {res['periodo']} · **Imagens usadas:** " + "; ".join(
        f"{k}: {', '.join(v)}" for k, v in list(res["datas"].items())[:3]) + (" ..." if len(res["datas"]) > 3 else ""))
    nao_saz = [a for a in res["alvos"] if not a.get("sazonal")]
    c1, c2, c3, c4, c5 = st.columns(5)
    c1.metric("Alvos (sem os sazonais)", len(nao_saz))
    c2.metric("Força Forte", sum(a["forca"] == "Forte" for a in nao_saz))
    c3.metric("Nova cobertura / edificação", sum(a["tipo"] == dt.TIPO_TELHADO for a in nao_saz))
    c4.metric("Vegetação / solo exposto", sum(a["tipo"] == dt.TIPO_VEGETACAO for a in nao_saz))
    c5.metric("Descartados como sazonais", n_saz)
    st.caption(
        "Sentinel-2 tem 10 m por pixel: o sistema detecta a mudança e onde ela está, mas a imagem do satélite "
        "não mostra a casa com nitidez. Para ver o lote de perto use a camada **Satélite alta resolução** do "
        "mapa (Esri, imagem atual, sem data definida), o link do Google Maps e o recorte CBERS-4A de 2 m."
    )
    if not alvos:
        st.info("Nenhum alvo com a força selecionada.")
        return

    st.subheader("🗺️ Mapa dos alvos")
    centro = st.session_state.get("alvos_centro")
    st_folium(mapa(alvos, centro=centro, zoom=15 if centro else 12), width="stretch", height=480,
              returned_objects=[], key="mapa_alvos")

    st.subheader("📋 Lista de alvos")
    pagina = alvos[(st.session_state.get("alvos_pagina", 1) - 1) * POR_PAGINA:][:POR_PAGINA]
    if st.button(f"📋 Consultar o cadastro municipal dos {len(pagina)} alvos da página atual",
                 help="Consulta no SISGRAN (Prefeitura) os lotes sob cada alvo: inscrição, endereço oficial, "
                      "área edificada cadastrada. Cerca de 7 s por alvo."):
        barra = st.progress(0.0, text="Consultando o cadastro municipal...")
        for i, a in enumerate(pagina, start=1):
            consultar_cadastro(a)
            barra.progress(i / len(pagina), text=f"Cadastro: alvo Nº {a['id']} ({i}/{len(pagina)})")
        barra.empty()
    df = tabela(alvos, st.session_state.get("cadastro"))
    st.dataframe(df, width="stretch", hide_index=True,
                 column_config={"Google Maps": st.column_config.LinkColumn("Google Maps", display_text="abrir")})
    st.download_button("⬇️ Baixar alvos (CSV)", data=df.to_csv(index=False).encode("utf-8-sig"),
                       file_name=f"alvos_obras_cg_{datetime.now():%Y%m%d}.csv", mime="text/csv")

    st.subheader("🔎 Detalhe de cada alvo")
    n_pag = max(1, int(np.ceil(len(alvos) / POR_PAGINA)))
    pag = st.number_input(f"Página (de {n_pag})", 1, n_pag, key="alvos_pagina")
    for a in alvos[(pag - 1) * POR_PAGINA: pag * POR_PAGINA]:
        # o clique num toggle reexecuta o script; sem 'expanded' o painel fecharia a cada clique
        abrir = st.session_state.get("alvo_aberto") == a["id"]

        def manter_aberto(i=a["id"]):
            st.session_state["alvo_aberto"] = i

        with st.expander(f"Nº {a['id']} — {a['forca']} — {a['tipo']} — {a['area_m2']:.0f} m² — "
                         f"entre {a['data_antes']} e {a['data_depois']} — {a['origem']}", expanded=abrir):
            st.markdown(f"**Coordenadas:** `{a['lat']:.6f}, {a['lon']:.6f}` · "
                        f"[Abrir no Google Maps (satélite)]({link_google(a)})")
            if a.get("sazonal") is not None:
                un = "de brilho" if a["tipo"] == dt.TIPO_TELHADO else "de NDVI"
                st.markdown(f"**Mesma época do ano anterior:** variação {un} de {a['variacao_ano_anterior']:+.3f} "
                            f"(neste ano: {a['intensidade']:+.3f}) — "
                            + ("**sazonal**, já mudava assim." if a["sazonal"] else "não mudava assim: **mudança nova**."))
            if a["id"] in st.session_state.get("cadastro", {}) and st.session_state["cadastro"][a["id"]]["endereco"]:
                st.markdown(f"**Endereço (cadastro municipal):** {st.session_state['cadastro'][a['id']]['endereco']}")
            elif st.toggle("Mostrar endereço aproximado", key=f"end_{a['id']}", on_change=manter_aberto):
                st.markdown(f"**Endereço aproximado:** {endereco_de(a['lat'], a['lon'])}")
            if "recorte" in a:
                st.image(figura(a), width="stretch")
                st.caption("Linha de cima: o mesmo recorte de 320 × 320 m em cada data (contorno azul = antes, "
                           "vermelho = depois). Gráfico: brilho e NDVI médios do lote em cada data; a faixa laranja "
                           "marca quando a mudança apareceu.")
            else:
                st.caption("Recorte não guardado para este alvo (fora dos 150 mais fortes da área).")
            if st.toggle("📋 Cadastro municipal (SISGRAN)", key=f"cad_{a['id']}", on_change=manter_aberto):
                with st.spinner("Consultando os lotes no SISGRAN..."):
                    av = consultar_cadastro(a)
                if av is not None:
                    st.markdown(f"**{av['indicio']}**")
                    st.dataframe(tabela_cadastro(av), width="stretch", hide_index=True)
                    st.caption(
                        f"Cadastro territorial da Prefeitura (SISGRAN/PLANURB), referência {av['data_cadastro'] or '—'}. "
                        "Obras feitas depois dessa data naturalmente ainda não aparecem no cadastro. A área da "
                        "mudança em cada lote é aproximada (pixels de 10 m; bordas pegam lotes vizinhos). "
                        "É indício para vistoria, não prova de irregularidade.")
            col_m, col_c = st.columns([1, 1])
            with col_m:
                if st.toggle("Mapa de alta resolução deste alvo", key=f"map_{a['id']}", on_change=manter_aberto):
                    st_folium(mapa([a], zoom=18, destaque=a), width="stretch", height=360,
                              returned_objects=[], key=f"mapa_{a['id']}")
            with col_c:
                if st.toggle("Recorte CBERS-4A de 2 m (INPE)", key=f"cb_{a['id']}", on_change=manter_aberto):
                    with st.spinner("Buscando no INPE..."):
                        try:
                            imgs = recortes_cbers(round(a["lat"], 6), round(a["lon"], 6), a["data_antes"], res["fim"])
                        except Exception as e:  # noqa: BLE001
                            imgs = None
                            st.warning(f"INPE indisponível agora ({type(e).__name__}). Tente de novo mais tarde.")
                    if imgs == []:
                        st.info("Sem imagem CBERS-4A de 2 m nos últimos 12 meses para este ponto.")
                    for rot, img in imgs or []:
                        st.image(img, caption=rot, width="stretch")
