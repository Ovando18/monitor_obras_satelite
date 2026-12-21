import io
from datetime import datetime, timedelta
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st
import folium
from streamlit_folium import st_folium
from pystac_client import Client
import planetary_computer
import stackstac
from geopy.geocoders import Nominatim
from geopy.extra.rate_limiter import RateLimiter

import analise_obras as ao

# -----------------------------------------------------------------------------
# Configuração da Página
# -----------------------------------------------------------------------------
st.set_page_config(
    page_title="Monitor de Obras Urbanas — Campo Grande/MS",
    page_icon="🛰️",
    layout="wide",
)

# -----------------------------------------------------------------------------
# Catálogo de Bairros e Pontos de Monitoramento (Campo Grande - MS)
# Coordenadas reais aproximadas de áreas urbanas e eixos de expansão
# -----------------------------------------------------------------------------
BAIRROS_CG = {
    "Vila Nasser": (-20.4150, -54.6225),
    "Carandá Bosque": (-20.4535, -54.5815),
    "Chácara Cachoeira": (-20.4615, -54.5765),
    "Rita Vieira": (-20.4955, -54.5760),
    "Tiradentes": (-20.4710, -54.5680),
    "Centro": (-20.4637, -54.6163),
    "Aero Rancho": (-20.5175, -54.6510),
    "Moreninhas": (-20.5435, -54.5890),
    "Nova Lima": (-20.3820, -54.6020),
    "Jardim dos Estados": (-20.4555, -54.6045),
    "Coophavila II": (-20.5150, -54.6780),
    "Santo Amaro": (-20.4480, -54.6680),
}

# Bounding box aproximado (em graus) ao redor do ponto (~1.2 km x 1.2 km)
DELTA_DEG = 0.006


@st.cache_resource
def get_geocoder():
    geolocator = Nominatim(user_agent="monitor_obras_campo_grande_ms")
    return RateLimiter(geolocator.reverse, min_delay_seconds=1)


def obter_endereco_completo(lat: float, lon: float) -> str:
    """Geocodificação reversa gratuita via OpenStreetMap (Nominatim)."""
    try:
        reverse = get_geocoder()
        location = reverse((lat, lon), language="pt-BR")
        if location and location.address:
            return location.address
    except Exception:
        pass
    return f"Coord. ({lat:.5f}, {lon:.5f}) - Campo Grande, MS"


@st.cache_data(ttl=3600, show_spinner=False, max_entries=64)
def carregar_cenas_limpas(lat: float, lon: float, data_inicio: str, data_fim: str, max_nuvem_local: int = 10):
    """Versão com cache e novas tentativas (falhas temporárias do serviço não ficam em cache)."""
    return ao.com_tentativas(
        lambda: _carregar_cenas_limpas(lat, lon, data_inicio, data_fim, max_nuvem_local)
    )


def _carregar_cenas_limpas(lat: float, lon: float, data_inicio: str, data_fim: str, max_nuvem_local: int = 10):
    """
    Consulta Sentinel-2 L2A (Microsoft Planetary Computer), baixa o recorte do bairro de TODAS as
    cenas candidatas (bandas B02, B03, B04, B08 e SCL) e mantém apenas as que estão limpas SOBRE
    O BAIRRO. O filtro eo:cloud_cover do catálogo vale para o tile inteiro (~110 km) e não serve
    para isso. Retorna até 4 cenas bem distribuídas no período, já em reflectância.
    """
    bbox = [lon - DELTA_DEG, lat - DELTA_DEG, lon + DELTA_DEG, lat + DELTA_DEG]
    catalog = Client.open(
        "https://planetarycomputer.microsoft.com/api/stac/v1",
        modifier=planetary_computer.sign_inplace,
    )
    search = catalog.search(
        collections=["sentinel-2-l2a"],
        bbox=bbox,
        datetime=f"{data_inicio}/{data_fim}",
        query={"eo:cloud_cover": {"lt": 80}},  # pré-filtro grosseiro; o filtro real é local
    )
    items = sorted(search.items(), key=lambda x: x.datetime)
    if len(items) < 2:
        return [], len(items)

    data = stackstac.stack(
        items,
        assets=["B04", "B03", "B02", "B08", "SCL"],
        bounds_latlon=bbox,
        resolution=10,
        epsg=31981,  # SIRGAS 2000 / UTM zone 21S (padrão oficial para Campo Grande-MS)
        rescale=False,
        dtype="float32",
        fill_value=np.float32(np.nan),
    ).compute()
    arr = data.values  # (T, 5, H, W)

    candidatas = []
    for t, item in enumerate(items):
        cena = ao.preparar_cena(
            arr[t], item.properties.get("s2:processing_baseline"), item.datetime.strftime("%d/%m/%Y")
        )
        cena["dia"] = item.datetime.date()
        candidatas.append(cena)

    # nuvem/sombra/névoa sobre o recorte, deduplicação por data e espaçamento no período
    selecionadas = ao.selecionar_cenas(candidatas, max_nuvem_local, n=4)
    return selecionadas, len(items)


def gerar_figura_comparativa_4_imagens(cenas, bairro, analise):
    """Painel comparativo de até 4 imagens (mesmo estiramento de cor) + alterações detectadas."""
    fig, axes = plt.subplots(1, 5, figsize=(20, 4.2))
    fig.suptitle(
        f"Comparativo Temporal — Bairro {bairro} | Área alterada: {analise['area_ha']} ha "
        f"({analise['pct_alterado']}%) — {analise['prioridade']}",
        fontsize=13,
        fontweight="bold",
    )
    rgbs = [ao.rgb_visual(c["red"], c["green"], c["blue"]) for c in cenas]

    for i in range(4):
        ax = axes[i]
        if i < len(rgbs):
            ax.imshow(rgbs[i])
            ax.set_title(f"Imagem {i+1}\n{cenas[i]['data']}", fontsize=10)
        else:
            ax.text(0.5, 0.5, "Sem cena limpa", ha="center", va="center")
        ax.axis("off")

    # 5º quadro: manchas detectadas sobre a imagem mais recente
    ax_diff = axes[4]
    ax_diff.imshow(rgbs[-1])
    mascara = analise["mascara"]
    sobreposicao = np.zeros((*mascara.shape, 4))
    sobreposicao[mascara] = (1.0, 0.0, 0.0, 0.85)  # vermelho sólido onde há indício de obra
    ax_diff.imshow(sobreposicao)
    ax_diff.set_title(
        f"Indícios de Obra ({analise['n_manchas']} mancha(s))\n(sobre a imagem mais recente)",
        fontsize=10, color="#B22222",
    )
    ax_diff.axis("off")

    plt.tight_layout()
    return fig


def gerar_relatorio_html(df: pd.DataFrame) -> bytes:
    """Exporta relatório formatado em HTML (pronto para impressão em PDF)."""
    html = f"""
    <html>
    <head>
        <meta charset="utf-8">
        <title>Relatório de Fiscalização de Obras — Campo Grande/MS</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 24px; color: #222; }}
            h1 {{ color: #1b365d; }}
            table {{ border-collapse: collapse; width: 100%; margin-top: 16px; font-size: 13px; }}
            th, td {{ border: 1px solid #ccc; padding: 8px; text-align: left; }}
            th {{ background-color: #1b365d; color: #fff; }}
            .alta {{ background-color: #fde8e8; font-weight: bold; color: #9b1c1c; }}
            .media {{ background-color: #fef3c7; color: #92400e; }}
        </style>
    </head>
    <body>
        <h1>Relatório de Fiscalização por Satélite — Campo Grande / MS</h1>
        <p><strong>Gerado em:</strong> {datetime.now().strftime('%d/%m/%Y %H:%M')}</p>
        <p><strong>Fonte das imagens:</strong> Sentinel-2 L2A (Copernicus/ESA) via Microsoft Planetary Computer (Gratuito, 10m/pixel)</p>
        {df.to_html(index=False, classes="tabela", escape=True)}
    </body>
    </html>
    """
    return html.encode("utf-8")


# -----------------------------------------------------------------------------
# Interface Lateral (Filtros)
# -----------------------------------------------------------------------------
st.title("🛰️ Fiscalização de Obras por Satélite — Campo Grande / MS")
st.caption(
    "Monitoramento gratuito com imagens Sentinel-2 (últimos 4 meses) para identificar alterações urbanas com indício de obra e priorizar vistorias."
)

with st.sidebar:
    st.header("⚙️ Configurações de Análise")
    hoje = datetime.today()
    quatro_meses_atras = hoje - timedelta(days=120)

    data_inicio = st.date_input("Data inicial", value=quatro_meses_atras)
    data_fim = st.date_input("Data final", value=hoje)
    max_nuvens = st.slider(
        "Máx. nuvens sobre o bairro (%)", 0, 30, 10,
        help="Medido no recorte do bairro (máscara SCL + teste de nuvem), não no tile inteiro do satélite.",
    )

    st.divider()
    st.header("📍 Filtro por Bairros")
    bairros_selecionados = st.multiselect(
        "Selecione os bairros de Campo Grande-MS",
        options=sorted(BAIRROS_CG.keys()),
        default=["Vila Nasser", "Carandá Bosque", "Rita Vieira", "Nova Lima"],
    )

    apenas_prioridade = st.checkbox("Mostrar apenas Prioridade Alta / Média", value=False)
    executar = st.button("🔎 Executar Análise e Gerar Relatório", type="primary", width="stretch")

# -----------------------------------------------------------------------------
# Execução Principal
# -----------------------------------------------------------------------------
def fmt_int(x) -> str:
    """Inteiro com separador de milhar brasileiro (1.900)."""
    return f"{x:,.0f}".replace(",", ".")


def executar_analise(bairros, data_inicio, data_fim, max_nuvens) -> dict:
    """Roda a análise e devolve tudo o que a tela precisa (fica guardado em st.session_state)."""
    resultados, figuras, avisos, erros = [], {}, [], []
    barra = st.progress(0, text="Consultando catálogo de satélite gratuito...")
    for idx, bairro in enumerate(bairros):
        lat, lon = BAIRROS_CG[bairro]
        barra.progress(idx / len(bairros), text=f"Analisando bairro: {bairro}...")
        try:
            cenas, n_candidatas = carregar_cenas_limpas(
                lat, lon, data_inicio.strftime("%Y-%m-%d"), data_fim.strftime("%Y-%m-%d"), max_nuvens
            )
            if len(cenas) < 2:
                avisos.append(
                    f"⚠️ **{bairro}**: só {len(cenas)} cena(s) limpa(s) sobre o bairro entre "
                    f"{n_candidatas} disponíveis no período. Amplie o período ou o limite de nuvens."
                )
                continue

            analise = ao.analisar_alteracao_obras(cenas)
            endereco = obter_endereco_completo(lat, lon)
            datas = [c["data"] for c in cenas]

            resultados.append({
                "Prioridade": f"{analise['icone']} {analise['prioridade']}",
                "Bairro": bairro,
                "Área Alterada (ha)": analise["area_ha"],
                "Alteração (%)": analise["pct_alterado"],
                "Manchas": analise["n_manchas"],
                "Maior Mancha (m²)": analise["maior_mancha_m2"],
                "Endereço Aproximado": endereco,
                "Coordenadas (Lat, Lon)": f"{lat:.5f}, {lon:.5f}",
                "Datas das Imagens": " | ".join(datas),
                "Indícios de Obra": analise["indicio"],
                "_lat": lat,
                "_lon": lon,
            })

            # guarda a figura já renderizada em PNG (leve e sobrevive aos reruns)
            fig = gerar_figura_comparativa_4_imagens(cenas, bairro, analise)
            buf = io.BytesIO()
            fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
            plt.close(fig)
            figuras[bairro] = buf.getvalue()
        except Exception as e:
            if ao.erro_temporario(e):
                erros.append(
                    f"Erro ao processar **{bairro}** (após 3 tentativas): {e}. Provável indisponibilidade "
                    "temporária do Planetary Computer; tente executar de novo em alguns minutos."
                )
            else:
                erros.append(
                    f"Erro interno ao processar **{bairro}**: {type(e).__name__}: {e}. Não é falha do "
                    "serviço de imagens: costuma ser incompatibilidade de versões das bibliotecas "
                    "(confira o requirements.txt e reinicie o app)."
                )
    barra.progress(1.0, text="Concluído!")

    df_total = pd.DataFrame(resultados)
    if not df_total.empty:
        df_total = df_total.sort_values(by=["Área Alterada (ha)", "Maior Mancha (m²)"], ascending=False)
    return dict(
        df_total=df_total, figuras=figuras, avisos=avisos, erros=erros,
        periodo=f"{data_inicio:%d/%m/%Y} a {data_fim:%d/%m/%Y}",
        gerado_em=datetime.now(),
    )


if executar:
    if not bairros_selecionados:
        st.warning("Selecione pelo menos um bairro no menu lateral.")
        st.session_state.pop("resultado", None)
    elif data_inicio >= data_fim:
        st.warning("A data inicial precisa ser anterior à data final.")
        st.session_state.pop("resultado", None)
    else:
        st.session_state["resultado"] = executar_analise(
            bairros_selecionados, data_inicio, data_fim, max_nuvens
        )

# Os resultados ficam em st.session_state: o mapa, os downloads e o filtro de prioridade
# disparam reruns do script, e sem isso a página voltaria à tela inicial.
res = st.session_state.get("resultado")
if res is None:
    if not executar:
        st.info(
            "👈 Selecione os bairros de Campo Grande-MS na barra lateral e clique em **Executar Análise e Gerar Relatório**."
        )
    st.stop()

for msg in res["avisos"]:
    st.warning(msg)
for msg in res["erros"]:
    st.error(msg)

df_total = res["df_total"]
if df_total.empty:
    st.info("Nenhum resultado pôde ser gerado. Tente ampliar o período ou o limite de nuvens.")
    st.stop()

df = df_total[~df_total["Prioridade"].str.contains("BAIXA")] if apenas_prioridade else df_total

# -----------------------------------------------------------------------------
# Métricas e Prioridades
# -----------------------------------------------------------------------------
st.markdown(f"**Período analisado:** {res['periodo']}")
col1, col2, col3, col4 = st.columns(4)
col1.metric("Bairros Analisados", len(df_total))
col2.metric("Prioridade ALTA (Crítica)", int(df_total["Prioridade"].str.contains("ALTA").sum()))
col3.metric("Prioridade MÉDIA", int(df_total["Prioridade"].str.contains("MÉDIA").sum()))
col4.metric("Maior Área Alterada", f"{df_total['Área Alterada (ha)'].max():.2f} ha")
st.caption(
    f"Critério: 🔴 ALTA = área alterada ≥ {ao.AREA_ALTA_HA:g} ha no recorte (~1,7 km²) ou alguma "
    f"mancha ≥ {fmt_int(ao.MANCHA_ALTA_M2)} m²; 🟡 MÉDIA = ao menos uma mancha ≥ "
    f"{fmt_int(ao.AREA_MINIMA_M2)} m²; 🟢 BAIXA = sem indício. Só contam alterações que persistem "
    "em todas as imagens mais recentes e terminam como solo exposto ou cobertura nova, fora de "
    "nuvens, sombras e névoa."
)

if df.empty:
    st.success("✅ Nenhum bairro com prioridade Alta ou Média no período analisado.")
    st.stop()

# -----------------------------------------------------------------------------
# Mapa Interativo de Campo Grande - MS
# -----------------------------------------------------------------------------
st.subheader("🗺️ Mapa de Prioridades para Fiscalização")
mapa = folium.Map(location=[-20.4697, -54.6201], zoom_start=12)
for _, row in df.iterrows():
    cor_pino = "red" if "ALTA" in row["Prioridade"] else ("orange" if "MÉDIA" in row["Prioridade"] else "green")
    folium.Marker(
        location=[row["_lat"], row["_lon"]],
        popup=f"<b>{row['Bairro']}</b><br>{row['Prioridade']} — {row['Área Alterada (ha)']} ha<br>{row['Endereço Aproximado']}",
        tooltip=f"{row['Bairro']} — {row['Área Alterada (ha)']} ha",
        icon=folium.Icon(color=cor_pino, icon="warning-sign"),
    ).add_to(mapa)
# returned_objects=[]: o mapa não devolve estado ao Python, então não dispara reruns
st_folium(mapa, height=420, use_container_width=True, returned_objects=[], key="mapa_prioridades")

# -----------------------------------------------------------------------------
# Tabela Resumo + Exportação de Relatório
# -----------------------------------------------------------------------------
st.subheader("📋 Relatório Tabular de Indícios de Obra")
df_exibicao = df.drop(columns=["_lat", "_lon"])
st.dataframe(df_exibicao, width="stretch", hide_index=True)

carimbo = res["gerado_em"].strftime("%Y%m%d")
c_csv, c_html = st.columns(2)
c_csv.download_button(
    "⬇️ Baixar Relatório (CSV)",
    data=df_exibicao.to_csv(index=False).encode("utf-8-sig"),
    file_name=f"relatorio_obras_cg_{carimbo}.csv",
    mime="text/csv",
    width="stretch",
    on_click="ignore",
)
c_html.download_button(
    "⬇️ Baixar Relatório Visual (HTML/PDF)",
    data=gerar_relatorio_html(df_exibicao),
    file_name=f"relatorio_obras_cg_{carimbo}.html",
    mime="text/html",
    width="stretch",
    on_click="ignore",
)

# -----------------------------------------------------------------------------
# Comparativo Visual por Bairro (ordenado por prioridade)
# -----------------------------------------------------------------------------
st.subheader("🖼️ Comparativo de Imagens por Bairro (Período Selecionado)")
for _, row in df.iterrows():
    bairro = row["Bairro"]
    with st.expander(
        f"{row['Prioridade']} — {bairro} | Área alterada: {row['Área Alterada (ha)']} ha",
        expanded=("ALTA" in row["Prioridade"]),
    ):
        st.markdown(
            f"**Endereço aproximado:** {row['Endereço Aproximado']}  \n"
            f"**Coordenadas:** `{row['Coordenadas (Lat, Lon)']}`  \n"
            f"**Datas das imagens:** `{row['Datas das Imagens']}`  \n"
            f"**Manchas:** {row['Manchas']} (maior: {fmt_int(row['Maior Mancha (m²)'])} m²)  \n"
            f"**Análise automática:** {row['Indícios de Obra']}"
        )
        st.image(res["figuras"][bairro], width="stretch")
