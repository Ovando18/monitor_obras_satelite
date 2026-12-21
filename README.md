# 🛰️ Monitor de Obras por Satélite — Campo Grande/MS

Painel em Streamlit que usa imagens gratuitas **Sentinel-2 L2A** (10 m/pixel, via Microsoft Planetary Computer) para encontrar indícios de obra (supressão de vegetação, solo exposto, cobertura nova) em bairros de Campo Grande/MS e priorizar vistorias.

![Painel](docs/painel.png)

## Como rodar

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

O painel abre em `http://localhost:8501`. Escolha o período, os bairros e clique em **Executar Análise e Gerar Relatório**. Na primeira execução, o download das cenas leva cerca de 1 a 2 minutos para 12 bairros. Depois, os resultados ficam em cache por 1 hora.

Acesso à internet necessário: `planetarycomputer.microsoft.com` e `*.blob.core.windows.net` (Sentinel-2), `data.inpe.br` (CBERS-4A, para a confirmação), `nominatim.openstreetmap.org` (endereços) e as CDNs do Leaflet/folium (mapa, no navegador).

### Publicar no Streamlit Community Cloud

Em [share.streamlit.io](https://share.streamlit.io) → **Create app**, escolha este repositório, a branch `main` e o arquivo `app.py`. Em **Advanced settings**, selecione **Python 3.12** (a versão testada). Nenhuma chave de API é necessária: o Planetary Computer, o catálogo do INPE e o Nominatim são públicos.

## Como a detecção funciona

A lógica fica em [`analise_obras.py`](analise_obras.py), sem dependência do Streamlit, e os limiares estão no topo do arquivo.

1. **Nuvem medida sobre o bairro**, não sobre o tile inteiro (~110 km): máscara SCL + teste de nuvem fina no azul + teste temporal de **sombra de nuvem**, com margem de 30 m.
2. **Seleção de cenas**: descarta cenas com nuvem acima do limite no recorte, duplicatas da mesma data e cenas com **névoa/fumaça** (percentil 10 do azul). Escolhe até 4 cenas espaçadas no período.
3. **Reflectância física** (com o offset do processing baseline ≥ 04.00) e **normalização radiométrica** entre datas por regressão linear. Isso remove efeitos globais de ângulo solar, névoa e umidade.
4. **Critérios por pixel**, comparando a composição das cenas iniciais com **cada** cena final (a mudança precisa persistir em todas):
   - *Supressão*: era vegetado (NDVI > 0,30), perdeu NDVI > 0,15, **terminou não vegetado** (NDVI < 0,25) e não escureceu (descarta queimadas).
   - *Solo exposto / cobertura nova*: lote com alguma vegetação que ficou mais claro e sem vegetação. Telhados já existentes não entram.
5. **Limpeza**: abertura morfológica 3×3 (remove faixas de borda causadas por desalinhamento sub-pixel) e área mínima de 1.000 m².

### Prioridade para vistoria (recorte de ~1,7 km² por bairro)

| Prioridade | Critério |
|---|---|
| 🔴 ALTA | área alterada ≥ 1 ha **ou** alguma mancha ≥ 3.500 m² |
| 🟡 MÉDIA | ao menos uma mancha persistente ≥ 1.000 m² |
| 🟢 BAIXA | nenhum indício |

![Comparativo de um bairro](docs/comparativo_bairro.png)

## Confirmação (CBERS-4A e anos anteriores)

Para cada bairro ALTA (e MÉDIA, por botão ou opção na barra lateral), as até 3 maiores manchas da triagem são verificadas em [`confirmacao.py`](confirmacao.py) e [`cbers.py`](cbers.py):

- **Mesma época de 1 e 2 anos antes no Sentinel-2:** se a área já tinha esse aspecto, é efeito sazonal (lote roçado, queimado ou capim seco).
- **CBERS-4A (INPE, 2 m):** imagem limpa antes e depois da mudança, procurada em janelas de 4 meses que crescem para 6, 9 e 12 meses quando há dúvida, com controle de nuvem, sombra e posição.

| Status | Efeito na prioridade |
|---|---|
| ✅ CONFIRMADO — o CBERS-4A também vê a mudança | mantém, com a anotação "confirmado pelo CBERS-4A" |
| ❌ NÃO CONFIRMADO — sazonal, temporária ou sem mudança em duas imagens CBERS | cai um nível quando vale para todas as manchas do bairro |
| ⚠️ INCONCLUSIVO / ⏳ PENDENTE (sem CBERS depois da mudança) | mantém |

Na validação com 15 manchas de 2024–2025 ([plano e resultados](docs/plano_confirmacao_cbers4a.md), [planilha](docs/validacao_2025.csv)), nenhuma mancha falsa foi confirmada e a única obra real da amostra foi confirmada; 8 das 11 falsas foram rebaixadas. Desde jan/2026 quase não há cenas CBERS-4A de Campo Grande, então a maioria das detecções recentes fica PENDENTE; o teste sazonal funciona sem o CBERS.

![Confirmação no painel](docs/confirmacao_app.png)

## Validação

- **139 testes automatizados** (triagem, leitura do CBERS-4A, janela, controle de qualidade e confirmação), com cenas sintéticas controladas e recortes reais gravados. Na triagem: obras de vários portes; variação de ângulo solar, névoa e fumaça; telhados clareando; capim seco; queimada; nuvem; sombra; ruído; mudança transitória. Cada uma das proteções foi desligada isoladamente (teste de mutação) para confirmar que pelo menos um teste falha.

  ```bash
  pip install -r requirements-dev.txt
  python -m pytest -q tests
  ```

- **Cenas reais dos 12 bairros**: obras sintéticas implantadas nas imagens reais (solo vermelho, solo escuro e telhado claro, com 0,64 e 2,25 ha) foram detectadas em **97,5%** da área. Mudanças presentes em uma única cena não foram marcadas.
- **Calibração**: os limiares foram ajustados e conferidos visualmente em dois períodos, ago–dez/2026 (início das chuvas) e abr–jul/2026 (estiagem).

## Limitações

- Não há validação com vistorias de campo. A taxa real de acertos e de obras que escapam ainda é desconhecida.
- Obras menores que cerca de 1.000 m², como uma casa em lote comum, ficam abaixo do que o Sentinel-2 detecta com confiança.
- O CBERS-4A tem poucas aquisições recentes sobre Campo Grande (uma cena útil em 2026); sem ela, a confirmação fica PENDENTE.
- No auge da estiagem, pasto e terreno baldio secando ainda geram falsos positivos na triagem. A confirmação rebaixa os que se repetem na mesma época de anos anteriores, mas não todos.
- Os pontos dos bairros são coordenadas aproximadas, e cada análise cobre um recorte de ~1,2 × 1,3 km ao redor do ponto.

## Fontes

- Imagens: Copernicus Sentinel-2 (ESA), via [Microsoft Planetary Computer](https://planetarycomputer.microsoft.com/).
- Endereços: © OpenStreetMap contributors (Nominatim).
- Confirmação: CBERS-4A WPM (INPE), via [catálogo STAC do INPE](https://data.inpe.br/stac/browser/).
