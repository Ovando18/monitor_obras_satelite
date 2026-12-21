# 🛰️ Monitor de Obras por Satélite — Campo Grande/MS

Painel em Streamlit que usa imagens gratuitas **Sentinel-2 L2A** (10 m/pixel, via Microsoft Planetary Computer) para encontrar indícios de obra (telhado/laje novos, supressão de vegetação, solo exposto) em Campo Grande/MS e priorizar vistorias.

O painel tem duas análises:

- **🎯 Alvos por lote (detalhado)**: varre bairros (com raio), um endereço/coordenada ou a cidade inteira e lista **cada lote** com indício de obra, a partir de ~300 m², com a variação entre as imagens, quando a mudança apareceu, mapa com satélite de alta resolução e recorte CBERS-4A de 2 m.
- **🏘️ Prioridade por bairro (resumo)**: classifica bairros em ALTA/MÉDIA/BAIXA e confirma com o CBERS-4A.

![Painel](docs/painel.png)

## Como rodar

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

O painel abre em `http://localhost:8501`. Escolha o período, os bairros e clique em **Executar Análise e Gerar Relatório**. Na primeira execução, o download das cenas leva cerca de 1 a 2 minutos para 12 bairros. Depois, os resultados ficam em cache por 1 hora.

Acesso à internet necessário: `planetarycomputer.microsoft.com` e `*.blob.core.windows.net` (Sentinel-2), `data.inpe.br` (CBERS-4A, para a confirmação), `sisgranmaps.campogrande.ms.gov.br` (cadastro municipal), `nominatim.openstreetmap.org` (endereços) e, no navegador, as CDNs do Leaflet/folium e `server.arcgisonline.com` (satélite de alta resolução).

### Publicar no Streamlit Community Cloud

Em [share.streamlit.io](https://share.streamlit.io) → **Create app**, escolha este repositório, a branch `main` e o arquivo `app.py`. Em **Advanced settings**, selecione **Python 3.12** (a versão testada). Nenhuma chave de API é necessária: o Planetary Computer, o catálogo do INPE e o Nominatim são públicos.

## Alvos por lote

A lógica fica em [`deteccao.py`](deteccao.py) e a página em [`pagina_alvos.py`](pagina_alvos.py).

1. **Série de até 8 imagens**: as menos nubladas do período (até 6) e, como referência "antes", as 2 mais recentes de antes do período. A janela total nunca passa de 12 meses. Nuvem e sombra são tratadas pixel a pixel, com **margem de 100 m** em volta (bordas de nuvem e névoa clareiam e imitariam telhado).
2. **Ponto de corte testado em todas as posições** (≥ 2 imagens antes e ≥ 2 depois). Um pixel muda quando a mudança vale em **todas** as imagens depois em que ele está sem nuvem. O primeiro corte em que isso acontece diz **quando** a mudança apareceu.
3. Dois tipos de mudança:
   - *Nova cobertura / edificação*: o pixel ficou ≥ 0,06 mais claro (reflectância) e ≥ 30% mais claro que antes, sem vegetação. Vale em área já urbanizada.
   - *Supressão de vegetação / solo exposto*: os critérios da triagem por bairro.
4. **Alvo**: ≥ 2 pixels fortes e ≥ 300 m². Pedaços a 10 m uns dos outros se juntam. Pixels vizinhos com metade da mudança, a até 20 m do núcleo, entram na área (obra em andamento clareia aos poucos). Manchas acima de 3 ha são descartadas (nuvem/névoa).
5. **Teste sazonal**: o mesmo recorte é analisado na **mesma época do ano anterior**. Se a variação deste ano não passa a do ano anterior por pelo menos 0,06 de brilho (ou 0,15 de NDVI), o alvo é **sazonal** e fica oculto (opção para mostrar). Motivo: telhados metálicos ficam mais claros no verão, com o sol mais alto, e isso se repete todo ano.
6. **Força**: score = área (centenas de m²) × variação total do lote. Forte ≥ 1,2 ou ≥ 1.000 m²; Moderado ≥ 0,5; Fraco abaixo.

Para cada alvo o painel mostra o recorte de 320 × 320 m em todas as datas, a curva de brilho/NDVI, a variação no ano anterior, o link do Google Maps, um mapa com a camada de **satélite de alta resolução (Esri World Imagery)** e o recorte **CBERS-4A de 2 m** do INPE (antes da mudança e o mais recente).

**Desempenho medido** (período 23/08 a 21/12/2026): raio de 1 km, ~20 s; cidade inteira (30 células de 5 km, 2 por vez, incluindo a mesma época do ano anterior), cerca de 7 min, com pico de memória de ~1 GB. Na cidade inteira foram 6.531 alvos, dos quais 3.180 sazonais (ocultos) e 3.351 mudanças novas: 2.144 Forte, 1.032 Moderado e 175 Fraco; 2.588 de nova cobertura e 763 de vegetação/solo exposto. Uma célula pode falhar por instabilidade do armazenamento do Planetary Computer; o painel avisa e, ao buscar de novo, só ela é refeita (as outras ficam em cache).

![Alvo](docs/alvo_detalhe.png)

### Cadastro municipal (SISGRAN)

No detalhe de cada alvo, o botão **📋 Cadastro municipal (SISGRAN)** consulta os lotes sob a mancha no cadastro territorial da Prefeitura (camada `vw_infra_imoveis`, referência 27/01/2025): inscrição, endereço oficial, loteamento/quadra/lote, área do terreno, **área edificada cadastrada** e uso. Também dá para consultar os 10 alvos da página de uma vez (cerca de 7 s por alvo); a tabela e o CSV ganham as colunas do cadastro.

Cada lote recebe um indício:

| Indício | Quando |
|---|---|
| 🔴 Obra em lote sem área edificada no cadastro | lote com 0 m² edificados (ou sem o dado) onde surgiu a mudança |
| 🟠 Mudança maior que a área edificada cadastrada | telhado novo com área maior que a edificada + 100 m² (margem de 1 pixel) |
| ⚪ Fora de lote cadastrado | rua, área pública ou loteamento ainda não cadastrado |
| 🟢 Compatível | o lote já tem área edificada compatível |

O indício do alvo é o mais grave entre os lotes com pelo menos 200 m² da mudança, para que um pixel de borda caindo num lote vizinho não decida o resultado. A área por lote é aproximada: até 12 pontos da máscara do alvo são consultados, e cada lote recebe a fração dos pontos que caíram nele.

A Prefeitura bloqueia a extração integral da camada, então o painel faz só consultas pontuais, como um clique no mapa do próprio SISGRAN (no máximo 8 lotes por consulta, 2 consultas por segundo), com cache de 7 dias. O cadastro é de janeiro de 2025: obra posterior naturalmente ainda não aparece nele. É indício para vistoria, não prova de irregularidade.

## Como a detecção funciona (prioridade por bairro)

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
- Sentinel-2 tem 10 m/pixel: os alvos por lote detectam mudanças a partir de ~300 m² (uma casa em lote comum fica no limite). A imagem do satélite não mostra a casa com nitidez; para ver o lote de perto, use a camada de alta resolução da Esri (imagem atual, sem data definida), o Google Maps e o CBERS-4A de 2 m.
- Revisão visual dos alvos (sem vistoria de campo): no recorte de teste, a maioria dos alvos não sazonais mostra telhado claro novo; os sazonais são telhados que já existiam. A taxa real de acerto continua desconhecida.
- O CBERS-4A tem poucas aquisições recentes sobre Campo Grande (uma cena útil em 2026); sem ela, a confirmação fica PENDENTE.
- No auge da estiagem, pasto e terreno baldio secando ainda geram falsos positivos na triagem. A confirmação rebaixa os que se repetem na mesma época de anos anteriores, mas não todos.
- Os pontos dos bairros são coordenadas aproximadas, e cada análise cobre um recorte de ~1,2 × 1,3 km ao redor do ponto.

## Fontes

- Imagens: Copernicus Sentinel-2 (ESA), via [Microsoft Planetary Computer](https://planetarycomputer.microsoft.com/).
- Endereços: © OpenStreetMap contributors (Nominatim).
- Mapa de alta resolução: Esri World Imagery (Esri, Maxar, Earthstar Geographics), carregado no navegador de quem usa o painel.
- Cadastro: Prefeitura de Campo Grande / SISGRAN (PLANURB), cadastro territorial de imóveis, consultado lote a lote.
- Confirmação: CBERS-4A WPM (INPE), via [catálogo STAC do INPE](https://data.inpe.br/stac/browser/).
