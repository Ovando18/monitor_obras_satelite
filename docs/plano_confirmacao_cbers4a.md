# Plano — Etapa de confirmação com CBERS-4A (WPM, 2 m)

*Situação em 21/12/2026. Os números deste plano foram medidos no catálogo STAC do INPE nesta data e não foram tirados de documentação.*

## 1. Objetivo

O Sentinel-2 (10 m, revisita de ~5 dias) continua sendo a **triagem**: ele aponta *onde* algo mudou. O CBERS-4A entra como **confirmação** das manchas MÉDIA e ALTA e cumpre três funções:

1. **Evidência visual a 2 m** para o fiscal: antes e depois, no nível de lote e de edificação.
2. **Segunda opinião independente** (outro satélite, outro sensor, outra data), para reduzir falsos positivos.
3. **Resolver dúvidas específicas**, ampliando a janela de tempo (regra da seção 4).

O CBERS-4A **não substitui** a triagem. Ele não tem revisita suficiente para isso (seção 2).

## 2. O que existe de fato sobre Campo Grande (medido)

Catálogo: `https://data.inpe.br/bdc/stac/v1/`, licença CC BY 4.0.

| Coleção | Conteúdo | Formato | Recorte de 1,2 km |
|---|---|---|---|
| `CB4A-WPM-PCA-FUSED-1` | RGB fusionado a **2 m** (PCA) | **COG** (blocos 512×512, com overviews) | **~5 s** |
| `CB4A-WPM-L4-DN-1` | PAN 2 m + azul, verde, vermelho e NIR a 8 m, ortorretificado, DN de 10 bits | GeoTIFF **em faixas** (não COG) | PAN: **~146 s**; cada banda de 8 m: **~10 s** |

**Cadência sobre os 12 bairros**, contando só cenas cujo contorno contém o bairro (as da órbita 214/138 tocam a área mas não cobrem nenhum):

| Ano | Cenas L4 | Cenas fusionadas |
|---|---|---|
| 2020–2022 | 18–27/ano | — |
| 2023–2025 | 11–17/ano | 3–7/ano |
| **2026** | **4 no catálogo, 1 útil (15/01)** | **1 (15/01)** |

- Órbitas úteis: **213/139** e **214/139**. A revisita nominal é de 31 dias.
- Meses com mais cenas: **abril a setembro** (estiagem). Entre outubro e março há poucas (nuvens).
- **O catálogo não informa cobertura de nuvens** (`eo:cloud_cover = null`). A verificação precisa ser feita por nós.
- Os DN não são calibrados: 10 bits, com saturação em 1023 observada sobre telhados claros. **Não existe produto de reflectância de superfície para o WPM** (só para MUX e WFI).

**Consequência direta:** na janela padrão (22/08 a 20/12/2026) **não há nenhuma cena CBERS-4A** sobre os bairros, e no último ano inteiro há uma só (15/01/2026). Para as detecções atuais, o CBERS hoje só consegue fornecer o **"antes"**. O "depois" ainda não existe.

![Exemplo: Vila Nasser](cbers_vila_nasser_exemplo.png)

*Vila Nasser: CBERS-4A fusionado (15/01/2026) ao lado do Sentinel-2 e da mancha MÉDIA detectada. O registro geométrico confere, e as casas são visíveis como blocos de 10 a 15 m. A fusão PCA gera artefatos de cor em blocos: serve como evidência visual, não para calcular índices.*

## 3. Fluxo da confirmação (por mancha)

1. **Recebe** a mancha detectada pelo Sentinel-2: contorno, área, tipo de indício e o **intervalo provável de início da mudança**, entre a última cena "antes" e a primeira "depois".
2. **Busca cenas CBERS-4A** cujo contorno contenha a mancha mais uma margem de 100 m:
   - **"Antes"**: anterior ao início provável da mudança.
   - **"Depois"**: posterior ao início provável, até hoje.
3. **Controle de qualidade de cada recorte**, já que o catálogo não informa nuvens:
   - pixels sem dado (borda da cena) acima de 5% → recorte descartado;
   - nuvem/névoa: brilho alto e saturação baixa em manchas contínuas, além de comparação com o Sentinel-2 da data mais próxima;
   - **co-registro**: deslocamento medido por correlação de fase contra o Sentinel-2. Acima de 10 m (5 px), o recorte é corrigido; se não for possível corrigir, é marcado como incerto.
4. **Medição** dentro da mancha, comparando antes e depois:
   - fração **vegetada** (vermelho e NIR do L4 a 8 m);
   - fração de **solo exposto** (relação vermelho/verde alta e NIR baixo);
   - fração de **cobertura nova** (pixels claros e não vegetados no fusionado de 2 m).
5. **Classifica** a confirmação (seção 5) e **gera o painel visual**: CBERS antes, CBERS depois, Sentinel-2 com a mancha e zoom de 240×240 m.

Leitura rápida primeiro: o **fusionado** (5 s) atende ao visual. O **L4 vermelho e NIR** (~20 s) só é lido quando precisa medir vegetação. O **PAN do L4** (146 s) só entra quando não existe fusionado para a data.

## 4. Regra da janela de tempo (4 meses → até 12 meses)

**Padrão:** a mesma janela de 4 meses da triagem.

**Ampliação só para dúvidas específicas**, sempre **mancha a mancha** e nunca para o painel inteiro. A ampliação é progressiva, **4 → 6 → 9 → 12 meses**. Para no primeiro degrau que resolve a dúvida e nunca passa de 12 meses.

### O que conta como "dúvida"

| Código | Situação | O que a ampliação busca |
|---|---|---|
| **D1 — sem imagem** | Não há cena CBERS limpa de "antes" ou de "depois" na janela | Recuar o "antes" até achar uma cena limpa. O "depois" só pode ir até hoje. |
| **D2 — limítrofe** | Área a ±20% de um limiar (1.000 m², 3.500 m² ou 1 ha), ou NDVI final entre 0,20 e 0,30 | Mais datas para ver se a mancha cresce, se estabiliza ou se some. |
| **D3 — sazonal** | Mudança começou na estiagem (jun–out) em pasto ou terreno vago | **Mesma estação do ano anterior** (a janela de 12 meses permite isso): se a área já ficava assim no ano passado, é sazonal. |
| **D4 — divergência** | Sentinel-2 e CBERS discordam (um vê mudança, o outro não) | Outra cena CBERS para desempatar. |
| **D5 — qualidade** | Recorte com nuvem, borda ou co-registro incerto | Outra data dentro do limite. |

A ampliação também vale para o **Sentinel-2 da mancha em dúvida**. A janela de 12 meses permite a comparação **ano contra ano na mesma estação**, que cancela a fenologia (capim seco, pasto) e é o melhor teste para D3.

Todo relatório registra: **janela usada** (4, 6, 9 ou 12 meses), **código da dúvida** e **datas das cenas** de cada satélite.

## 5. Resultado da confirmação

| Status | Critério |
|---|---|
| ✅ **CONFIRMADO** | No CBERS, "antes" vegetado ou vago e "depois" com solo exposto ou cobertura nova em ≥ 50% da mancha |
| ❌ **NÃO CONFIRMADO** | Duas imagens CBERS "depois" mostram a área igual ao "antes" (≤ 20% da mancha); ou o CBERS viu a mudança e depois a área voltou ao que era (temporária); ou o Sentinel-2 mostra que a área já tinha esse aspecto na mesma época de 1 ou 2 anos antes (sazonal, decide mesmo sem CBERS) |
| ⚠️ **INCONCLUSIVO** | Imagens existem, mas com nuvem, borda ou co-registro ruim, ou a medição fica entre 20% e 50% |
| ⏳ **PENDENTE** | Ainda não há cena CBERS "depois" dentro do limite de 12 meses. É o caso atual de todas as detecções de ago–dez/2026. |

Regras de prioridade:
- ALTA ou MÉDIA **não confirmadas** caem um nível e recebem a anotação.
- **CONFIRMADO** fica marcado no relatório como "confirmado pelo CBERS-4A". A medição usa o L4 reamostrado a 10 m; o fusionado de 2 m é para conferência visual.
- **PENDENTE não muda a prioridade**: a vistoria continua valendo pela triagem.

## 6. Mudanças no app

- **Novo módulo `cbers.py`**, com o mesmo padrão do `analise_obras.py`: sem Streamlit, testável, com novas tentativas (`com_tentativas`) e cache por cena e recorte.
- **No painel**: em cada bairro MÉDIA ou ALTA, uma seção "Confirmação CBERS-4A" com status, datas, janela usada, motivo da ampliação e o painel visual.
  - **ALTA**: o quick-look fusionado (5 s) é carregado automaticamente.
  - **MÉDIA**: botão "Confirmar com CBERS-4A", para não alongar a análise principal.
- **Relatório CSV/HTML**: novas colunas *Status CBERS*, *Data antes*, *Data depois*, *Janela (meses)* e *Dúvida*.
- **Rede**: o deploy precisa alcançar `data.inpe.br`. É público, sem chave.

## 7. Validação antes de entrar em produção

1. **Testes unitários com recortes gravados** (`tests/fixtures/`, poucos KB), sem rede: regra da janela (degraus 4/6/9/12, nunca passar de 12, "depois" nunca no futuro), regras de status, controle de qualidade e co-registro com deslocamento conhecido.
2. **Validação real em 2025**, período com boa cobertura CBERS (fusionados de 12/12 bairros em 07/05, 07/06, 08/07 e 13/09/2025):
   - rodar a triagem Sentinel-2 em abr–set/2025;
   - confirmar cada mancha com CBERS antes e depois;
   - medir a **taxa de confirmação** da triagem, que hoje não conhecemos.
3. **Revisão visual** de todas as manchas da validação, com uma planilha de resultado (confirmado, falso positivo, indeterminado) para calibrar os limiares da seção 5.
4. **Teste de ponta a ponta no navegador**, como nas etapas anteriores, incluindo o caso PENDENTE.

## 8. Riscos

| Risco | Impacto | Mitigação |
|---|---|---|
| **Lacuna de aquisições em 2026** (1 cena útil no ano) e satélite além da vida útil projetada (lançado em 2019, projetado para 5 anos) | Confirmação fica PENDENTE por meses | Status PENDENTE explícito; a triagem continua valendo; deixar o módulo genérico para outra fonte de alta resolução no futuro |
| Catálogo sem cobertura de nuvens | Recortes nublados tratados como válidos | Controle de qualidade próprio (seção 3) e comparação com Sentinel-2 |
| L4 não é COG | Leitura do PAN lenta (~2,5 min) | Priorizar o fusionado (COG); PAN só como último recurso; cache |
| DN sem calibração, saturação em 1023 | Índices absolutos não comparáveis entre datas | Só frações relativas dentro do recorte, nunca limiares absolutos de DN |
| Artefatos da fusão PCA | Cores falsas em blocos | Fusionado só para visual; medição no L4 a 8 m |
| Janela de 12 meses mistura estações | Falso "confirmado" por sazonalidade | Comparação na mesma estação (D3) |

## 9. Fases

| Fase | Entrega | Critério de pronto |
|---|---|---|
| 1 ✅ | `cbers.py`: busca por contorno, leitura de recortes (fusionado e L4), cache e retentativas | Testes de leitura com recortes gravados |
| 2 ✅ | Regra da janela (D1–D5) e controle de qualidade | Testes unitários da janela e da qualidade |
| 3 ✅ | Medição, classificação e painel visual | Testes de status |
| 4 ✅ | Validação real em 2025 | Taxa de confirmação medida e limiares ajustados |
| 5 ✅ | Integração no app e no relatório | Teste de ponta a ponta no navegador sem erros |

### Fase 1 — concluída em 21/12/2026

- `cbers.py`:
  - `buscar_aquisicoes` busca no STAC do INPE com margem de 100 m, descarta cenas que só tocam a área e junta o fusionado e o L4 da mesma data e órbita em uma `Aquisicao`.
  - `ler_fusionado`, `ler_l4` e `ler_recorte` leem só os blocos necessários e reprojetam para EPSG:31981 numa grade alinhada à resolução, para que recortes de datas diferentes caiam nos mesmos pixels. Pixel sem dado vira NaN, e cada recorte informa a fração sem dado.
  - O cache em disco fica em `~/.cache/monitor_obras/cbers`, ou na pasta indicada por `MONITOR_OBRAS_CACHE`.
  - As novas tentativas usam o mesmo `com_tentativas` do app, sem repetir erros de programação.
- Medido sobre a Vila Nasser, num recorte de 1,3 km:
  - busca de 2025–2026: 7,6 s, com 6 aquisições (fusionados em 07/05, 07/06, 08/07 e 13/09/2025 e em 15/01/2026);
  - recorte fusionado de 2 m: 6,8 s;
  - vermelho e NIR do L4 a 8 m: 21,9 s.
- `tests/test_cbers.py`: 15 testes sem rede, com recortes reais gravados em `tests/fixtures/cbers` (112 KB). Um 16º teste compara o recorte gravado com o baixado do INPE e só roda com `CBERS_REDE=1`.
  - Cobrem a posição geográfica (um alvo conhecido cai no pixel certo, com erro de até 12 m) e o alinhamento entre L4 e fusionado.
  - Também cobrem bordas de cena, cache, falhas temporárias e erros de programação.
  - Introduzi 8 erros de propósito no módulo, um de cada vez, e cada um quebrou pelo menos um teste.

### Fase 2 — concluída em 21/12/2026

Novo módulo `confirmacao.py`:

- **`resolver_janela`:** aplica os degraus 4 → 6 → 9 → 12 meses à mancha e para no primeiro que resolve.
  - Nunca passa de 12 meses, e o "depois" nunca passa de hoje.
  - Cenas entre a última data Sentinel-2 "antes" e a primeira "depois" são ignoradas, porque não se sabe de que lado da mudança estão.
  - **D2** e **D3** vêm da triagem (`duvidas_da_triagem`). **D1** e **D5** surgem conforme há ou não cena aprovada. **D4** entra de fora, na Fase 3.
  - O controle de qualidade de cada aquisição roda só quando necessário e uma vez por aquisição. Vai da mais recente para a mais antiga.
  - O resultado registra a janela usada, as dúvidas, as que ficaram sem resposta e o histórico por degrau.
- **`avaliar_qualidade`:** devolve "aprovada", "incerta" (posição não verificável ou sem Sentinel-2 limpo; pode ser usada, mas leva a INCONCLUSIVO) ou "reprovada".
- **`criar_avaliador`:** liga tudo aos dados reais.
  - Lê um contexto de ~1,2 km do fusionado; quando não há fusionado, usa o vermelho, verde e azul do L4 a 10 m.
  - Busca o Sentinel-2 limpo em até 20 dias (`cbers.ler_referencia_s2`), com a mesma máscara de nuvem da triagem.
  - Mede as frações só na mancha mais a margem de 100 m.

**O que os dados reais mostraram** (79 recortes fusionados de 2025 a jan/2026 nos 12 bairros, comparados com o Sentinel-2 da data mais próxima):

| Achado | Consequência no controle de qualidade |
|---|---|
| O contorno do fusionado no catálogo é um retângulo aproximado: em 11/04, 12/06 e 13/07/2025 ele "cobre" vários bairros, mas o recorte vem 100% sem dado | Teste de sem dado na região (≤ 5%), além do teste de contorno |
| CBERS deslocado tipicamente 7–10 m em relação ao Sentinel-2, com padrão por data (ex.: ~8,5 m para oeste em 07/05 e 08/07/2025) | Correção só acima de 10 m. Medida pouco confiável (pico fraco, valor > 40 m ou metades norte e sul discordando > 10 m) → "incerta" |
| 07/06/2025 tem névoa na cena toda; 13/09/2025 tem cúmulos com sombras; 15/01/2026 tem uma nuvem grande sobre as Moreninhas | Nuvem e sombra por comparação com o Sentinel-2: o CBERS é previsto pela mediana por faixa de brilho do Sentinel-2, e o resíduo acima de 0,35 (nuvem) ou abaixo de −0,30 (sombra), em unidades da faixa P10–P90 do CBERS, em manchas ≥ 1.000 m², é nuvem ou sombra. Reprovado se nuvem + sombra > 10% da região |
| Telhados cerâmicos e galpões claros parecem mais claros no CBERS | Manchas < 1.000 m² não contam, e os pixels mais extremos do Sentinel-2 não são julgados. Sobra 1–4% de falso alarme em áreas industriais, sempre para o lado conservador |
| O Sentinel-2 de referência às vezes tem nuvem fina que a SCL não marca (Jardim dos Estados, 12/01/2026) | A referência usa a máscara da triagem e os pixels encobertos ficam fora da comparação. Referência encoberta na região → "incerta" |
| A relação azul/vermelho não separa a cena com névoa das limpas | O teste de "cor anômala" foi descartado. A cor do fusionado continua só para visualização; a medição (Fase 3) usa o L4 |

**Resultado nas 79 cenas:**
- 07/05 e 08/07/2025: aprovadas nos 12 bairros.
- 07/06/2025: reprovada nos 12.
- 13/09/2025: reprovada em 9 de 9.
- 15/01/2026: aprovada em 10 de 12; reprovadas Moreninhas (nuvem) e Santo Amaro (borda).
- Cenas vazias: todas reprovadas.

As grades de saída passam a ter bordas em múltiplos de 40 m, para que 2, 8 e 10 m tenham a mesma origem (1 pixel de 10 m = 5×5 pixels de 2 m). A chave do cache inclui a grade.

**Testes** (`tests/test_confirmacao.py`, 41 testes, sem rede):
- Regra da janela, com os limites de 12 meses e de hoje.
- Seis casos reais gravados em `tests/fixtures/qualidade` (508 KB): limpa, cúmulos, nuvem grande, névoa, só sombras e referência nublada.
- Co-registro, com deslocamento conhecido e correção.
- Borda, referência encoberta e posição não verificável.
- 15 erros introduzidos de propósito no módulo, todos pegos.

Com `CBERS_REDE=1`, um teste real reproduz a janela retroativa na Vila Nasser:
- Uma mancha simulada em junho/2025 resolve com 6 meses (D1).
- Antes: 07/05/2025. Depois: 13/08/2025 (só L4).
- A cena de 13/09/2025 é pulada por ter 46% de nuvem.

Para uma mancha de hoje, a janela vai a 12 meses e fica **pendente** com o "antes" de 15/01/2026.

### Fase 3 — concluída em 21/12/2026

**Da triagem para a confirmação** (`analise_obras.py`):
- `extrair_manchas` transforma a máscara da triagem em manchas com contorno (UTM 21S), área, última data "antes", primeira data "depois" e NDVI antes/depois.
- `criterios_mudanca` é a regra de mudança por pixel (supressão de vegetação ou exposição de solo). A triagem Sentinel-2 e a confirmação CBERS usam **a mesma função**, para que "confirmar" signifique ver a mesma coisa com outro satélite.

**Medição** (`confirmacao.py`):
- Lê vermelho, verde, azul e NIR do L4 a 10 m, na mesma grade do Sentinel-2.
- Co-registra o L4 com o Sentinel-2 limpo da mesma época e corrige o deslocamento.
- Calibra cada banda do L4 para reflectância comparando com o Sentinel-2, **só fora da mancha** (dilatada) e só em pixel limpo. Com menos de 300 pixels de calibração, a data não é medida.
- Mede a fração da mancha com mudança e a fração observável nas duas datas.

**Decisão** (`decidir_status`, função pura):

| Situação | Status |
|---|---|
| Sem imagem "depois" aprovada em até 12 meses | ⏳ PENDENTE |
| Sem "antes", sem L4, < 50% da mancha observável, ou posição não verificável | ⚠️ INCONCLUSIVO |
| Mudança em ≥ 50% da mancha | ✅ CONFIRMADO |
| ...mas a área já era assim na mesma estação do ano anterior (D3) | ❌ NÃO CONFIRMADO (sazonal) |
| ...e não há imagem da estação anterior para descartar efeito sazonal (D3) | ⚠️ INCONCLUSIVO |
| Mudança em ≤ 20%: busca outra imagem depois (D4) | ❌ NÃO CONFIRMADO só se as duas ficarem ≤ 20%; se discordarem ou não houver a segunda, ⚠️ INCONCLUSIVO |
| Entre 20% e 50% | ⚠️ INCONCLUSIVO |

A prioridade final (`prioridade_final`) cai um nível quando NÃO CONFIRMADO, recebe "confirmado pelo CBERS-4A" quando CONFIRMADO, e não muda nos outros casos.

**Painel** (`figura_confirmacao`): três quadros com o contorno da mancha — CBERS antes (2 m), CBERS depois (2 m, ou L4 calibrado em cores naturais), Sentinel-2 da época — e a janela, as dúvidas e a medição no rodapé. Quando não há CBERS depois, o terceiro quadro mostra o Sentinel-2 em que a mudança apareceu.

**Resultado real** — triagem Sentinel-2 de 15/04 a 15/08/2025 nos 12 bairros, confirmada como se hoje fosse 31/08/2025 (`docs/cbers_confirmacao_2025.png`):

| Mancha | Triagem | CBERS-4A | Janela |
|---|---|---|---|
| Vila Nasser, 1.500 m² | MÉDIA | ✅ CONFIRMADO, 100% (07/05 → 13/08/2025) | 9 meses (D2) |
| Moreninhas, 1.500 m² | MÉDIA | ✅ CONFIRMADO, 93% | 4 meses |
| Rita Vieira, 2.700 m² | MÉDIA | ⚠️ INCONCLUSIVO, 11%, sem segunda imagem depois | 12 meses (D3, D4) |
| Coophavila II, 3.500 m² | ALTA | ⏳ PENDENTE: sem CBERS limpo depois de 21/07 | 12 meses |
| Coophavila II, 1.200 m² | ALTA | ⏳ PENDENTE | 12 meses |

No Rita Vieira, a única imagem "antes" aprovada para a região é a de 07/06/2025, com névoa, e nela a área já parece solo exposto. O CBERS não vê a mudança que o Sentinel-2 viu, mas sem uma segunda imagem depois o sistema não descarta a detecção — o que é o comportamento desejado.

**Testes** (`tests/test_confirmacao_fase3.py`, 30 testes, sem rede):
- Manchas extraídas de uma triagem sintética, com área, contorno e datas.
- Calibração: recupera ganhos e deslocamento conhecidos, ignora a mancha e as nuvens, recusa com poucos pixels.
- Medição: fração de mudança, fração observável, supressão e exposição.
- Tabela de status (14 casos) e prioridade final.
- Orquestração com avaliador e medidor falsos: CONFIRMADO, PENDENTE, D4 com uma e duas imagens depois, sazonal, imagem incerta, sem L4, e cada data avaliada e medida uma só vez.
- Painel com e sem imagem depois.
- 22 erros introduzidos de propósito: 21 pegos. O que escapou é equivalente (a escolha da segunda imagem depois entre várias nunca acontece, porque o controle de qualidade para ao achar duas).

Suíte completa: 125 testes sem rede e 5 com rede, todos passando.


### Fase 4 — concluída em 21/12/2026

**Como foi feita:**
- Triagem Sentinel-2 em 5 janelas de 4 meses (set/2024 a dez/2025) nos 12 bairros: **15 manchas** (a janela ago–dez/2025 não achou nenhuma).
- Confirmação de cada mancha em dois modos: **no dia da triagem** (o que o app teria mostrado) e **7 meses depois** (com mais imagens CBERS).
- **Revisão visual** de todas as manchas com uma ficha: CBERS de 2 m antes/depois e Sentinel-2 antes, depois, 45 dias depois e um ano antes, com o contorno. Planilha em `docs/validacao_2025.csv`; exemplos em `docs/validacao_2025_exemplos.png`.
- Não há vistoria de campo: o rótulo é a minha leitura das imagens, e 3 manchas ficaram "incerto".

**Resultado da revisão:** 1 obra real (terraplanagem em Moreninhas), 3 incertas e **11 falsas**. Das falsas, 8 são o mesmo fenômeno: **lote roçado, queimado ou com capim seco na estiagem**, que na mesma época do ano anterior já tinha esse aspecto e volta a ficar verde nas chuvas. As outras são uma roçada temporária em dezembro e duas manchas sem mudança visível a 2 m.

**O que isso mostrou sobre a confirmação da Fase 3:** o CBERS-4A, olhando na mesma época, vê a mesma coisa que o Sentinel-2. Ele confirma que **a mudança aconteceu**, mas não que **é obra**. No modo "no dia da triagem", a Fase 3 confirmou 2 manchas falsas (o mesmo lote sazonal da Vila Nasser, em duas janelas).

**Regras novas** (`confirmacao.py`):
1. **Teste sazonal com o arquivo Sentinel-2** (`medir_sazonal_s2`): mede a mudança na mancha entre a mesma época de 1 e 2 anos antes (± 25 dias) e a primeira data "depois". Se a menor delas for ≤ 20%, a área já era assim: **NÃO CONFIRMADO (sazonal)**. Vale para todas as manchas e não depende do CBERS — o que importa, porque em 2026 quase não há cenas CBERS.
2. **Mudança temporária:** se o CBERS viu a mudança numa imagem e, numa imagem mais recente, a área voltou ao que era, **NÃO CONFIRMADO (temporária)** — obra não desfaz. Antes isso ficava INCONCLUSIVO ("discordam").

**Antes e depois das regras novas** (15 manchas):

| Revisão visual | Fase 3, no dia da triagem | Fase 4, no dia da triagem | Fase 4, 7 meses depois |
|---|---|---|---|
| Real (1) | CONFIRMADO | CONFIRMADO | CONFIRMADO |
| Incerta (3) | 2 PENDENTE, 1 INCONCLUSIVO | 2 PENDENTE, 1 INCONCLUSIVO | 3 NÃO CONFIRMADO |
| Falsa (11) | **2 CONFIRMADO**, 1 NÃO CONFIRMADO, 8 PENDENTE | **8 NÃO CONFIRMADO**, 3 PENDENTE | 9 NÃO CONFIRMADO, 2 INCONCLUSIVO |

- Nenhuma mancha falsa é mais "confirmada", e a obra real continua confirmada nos dois modos.
- As 3 incertas viram NÃO CONFIRMADO 7 meses depois porque duas imagens CBERS posteriores não mostram mudança. Em Chácara Cachoeira/Carandá, a imagem "antes" é de setembro (seca) e a "depois" de julho (seca), então as duas mostram o mesmo capim seco; o resultado pode estar certo, mas a comparação é entre estações iguais e não diz muito.

**Limiares:** os de status (50% / 20%) ficaram como estavam: as medições do CBERS caíram longe deles (0–12% ou 93–100%), com uma única exceção de 26%. O limiar sazonal ficou em 20%: as manchas sazonais deram 0–6%, e a obra real 93–100%. Subir para 50% pegaria mais uma falsa (46%), mas com uma única obra real na amostra não há como medir o custo disso, então mantive o valor mais conservador. A amostra é pequena (15 manchas, 1 obra) — os números são indicativos, não uma taxa estatística.

**Período atual (ago–dez/2026):** das 5 manchas MÉDIA, a da Coophavila II passa a NÃO CONFIRMADO (sazonal: em 24/10/2025 o lote já estava assim). As outras 4 ficam PENDENTE (sem CBERS depois de 15/01/2026). Vila Nasser e Chácara Cachoeira continuam com solo exposto em dezembro, já nas chuvas, o que é um bom sinal de obra.

**Bug encontrado:** duas threads lendo o mesmo recorte gravavam o mesmo arquivo temporário do cache e uma derrubava a outra (`FileNotFoundError`). Isso também aconteceria no app com dois usuários simultâneos. O cache agora usa um nome temporário único; há um teste que força 6 gravações simultâneas e falha no código antigo.

**Testes:** 12 testes novos (regras sazonal e temporária, leitor Sentinel-2 falso, cache concorrente) e um teste com rede que reproduz o lote sazonal da Vila Nasser e a obra de Moreninhas. 12 erros introduzidos de propósito, todos pegos. Suíte: 137 testes sem rede e 6 com rede, todos passando.


### Fase 5 — concluída em 21/12/2026

**No painel** (`app.py`):
- A triagem agora guarda as manchas de cada bairro, com contorno, e o transform da grade do Sentinel-2.
- **Bairros ALTA** são confirmados automaticamente depois da triagem. **MÉDIA**: botão "🛰️ Confirmar com CBERS-4A" em cada bairro, ou a opção "Confirmar também os bairros MÉDIA automaticamente" na barra lateral (vale também depois da análise, sem refazer a triagem).
- São verificadas as **3 maiores manchas** de cada bairro, em paralelo (3 de cada vez). Uma mancha que falha (INPE ou Planetary Computer fora do ar) não derruba as outras: aparece um aviso com o botão "🔁 Tentar de novo", e a falha não fica em cache.
- **Prioridade final do bairro** (`resumo_bairro`): alguma mancha CONFIRMADA mantém a prioridade com a anotação; todas as manchas verificadas e NÃO CONFIRMADAS rebaixam um nível; nos outros casos a prioridade da triagem fica. Mapa, métricas, filtro "apenas Alta/Média" e ordenação usam a prioridade final.
- Em cada bairro, a seção "🛰️ Confirmação CBERS-4A" mostra, por mancha, o status, o motivo, as datas e o painel visual da Fase 3.

**No relatório:**
- Tabela de bairros com as colunas *Prioridade (triagem)*, *Confirmação CBERS-4A* e *Prioridade* (final).
- Nova tabela e novo CSV **"Manchas"**: coordenadas, datas da mudança no Sentinel-2, status, motivo, datas CBERS antes/depois, janela, dúvidas, mudança CBERS (%) e mudança vs. ano anterior (%).
- O HTML inclui as duas tabelas.

**Outras correções:** o catálogo do INPE só anuncia GET, então a busca passou a usar GET (sumiu o aviso `PystacClientWarning` no log). O painel do bairro continua aberto depois do clique em "Confirmar", mesmo quando o rótulo muda porque a prioridade caiu.

**Teste de ponta a ponta no navegador** (Chromium, 12 bairros, servidor local):

| Cenário | Resultado |
|---|---|
| Período atual (22/08 a 21/12/2026): análise, botão na Coophavila II e depois "confirmar todas as MÉDIA" | Coophavila II passa de MÉDIA para BAIXA (sazonal: em 24/10/2025 o lote já estava assim); as outras 4 MÉDIA ficam PENDENTE; métricas 0 ALTA / 4 MÉDIA; mapa com 4 laranja e 8 verdes |
| 01/06 a 01/10/2025, com um bairro ALTA | Coophavila II confirmada automaticamente: mancha de 7.600 m² PENDENTE e de 3.900 m² NÃO CONFIRMADA (sazonal); o bairro continua ALTA porque uma mancha ficou pendente |
| Downloads (bairros CSV, manchas CSV, HTML) nos dois cenários | Arquivos corretos; o HTML tem as duas tabelas |

Nenhum erro de JavaScript e nenhum erro no log do servidor. Uma confirmação leva cerca de 20 s na primeira vez; depois fica em cache enquanto o app estiver no ar.

**Para o Streamlit Cloud:** nada a configurar; o catálogo e as imagens do INPE são públicos (`data.inpe.br`). Os recortes ficam em disco na pasta temporária do servidor.

## Fontes

- Catálogo STAC do INPE: <https://data.inpe.br/bdc/stac/v1/> e <https://data.inpe.br/stac/browser/collections/CB4A-WPM-PCA-FUSED-1>
- Satélite CBERS-4A (INPE): <https://data.inpe.br/dados/satelite-cbers-4a/>
- Nova coleção fusionada de 2 m (INPE): <https://data.inpe.br/nova-colecao-de-imagens-fusionadas-de-alta-resolucao-espacial-do-satelite-sensor-cbers-4a-wpm/>
- Status da missão (eoPortal): <https://www.eoportal.org/satellite-missions/cbers-4a>
