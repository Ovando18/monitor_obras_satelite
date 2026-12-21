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
| ❌ **NÃO CONFIRMADO** | O CBERS "depois" mostra a área igual ao "antes" (vegetação ou uso inalterado) |
| ⚠️ **INCONCLUSIVO** | Imagens existem, mas com nuvem, borda ou co-registro ruim, ou a medição fica entre 20% e 50% |
| ⏳ **PENDENTE** | Ainda não há cena CBERS "depois" dentro do limite de 12 meses. É o caso atual de todas as detecções de ago–dez/2026. |

Regras de prioridade:
- ALTA ou MÉDIA **não confirmadas** caem um nível e recebem a anotação.
- **CONFIRMADO** fica marcado no relatório como "verificado a 2 m".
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
| 3 | Medição, classificação e painel visual | Testes de status |
| 4 | Validação real em 2025 | Taxa de confirmação medida e limiares ajustados |
| 5 | Integração no app e no relatório | Teste de ponta a ponta no navegador sem erros |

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

## Fontes

- Catálogo STAC do INPE: <https://data.inpe.br/bdc/stac/v1/> e <https://data.inpe.br/stac/browser/collections/CB4A-WPM-PCA-FUSED-1>
- Satélite CBERS-4A (INPE): <https://data.inpe.br/dados/satelite-cbers-4a/>
- Nova coleção fusionada de 2 m (INPE): <https://data.inpe.br/nova-colecao-de-imagens-fusionadas-de-alta-resolucao-espacial-do-satelite-sensor-cbers-4a-wpm/>
- Status da missão (eoPortal): <https://www.eoportal.org/satellite-missions/cbers-4a>
