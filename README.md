# TCC BX — Plano final (escopo A)

> [!TIP]
> <https://claude.ai/artifact/P2YWShJs7cjeNAv5uDhdR8#901befa0-d6f6>

PDF mais recente da `main`: <https://github.com/hellmrf/BIOX/releases/download/rascunho/TCC-rascunho.pdf>

O TCC passa a responder o que técnicas de bancada detectam em misturas BX — composição e envelhecimento natural — e com que limite. A base de dados fica congelada nas medidas até 22–23/10/2026 (13 semanas); não depende de novos experimentos.

## Como reproduzir

Todas as figuras e tabelas geradas do TCC saem dos dados brutos em `data/` (viscosidade, tensão superficial, FTIR, UV-Vis e TG):

1. Da raiz do repositório, rode `uv run data/analise_dados_brutos/bx_pipeline_dados_brutos.py`. É preciso ter `uv` e `pdftotext` (poppler-utils), e o script leva uns 20 s. Ele lê os brutos, refaz toda a estatística e grava:
   - `src/figuras/dados/`: os dados de cada figura (`<nome>_*.csv`) e os números escritos nelas (`valores.tex`);
   - `src/tabelas/`: as tabelas `tab_desempenho`, `tab_variacao` e `tab_pca_integrada`;
   - `data/analise_dados_brutos/conferencia_texto.csv`: cada número citado no texto com o valor recalculado e o estado (OK, DIVERGE ou VER).
2. Compile `src/main.tex` com `cd src && arara main.tex`. Cada figura é um arquivo pgfplots `src/figuras/<nome>.tex`, com o mesmo nome do `\label{fig:<nome>}` e da seção `fig:<nome>` do script.

As saídas do passo 1 são versionadas. Por isso o GitHub Actions compila o PDF sem rodar Python.

## Pergunta, título e hipóteses

Pergunta: em 13 semanas de armazenamento natural, quais técnicas de bancada (viscosidade, tensão superficial, FTIR, UV-Vis, TG) distinguem a composição das misturas BX e detectam envelhecimento acima do erro de medição?

Título, duas opções para a orientadora:

1. Sensibilidade de técnicas físico-químicas de bancada à composição e ao envelhecimento natural de misturas diesel–biodiesel (BX)
2. Composição sim, envelhecimento não: o que técnicas de bancada detectam em misturas diesel–biodiesel armazenadas por 13 semanas

Hipóteses:

- **H1 — Composição.** As propriedades seguem regras de mistura com o teor de biodiesel; FTIR e UV-Vis quantificam o teor. Já sustentada pelos dados.
- **H2 — Envelhecimento.** Em 13 semanas, à temperatura ambiente e em frasco fechado, as variações ficam abaixo da mudança mínima detectável (MDC) de cada técnica. O B0 é o controle negativo.
- **H3 — Artefatos.** Tendências aparentes e correlações entre propriedades vêm do sistema de medição, e verificações simples as identificam: linearidade da curva de fluxo, B0 como controle, branco do cristal, razões dentro do mesmo espectro.

MDC = 1,96 × √2 × s, com s = desvio-padrão residual entre semanas (modelo aditivo mistura + semana). É a menor diferença entre duas medidas que o laboratório consegue distinguir do ruído com 95% de confiança.

## Resultado em uma tabela

FTIR, UV-Vis e viscosidade medem bem a composição; nenhuma técnica mostra envelhecimento do B100 que se sustente contra o ruído e o controle B0. Esta tabela é o núcleo dos resultados e a Tabela 2 do TCC.

| Técnica | Menor diferença de teor que distingue (p.p. de biodiesel) | MDC | Variação do B100 no período (em MDC) | Veredito |
| --- | --- | --- | --- | --- |
| FTIR — área C=O (ATR) | 3,6 (validação cruzada: erro 1,8) | 0,23 | −0,7 | Melhor técnica para composição |
| UV-Vis — A450 | 5,5 | 0,082 | −2,1, degrau em 04/09 em todos os poços | Composição sim; queda vem do volume no poço |
| Viscosidade newtoniana, até 17/09 | 13 | 0,13 cP (≈4%) | −0,2 (7 semanas válidas) | Composição sim; dados de 25/09 em diante inválidos |
| TG — T50, sem corridas deslocadas | 29 | 21 °C | +0,3 (12 semanas, p = 0,56) | Composição sim; 31% das corridas deslocadas por artefato |
| Tensão superficial (anel) | 70 | 1,6 mN/m | −1,9, mas o B0 também cai; B100 − B0 não significativo (p = 0,18) | Só separa os extremos com o protocolo atual |
| FTIR — ombro C=O A1715/A1742 (oxidação) | — | 0,007 | +0,6, igual em todas as misturas | Oxidação não detectada |
| UV-Vis — forma A450/A400 (carotenoides) | — | 0,023 | 0,0 | Pigmento intacto |

No FTIR, OH (3200–3600 cm⁻¹), =C–H cis (3008 cm⁻¹) e trans C=C (968 cm⁻¹) também não mudam. Correlações entre técnicas: r = 0,56–0,99 com todas as misturas juntas, |r| ≤ 0,24 depois de retirar mistura e semana (crítico ≈ 0,27) — a associação é só composição. O TG agora cobre 12 datas (13/07–08/10); sem as corridas deslocadas, o T50 do B100 varia +6 °C (IC 95%: −17 a +36 °C), sem tendência. PCA dos espectros FTIR: o 1º componente explica 97% e é o teor de biodiesel; os seguintes são artefatos na região C–H.

## Sumário do texto

Os resultados se organizam por H1–H3; as figuras são geradas pelo pipeline (ver *Como reproduzir*). Meta: 30–40 páginas, 8 figuras, 4 tabelas.

| Seção | O que diz | Figuras e tabelas | Situação |
| --- | --- | --- | --- |
| 1. Introdução (\~3 p.) | BX e armazenamento; lacuna: monitorar envelhecimento natural com técnicas de bancada; pergunta e H1–H3 | — | A escrever |
| 2. Fundamentação | Autoxidação (curta); regras de mistura; marcadores FTIR e UV; repetibilidade e MDC; séries curtas (Theil–Sen, Mann–Kendall), paradoxo de Simpson, PCA | — | A escrever |
| 3. Parte experimental, como executada | 7 misturas, frasco único, alíquotas semanais, réplicas B10A–F; equipamentos e condições reais; tratamento de dados | F1 linha do tempo; Tabela 1 inventário | Confirmar no laboratório |
| 4.1 Composição (H1) | Viscosidade, FTIR, UV-Vis e TG seguem regras de mistura; tensão quase não separa B0–B50; PCA = teor de éster (97%) | F2 composição; F3 espectros e PCA | Pronto |
| 4.2 Desempenho das técnicas | Quanto de cada sinal é composição, dia ou ruído; MDC e menor diferença de teor | F7 partição da variância; Tabela 2 (a tabela acima) | Pronto |
| 4.3 Envelhecimento (H2) | Nenhum marcador do B100 passa de 1 MDC de forma que o B0 não acompanhe | F6 desvios em MDC; Tabela 3 tendências | Pronto |
| 4.4 Artefatos de medição (H3) | Offset do viscosímetro, falhas do anel, background do FTIR, caminho óptico na microplaca | F4 viscosidade; F5 tensão; S1–S3; Tabela 4 (abaixo) | Confirmar no laboratório |
| 4.5 Correlação entre propriedades | r = 0,75 entre viscosidade e tensão vem da composição; residual r = 0,15 (p = 0,27) | F8 Simpson | Pronto |
| 4.6 Recomendações de protocolo | O que um laboratório de controle deve medir, com que verificação e frequência | Tabela 4 | A escrever |
| 5. Conclusões | Resposta a H1–H3; limitações (um frasco por mistura, 13 semanas, sem referência lacrada); perspectivas | — | A escrever |

Tabela 4 — artefatos encontrados e a verificação que os pega:

| Técnica | Artefato | Como aparece | Verificação / correção |
| --- | --- | --- | --- |
| Viscosímetro | Offset de torque a partir de 25/09 | Curva de fluxo deixa de ser plana; todas as misturas e o B0 sobem 13–24% | Exigir curva τ × γ̇ linear pela origem; autozero; óleo padrão no dia; usar a inclinação, não um ponto |
| Viscosímetro | Banho não registrado | Coluna Bath = EEEE; sonda 18–31 °C sem efeito nos valores | Registrar a temperatura do banho em cada corrida |
| Tensão (anel) | Leituras impossíveis ou muito baixas | 103–106 mN/m (4 vezes); 15,0, 15,9 e 21,7 mN/m | Triplicata com anel flambado; aceitar só se dp < 0,3 mN/m |
| Tensão (anel) | Sensor de temperatura travado | T = 40,00 exato a partir de 29/09 | Conferir sensor; anotar T do banho |
| FTIR HATR | Background com resíduo de éster | Banda C=O negativa no B0 em 4 datas | Espectro do cristal limpo antes de cada amostra (linha reta) |
| FTIR | Resolução mudou em 23/09 | Degrau na forma da C=O em todas as misturas | Fixar parâmetros de aquisição no método |
| UV-Vis (microplaca) | Amostra pura satura abaixo de \~360 nm | 232/270 nm inacessíveis | Diluir em solvente e usar cubeta de quartzo |
| UV-Vis (microplaca) | Volume no poço varia | A450 cai \~8% em 04/09 em todos os poços | Usar razões dentro do espectro (A450/A400) ou volume aferido |
| TG | Curvas deslocadas a partir de 13/08 | 26 de 84 corridas, em todas as misturas e no B0: T50 25–94 °C menor e quase sem resíduo a 400 °C | Mesmo cadinho, tampa, vazão e massa (15 ± 1 mg) em toda corrida; repetir quando o B0 sair da faixa |

## Pendências com o laboratório

Nenhuma muda a conclusão; todas mudam frases da Parte experimental ou da discussão dos artefatos. Vale perguntar tudo de uma vez à Isabela e a quem operou cada equipamento.

- [ ] Viscosidade: a que temperatura foi medida? Os valores (B100 3,52 cP; B0 2,45 cP) batem com a literatura a 40 °C, mas o banho não foi registrado.
- [ ] Viscosímetro: o que mudou entre 17/09 e 25/09 (spindle, autozero, limpeza do copo, operador)?
- [ ] FTIR: por que a resolução passou de 2 para 4 cm⁻¹ em 23/09?
- [ ] Réplicas B10A–F: são preparos independentes, com os mesmos lotes de diesel e biodiesel? O FTIR estima 7–9% de biodiesel nas B10A/B/C, contra 11% no B10 principal.
- [ ] Tensão: a pasta de 21/09 está vazia, e o B0 de 28/09 na planilha (24,83 mN/m) não tem arquivo bruto; o bruto de 29/09 deu 103,7.
- [ ] Biodiesel: matéria-prima e se tem antioxidante — isso ajuda a explicar a estabilidade em 13 semanas.
- [ ] UV-Vis: volume pipetado por poço e se mudou em 04/09.
- [ ] TG: o que mudou a partir de 13/08 (cadinho, tampa, vazão de ar, como a amostra foi colocada)? 31% das corridas saem deslocadas, inclusive no B0.
- [ ] Armazenamento: frasco (vidro âmbar?), volume inicial, temperatura da sala, quantas vezes cada frasco foi aberto por semana.

## Cronograma proposto

Seis semanas até a entrega, supondo 07/12 (a confirmar com a orientadora); as datas abaixo são proposta, ajustáveis.

- [ ] Até 03/11 — respostas às pendências do laboratório; base congelada
- [ ] Até 10/11 — Parte experimental e Resultados 4.1–4.3 redigidos
- [ ] Até 17/11 — Resultados 4.4–4.6 e Conclusões
- [ ] Até 24/11 — Introdução e Fundamentação enxutas; versão completa para a orientadora
- [ ] Até 01/12 — revisão da orientadora incorporada
- [ ] 07/12 — entrega

Opcional, meio dia de bancada: medir um óleo padrão e as 7 misturas no viscosímetro depois de autozero e checagem do spindle. Se as curvas voltarem a ser planas, o artefato fica comprovado como instrumental — um parágrafo a mais, sem mudar o escopo.

## O que sai do projeto original

Tudo abaixo vira perspectiva em uma frase nas Conclusões; nada disso tem dados ou cabe no prazo.

- “Causalidade” → “associação e limites de detecção”: um frasco por mistura e dados observacionais não sustentam causalidade.
- PLS, PLS-DA e redes neurais: não há classes de envelhecimento nem variação temporal real para modelar.
- ANOVA de dois fatores com Tukey: sem réplicas a interação mistura × tempo não é testável; entram o modelo aditivo, Theil–Sen e Mann–Kendall.
- UV 232/268 nm: inacessível na microplaca com amostra pura; entra a região visível (carotenoides).
- Cinética de TG (energia de ativação): exige várias taxas de aquecimento; o TG entra com T10, T50 e T90.
- Calor de combustão, condutividade, massa específica, acidez, Rancimat e PetroOxy: sem dados.

O diagnóstico inicial de 27/10, feito só com a planilha, continua na segunda aba; os números dele que mudaram com os dados brutos estão corrigidos aqui.
