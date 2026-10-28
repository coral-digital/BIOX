# PCA de viscosidade e tensão superficial

## Executar no MATLAB

Salve `analise_visc_ts.m` em uma pasta, abra essa pasta no MATLAB e execute:

```matlab
R = analise_visc_ts;
```

Selecione a planilha quando aparecer a janela. Ou informe diretamente:

```matlab
arquivo = 'D:\Rita\OneDrive\RITA _ UFMG\diversos\ISABELA_JULIO\Corr_VISCxTS.xlsx';
R = analise_visc_ts(arquivo, 'ambos');
```

Requisito: MATLAB R2020b ou posterior, com Statistics and Machine Learning Toolbox. Os resultados são gravados na subpasta `resultados_visc_ts` da pasta atual. Não altera a planilha original. As unidades das duas medidas não foram informadas, por isso os eixos não inventam unidades.

Para selecionar o agrupamento e os parâmetros:

```matlab
R = analise_visc_ts(arquivo, 'concentracao', 'resultados_concentracao', 5000, 3);
R = analise_visc_ts(arquivo, 'tempo', 'resultados_tempo', 5000, 3);
```

Os dois últimos argumentos são o número de reamostragens e o comprimento do bloco temporal (número de datas consecutivas). Semente aleatória fixa: 20261023. Como há apenas 12 datas, avalie a sensibilidade com blocos 2, 3 e 4, em pastas diferentes, sem escolher o bloco pelo menor p-valor. Para a comparação por tempo, o comprimento do bloco não é utilizado.

## Dados considerados

As abas B0, B10, B20, B30, B40, B50 e B100 contêm 12 datas cada: 84 pares de medidas entre 27/07/2026 e 12/10/2026. Bxx significa xx% de biodiesel em diesel, conforme informado pela usuária. B0 é diesel puro e B100, biodiesel puro. Cada série acompanha a mesma amostra no tempo.

O programa lê as três primeiras colunas de cada aba: data, viscosidade e tensão superficial. Descarta apenas linhas sem data (como a linha de correlação `r`). Não exclui valores discrepantes. Interrompe em caso de medidas ausentes, datas desalinhadas ou duplicatas mistura/data, para não emparelhar observações incorretamente.

A aba Global não é utilizada: contém somente as oito primeiras datas por mistura, e os pares de tensão de B100 diferem dos registrados na aba B100. Por exemplo, Global!B50 contém 26,23 e B100!C2 contém 27,88. Além disso, a média de tensão de B100 na aba Global utiliza um número de valores diferente da média de viscosidade. Não reproduza automaticamente os resumos dessa aba.

Confira B10!C13: tensão 14,99 em 12/10/2026. O valor é preservado. Se houver correção experimental documentada, corrija uma cópia da fonte e rode novamente; não remova o ponto apenas por mudar o resultado.

## PCA

Cada linha é uma combinação mistura/data. Apenas viscosidade e tensão entram no PCA, com média zero e desvio padrão um (z-score), para equilibrar escalas. Tempo e concentração são usados para colorir o mesmo espaço de escores. Não são entradas numéricas do PCA.

Com duas variáveis, há no máximo dois componentes: PC1 e PC2 juntos retêm 100% da variância. O PCA é descritivo, não um teste de separação de grupos, e sua proximidade visual não demonstra diferença estatística. Os coeficientes das cargas e os escores podem ter os sinais invertidos em outras implementações sem alterar a interpretação.

Saídas: `pca.png`, `pca_cargas.csv`, `pca_escores.csv`, `pca_variancia.csv`.

## Correlações: duas perguntas diferentes

- **Por concentração:** em cada mistura, viscosidade e tensão variam juntas ao longo das 12 datas? Uma linha por mistura, N = 12 medidas repetidas, não 12 réplicas independentes.
- **Por tempo:** em cada data, misturas com maior viscosidade também têm maior tensão? Uma linha por data, N = 7 misturas distintas.

Calcula Pearson (associação linear) e Spearman (associação monotônica baseada em postos). O gráfico de dispersão ajuda a avaliar linearidade e influência de pontos extremos. Não se testa normalidade para selecionar automaticamente um dos dois métodos.

A correlação global agrupa todas as misturas/datas e pode refletir a composição dos grupos. Também é fornecida uma correlação residual após retirar efeitos aditivos de mistura e data, por regressão com indicadores. Essa correlação residual é descritiva, não trata autocorrelação nem efeitos aleatórios e não mede causalidade.

## Reamostragem e testes exploratórios

Não se aplica o teste usual de Pearson nem o teste z de Fisher para grupos independentes, pois as amostras foram acompanhadas no tempo.

**Por concentração:** bootstrap de blocos circulares de datas, com comprimento padrão 3. Cada reamostragem usa os mesmos índices em todas as misturas, preservando a correspondência das datas e parte da dependência temporal. A circularidade pode ligar a última à primeira data. O método pressupõe uma dinâmica aproximadamente estacionária dentro de cada série; tendências e mudanças de regime podem invalidar essa aproximação. Com só 12 datas, a incerteza é pouco estimada.

**Por tempo:** bootstrap de trajetórias completas, reamostrando as sete misturas com reposição e mantendo todas as datas de cada trajetória juntas. Como as concentrações são níveis fixos escolhidos experimentalmente, esses intervalos e p-valores são somente uma análise de sensibilidade à composição empírica das misturas. Não são testes confirmatórios sobre uma população de concentrações. Sete trajetórias oferecem pouca informação para reamostragem.

Para cada correlação, a hipótese nula exploratória é coeficiente igual a zero. Para cada par de grupos, é igualdade dos coeficientes de Pearson: `DeltaPearson = r(grupo1) - r(grupo2)`. A diferença é calculada dentro de cada reamostragem conjunta. Uma correlação significativa em um grupo e não significativa em outro não demonstra diferença entre elas.

Os intervalos de 95% são percentis bootstrap marginais. Os p-valores bilaterais são aproximações por bootstrap centrado: proporção de desvios bootstrap, em módulo, pelo menos tão grandes quanto a estimativa observada, com correção +1. Não são testes exatos sob a hipótese nula. A correção de Holm é aplicada separadamente a: (a) Pearson e Spearman de todos os grupos de um agrupamento, conjuntamente; (b) todos os pares de Pearson daquele agrupamento. Não há correção conjunta envolvendo todos os arquivos nem intervalos simultâneos. Por isso um intervalo marginal pode excluir zero mesmo quando p_Holm não é menor que 0,05.

Reamostragens com variável constante geram correlação indefinida. `BootstrapValidos` informa o número utilizável. Com menos de 90% válidas, intervalos e testes são deixados indisponíveis (NaN). A coluna `EvidenciaExploratoria` indica apenas `p_Holm < 0,05`, sem interpretação confirmatória.

Sem réplicas independentes por concentração, efeito da concentração e particularidades da amostra não podem ser separados. Estes dados não sustentam um teste confirmatório de efeito de concentração. Para isso, obtenha réplicas independentes com identificador de amostra e planeje uma análise longitudinal com estrutura de dependência adequada.

## Arquivos de resultados

- `dados_utilizados.csv`: dados lidos, aba, porcentagem e linha original.
- `correlacoes_concentracao.csv` / `correlacoes_tempo.csv`: coeficientes, intervalos, p aproximados, ajuste de Holm e contagem de reamostragens válidas.
- `comparacoes_concentracao.csv` / `comparacoes_tempo.csv`: diferenças de Pearson entre pares, intervalos marginais e p aproximados ajustados.
- `dispersao_concentracao.png` / `dispersao_tempo.png`: gráficos por grupo com retas descritivas.
- `correlacao_global_descritiva.csv`: correlações agrupadas e residual.
- `analise_completa.mat`: estrutura R, dados, PCA, tabelas e configuração.

## Conferência numérica independente da implementação MATLAB

Com todos os 84 pares das abas individuais:

| Grupo | Pearson ao longo do tempo |
|---|---:|
| B0 | -0,04436 |
| B10 | -0,11731 |
| B20 | 0,09920 |
| B30 | -0,12173 |
| B40 | 0,27114 |
| B50 | -0,33774 |
| B100 | 0,05972 |

Pearson agrupado: 0,35388854. Variância do PCA padronizado: PC1 = 67,69443%; PC2 = 32,30557%. Esses valores foram calculados diretamente dos dados com NumPy, sem usar a aba Global. Não são resultados de testes de significância.

Documentação oficial das funções MATLAB:
- https://www.mathworks.com/help/stats/pca.html
- https://www.mathworks.com/help/stats/corr.html

## Verificação e limite de execução

Os coeficientes e a variância explicada acima foram conferidos por cálculo independente em Python/NumPy. O analisador estático de MATLAB foi utilizado para verificar o código. A execução completa neste computador não pôde ser concluída porque o MATLAB retornou falha de comunicação com os serviços MathWorks (erro 5201), antes de executar a função. Assim, os gráficos e os resultados bootstrap serão produzidos quando o programa for executado em uma instalação MATLAB com licença/serviços disponíveis; não foram apresentados como já executados.
