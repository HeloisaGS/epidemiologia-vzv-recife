# Modelagem Compartimental da Dinâmica do Vírus Varicella-Zoster

Projeto de pesquisa sobre a dinâmica do vírus Varicella-Zoster (VZV) no
Recife, com foco na relação entre varicela, latência viral e reativação
como herpes-zóster (HZ). O projeto utiliza dados de internações,
população e cobertura vacinal para realizar análises epidemiológicas e
simulações por meio de modelos compartimentais.

## Objetivos

-   Organizar e analisar os registros de internações por herpes-zóster
    (CID-10 B02) de residentes do Recife.
-   Calcular taxas de internação por faixa etária.
-   Desenvolver modelos compartimentais para representar a dinâmica da
    varicela e do herpes-zóster.
-   Ajustar parâmetros do modelo aos dados observados e avaliar a
    sensibilidade dos resultados.
-   Explorar cenários de vacinação e hipóteses relacionadas ao reforço
    imunológico exógeno (*exogenous boosting*).

## Estrutura do projeto

``` text
Epidemio/
├── codigo/
│   ├── 01_limpeza.py
│   ├── 02_tratamento.py
│   ├── 03_populacao.py
│   ├── 04_taxas.py
│   ├── 05_modelo_sem_idade.py
│   ├── 06_modelo_com_idade.py
│   ├── 07_calibracao.py
│   ├── 08_sensibilidade.py
│   ├── 09_vacinacao_cenarios.py
│   └── 10_cobertura.py
├── consultas/
│   └── sih_b02_recife.sql
├── dados/
│   ├── brutos/
│   └── tratados/
└── figuras/
```

Os arquivos de dados brutos são utilizados como entrada. Os arquivos
tratados, tabelas, gráficos e parâmetros calibrados são gerados ou
atualizados pelos scripts.

## Tecnologias utilizadas

-   Python
-   NumPy
-   Pandas
-   SciPy
-   Matplotlib

## Como executar

### 1. Preparar o ambiente

Recomenda-se utilizar Python 3.10 ou superior. Na pasta raiz do projeto,
instale as bibliotecas necessárias:

``` bash
python -m pip install numpy pandas scipy matplotlib
```

### 2. Executar a preparação dos dados

Os comandos devem ser executados a partir da pasta raiz `Epidemio/`,
para que os caminhos relativos dos arquivos sejam encontrados.

``` bash
python codigo/01_limpeza.py
python codigo/02_tratamento.py
python codigo/03_populacao.py
python codigo/04_taxas.py
```

Esses scripts realizam, respectivamente, uma inspeção inicial dos
registros, o tratamento das internações, a estimativa da população por
faixa etária e o cálculo das taxas de internação.

### 3. Executar os modelos exploratórios

``` bash
python codigo/05_modelo_sem_idade.py
python codigo/06_modelo_com_idade.py
```

Esses scripts implementam versões exploratórias do modelo, primeiro sem
estratificação etária e depois com estrutura por idade.

### 4. Calibrar, testar sensibilidade e simular cenários

``` bash
python codigo/07_calibracao.py
python codigo/08_sensibilidade.py
python codigo/09_vacinacao_cenarios.py
```

A execução do script `07_calibracao.py` gera o arquivo
`dados/tratados/parametros_calibrados.json`, utilizado pelo script
`09_vacinacao_cenarios.py`. Por isso, a calibração deve ser executada
antes das simulações de vacinação.

Os parâmetros e as hipóteses dos cenários são centralizados em
`codigo/parametros.py`. Após alterações nos parâmetros utilizados na
calibração, execute novamente os scripts `07`, `08` e `09`, nessa ordem.

### 5. Exportar a série de cobertura vacinal

``` bash
python codigo/10_cobertura.py
```

Esse script organiza as séries de cobertura definidas em `parametros.py`
e exporta a tabela
`dados/tratados/cobertura_varicela_recife_2013_2025.csv`. Ele não é uma
etapa obrigatória antes da execução do script `09`, pois o modelo
importa as séries diretamente de `parametros.py`.

## Organização dos scripts

  -----------------------------------------------------------------------
  Script                              Função
  ----------------------------------- -----------------------------------
  `01_limpeza.py`                     Inspeção inicial dos dados brutos e
                                      análise preliminar das internações.

  `02_tratamento.py`                  Remoção de duplicatas, seleção de
                                      residentes do Recife, classificação
                                      etária e exportação dos dados
                                      tratados.

  `03_populacao.py`                   Leitura dos dados censitários do
                                      IBGE e estimativa da população por
                                      faixa etária entre 2009 e 2025.

  `04_taxas.py`                       Cálculo das taxas de internação por
                                      100 mil habitantes e geração de
                                      gráficos.

  `05_modelo_sem_idade.py`            Modelo compartimental exploratório
                                      sem estratificação etária.

  `06_modelo_com_idade.py`            Modelo compartimental com estrutura
                                      etária.

  `07_calibracao.py`                  Ajuste dos parâmetros de reativação
                                      aos dados de internação e avaliação
                                      da adequação do modelo.

  `08_sensibilidade.py`               Avaliação da sensibilidade dos
                                      resultados a diferentes valores de
                                      parâmetros e hipóteses.

  `09_vacinacao_cenarios.py`          Simulação de cenários de vacinação,
                                      reforço imunológico e alterações
                                      hipotéticas na reativação.

  `10_cobertura.py`                   Organização e exportação das séries
                                      de cobertura vacinal utilizadas nos
                                      cenários.

  `parametros.py`                     Arquivo central de parâmetros
                                      demográficos, epidemiológicos,
                                      vacinais e dos cenários.
  -----------------------------------------------------------------------

## Resultados de referência

Na série analisada, foram identificadas **255 internações por
herpes-zóster entre residentes do Recife, no período de 2009 a 2025**.
Esse total corresponde aos registros observados utilizados na análise, e
não a uma estimativa do modelo.

A execução atual do script `09_vacinacao_cenarios.py` produziu as
seguintes estimativas:

  -----------------------------------------------------------------------
  Cenário simulado        Internações estimadas  Estimativa em 2020--2025
                                   (2009--2025) 
  ------------------- ------------------------- -------------------------
  Sem vacinação                           225,2                      82,2

  Vacinação, sem                          220,2                      78,6
  reforço (`κ = 0`)                             

  Vacinação,                              221,1                      79,4
  registros brutos                              
  (`κ = 0`)                                     

  Vacinação, reforço                      257,4                      94,6
  moderado (`κ = 20`)                           

  Vacinação, reforço                      346,3                     132,2
  forte (`κ = 100`)                             

  Reativação                              249,8                     106,8
  multiplicada por                              
  1,3 a partir de                               
  2020                                          

  Reativação                              274,4                     131,4
  multiplicada por                              
  1,6 a partir de                               
  2020                                          
  -----------------------------------------------------------------------

**Interpretação:** os valores da tabela são resultados de simulações sob
diferentes hipóteses. Eles não representam contagens observadas nem
demonstram, isoladamente, que a vacinação aumentou a ocorrência de
herpes-zóster ou que houve aumento real de 30% ou 60% na reativação.

Nos anos de 2018 e 2019, a série principal utiliza cobertura hipotética
de 65%, devido à ausência de valores selecionados para esses anos na
série de cobertura de varicela. Os registros brutos da vacina tetraviral
nesses anos (3,44% e 4,11%) são avaliados em um cenário alternativo.
Portanto, a hipótese de 65% não deve ser interpretada como cobertura
observada.

Os resultados podem mudar quando os parâmetros, os dados de entrada ou
as hipóteses dos cenários forem atualizados. Os números apresentados
aqui correspondem a uma execução específica do projeto.

## Dados e limitações

O projeto utiliza registros de internação do Sistema de Informações
Hospitalares do SUS (SIH/SUS), dados populacionais do Instituto
Brasileiro de Geografia e Estatística (IBGE) e séries de cobertura
vacinal consultadas no SI-PNI/TabNet.

Algumas coberturas vacinais são hipóteses para anos sem valores
disponíveis na série selecionada. Além disso, os cenários de reforço
imunológico e de multiplicação da taxa de reativação são exploratórios.
As simulações devem ser interpretadas considerando essas hipóteses e as
limitações dos dados de internação, que não correspondem a todos os
casos de herpes-zóster na população.

O modelo é uma representação matemática simplificada da dinâmica
epidemiológica. Seus resultados não devem ser interpretados como
previsões clínicas individuais ou como evidência causal.

## Reprodutibilidade

Para reproduzir os resultados, mantenha os arquivos de dados na
estrutura de pastas apresentada, instale as dependências e execute os
scripts na ordem indicada. A calibração deve ser refeita sempre que os
dados ou os parâmetros relevantes forem alterados.
