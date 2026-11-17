import pandas as pd

# Valores lidos no TabNet (SI-PNI), município Recife, em fração.
# Conferir com os CSVs em dados/brutos/ (cobertura_tetraviral_recife.csv e cobertura_varicela_recife.csv)
tetraviral = {2013: 21.45, 2014: 94.90, 2015: 72.21, 2016: 64.66, 2017: 33.38}
varicela   = {2020: 65.67, 2021: 62.93, 2022: 65.38}
HIPOTESE   = 65.0                      # 2018-2019 e 2023 em diante (sem dado)

linhas = []
for ano in range(2013, 2026):
    if ano in tetraviral:
        linhas.append((ano, tetraviral[ano] / 100, "tetraviral", "observado"))
    elif ano in varicela:
        linhas.append((ano, varicela[ano] / 100, "varicela", "observado"))
    else:
        linhas.append((ano, HIPOTESE / 100, "hipotese", "hipotese"))

df = pd.DataFrame(linhas, columns=["ano", "cobertura", "vacina", "tipo"])
df.to_csv("dados/tratados/cobertura_varicela_recife_2013_2025.csv", index=False)
print(df)