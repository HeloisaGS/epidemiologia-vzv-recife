import pandas as pd

# As coberturas vêm de parametros.py (fonte única, a mesma usada no modelo)
from parametros import REAL, COBERTURA, COBERTURA_BRUTA

linhas = []
for ano in range(2013, 2026):
    if ano in REAL:                                   # valor lido no TabNet (SI-PNI)
        vacina, tipo = ("tetraviral" if ano <= 2017 else "varicela"), "observado"
    else:                                             # sem dado: hipótese
        vacina, tipo = "hipotese", "hipotese"
    linhas.append((ano, COBERTURA[ano], COBERTURA_BRUTA[ano], vacina, tipo))

df = pd.DataFrame(linhas, columns=["ano", "cobertura", "cobertura_registros_brutos", "vacina", "tipo"])
df.to_csv("dados/tratados/cobertura_varicela_recife_2013_2025.csv", index=False)
print(df)