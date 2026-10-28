import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("dados/brutos/sih_b02_recife_2008_2025.csv")

print(df.shape)
print(df.dtypes)
print(df["unidade_medida_idade_paciente"].value_counts(dropna=False))
print(df["sexo_paciente"].value_counts(dropna=False))
print(df["id_aih"].duplicated().sum(), "AIHs duplicadas")

# Remove duplicatas por AIH
df = df.drop_duplicates(subset="id_aih")

# Série por RESIDÊNCIA em Recife
df["data_internacao"] = pd.to_datetime(df["data_internacao"])
df["ano_int"] = df["data_internacao"].dt.year
res = df[df["id_municipio_paciente"].astype(str) == "261160"]

serie = res.groupby("ano_int").size()
print(serie)

serie.plot(kind="bar", title="Internações por herpes-zóster, residentes do Recife")
plt.xlabel("Ano"); plt.ylabel("Internações")
plt.tight_layout(); plt.show()