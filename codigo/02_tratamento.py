import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("dados/brutos/sih_b02_recife_2008_2025.csv")
df = df.drop(columns=["cid_principal_categoria"])   # vem toda vazia
df = df.drop_duplicates(subset="id_aih")
df["data_internacao"] = pd.to_datetime(df["data_internacao"])
df["ano_int"] = df["data_internacao"].dt.year

# Checagem do 2008
print("Menor data de internação:", df["data_internacao"].min())
print(df.groupby("ano")["id_aih"].count().head(4), "\n(contagem por ano de processamento)")

# Idade em anos (unidade 4 = anos; 3 = meses -> menos de 1 ano)
df["idade_anos"] = df["idade_paciente"].where(df["unidade_medida_idade_paciente"] == 4, 0)

bins = [-1, 19, 39, 59, 79, 120]
labels = ["0-19", "20-39", "40-59", "60-79", "80+"]
df["faixa"] = pd.cut(df["idade_anos"], bins=bins, labels=labels)

# Duas séries: residência e local de internação
res = df[df["id_municipio_paciente"] == 261160].copy()
hosp = df[df["id_municipio_estabelecimento"] == 261160]

print("\nResidentes: internações por ano e faixa etária")
print(pd.crosstab(res["ano_int"], res["faixa"], margins=True))

print("\nProporção por faixa (residentes):")
print(res["faixa"].value_counts(normalize=True).sort_index().round(3))

print("\nÓbitos entre residentes:", res["indicador_obito"].sum())

# Gráfico comparando as duas séries
pd.DataFrame({
    "Residentes do Recife": res.groupby("ano_int").size(),
    "Internados em hospitais do Recife": hosp.groupby("ano_int").size(),
}).plot(marker="o", title="Internações por herpes-zóster (B02)")
plt.xlabel("Ano"); plt.ylabel("Internações"); plt.tight_layout(); plt.show()

# Salva os dados tratados
res.to_csv("dados/tratados/internacoes_hz_residentes_recife.csv", index=False)