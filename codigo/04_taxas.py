import pandas as pd
import matplotlib.pyplot as plt

# Internações (residentes do Recife) e população
hz = pd.read_csv("dados/tratados/internacoes_hz_residentes_recife.csv")
pop = pd.read_csv("dados/tratados/populacao_recife_faixas_2009_2025.csv", index_col="ano")

# Recria as faixas etárias (mesma lógica do 02_tratamento)
hz["data_internacao"] = pd.to_datetime(hz["data_internacao"])
hz["ano_int"] = hz["data_internacao"].dt.year
hz["idade_anos"] = hz["idade_paciente"].where(hz["unidade_medida_idade_paciente"] == 4, 0)
hz["faixa"] = pd.cut(hz["idade_anos"], bins=[-1, 19, 39, 59, 79, 120],
                     labels=["0-19", "20-39", "40-59", "60-79", "80+"])

casos = pd.crosstab(hz["ano_int"], hz["faixa"]).reindex(pop.index, fill_value=0)

# Taxa por 100 mil
taxa = casos / pop * 100_000
taxa.to_csv("dados/tratados/taxas_hz_por_100mil.csv")
print(taxa.round(2))

# Taxa média por faixa (todo o período) e taxa total
print("\nTaxa média por faixa (por 100 mil):")
print((casos.sum() / pop.sum() * 100_000).round(2))
total = casos.sum(axis=1) / pop.sum(axis=1) * 100_000
print("\nTaxa total por ano:")
print(total.round(2))

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
taxa.plot(ax=ax[0], marker="o", title="Taxa por faixa etária (por 100 mil)")
total.plot(ax=ax[1], marker="o", color="black", title="Taxa total (por 100 mil)")
for a in ax:
    a.set_xlabel("Ano"); a.set_ylabel("Internações por 100 mil")
plt.tight_layout(); plt.show()