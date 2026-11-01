import csv
import re
import numpy as np
import pandas as pd

FAIXAS = {"0-19": (0, 19), "20-39": (20, 39), "40-59": (40, 59),
          "60-79": (60, 79), "80+": (80, 200)}

def idade_simples(nome):
    """'15 anos' -> 15 ; '100 anos ou mais' -> 100 ; ignora grupos e meses."""
    nome = nome.strip()
    if nome == "100 anos ou mais":
        return 100
    m = re.fullmatch(r"(\d+) anos?", nome)
    if m:
        return int(m.group(1))
    if "mês" in nome or "meses" in nome or nome == "Menos de 1 ano":
        return None          # tratados abaixo (0 anos)
    return None

def le_2022(caminho, cod="2611606"):
    with open(caminho, encoding="utf-8-sig", newline="") as f:
        linhas = list(csv.reader(f, delimiter=";"))
    idx = max(i for i, l in enumerate(linhas) if l and l[0] == "Cód.")
    nomes = linhas[idx]
    reg = dict(zip(nomes, next(l for l in linhas[idx+1:] if l and l[0] == cod)))
    pop = {}
    pop[0] = int(reg["Menos de 1 ano"])
    for k, v in reg.items():
        i = idade_simples(k)
        if i is not None and v.isdigit():
            pop[i] = int(v)
    return pop, int(reg["Total"])

def le_2010(caminho, cod="2611606"):
    pop, total = {}, None
    with open(caminho, encoding="utf-8-sig", newline="") as f:
        for l in csv.reader(f, delimiter=";"):
            if len(l) < 5 or l[0] != cod:
                continue
            nome, valor = l[2], l[4]
            if not valor.isdigit():
                continue
            if nome == "Total":
                total = int(valor)
            elif nome == "Menos de 1 ano":
                pop[0] = int(valor)
            else:
                i = idade_simples(nome)
                if i is not None:
                    pop[i] = int(valor)
    return pop, total

def agrega(pop):
    return {f: sum(v for i, v in pop.items() if a <= i <= b)
            for f, (a, b) in FAIXAS.items()}

p22, t22 = le_2022("dados/brutos/ibge_censo2022_recife.csv")
p10, t10 = le_2010("dados/brutos/ibge_censo2010_recife.csv")
f22, f10 = agrega(p22), agrega(p10)

print("2010:", f10, "| soma:", sum(f10.values()), "| total IBGE:", t10)
print("2022:", f22, "| soma:", sum(f22.values()), "| total IBGE:", t22)

# Interpolação/extrapolação exponencial por faixa, 2009-2025
anos = range(2009, 2026)
pop = pd.DataFrame(index=anos, columns=list(FAIXAS), dtype=float)
for f in FAIXAS:
    r = np.log(f22[f] / f10[f]) / 12
    for a in anos:
        pop.loc[a, f] = f10[f] * np.exp(r * (a - 2010))
pop.index.name = "ano"
pop.round(0).astype(int).to_csv("dados/tratados/populacao_recife_faixas_2009_2025.csv")
print(pop.round(0).astype(int))