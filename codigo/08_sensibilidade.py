import os
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import chi2
import matplotlib.pyplot as plt

# ================= Dados (igual ao 07) =================
hz = pd.read_csv("dados/tratados/internacoes_hz_residentes_recife.csv")
pop = pd.read_csv("dados/tratados/populacao_recife_faixas_2009_2025.csv", index_col="ano")
hz["ano_int"] = pd.to_datetime(hz["data_internacao"]).dt.year
hz["idade_anos"] = hz["idade_paciente"].where(hz["unidade_medida_idade_paciente"] == 4, 0)
hz["grupo"] = pd.cut(hz["idade_anos"], bins=[-1, 39, 59, 120], labels=["0-39", "40-59", "60+"])
anos = np.arange(2009, 2026)
GR = ["0-39", "40-59", "60+"]
obs = pd.crosstab(hz["ano_int"], hz["grupo"]).reindex(anos, fill_value=0)[GR].values.astype(float)
P = pd.DataFrame({"0-39": pop["0-19"] + pop["20-39"], "40-59": pop["40-59"],
                  "60+": pop["60-79"] + pop["80+"]}).loc[anos][GR].values.astype(float)

# ================= Modelo (parametrizado por R0 e padrão de contatos) =================
K = 20; da = 5.0
age = np.arange(K) * da + da / 2
a_rate = 1 / da
mu = 6e-5 * np.exp(0.095 * age)
sigma, gamma, rho, eps = 365 / 14, 365 / 7, 365 / 21, 1e-7
N = np.zeros(K); N[0] = 1 / (a_rate + mu[0])
for k in range(1, K):
    N[k] = N[k-1] * a_rate / ((a_rate + mu[k]) if k < K - 1 else mu[k])
N /= N.sum()
B = (mu * N).sum()
out = a_rate * np.ones(K); out[-1] = 0
A = -np.diag(out) + np.diag(out[:-1], -1)

def equilibrio_varicela(R0, ell):
    C = np.exp(-np.abs(age[:, None] - age[None, :]) / ell)
    beta = R0 * gamma / np.max(np.abs(np.linalg.eigvals(C * (N[:, None] / N[None, :]))))
    def f(t, y):
        S, E, I = y.reshape(3, K)
        inf = beta * (C @ (I / N + eps)) * S
        dS = A @ S - inf - mu * S; dS[0] += B
        return np.concatenate([dS, A @ E + inf - (sigma + mu) * E,
                               A @ I + sigma * E - (gamma + mu) * I])
    S0 = N * np.exp(-0.25 * age)
    s = solve_ivp(f, (0, 200), np.concatenate([S0, np.zeros(K), np.zeros(K)]),
                  method="LSODA", rtol=1e-8, atol=1e-12)
    assert s.success
    return s.y[2*K:3*K, -1]

def make_taxa(I_eq):
    I2 = np.eye(K)
    def taxa(theta):
        alpha = np.exp(theta[0] + theta[1] * (age - 50))
        M = np.block([[A - np.diag(alpha + mu), rho * I2], [np.diag(alpha), A - np.diag(rho + mu)]])
        LZ = np.linalg.solve(M, -np.concatenate([gamma * I_eq, np.zeros(K)]))
        inc = alpha * LZ[:K]
        g = [(0, 40), (40, 60), (60, 200)]
        return np.array([inc[(age >= lo) & (age < hi)].sum() / N[(age >= lo) & (age < hi)].sum()
                         for lo, hi in g])
    return taxa

def calibra(taxa, fit):
    def nll(th):
        m = np.maximum(P[fit] * taxa(th)[None, :], 1e-12)
        return np.sum(m - obs[fit] * np.log(m) + gammaln(obs[fit] + 1))
    best = None
    for b0 in [0.0, 0.02, 0.04]:
        r = minimize(nll, [np.log(1e-5), b0], method="Nelder-Mead",
                     options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
        if best is None or r.fun < best.fun: best = r
    return best.x

def razao(esp, mask):
    o, e = obs[mask].sum(), esp[mask].sum()
    lo = chi2.ppf(0.025, 2*o) / 2 / e if o > 0 else 0
    hi = chi2.ppf(0.975, 2*(o+1)) / 2 / e
    return o / e, lo, hi

# ================= Cenários =================
# (rótulo, R0, comprimento de contato, último ano da calibração)
cenarios = [
    ("Base (R0=6, contato=8, calib. até 2019)", 6, 8, 2019),
    ("Calibrar só 2009-2017",                    6, 8, 2017),
    ("Calibrar só 2009-2015",                    6, 8, 2015),
    ("R0 = 4",                                   4, 8, 2019),
    ("R0 = 8",                                   8, 8, 2019),
    ("R0 = 10",                                 10, 8, 2019),
    ("Contatos mais locais (4)",                 6, 4, 2019),
    ("Contatos mais amplos (16)",                6, 16, 2019),
    ("Mistura homogênea",                        6, 1e6, 2019),
]
per = {"2020-2025": (anos >= 2020), "2022-2025": (anos >= 2022)}

linhas = []
for rot, R0, ell, fim in cenarios:
    I_eq = equilibrio_varicela(R0, ell)
    taxa = make_taxa(I_eq)
    fit = anos <= fim
    th = calibra(taxa, fit)
    esp = P * taxa(th)[None, :]
    tx = taxa(th)
    phi = np.sum((obs[fit] - esp[fit])**2 / esp[fit]) / (fit.sum()*3 - 2)
    r1 = razao(esp, per["2020-2025"]); r2 = razao(esp, per["2022-2025"])
    linhas.append(dict(cenario=rot, b=th[1], gradiente=tx[2]/tx[0], dispersao=phi,
                       r2020=r1[0], lo2020=r1[1], hi2020=r1[2],
                       r2022=r2[0], lo2022=r2[1], hi2022=r2[2]))
df = pd.DataFrame(linhas)

print("\nResultados por cenário (razão = observado / esperado sem mudança de reativação)\n")
for _, r in df.iterrows():
    print(f"{r.cenario}")
    print(f"   b = {r.b:.4f} | razão 60+/0-39 = {r.gradiente:.1f} | dispersão = {r.dispersao:.2f}")
    print(f"   2020-2025: {r.r2020:.2f} (IC95% {r.lo2020:.2f}-{r.hi2020:.2f})   "
          f"2022-2025: {r.r2022:.2f} (IC95% {r.lo2022:.2f}-{r.hi2022:.2f})")
df.round(4).to_csv("dados/tratados/sensibilidade.csv", index=False)

# ================= Figura =================
fig, ax = plt.subplots(figsize=(9, 5))
y = np.arange(len(df))[::-1]
for off, col, lab in [(0.15, "2020", "2020-2025"), (-0.15, "2022", "2022-2025")]:
    ax.errorbar(df[f"r{col}"], y + off,
                xerr=[df[f"r{col}"] - df[f"lo{col}"], df[f"hi{col}"] - df[f"r{col}"]],
                fmt="o", capsize=3, label=lab)
ax.axvline(1, color="gray", ls="--")
ax.set_yticks(y); ax.set_yticklabels(df["cenario"])
ax.set_xlabel("Razão observado / esperado (1 = sem mudança)")
ax.set_title("Sensibilidade da razão pós-2020 às suposições")
ax.legend()
plt.tight_layout()
os.makedirs("figuras", exist_ok=True)
plt.savefig("figuras/08_sensibilidade.png", dpi=300, bbox_inches="tight")
plt.show()