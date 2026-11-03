import os
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import chi2
import matplotlib.pyplot as plt

rng = np.random.default_rng(42)

# ================= 1. Dados observados =================
hz = pd.read_csv("dados/tratados/internacoes_hz_residentes_recife.csv")
pop = pd.read_csv("dados/tratados/populacao_recife_faixas_2009_2025.csv", index_col="ano")

hz["ano_int"] = pd.to_datetime(hz["data_internacao"]).dt.year
hz["idade_anos"] = hz["idade_paciente"].where(hz["unidade_medida_idade_paciente"] == 4, 0)
hz["grupo"] = pd.cut(hz["idade_anos"], bins=[-1, 39, 59, 120], labels=["0-39", "40-59", "60+"])

anos = np.arange(2009, 2026)
casos = pd.crosstab(hz["ano_int"], hz["grupo"]).reindex(anos, fill_value=0)
popg = pd.DataFrame({"0-39": pop["0-19"] + pop["20-39"],
                     "40-59": pop["40-59"],
                     "60+": pop["60-79"] + pop["80+"]}).loc[anos]
GR = ["0-39", "40-59", "60+"]
obs = casos[GR].values.astype(float)         # (17 anos x 3 grupos)
P = popg[GR].values.astype(float)
print("Total de internações usadas:", int(obs.sum()))

# ================= 2. Parte do modelo que não depende de alpha =================
K = 20; da = 5.0
age = np.arange(K) * da + da / 2
a_rate = 1 / da
mu = 6e-5 * np.exp(0.095 * age)
sigma, gamma, rho, eps, R0_alvo = 365 / 14, 365 / 7, 365 / 21, 1e-7, 6.0

N = np.zeros(K); N[0] = 1 / (a_rate + mu[0])
for k in range(1, K):
    N[k] = N[k-1] * a_rate / ((a_rate + mu[k]) if k < K - 1 else mu[k])
N /= N.sum()
B = (mu * N).sum()
C = np.exp(-np.abs(age[:, None] - age[None, :]) / 8.0)
beta = R0_alvo * gamma / np.max(np.abs(np.linalg.eigvals(C * (N[:, None] / N[None, :]))))
out = a_rate * np.ones(K); out[-1] = 0
A = -np.diag(out) + np.diag(out[:-1], -1)      # operador de envelhecimento

def varicela(t, y):
    S, E, I = y.reshape(3, K)
    lam = beta * C @ (I / N + eps)
    def ag(X): return A @ X
    inf = lam * S
    dS = ag(S) - inf - mu * S; dS[0] += B
    return np.concatenate([dS, ag(E) + inf - (sigma + mu) * E,
                           ag(I) + sigma * E - (gamma + mu) * I])

S0 = N * np.exp(-0.25 * age)
sol = solve_ivp(varicela, (0, 200), np.concatenate([S0, np.zeros(K), np.zeros(K)]),
                method="LSODA", rtol=1e-8, atol=1e-12)
assert sol.success, "Falha na integração da varicela"
I_eq = sol.y[2*K:3*K, -1]                       # infecciosos no equilíbrio

def hz_por_idade(alpha):
    """Equilíbrio de (L, Z) dado alpha(idade). Devolve incidência por idade (fração da pop/ano)."""
    I2 = np.eye(K)
    M = np.block([[A - np.diag(alpha + mu), rho * I2],
                  [np.diag(alpha),          A - np.diag(rho + mu)]])
    rhs = -np.concatenate([gamma * I_eq, np.zeros(K)])
    LZ = np.linalg.solve(M, rhs)
    return alpha * LZ[:K]

def taxa_grupos(theta):
    """Taxa (por habitante/ano) nos 3 grupos, dado theta = (log a_h, b)."""
    alpha = np.exp(theta[0] + theta[1] * (age - 50))
    inc = hz_por_idade(alpha)
    g = [(0, 40), (40, 60), (60, 200)]
    return np.array([inc[(age >= lo) & (age < hi)].sum() / N[(age >= lo) & (age < hi)].sum()
                     for lo, hi in g])

# ================= 3. Verossimilhança de Poisson =================
fit = (anos <= 2019)

def nll(theta, mask=fit):
    mu_hat = P[mask] * taxa_grupos(theta)[None, :]
    mu_hat = np.maximum(mu_hat, 1e-12)
    return np.sum(mu_hat - obs[mask] * np.log(mu_hat) + gammaln(obs[mask] + 1))

best = None
for b0 in [0.0, 0.02, 0.04]:                       # várias partidas, evita mínimo local
    r = minimize(nll, [np.log(1e-5), b0], method="Nelder-Mead",
                 options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
    if best is None or r.fun < best.fun: best = r
th = best.x
print(f"\nAjuste (2009-2019): a_h(50 anos) = {np.exp(th[0]):.3e} /ano | b = {th[1]:.4f} /ano")
print("NLL:", round(best.fun, 3), "| convergiu:", best.success)

# incerteza: Hessiana numérica -> covariância
def hess(f, x, h=1e-3):
    n = len(x); H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            ei, ej = np.eye(n)[i] * h, np.eye(n)[j] * h
            H[i, j] = (f(x+ei+ej) - f(x+ei-ej) - f(x-ei+ej) + f(x-ei-ej)) / (4*h*h)
    return H
cov = np.linalg.inv(hess(nll, th))
se = np.sqrt(np.diag(cov))
print(f"Erro-padrão: log a_h ± {se[0]:.3f} | b ± {se[1]:.4f}")
print(f"b: IC95% aprox. [{th[1]-1.96*se[1]:.3f}, {th[1]+1.96*se[1]:.3f}]")

# ================= 4. Qualidade do ajuste =================
taxa = taxa_grupos(th)
esp = P * taxa[None, :]                           # contagens esperadas
print("\nTaxa ajustada (por 100 mil):", {g: round(float(v), 2) for g, v in zip(GR, taxa * 1e5)})
tx_obs = obs[fit].sum(0) / P[fit].sum(0) * 1e5
print("Taxa observada 2009-2019 (por 100 mil):", {g: round(float(v), 2) for g, v in zip(GR, tx_obs)})
print("Razão 60+/0-39: ajustado %.1f | observado %.1f" % (taxa[2]/taxa[0], tx_obs[2]/tx_obs[0]))

pearson = np.sum((obs[fit] - esp[fit])**2 / esp[fit])
gl = fit.sum()*3 - 2
print(f"Dispersão de Pearson (2009-2019): {pearson/gl:.2f}  (≈1 = Poisson ok; >1.5 = intervalos otimistas)")

# ================= 5. Teste pós-pandemia =================
def razao(mask, rotulo):
    o, e = obs[mask].sum(), esp[mask].sum()
    lo = chi2.ppf(0.025, 2*o) / 2 / e if o > 0 else 0
    hi = chi2.ppf(0.975, 2*(o+1)) / 2 / e
    print(f"  {rotulo}: observado {int(o):3d} | esperado {e:6.1f} | razão {o/e:.2f} (IC95% Poisson {lo:.2f} a {hi:.2f})")
print("\nRazão observado/esperado (esperado = modelo calibrado em 2009-2019, sem mudança de reativação):")
razao(anos <= 2017, "2009-2017")
razao((anos >= 2018) & (anos <= 2019), "2018-2019")
razao((anos >= 2020) & (anos <= 2025), "2020-2025")
razao((anos >= 2022) & (anos <= 2025), "2022-2025")

# ================= 6. Faixa de previsão por simulação =================
S_sim = 3000
ths = rng.multivariate_normal(th, cov, S_sim)
tot_sim = np.array([rng.poisson(P * taxa_grupos(t)[None, :]).sum(1) for t in ths])  # (S_sim, 17)
lo, hi = np.percentile(tot_sim, [2.5, 97.5], axis=0)
tot_obs = obs.sum(1)
fora = [(int(a), int(o)) for a, o, l, h in zip(anos, tot_obs, lo, hi) if (o < l or o > h)]
print("\nAnos com total fora da faixa de previsão 95%:", fora if fora else "nenhum")

# ================= 7. Figuras =================
os.makedirs("figuras", exist_ok=True)
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
ax[0].fill_between(anos, lo, hi, color="tab:blue", alpha=0.2, label="Previsão 95%")
ax[0].plot(anos, esp.sum(1), color="tab:blue", label="Modelo calibrado (2009-2019)")
ax[0].plot(anos, tot_obs, "ko-", label="Observado")
ax[0].axvline(2019.5, color="gray", ls="--"); ax[0].text(2019.7, ax[0].get_ylim()[1]*0.92, "teste", color="gray")
ax[0].set_title("Internações por HZ: observado x modelo"); ax[0].set_xlabel("Ano"); ax[0].set_ylabel("Internações/ano")
ax[0].legend(loc="upper left")
x = np.arange(3); w = 0.38
ax[1].bar(x - w/2, tx_obs, w, label="Observado 2009-2019")
ax[1].bar(x + w/2, taxa * 1e5, w, label="Modelo ajustado")
ax[1].set_xticks(x); ax[1].set_xticklabels(GR); ax[1].set_ylabel("Internações por 100 mil/ano")
ax[1].set_title("Gradiente por idade"); ax[1].legend()
plt.tight_layout()
plt.savefig("figuras/07_calibracao.png", dpi=300, bbox_inches="tight")
plt.show()