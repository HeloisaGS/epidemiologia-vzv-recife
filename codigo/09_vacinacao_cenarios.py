import os
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# ================= Parâmetros calibrados (do 07_calibracao.py) =================
# ATENÇÃO: atualize se rodar a calibração de novo
LOG_AH, B_IDADE = np.log(1.143e-5), 0.0204

# ================= Vacinação =================
ANO_INICIO = 2013
# Cobertura em Recife (SI-PNI/TabNet), em fração. 2013-2017: tetraviral; 2020-2022: varicela.
REAL = {2013: 0.2145, 2014: 0.9490, 2015: 0.7221, 2016: 0.6466, 2017: 0.3338,
        2020: 0.6567, 2021: 0.6293, 2022: 0.6538}
# 2018-2019 NÃO têm cobertura de varicela nas duas séries -> HIPÓTESE (valor de 2020-2022)
HIP_1819 = 0.65
HIP_FUTURO = 0.65                                        # 2023 em diante: hipótese
COBERTURA = dict(REAL)
COBERTURA.update({2018: HIP_1819, 2019: HIP_1819})
COBERTURA.update({a: HIP_FUTURO for a in range(2023, 2061)})
# Variante "só os registros brutos": 2018-2019 com o que a tetraviral mostra (~4%)
COBERTURA_BRUTA = dict(COBERTURA)
COBERTURA_BRUTA.update({2018: 0.0344, 2019: 0.0411})

EFICACIA = 0.80                                          # proteção da vacina (confirmar na literatura)

# ================= Dados observados =================
hz = pd.read_csv("dados/tratados/internacoes_hz_residentes_recife.csv")
pop = pd.read_csv("dados/tratados/populacao_recife_faixas_2009_2025.csv", index_col="ano")
hz["ano_int"] = pd.to_datetime(hz["data_internacao"]).dt.year
anos_obs = np.arange(2009, 2026)
obs_tot = hz.groupby("ano_int").size().reindex(anos_obs, fill_value=0).values.astype(float)
GR = ["0-39", "40-59", "60+"]
P = pd.DataFrame({"0-39": pop["0-19"] + pop["20-39"], "40-59": pop["40-59"],
                  "60+": pop["60-79"] + pop["80+"]}).loc[anos_obs][GR].values.astype(float)

# ================= Modelo =================
K = 20; da = 5.0
age = np.arange(K) * da + da / 2
a_rate = 1 / da
mu = 6e-5 * np.exp(0.095 * age)
sigma, gamma, rho, eps, R0 = 365 / 14, 365 / 7, 365 / 21, 1e-7, 6.0
N = np.zeros(K); N[0] = 1 / (a_rate + mu[0])
for k in range(1, K):
    N[k] = N[k-1] * a_rate / ((a_rate + mu[k]) if k < K - 1 else mu[k])
N /= N.sum()
B = (mu * N).sum()
C = np.exp(-np.abs(age[:, None] - age[None, :]) / 8.0)
beta = R0 * gamma / np.max(np.abs(np.linalg.eigvals(C * (N[:, None] / N[None, :]))))
out = a_rate * np.ones(K); out[-1] = 0
A = -np.diag(out) + np.diag(out[:-1], -1)
alpha0 = np.exp(LOG_AH + B_IDADE * (age - 50))
GRUPOS = [(0, 40), (40, 60), (60, 200)]
mask_g = [(age >= lo) & (age < hi) for lo, hi in GRUPOS]

def foi(I):                       # força de infecção por idade
    return beta * (C @ (I / N + eps))

def rhs(t, y, cob, k_boost, mult_pos, lam_ref, ano0):
    S, E, I, L, Z, Rv = y[:6*K].reshape(6, K)
    ano = ano0 + t
    c = cob.get(int(np.floor(ano)), 0.0)
    lam = foi(I)
    alpha = alpha0 * (mult_pos if ano >= 2020 else 1.0) \
            * (1 + k_boost * lam_ref) / (1 + k_boost * lam)   # reforço exógeno (Hope-Simpson)
    inf = lam * S
    dS = A @ S - inf - mu * S;                 dS[0] += B * (1 - c * EFICACIA)
    dE = A @ E + inf - (sigma + mu) * E
    dI = A @ I + sigma * E - (gamma + mu) * I
    dL = A @ L + gamma * I + rho * Z - (alpha + mu) * L
    dZ = A @ Z + alpha * L - (rho + mu) * Z
    dR = A @ Rv - mu * Rv;                     dR[0] += B * c * EFICACIA
    return np.concatenate([dS, dE, dI, dL, dZ, dR, alpha * L])

# --- equilíbrio pré-vacinação (burn-in) ---
S0 = N * np.exp(-0.25 * age)
y0 = np.concatenate([S0, np.zeros(K), np.zeros(K), N - S0, np.zeros(K), np.zeros(K), np.zeros(K)])
bi = solve_ivp(rhs, (0, 200), y0, method="LSODA", rtol=1e-8, atol=1e-12,
               args=({}, 0.0, 1.0, np.zeros(K), 2009.0))
assert bi.success, "Falha no burn-in"
yeq = bi.y[:, -1].copy(); yeq[6*K:] = 0
lam_ref = foi(yeq[2*K:3*K])

ANO_FIM = 2060
anos = np.arange(2009, ANO_FIM + 1)

def roda(cob, k_boost=0.0, mult_pos=1.0):
    s = solve_ivp(rhs, (0, ANO_FIM - 2009), yeq, t_eval=anos - 2009, method="LSODA",
                  rtol=1e-8, atol=1e-12, args=(cob, k_boost, mult_pos, lam_ref, 2009.0))
    assert s.success, "Falha na integração"
    cz = s.y[6*K:7*K]                                   # casos acumulados por classe
    casos_cls = np.diff(cz, axis=1)                     # (K x 51)
    taxa = np.array([casos_cls[m].sum(0) / N[m].sum() for m in mask_g]).T   # por habitante
    return taxa[:len(anos) - 1], s

SEM_VAC = {}
print("Força de infecção pré-vacina (por ano): 0-5 anos %.2f | 20-25 anos %.3f | 60-65 anos %.3f"
      % (lam_ref[0], lam_ref[4], lam_ref[12]))

# ================= Cenários =================
cen = {
 "Sem vacinação":                        dict(cob=SEM_VAC),
 "Vacinação, sem reforço (k=0)":         dict(cob=COBERTURA, k_boost=0.0),
 "Vacinação, registros brutos (k=0)":    dict(cob=COBERTURA_BRUTA, k_boost=0.0),
 "Vacinação, reforço moderado (k=20)":   dict(cob=COBERTURA, k_boost=20.0),
 "Vacinação, reforço forte (k=100)":     dict(cob=COBERTURA, k_boost=100.0),
 "Reativação x1,3 a partir de 2020":     dict(cob=SEM_VAC, mult_pos=1.3),
 "Reativação x1,6 a partir de 2020":     dict(cob=SEM_VAC, mult_pos=1.6),
}
res = {n: roda(**kw)[0] for n, kw in cen.items()}
CEN_REFORCO = ["Vacinação, sem reforço (k=0)", "Vacinação, reforço moderado (k=20)",
               "Vacinação, reforço forte (k=100)"]

# comparação com observado (2009-2025): esperado = taxa por grupo x população do Recife
n_obs = len(anos_obs)
print("\nInternações por HZ, 2009-2025 (observado = %d):" % obs_tot.sum())
for n, tx in res.items():
    esp = (tx[:n_obs] * P).sum(1)
    print(f"  {n:38s} esperado total {esp.sum():6.1f} | 2020-2025: {esp[anos_obs>=2020].sum():5.1f} "
          f"(obs {obs_tot[anos_obs>=2020].sum():.0f})")

# efeito da vacinação sobre o HZ ao longo do tempo, relativo ao cenário sem vacinação
base = res["Sem vacinação"]
print("\nHZ no grupo 60+ relativo ao cenário sem vacinação:")
for n in CEN_REFORCO:
    r = res[n][:, 2] / base[:, 2]
    print(f"  {n:38s} 2025: {r[2025-2009]:.3f} | 2040: {r[2040-2009]:.3f} | 2059: {r[-1]:.3f}")
r0 = res["Vacinação, sem reforço (k=0)"][:, 0] / base[:, 0]
print("HZ no grupo 0-39 relativo ao cenário sem vacinação (k=0): 2025: %.3f | 2059: %.3f"
      % (r0[2025-2009], r0[-1]))

# ================= Figuras =================
os.makedirs("figuras", exist_ok=True)
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
ax[0].plot(anos_obs, obs_tot, "ko-", label="Observado")
for n in ["Sem vacinação", "Reativação x1,3 a partir de 2020", "Reativação x1,6 a partir de 2020"]:
    ax[0].plot(anos_obs, (res[n][:n_obs] * P).sum(1), label=n)
ax[0].axvline(2019.5, color="gray", ls="--")
ax[0].set_title("Cenários de reativação (2009-2025)"); ax[0].set_xlabel("Ano")
ax[0].set_ylabel("Internações/ano"); ax[0].legend(fontsize=8)
ap = anos[:-1]
for n in CEN_REFORCO:
    ax[1].plot(ap, res[n][:, 2] / base[:, 2], label=n)
ax[1].axhline(1, color="gray", ls="--"); ax[1].axvline(2025.5, color="gray", ls=":")
ax[1].set_title("HZ em 60+ com vacinação (relativo a sem vacinação)")
ax[1].set_xlabel("Ano (após 2025: projeção)"); ax[1].legend(fontsize=8)
plt.tight_layout()
plt.savefig("figuras/09_cenarios.png", dpi=300, bbox_inches="tight")
plt.show()