import os
import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# Parâmetros do modelo e dos cenários: editar em parametros.py
from parametros import (K, age, a_rate, mu, sigma, gamma, rho, eps, R0, N, B, A, C, beta,
                        EFICACIA, COBERTURA, COBERTURA_BRUTA, ANO_MULT, MULT_1, MULT_2,
                        KAPPA_MOD, KAPPA_FORTE)

# Calibração: vem do 07_calibracao.py (arquivo salvo automaticamente)
try:
    with open("dados/tratados/parametros_calibrados.json") as f:
        _cal = json.load(f)
except FileNotFoundError:
    raise SystemExit("Rode antes o 07_calibracao.py (ele gera dados/tratados/parametros_calibrados.json).")
LOG_AH, B_IDADE = _cal["log_ah"], _cal["b"]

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
    alpha = alpha0 * (mult_pos if ano >= ANO_MULT else 1.0) \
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

# ================= Cenários (valores vêm de parametros.py) =================
def _v(x): return f"{x:g}".replace(".", ",")
N_SEM, N_VAC0 = "Sem vacinação", "Vacinação, sem reforço (k=0)"
N_BRUTO = "Vacinação, registros brutos (k=0)"
N_MOD = f"Vacinação, reforço moderado (k={_v(KAPPA_MOD)})"
N_FORTE = f"Vacinação, reforço forte (k={_v(KAPPA_FORTE)})"
N_R1 = f"Reativação x{_v(MULT_1)} a partir de {ANO_MULT}"
N_R2 = f"Reativação x{_v(MULT_2)} a partir de {ANO_MULT}"
cen = {
 N_SEM:   dict(cob=SEM_VAC),
 N_VAC0:  dict(cob=COBERTURA, k_boost=0.0),
 N_BRUTO: dict(cob=COBERTURA_BRUTA, k_boost=0.0),
 N_MOD:   dict(cob=COBERTURA, k_boost=KAPPA_MOD),
 N_FORTE: dict(cob=COBERTURA, k_boost=KAPPA_FORTE),
 N_R1:    dict(cob=SEM_VAC, mult_pos=MULT_1),
 N_R2:    dict(cob=SEM_VAC, mult_pos=MULT_2),
}
res = {n: roda(**kw)[0] for n, kw in cen.items()}
CEN_REFORCO = [N_VAC0, N_MOD, N_FORTE]

# comparação com observado (2009-2025): esperado = taxa por grupo x população do Recife
n_obs = len(anos_obs)
print("\nInternações por HZ, 2009-2025 (observado = %d):" % obs_tot.sum())
for n, tx in res.items():
    esp = (tx[:n_obs] * P).sum(1)
    print(f"  {n:38s} esperado total {esp.sum():6.1f} | 2020-2025: {esp[anos_obs>=2020].sum():5.1f} "
          f"(obs {obs_tot[anos_obs>=2020].sum():.0f})")

# efeito da vacinação sobre o HZ ao longo do tempo, relativo ao cenário sem vacinação
base = res[N_SEM]
print("\nHZ no grupo 60+ relativo ao cenário sem vacinação:")
for n in CEN_REFORCO:
    r = res[n][:, 2] / base[:, 2]
    print(f"  {n:38s} 2025: {r[2025-2009]:.3f} | 2040: {r[2040-2009]:.3f} | 2059: {r[-1]:.3f}")
r0 = res[N_VAC0][:, 0] / base[:, 0]
print("HZ no grupo 0-39 relativo ao cenário sem vacinação (k=0): 2025: %.3f | 2059: %.3f"
      % (r0[2025-2009], r0[-1]))

# ================= Figuras =================
os.makedirs("figuras", exist_ok=True)
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
ax[0].plot(anos_obs, obs_tot, "ko-", label="Observado")
for n in [N_SEM, N_R1, N_R2]:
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