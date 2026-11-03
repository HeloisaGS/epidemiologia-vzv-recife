import os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# ---------------- Estrutura etária (tempo em ANOS) ----------------
K = 20; da = 5.0                        # 20 classes de 5 anos (0 a 99)
age = np.arange(K) * da + da / 2        # idade média de cada classe
a_rate = 1 / da                         # taxa de envelhecimento
mu = 6e-5 * np.exp(0.095 * age)         # mortalidade por idade (provisória)

# ---------------- Parâmetros (ordens de grandeza; confirmar na literatura) ----------------
sigma = 365 / 14                        # E -> I
gamma = 365 / 7                         # I -> L
rho = 365 / 21                          # Z -> L
eps = 1e-7                              # importação de infecção
R0_alvo = 6.0
alpha = 1.5e-3 * np.exp(0.035 * (age - 50))   # reativação por idade (a CALIBRAR)

# ---------------- Demografia estacionária ----------------
N = np.zeros(K); N[0] = 1 / (a_rate + mu[0])
for k in range(1, K):
    N[k] = N[k-1] * a_rate / ((a_rate + mu[k]) if k < K - 1 else mu[k])
N /= N.sum()
B = (mu * N).sum()                      # nascimentos = mortes

# ---------------- Contatos (assortativos, simples) ----------------
C = np.exp(-np.abs(age[:, None] - age[None, :]) / 8.0)
M = C * (N[:, None] / N[None, :])
beta = R0_alvo * gamma / np.max(np.abs(np.linalg.eigvals(M)))

def modelo(t, y):
    S, E, I, L, Z = y[:5*K].reshape(5, K)
    lam = beta * C @ (I / N + eps)      # força de infecção por idade
    out = a_rate * np.ones(K); out[-1] = 0
    def ag(X):
        d = -out * X; d[1:] += out[:-1] * X[:-1]; return d
    inf = lam * S
    dS = ag(S) - inf - mu * S; dS[0] += B
    dE = ag(E) + inf - (sigma + mu) * E
    dI = ag(I) + sigma * E - (gamma + mu) * I
    dL = ag(L) + gamma * I + rho * Z - (alpha + mu) * L
    dZ = ag(Z) + alpha * L - (rho + mu) * Z
    return np.concatenate([dS, dE, dI, dL, dZ, sigma * E, alpha * L])

# Condição inicial: maioria já imune nas idades mais velhas
S0 = N * np.exp(-0.25 * age)
y0 = np.concatenate([S0, np.zeros(K), np.zeros(K), N - S0,
                     np.zeros(K), np.zeros(K), np.zeros(K)])

anos = np.arange(0, 201)
sol = solve_ivp(modelo, (0, 200), y0, t_eval=anos, method="LSODA",
                rtol=1e-8, atol=1e-12)
print("Integração OK?", sol.success, "|", len(sol.t), "de", len(anos))
if not sol.success or len(sol.t) != len(anos):
    raise SystemExit("A integração falhou; não use os resultados.")

Y = sol.y
total = Y[:5*K].reshape(5, K, -1).sum(axis=(0, 1))
print("Soma da população min/max:", total.min().round(6), total.max().round(6))
print("Menor valor de qualquer compartimento:", Y[:5*K].min())

cv, cz = Y[5*K:6*K], Y[6*K:7*K]
incv = np.diff(cv, axis=1)[:, -20:].mean(axis=1) / N * 1e5   # casos/100 mil/ano
incz = np.diff(cz, axis=1)[:, -20:].mean(axis=1) / N * 1e5

def grupo(lo, hi):
    m = (age >= lo) & (age < hi)
    return np.diff(cz, axis=1)[m, -20:].sum(axis=0).mean() / N[m].sum() * 1e5

mod = {"0-39": grupo(0, 40), "40-59": grupo(40, 60), "60+": grupo(60, 200)}
obs = {"0-39": 0.658, "40-59": 1.128, "60+": 2.059}   # internações/100 mil, 2009-2025 (04_taxas)

print("\nHZ no modelo (casos/100 mil/ano) x internações observadas (por 100 mil/ano):")
for g in mod:
    print(f"  {g:6s} modelo {mod[g]:7.1f} | observado {obs[g]:5.2f} | "
          f"fração hospitalizada implícita {obs[g]/mod[g]:.4f}")
print(f"  Razão 60+/0-39: modelo {mod['60+']/mod['0-39']:.1f} | observado {obs['60+']/obs['0-39']:.1f}")
print("Fração suscetível aos 40 anos ou mais:", (Y[:K, -1] / N)[8:].mean().round(3))

# ---------------- Gráficos ----------------
os.makedirs("figuras", exist_ok=True)
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].semilogy(age, np.maximum(incv, 1e-2), "o-", color="tab:red")
ax[0].set_title("Varicela por idade (casos/100 mil/ano)")
ax[1].plot(age, incz, "o-", color="tab:purple")
ax[1].set_title("Herpes-zóster por idade (casos/100 mil/ano)")
ax[2].plot(age, 1 - Y[:K, -1] / N, "o-", color="tab:green")
ax[2].set_title("Fração já infectada (soroprevalência)")
for a in ax: a.set_xlabel("Idade (anos)")
plt.tight_layout()
plt.savefig("figuras/06_modelo_com_idade.png", dpi=300, bbox_inches="tight")
plt.show()