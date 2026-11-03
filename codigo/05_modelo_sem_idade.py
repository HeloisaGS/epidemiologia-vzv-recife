import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# ---------------- Parâmetros (tempo em ANOS) ----------------
# Ordens de grandeza: confirme cada um na literatura e registre a fonte
mu = 1 / 75              # nascimentos = mortes
R0 = 6.0                 # varicela
sigma = 365 / 14         # E -> I (incubação ~14 dias)
gamma = 365 / 7          # I -> L (infeccioso ~7 dias)
beta = R0 * (gamma + mu) * (sigma + mu) / sigma
alpha = 0.004            # reativação L -> Z (por ano), provisório
rho = 365 / 21           # Z -> L (HZ dura ~3 semanas)
eps = 1e-7               # importação de infecção (evita extinção numérica)

# Estados em FRAÇÕES da população: s, e, i, l, z, cv, cz
# cv e cz = casos acumulados (per capita) de varicela e de HZ
def modelo(t, y):
    s, e, i, l, z, cv, cz = y
    inf = beta * s * (i + eps)
    return [mu - inf - mu * s,
            inf - (sigma + mu) * e,
            sigma * e - (gamma + mu) * i,
            gamma * i + rho * z - (alpha + mu) * l,
            alpha * l - (rho + mu) * z,
            sigma * e,
            alpha * l]

# Condição inicial: equilíbrio endêmico aproximado da varicela
s0 = 1 / R0
i0 = mu * (1 - s0) / (beta * s0)
e0 = (gamma + mu) * i0 / sigma
y0 = [s0, e0, i0, 1 - s0 - e0 - i0, 0, 0, 0]

anos = np.arange(0, 201)
sol = solve_ivp(modelo, (0, anos[-1]), y0, t_eval=anos,
                method="LSODA", rtol=1e-8, atol=1e-12)

print("Integração OK?", sol.success, "|", sol.message)
print("Pontos calculados:", len(sol.t), "de", len(anos))
if not sol.success or len(sol.t) != len(anos):
    raise SystemExit("A integração falhou; não use os resultados abaixo.")

s, e, i, l, z, cv, cz = sol.y

# ---------------- Validação ----------------
total = s + e + i + l + z
print("Soma das frações min/max:", total.min().round(6), total.max().round(6))
print("Menor valor de qualquer compartimento:", sol.y[:5].min())

inc_vzv = np.diff(cv) * 100_000     # casos/100 mil/ano
inc_hz = np.diff(cz) * 100_000

print("\nEquilíbrio (média dos últimos 20 anos):")
print(f"  Varicela: {inc_vzv[-20:].mean():.0f} casos/100 mil/ano")
print(f"  HZ:       {inc_hz[-20:].mean():.0f} casos/100 mil/ano")
print(f"  Suscetíveis: {s[-1]:.3f}  (esperado 1/R0 = {1/R0:.3f})")
print(f"  Risco de HZ na vida ~ alpha/(alpha+mu) = {alpha/(alpha+mu):.2f}")

OBS = 1.0   # internações por 100 mil observadas (taxa total média do 04_taxas.py)
print(f"  Fração hospitalizada implícita ~ {OBS / inc_hz[-20:].mean():.4f}")

# ---------------- Gráficos ----------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].plot(anos, s, label="S"); ax[0].plot(anos, l, label="L")
ax[0].set_title("Fração suscetível e latente"); ax[0].legend()
ax[1].plot(anos[1:], inc_vzv, color="tab:red")
ax[1].set_title("Varicela (casos/100 mil/ano)")
ax[2].plot(anos[1:], inc_hz, color="tab:purple")
ax[2].set_title("Herpes-zóster (casos/100 mil/ano)")
for a in ax: a.set_xlabel("Anos")
plt.tight_layout(); plt.show()