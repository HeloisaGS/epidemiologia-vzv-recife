"""
PARÂMETROS DO MODELO - FONTE ÚNICA.
Edite os valores AQUI. Os scripts 07, 08 e 09 importam este arquivo.
Depois de mudar algo marcado como [CALIBRAÇÃO], rode de novo, nesta ordem: 07 -> 08 -> 09.
O 07 salva a calibração em dados/tratados/parametros_calibrados.json e o 09 lê de lá.
"""
import numpy as np

# ---------- Estrutura etária e demografia ----------
K = 20                      # número de classes etárias
DA = 5.0                    # largura de cada classe (anos)
age = np.arange(K) * DA + DA / 2
a_rate = 1 / DA             # envelhecimento entre classes (por ano)
MU_A, MU_B = 6e-5, 0.095    # mortalidade mu(idade) = MU_A*exp(MU_B*idade)  [PROVISÓRIO] [CALIBRAÇÃO]
mu = MU_A * np.exp(MU_B * age)

# ---------- Varicela e herpes-zóster (taxas por ano) ----------
sigma = 365 / 14            # incubação ~14 dias            [PENDENTE: fonte] [CALIBRAÇÃO]
gamma = 365 / 7             # período infeccioso ~7 dias    [PENDENTE: fonte] [CALIBRAÇÃO]
rho = 365 / 21              # duração do HZ ~21 dias        [CALIBRAÇÃO]
eps = 1e-7                  # importação de infecção (artifício numérico)
R0 = 6.0                    # R0 nominal da varicela        [PENDENTE: fonte] [CALIBRAÇÃO]
ELL = 8.0                   # escala de contatos entre idades (anos) [CALIBRAÇÃO]

# ---------- Vacinação (afeta só o 09) ----------
ANO_INICIO_VACINA = 2013
EFICACIA = 0.80             # [PENDENTE: fonte]
# Cobertura em Recife (SI-PNI/TabNet), em fração. 2013-2017: tetraviral; 2020-2022: varicela.
REAL = {2013: 0.2145, 2014: 0.9490, 2015: 0.7221, 2016: 0.6466, 2017: 0.3338,
        2020: 0.6567, 2021: 0.6293, 2022: 0.6538}
HIP_1819 = 0.65             # 2018-2019 sem dado de varicela -> HIPÓTESE
HIP_FUTURO = 0.65           # 2023 em diante -> HIPÓTESE
COBERTURA = dict(REAL)
COBERTURA.update({2018: HIP_1819, 2019: HIP_1819})
COBERTURA.update({a: HIP_FUTURO for a in range(2023, 2061)})
COBERTURA_BRUTA = dict(COBERTURA)
COBERTURA_BRUTA.update({2018: 0.0344, 2019: 0.0411})   # registros brutos da tetraviral

# ---------- Cenários (afetam só o 09) ----------
ANO_MULT = 2020             # ano em que o multiplicador de reativação passa a valer
MULT_1, MULT_2 = 1.3, 1.6   # [PENDENTE: trocar pelo valor estimado (1,36) e pelo da literatura]
KAPPA_MOD, KAPPA_FORTE = 20.0, 100.0    # reforço exógeno (cenários ilustrativos)

SEED = 42

# ---------- Derivados (não editar) ----------
N = np.zeros(K); N[0] = 1 / (a_rate + mu[0])
for _k in range(1, K):
    N[_k] = N[_k - 1] * a_rate / ((a_rate + mu[_k]) if _k < K - 1 else mu[_k])
N /= N.sum()                # população estacionária por classe
B = (mu * N).sum()          # nascimentos = mortes
_out = a_rate * np.ones(K); _out[-1] = 0
A = -np.diag(_out) + np.diag(_out[:-1], -1)     # operador de envelhecimento

def matriz_contatos(ell):
    return np.exp(-np.abs(age[:, None] - age[None, :]) / ell)

def calcula_beta(R0_alvo, C):
    return R0_alvo * gamma / np.max(np.abs(np.linalg.eigvals(C * (N[:, None] / N[None, :]))))

C = matriz_contatos(ELL)
beta = calcula_beta(R0, C)