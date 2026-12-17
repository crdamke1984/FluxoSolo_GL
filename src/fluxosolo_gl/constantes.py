"""Parâmetros fixos do protocolo reproduzido do notebook original.

Limites para lambda, capacidade térmica e pesos eta são ILUSTRATIVOS.
Alterá-los requer revisão científica e emissão de uma nova versão do programa.
"""

# Célula 002
SEED = 42

# Célula 002
DT = 900.0

# Célula 002
Z = {'T1': .01, 'T5': .05, 'T10': .10}

# Célula 002
DELTA_Z = Z['T10'] - Z['T1']

# Célula 002
WARMUP_DIAS = 8

# Célula 002
LAMBDA_BOUNDS = (.05, 4.0)

# Célula 002
C_BOUNDS = (.5e6, 4e6)

# Célula 002
ETAS = [0.0, 1e-4, 1e-2]

# Célula 014
PLANOS = {
    'interanual_2024_2025': (('2024-01-01','2025-01-01'), ('2025-01-01','2026-01-01')),
    'janela_chuvosa': (('2024-11-01','2025-01-01'), ('2025-01-01','2025-05-01')),
    'janela_seca': (('2025-05-01','2025-07-01'), ('2025-07-01','2025-11-01')),
}

# Célula 014
JANELA_T0_GRADIENTE = (6, 10)

# Célula 027
MODELOS_PARA_GRAFICOS = ['M1', 'M2', 'HOD', 'HOD_intercepto', 'M3', 'M4']

# Célula 027
ROTULOS_GRAFICOS = {
    'M1': 'M1', 'M2': 'M2',
    'HOD': 'HOD', 'HOD_intercepto': 'HOD + intercept',
    'M3': 'M3', 'M4': 'M4',
    'M3_multicamadas':'M3-3T',
    'M4_multicamadas':'M4-3T',
    'Inverso_K10_eta0':'Inverse K10 (unpenalized)',
    'Inverso_Ktrap_eta0':'Inverse Ktrap (unpenalized)'
}

# Célula 027
JANELAS_GRAFICOS = {
    'interanual_2024_2025': ('2025-01-10', '2026-01-01'),  # ~um ano de validação
    'janela_chuvosa': ('2025-02-01', '2025-04-02'),       # 60 dias consecutivos
    'janela_seca': ('2025-08-01', '2025-10-01'),          # 61 dias consecutivos
}

# Célula 027
FREQUENCIAS_VISUAIS = {
    'interanual_2024_2025': '6h', 'janela_chuvosa': '3h', 'janela_seca': '3h'
}

# Célula 027
EXPERIMENT_TITLES_EN = {
    'interanual_2024_2025': 'Interannual (2024–2025)',
    'janela_chuvosa': 'Rainy-season window',
    'janela_seca': 'Dry-season window',
}

# Célula 031
MODELOS_BARRAS = [
    'M1', 'M2', 'HOD', 'HOD_intercepto', 'M3', 'M4',
    'M3_multicamadas', 'M4_multicamadas',
    'Inverso_K10_eta0', 'Inverso_Ktrap_eta0'
]

# Célula 031
METRICAS_BARRAS = ('RMSE', 'MAE', 'BIAS', 'NSE', 'R2_Pearson')

# Célula 031
ROTULOS_METRICAS = {
    'RMSE': 'RMSE (W m$^{-2}$)',
    'MAE': 'MAE (W m$^{-2}$)',
    'BIAS': 'BIAS (W m$^{-2}$)',
    'NSE': 'NSE (dimensionless)',
    'R2_Pearson': '$R^2$ (Pearson; dimensionless)',
}

# Célula 031
ROTULOS_EXPERIMENTOS = {
    'interanual_2024_2025': 'Interannual (2024 → 2025)',
    'janela_chuvosa': 'Rainy season',
    'janela_seca': 'Dry season',
}

# Célula 040
MODELOS_T0 = {
    'HOD': (['F_T10'], False),
    'HOD_intercepto': (['F_T10'], True),
    'M3': (['F_T10', 'K10'], False),
    'M4': (['F_T10', 'K10'], True),
}

# Célula 047
EXPERIMENTO_RESIDUOS = 'interanual_2024_2025'

# Célula 047
MODELOS_RESIDUOS_HORARIOS = ['M1', 'M2', 'HOD', 'M3', 'M4']

# Célula 047
MODELOS_RESIDUOS_DETALHE = ['HOD', 'M3', 'M4']

# Célula 047
ESTILOS_RESIDUOS = {
    'M1': {'color': '#C65352', 'linestyle': '--'},
    'M2': {'color': '#CC8B16', 'linestyle': '-.'},
    'HOD': {'color': '#167F93', 'linestyle': '-'},
    'M3': {'color': '#7555A7', 'linestyle': '-'},
    'M4': {'color': '#27805B', 'linestyle': ':'},
}

# Célula 049
FIT_LW = 3.6

# Célula 049
FIT_WHITE_HALO_LW = 7.2

# Célula 049
MODELOS_DIA_NOITE = ['HOD', 'HOD_intercepto', 'M3', 'M4']

# Célula 049
ROTULOS_DIA_NOITE = {
    'HOD': 'HOD',
    'HOD_intercepto': 'HOD + intercept',
    'M3': 'M3 (joint fit)',
    'M4': 'M4 (fit + intercept)'
}
