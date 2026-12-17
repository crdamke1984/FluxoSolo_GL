"""Geração de exemplo meteorológico inteiramente sintético, sem dados observados.

A base não é um retrato nem um ajuste estatístico de nenhuma estação específica.
Aplica radiação diurna aproximada, chuvas intermitentes, superfície térmica
sazonal e condução 1D com discretização implícita da equação do calor.

Condutividade 1.20 W/(m K), capacidade volumétrica 2.00 MJ/(m³ K),
difusividade 6e-7 m²/s, profundidades 1/5/10 cm, passo 15 min.
Não substitui observações para validação científica nem inferência climática.
"""
from __future__ import annotations

import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import solve_banded
from scipy.ndimage import gaussian_filter1d

from .constantes import DT, Z

LATITUDE_GRAUS = -20.0  # cenário ilustrativo de clima tropical no hemisfério sul
CONDUTIVIDADE = 1.20  # W/(m K)
CAPACIDADE = 2.00e6  # J/(m³ K)
DIFUSIVIDADE = CONDUTIVIDADE / CAPACIDADE  # m²/s
DX = 0.01  # m
PROFUNDIDADE_MAX = 0.75  # m
SEMENTE_PADRAO = 20261117

# Probabilidades ilustrativas de episódios de precipitação por dia (jan-dez).
CHUVA_PROB_MES = np.array([.51, .50, .48, .32, .15, .08, .07, .06, .17, .34, .47, .55])


def gerar_serie_sintetica(
    inicio: str = '2024-01-01',
    fim: str = '2025-12-31',
    semente: int = SEMENTE_PADRAO,
) -> pd.DataFrame:
    """Cria séries sintéticas com relações físicas explícitas.

    ``inicio`` e ``fim`` são dias civis inclusivos; a data inicial é precedida
    internamente por 90 dias de estabilização térmica (não exportados).
    O esquema 1D é Euler implícito em z, com temperatura prescrita na superfície
    e a 75 cm; G(z=1cm) é calculado por Fourier -lambda * dT/dz.
    A radiação é não negativa; precipitação representa mm em cada intervalo.
    """
    dia_inicio = pd.Timestamp(inicio).normalize()
    dia_fim = pd.Timestamp(fim).normalize()
    if pd.isna(dia_inicio) or pd.isna(dia_fim) or dia_fim < dia_inicio:
        raise ValueError('Período inválido: fim deve ser igual ou posterior ao início.')
    if (dia_fim - dia_inicio).days > 3652:
        raise ValueError('Limite de dez anos para a demonstração sintética.')
    if DT != 900.0 or Z != {'T1': .01, 'T5': .05, 'T10': .10}:
        raise ValueError('Este gerador foi formulado para 15 minutos e profundidades 1, 5 e 10 cm.')
    rng = np.random.default_rng(int(semente))
    hora_inicio = dia_inicio - pd.Timedelta(days=90)
    fim_exclusivo = dia_fim + pd.Timedelta(days=1)
    ts = pd.date_range(hora_inicio, fim_exclusivo, freq='15min', inclusive='left')
    n = len(ts)
    dias = pd.date_range(hora_inicio, dia_fim, freq='D')
    n_dias = len(dias)
    passos_dia = 96
    assert n == n_dias * passos_dia

    # Ocorrência e distribuição intradiária da chuva em episódios de 1 a 4h.
    # Volumes são hipóteses sintéticas e não foram ajustados a estações reais.
    prec = np.zeros(n, dtype=float)
    evento_dia = np.zeros(n_dias, dtype=bool)
    for i, dia in enumerate(dias):
        m = dia.month - 1
        if rng.random() >= CHUVA_PROB_MES[m]:
            continue
        evento_dia[i] = True
        num_episodios = 1 + int(rng.random() < .12)
        for _ in range(num_episodios):
            # Maioria dos episódios à tarde, mas há possibilidade de manhã/noite.
            periodo = int(rng.integers(47, 84)) if rng.random() < .70 else int(rng.integers(0, 84))
            duracao = int(rng.integers(4, 14))
            volume = float(np.clip(rng.gamma(1.85, 6.0), .6, 40.0))
            if m in (4, 5, 6, 7):
                volume *= .60
            pesos = rng.gamma(1.6, 1.0, duracao)
            pesos /= pesos.sum()
            a = i * passos_dia + periodo
            b = min(i * passos_dia + passos_dia, a + duracao)
            prec[a:b] += volume * pesos[:b-a] / pesos[:b-a].sum()

    # Nuvens: variação entre dias e suavização de aproximadamente 2h.
    chuva_diaria = prec.reshape(-1, passos_dia).sum(axis=1)
    umidade_mensal = np.array([.70, .70, .65, .48, .33, .20, .20, .20, .38, .51, .65, .70])
    cobertura = np.clip(umidade_mensal[dias.month.to_numpy()-1]
                        + rng.normal(0, .17, n_dias)
                        + np.minimum(chuva_diaria / 38., .30), .04, .92)
    nuvem_15min = gaussian_filter1d(np.repeat(cobertura, passos_dia), sigma=7, mode='nearest')

    # Solar horizontal sob geometria aproximada: valores zero à noite.
    doy = ts.dayofyear.to_numpy()
    hora = ts.hour.to_numpy() + ts.minute.to_numpy() / 60.0
    latitude = np.deg2rad(LATITUDE_GRAUS)
    decl = np.deg2rad(23.44) * np.sin(2*np.pi*(doy-81)/365.2425)
    ang_horario = np.pi * (hora - 12.2) / 12.0
    elev = np.sin(latitude)*np.sin(decl) + np.cos(latitude)*np.cos(decl)*np.cos(ang_horario)
    elev = np.maximum(elev, 0.)
    céu_limpo = 1070. * np.power(elev, 1.18)
    # Nuvens e episódios de chuva reduzem a irradiância instantânea.
    fator_nuvem = .99 - .75 * nuvem_15min
    fator_nuvem = np.where(prec > 0.01, np.minimum(.23, fator_nuvem), fator_nuvem)
    rg = np.clip(céu_limpo * fator_nuvem, 0., 1150.)

    # Temperatura na superfície; forçamento solar vinculado à energia do dia,
    # amplitude térmica atenuada pelas nuvens e resfriamento após chuvas.
    soma_diaria = rg.reshape(-1, passos_dia).sum(axis=1)
    soma_clara = céu_limpo.reshape(-1, passos_dia).sum(axis=1)
    insolacao_rel = np.clip(soma_diaria / np.maximum(soma_clara, 1.), .05, 1.)
    anomalia = np.zeros(n_dias)
    for i in range(1, n_dias):
        anomalia[i] = .82 * anomalia[i-1] + rng.normal(0, .42)
    dia_ano = dias.dayofyear.to_numpy()
    t_media_dias = 25.7 + 2.25 * np.cos(2*np.pi*(dia_ano-32)/365.2425) + anomalia
    amplitude_dias = np.clip(3.3 + 4.4 * insolacao_rel, 3.2, 7.8)
    t_media = gaussian_filter1d(np.repeat(t_media_dias, passos_dia), sigma=20, mode='nearest')
    amplitude = gaussian_filter1d(np.repeat(amplitude_dias, passos_dia), sigma=20, mode='nearest')
    # A superfície atinge o máximo no meio/fim da tarde em dias sem chuva.
    fase_diurna = np.sin(2*np.pi*(hora-9.0)/24.)
    evento_ativo = gaussian_filter1d((prec > .15).astype(float), sigma=5, mode='constant')
    chuva_resfriamento = 1.8 * np.clip(evento_ativo, 0., 1.)
    temp_superficie = t_media + amplitude*fase_diurna - chuva_resfriamento

    # Condição profunda coerente com amortecimento/atraso da onda anual.
    segundos_ano = 365.2425*86400.
    d_anual = np.sqrt(2*DIFUSIVIDADE/(2*np.pi/segundos_ano))
    profundidade_fim = PROFUNDIDADE_MAX
    dia_ano_ts = ts.dayofyear.to_numpy() + hora/24.
    temp_profunda = 25.7 + 2.25*np.exp(-profundidade_fim/d_anual) * np.cos(
        2*np.pi*(dia_ano_ts-32)/365.2425 - profundidade_fim/d_anual
    )

    # Integração implícita da equação C*dT/dt = lambda*d2T/dz2.
    n_niveis = round(PROFUNDIDADE_MAX/DX)+1
    niveis = np.arange(n_niveis)*DX
    razao = DIFUSIVIDADE * DT / DX**2
    n_interior = n_niveis - 2
    ab = np.zeros((3, n_interior))
    ab[0, 1:] = -razao
    ab[1, :] = 1 + 2*razao
    ab[2, :-1] = -razao
    interior = np.linspace(temp_superficie[0], temp_profunda[0], n_niveis)[1:-1]
    t1 = np.empty(n)
    t5 = np.empty(n)
    t10 = np.empty(n)
    g1 = np.empty(n)
    for i in range(n):
        rhs = interior.copy()
        rhs[0] += razao*temp_superficie[i]
        rhs[-1] += razao*temp_profunda[i]
        interior = solve_banded((1, 1), ab, rhs, overwrite_ab=False,
                                overwrite_b=True, check_finite=False)
        # Temperatura em z=0.01, z=0.05, z=0.10, fluxo em z=0.01.
        t1[i], t5[i], t10[i] = interior[0], interior[4], interior[9]
        g1[i] = -CONDUTIVIDADE*(interior[1] - temp_superficie[i])/(2*DX)

    # Pequeno ruído de sensor independente, sem substituir a dinâmica física.
    sel = (ts >= dia_inicio)
    exportar = pd.DataFrame({
        'timestamp': ts[sel].strftime('%d/%m/%Y %H:%M'),
        'RG': np.round(rg[sel], 2),
        'Prec': np.round(prec[sel], 4),
        'G': np.round(g1[sel] + rng.normal(0, .55, np.count_nonzero(sel)), 3),
        'T1': np.round(t1[sel] + rng.normal(0, .025, np.count_nonzero(sel)), 3),
        'T5': np.round(t5[sel] + rng.normal(0, .025, np.count_nonzero(sel)), 3),
        'T10': np.round(t10[sel] + rng.normal(0, .025, np.count_nonzero(sel)), 3),
    })
    return exportar


def salvar_serie_sintetica(
    caminho: str | Path,
    inicio: str = '2024-01-01',
    fim: str = '2025-12-31',
    semente: int = SEMENTE_PADRAO,
) -> Path:
    """Grava somente valores sintéticos no formato de entrada do FluxoSolo GL."""
    destino = Path(caminho)
    destino.parent.mkdir(parents=True, exist_ok=True)
    dados = gerar_serie_sintetica(inicio=inicio, fim=fim, semente=semente)
    dados.to_csv(destino, index=False, encoding='utf-8')
    return destino
