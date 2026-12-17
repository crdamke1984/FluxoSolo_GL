"""Rotinas de visualização científicas (backend não interativo)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
from .constantes import *
from .numerico import metricas, recortar_validacao

# Proveniência: célula 027
def experiment_title(key):
    return EXPERIMENT_TITLES_EN.get(key, key)

# Proveniência: célula 027
def salvar_figura(fig, prefixo, out):
    for extensao in ('png', 'pdf'):
        fig.savefig(out/f'{prefixo}.{extensao}', dpi=210, bbox_inches='tight')

# Proveniência: célula 027
def grafico_serie_longa(experimento, df, intervalo, frequencia, out, modelos=MODELOS_PARA_GRAFICOS):
    """Média agregada APENAS para o desenho; RMSE calculado em 15 min."""
    janela = recortar_validacao(df, *intervalo)
    serie = janela.set_index('timestamp')[['G_medido'] + list(modelos)].resample(frequencia).mean()
    usa_suavizacao = experimento == 'interanual_2024_2025'
    if usa_suavizacao:
        # frequência de 6 h -> 4 pontos por dia; 28 pontos ~= 7 dias
        serie_suave = serie.rolling(window=28, center=True, min_periods=1).mean()
    else:
        serie_suave = serie.copy()

    fig, eixos = plt.subplots(3, 2, figsize=(17, 10.6), sharex=True,
                             constrained_layout=True)
    eixos = np.ravel(eixos)
    for ax, modelo in zip(eixos, modelos):
        y = janela.G_medido.to_numpy(float)
        yh = janela[modelo].to_numpy(float)
        met = metricas(y, yh)

        if usa_suavizacao:
            ax.plot(serie.index, serie.G_medido, color='#202124', lw=0.45, alpha=0.25,
                    rasterized=True)
            ax.plot(serie.index, serie[modelo], color='#C26439', lw=0.45, alpha=0.22,
                    rasterized=True)
            ax.plot(serie_suave.index, serie_suave.G_medido, color='#202124', lw=1.55,
                    label=r'$G_{\mathrm{measured}}$ (6-hour mean + 7-day moving average)', rasterized=True)
            ax.plot(serie_suave.index, serie_suave[modelo], color='#C26439', lw=1.25,
                    label=r'$G_{\mathrm{estimated}}$ (6-hour mean + 7-day moving average)', rasterized=True)
        else:
            ax.plot(serie.index, serie.G_medido, color='#202124', lw=1.15,
                    label=r'$G_{\mathrm{measured}}$', rasterized=True)
            ax.plot(serie.index, serie[modelo], lw=0.9, color='#C26439',
                    label=r'$G_{\mathrm{estimated}}$', rasterized=True)

        ax.axhline(0, color='gray', lw=0.6, alpha=0.65)
        ax.set_title(f'{ROTULOS_GRAFICOS.get(modelo, modelo)} | RMSE (15 min): {met["RMSE"]:.2f} W/m²', fontsize=11)
        ax.set_ylabel(r'Soil heat flux (W m$^{-2}$)')
        ax.grid(alpha=0.25, linewidth=.4)
        if usa_suavizacao:
            ax.xaxis.set_major_locator(mdates.MonthLocator(interval=2))
            ax.xaxis.set_major_formatter(mdates.DateFormatter('%b/%Y'))
            ax.tick_params(axis='x', rotation=0)
        else:
            ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=7))
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(ax.xaxis.get_major_locator()))
        ax.legend(loc='upper right', fontsize=7.4, frameon=False)
    for ax in eixos[-2:]:
        ax.set_xlabel('Date (validation)')
    supt = (f'Measured vs. estimated soil heat flux — {experiment_title(experimento)} | '
            f'{janela.timestamp.min():%d/%m/%Y} to {janela.timestamp.max():%d/%m/%Y}')
    if usa_suavizacao:
        supt += ' | thin lines: 6-hour mean; thick lines: 7-day moving average'
    else:
        supt += f' | plotted averages: {frequencia}'
    fig.suptitle(supt, fontsize=12.6)
    salvar_figura(fig, f'serie_longa_{experimento}', out)
    plt.close(fig)
    return janela, serie

# Proveniência: célula 027
def grafico_dispersao_validacao(experimento, df, out, modelos=MODELOS_PARA_GRAFICOS):
    """Todos os pontos de 15 min, identidade 1:1 e regressão só descritiva."""
    fig, eixos = plt.subplots(3, 2, figsize=(13, 16), constrained_layout=True)
    eixos = np.ravel(eixos)
    estatisticas = []
    for ax, modelo in zip(eixos, modelos):
        x = df.G_medido.to_numpy(float)
        y = df[modelo].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        xv, yv = x[ok], y[ok]
        met = metricas(xv, yv)
        if len(xv) < 3:
            ax.text(.5,.5,'Insufficient data',transform=ax.transAxes,ha='center')
            estatisticas.append({'experimento': experimento, 'modelo': modelo, **met})
            continue
        limite_min = min(np.min(xv), np.min(yv))
        limite_max = max(np.max(xv), np.max(yv))
        margem = max((limite_max-limite_min)*0.05, 1.0)
        limites = (limite_min-margem, limite_max+margem)
        ax.scatter(xv, yv, s=2.0, alpha=.09, marker='.',
                   color='#286E96', rasterized=True)
        ax.plot(limites, limites, color='#282828', ls='--', lw=1.15, label='1:1 reference')
        a, b = np.polyfit(xv, yv, 1)
        xx = np.array(limites)
        ax.plot(xx, a*xx+b, color='#BA5F39', lw=1.05,
                label=f'Descriptive fit: y={a:.2f}x{b:+.2f}')
        ax.set_xlim(limites)
        ax.set_ylim(limites)
        ax.set_aspect('equal', adjustable='box')
        ax.set_xlabel(r'$G_{\mathrm{measured}}$ (W m$^{-2}$)')
        ax.set_ylabel(r'$G_{\mathrm{estimated}}$ (W m$^{-2}$)')
        ax.set_title(ROTULOS_GRAFICOS.get(modelo, modelo))
        ax.text(.04, .96,
                f'N={met["N"]:,} | RMSE={met["RMSE"]:.2f} W/m²\n'
                f'R²(Pearson)={met["R2_Pearson"]:.3f} | NSE={met["NSE"]:.3f}',
                transform=ax.transAxes, va='top', fontsize=8.5,
                bbox={'facecolor': 'white', 'alpha': .84, 'edgecolor': 'none'})
        ax.legend(loc='lower right', fontsize=8, frameon=True)
        ax.grid(alpha=.19, lw=.45)
        estatisticas.append({'experimento': experimento, 'modelo': modelo,
                             'slope_descritivo': float(a),
                             'intercepto_descritivo': float(b), **met})
    fig.suptitle(f'Scatter plot — full validation — {experiment_title(experimento)} | '
                 'original 15-minute observations', fontsize=13)
    salvar_figura(fig, f'dispersao_validacao_{experimento}', out)
    plt.close(fig)
    return pd.DataFrame(estatisticas)

# Proveniência: célula 032
def grafico_barras_metrica(tabela, experimento, metrica, modelos, out):
    w = tabela.loc[tabela.experimento.eq(experimento)].copy()
    piv = w.pivot(index='modelo', columns='conjunto', values=metrica).reindex(modelos)
    y = np.arange(len(modelos), dtype=float)
    altura = 0.36
    fig, ax = plt.subplots(figsize=(12.5, max(5.2, 0.48*len(modelos)+2.0)))
    barras_cal = ax.barh(y - altura/2, piv['Calibração'].to_numpy(float),
                         height=altura, label='Calibration')
    barras_val = ax.barh(y + altura/2, piv['Validação'].to_numpy(float),
                         height=altura, label='Validation')
    ax.set_yticks(y, [ROTULOS_GRAFICOS.get(m, m) for m in modelos])
    ax.invert_yaxis()
    ax.set_xlabel(ROTULOS_METRICAS[metrica])
    ax.set_title(f'{metrica if metrica != "R2_Pearson" else "R² (Pearson)"} — '
                 f'{ROTULOS_EXPERIMENTOS.get(experimento, experimento)}\n'
                 'Calibration vs. validation (original 15-minute observations)')
    ax.axvline(0, linewidth=0.8, linestyle='--', alpha=0.6)
    if metrica in ('NSE', 'R2_Pearson'):
        ax.axvline(1, linewidth=0.85, linestyle=':', alpha=0.65)
    ax.grid(axis='x', alpha=0.22)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc='best')
    # Texto orientativo para comparação científica das métricas.
    interpretacao = ('Best: closest to zero (consider sign)' if metrica == 'BIAS'
                    else 'Best: closest to 1' if metrica in ('NSE','R2_Pearson')
                    else 'Best: lower values')
    fig.text(0.52, 0.01, interpretacao, ha='center', va='bottom', fontsize=9)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    nome_arq = f'barras_{metrica.lower()}_{experimento}'
    for extensao in ('png', 'pdf'):
        fig.savefig(out / f'{nome_arq}.{extensao}', dpi=200, bbox_inches='tight')
    
    plt.close(fig)
    return nome_arq

# Proveniência: célula 049
def _estatisticas_disp(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]; y = y[ok]
    if len(x) < 3:
        return {
            'N': len(x), 'RMSE': np.nan, 'NSE': np.nan, 'R2_Pearson': np.nan,
            'slope_descritivo': np.nan, 'intercepto_descritivo': np.nan,
            'x': x, 'y': y
        }
    met = metricas(x, y)
    slope, intercept = np.polyfit(x, y, 1)
    return {
        'N': len(x),
        'RMSE': float(met['RMSE']),
        'NSE': float(met['NSE']),
        'R2_Pearson': float(met['R2_Pearson']),
        'slope_descritivo': float(slope),
        'intercepto_descritivo': float(intercept),
        'x': x, 'y': y,
    }

# Proveniência: célula 049
def figura_dispersao_combinada_dia_noite(p, G_observado, dia, noite, out, experimento=EXPERIMENTO_RESIDUOS,
                                          modelos=MODELOS_DIA_NOITE):
    fig, eixos = plt.subplots(2, 2, figsize=(13.2, 10.6), sharex=True, sharey=True,
                              constrained_layout=True)
    eixos = np.ravel(eixos)
    linhas = []

    # Escala compartilhada FIXA em todos os painéis. No código anterior,
    # set_xlim/set_ylim dentro do laço alterava os limites dos demais eixos,
    # pois a figura utiliza sharex=True e sharey=True.
    vetores = [np.asarray(G_observado, dtype=float)]
    vetores += [np.asarray(p[modelo], dtype=float) for modelo in modelos]
    finitos = np.concatenate([v[np.isfinite(v)] for v in vetores])
    if finitos.size == 0:
        raise ValueError('Sem dados válidos para os gráficos de dispersão.')
    limite_min, limite_max = float(finitos.min()), float(finitos.max())
    margem = max(1.0, 0.05 * (limite_max - limite_min))
    lims = (limite_min - margem, limite_max + margem)

    for ax, modelo in zip(eixos, modelos):
        y_true = G_observado
        y_pred = np.asarray(p[modelo], dtype=float)

        est_dia = _estatisticas_disp(y_true[dia], y_pred[dia])
        est_noite = _estatisticas_disp(y_true[noite], y_pred[noite])

        x_dia, y_dia = est_dia['x'], est_dia['y']
        x_noite, y_noite = est_noite['x'], est_noite['y']

        linhas.append({'experimento': experimento, 'modelo': modelo, 'periodo': 'dia',
                       'N': est_dia['N'], 'RMSE': est_dia['RMSE'], 'NSE': est_dia['NSE'],
                       'R2_Pearson': est_dia['R2_Pearson'],
                       'slope_descritivo': est_dia['slope_descritivo'],
                       'intercepto_descritivo': est_dia['intercepto_descritivo']})
        linhas.append({'experimento': experimento, 'modelo': modelo, 'periodo': 'noite',
                       'N': est_noite['N'], 'RMSE': est_noite['RMSE'], 'NSE': est_noite['NSE'],
                       'R2_Pearson': est_noite['R2_Pearson'],
                       'slope_descritivo': est_noite['slope_descritivo'],
                       'intercepto_descritivo': est_noite['intercepto_descritivo']})


        ax.scatter(x_dia, y_dia, s=10, alpha=0.14, color='red',
                   label='Day', rasterized=True, zorder=2)
        ax.scatter(x_noite, y_noite, s=10, alpha=0.14, color='blue',
                   label='Night', rasterized=True, zorder=2)
        ax.plot(lims, lims, 'k--', lw=2.0, label='y = x', zorder=3)

        xs = np.linspace(lims[0], lims[1], 200)
        line_day, = ax.plot(
            xs, est_dia['slope_descritivo'] * xs + est_dia['intercepto_descritivo'],
            color='red', linestyle=':', lw=FIT_LW, label='Day fit', zorder=5
        )
        line_day.set_path_effects([
            pe.Stroke(linewidth=FIT_WHITE_HALO_LW, foreground='white'),
            pe.Normal(),
        ])

        line_night, = ax.plot(
            xs, est_noite['slope_descritivo'] * xs + est_noite['intercepto_descritivo'],
            color='blue', linestyle=':', lw=FIT_LW, label='Night fit', zorder=6
        )
        line_night.set_path_effects([
            pe.Stroke(linewidth=FIT_WHITE_HALO_LW, foreground='white'),
            pe.Normal(),
        ])

        ax.set_xlim(*lims)
        ax.set_ylim(*lims)
        ax.grid(alpha=0.25, linewidth=0.4)
        ax.set_title(ROTULOS_DIA_NOITE.get(modelo, modelo), fontsize=12)
        ax.set_xlabel('G measured (W/m²)')
        ax.set_ylabel('G estimated (W/m²)')
        ax.legend(loc='lower right', fontsize=8, frameon=True, facecolor='white', framealpha=0.95)

        texto = (
            f'Day:  RMSE = {est_dia["RMSE"]:.2f},  $R^2$ = {est_dia["R2_Pearson"]:.3f},  a = {est_dia["slope_descritivo"]:.3f}\n'
            f'Night: RMSE = {est_noite["RMSE"]:.2f}, $R^2$ = {est_noite["R2_Pearson"]:.3f}, a = {est_noite["slope_descritivo"]:.3f}'
        )
        ax.text(0.02, 0.98, texto, transform=ax.transAxes,
                ha='left', va='top', fontsize=8,
                bbox=dict(boxstyle='round,pad=0.28', fc='white', ec='0.75', alpha=0.9))

    fig.suptitle('Measured vs. estimated soil heat flux — day/night | 2025 interannual validation', fontsize=16)
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'dispersao_combinada_dia_noite_{experimento}.{ext}',
                    dpi=220, bbox_inches='tight')
    plt.close(fig)
    return pd.DataFrame(linhas)

