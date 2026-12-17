"""Execução sequencial e auditável dos experimentos científicos.

A rotina foi reorganizada a partir do notebook do usuário. Modelos, limiares,
planos experimentais e equações seguem a implementação original.
"""
from pathlib import Path
import hashlib
import json
import logging
import numpy as np
import pandas as pd
from . import __version__
from .constantes import *
from .numerico import *
from .graficos import *
import matplotlib.pyplot as plt

logger = logging.getLogger(__name__)


def executar_analise(arquivo_dados: Path, pasta_saida: Path, gerar_figuras: bool = True) -> Path:
    """Executa todos os protocolos e salva CSV, figuras e metadados na pasta escolhida.

    Exige dados de 15 minutos nas janelas temporais especificadas no protocolo.
    Nunca preenche lacunas nem reajusta modelos utilizando a validação.
    """
    arquivo_dados = Path(arquivo_dados).expanduser().resolve()
    OUT = Path(pasta_saida).expanduser().resolve()
    if not arquivo_dados.is_file():
        raise FileNotFoundError(f'CSV não encontrado: {arquivo_dados}')
    OUT.mkdir(parents=True, exist_ok=True)
    logger.info('Iniciando análise: %s', arquivo_dados)

    # ================= Notebook: célula 003 =================
    dados = importar_dados(arquivo_dados)

    print('Observações:', len(dados), '| Período:', dados.timestamp.min(), 'até', dados.timestamp.max())

    print(dados.head())

    # ================= Notebook: célula 005 =================
    qc, qc_global = relatorio_qualidade(dados)

    print(qc)

    print(qc_global)

    qc.to_csv(OUT/'controle_qualidade.csv', index=False)

    janelas_qualidade = validar_protocolos_temporais(dados)
    janelas_qualidade.to_csv(OUT/'controle_qualidade_janelas.csv', index=False)
    if not janelas_qualidade.valido.all():
        raise ValueError('As janelas temporais de calibração/validação apresentam lacunas ou medições essenciais inválidas; consulte controle_qualidade_janelas.csv.')
    alertas_rg = dados.loc[dados.RG.lt(0), ['timestamp', 'RG']].copy()
    if not alertas_rg.empty:
        alertas_rg.to_csv(OUT/'alertas_radiacao_negativa.csv', index=False)
        logger.warning('Encontrados %d registros com radiação global negativa; não foram corrigidos e poderão afetar a classificação dia/noite.', len(alertas_rg))


    pm = (dados.set_index('timestamp')['Prec'].resample('MS').sum(min_count=1)
          .rename('Prec_mm').reset_index())

    pm['regime_80mm'] = np.where(pm.Prec_mm >= 80, 'chuvoso', 'seco')

    pm.to_csv(OUT/'precipitacao_mensal.csv', index=False)

    print(pm)

    # ================= Notebook: célula 006 =================
    if gerar_figuras:
        fig, ax = plt.subplots(figsize=(10, 3.5))

        p2024 = pm[(pm.timestamp >= '2024-01-01') & (pm.timestamp < '2026-01-01')]

        ax.bar(p2024.timestamp, p2024.Prec_mm, width=21, label='Monthly precipitation')

        ax.axhline(80, color='black', ls='--', lw=1, label='Operational threshold: 80 mm/month')

        ax.set(xlabel='Month', ylabel='Monthly precipitation (mm)')

        ax.legend()

        fig.autofmt_xdate()

        fig.tight_layout()

        fig.savefig(OUT/"precipitacao_mensal_secao2-7.pdf", format="pdf", bbox_inches="tight")

        plt.close(fig)

    # ================= Notebook: célula 009 =================
    print(teste_gl())

    # ================= Notebook: célula 014 =================
    for plano in PLANOS:
        c,v = obter_split(dados, plano)
        print(plano, ': calibração=', len(c), ', validação=', len(v))

    # ================= Notebook: célula 016 =================
    cal,val=obter_split(dados, 'interanual_2024_2025')

    prev,par=modelos_referencia(cal,val)

    print('Parâmetros M1/M2:')

    print(pd.DataFrame(par).T.loc[['M1','M2']])

    # ================= Notebook: célula 018 =================
    cal_diag, val_diag = obter_split(dados, 'interanual_2024_2025')

    alpha_diag, amplitudes_diag = difusividade_amplitude(cal_diag)

    linhas_diag = []

    for metodo in ['M1', 'M2']:
        lam, n_grad = lambda_gradiente(cal_diag, metodo)
        capacidade = lam / alpha_diag if lam > 0 and alpha_diag > 0 else np.nan
        efusividade = np.sqrt(lam * capacidade) if np.isfinite(capacidade) else np.nan
        linhas_diag.append({'modelo': metodo, 'N_grad': n_grad, 'lambda_W_mK': lam,
                            'alpha_m2_s': alpha_diag, 'C_J_m3K': capacidade,
                            'I_W_s05_m2K': efusividade})

    tabela_m1_m2 = pd.DataFrame(linhas_diag)

    print('Parâmetros identificados usando SOMENTE 2024:')

    print(tabela_m1_m2)

    print('Amplitude térmica por mês de calibração e inclusão no cálculo de alpha:')

    print(amplitudes_diag.round(6))

    tabela_m1_m2.to_csv(OUT/'detalhes_parametros_M1_M2.csv', index=False)

    amplitudes_diag.to_csv(OUT/'amplitudes_difusividade_M1_M2.csv', index=True)

    # ================= Notebook: célula 020 =================
    for k in ['K10','Ktrap']:
        for eta in ETAS:
            nome=f'Inverso_{k}_eta{eta:g}'
            par[nome]=ajustar_fisico(cal,k,eta)
            prev[nome]=prever_fisico(val,par[nome])

    print('Parâmetros das inversões restritas:')

    print(pd.DataFrame({k:v for k,v in par.items() if k.startswith('Inverso')}).T)

    # ================= Notebook: célula 022 =================
    comparativo=pd.DataFrame([{'modelo':nome,**metricas(val.G.to_numpy(),pred)} for nome,pred in prev.items()])

    comparativo=comparativo.sort_values('RMSE')

    print(comparativo)

    comparativo.to_csv(OUT/'comparacao_2024_2025.csv',index=False)

    # ================= Notebook: célula 023 =================
    if gerar_figuras:
        fig, ax=plt.subplots(figsize=(10,5))

        selec=comparativo[np.isfinite(comparativo.RMSE)]

        ax.barh(selec.modelo,selec.RMSE)

        ax.invert_yaxis()

        ax.set(xlabel='Validation RMSE (W/m²)',title='Calibration: 2024 | Validation: 2025')

        fig.tight_layout()

        fig.savefig(OUT/'rmse_2024_2025.pdf',format="pdf", bbox_inches="tight")

        plt.close(fig)

    # ================= Notebook: célula 025 =================
    metodos=[]

    parametros=[]

    pacotes={}

    for nome in PLANOS:
        mr,pa,p,treino,teste=executar_protocolo(dados, nome)
        metodos.append(mr);parametros.append(pa)
        pacotes[nome]=(p,treino,teste)

    resultados=pd.concat(metodos,ignore_index=True)

    parametros=pd.concat(parametros,ignore_index=True)

    resultados.to_csv(OUT/'resultados_todos_experimentos.csv',index=False)

    parametros.to_csv(OUT/'parametros_todos_experimentos.csv',index=False)

    print(resultados.pivot(index='modelo', columns='experimento',values='RMSE').round(3))

    # ================= Notebook: célula 028 =================
    estatisticas_graficos = []

    for experiencia in PLANOS:
        predicoes, treino, validacao = pacotes[experiencia]
        tabela = tabela_predicoes_validacao(validacao, predicoes)
        periodo = JANELAS_GRAFICOS[experiencia]
        if gerar_figuras:
            janela, suavizada = grafico_serie_longa(
                experiencia, tabela, periodo, FREQUENCIAS_VISUAIS[experiencia], OUT
            )
            estatisticas_graficos.append(grafico_dispersao_validacao(experiencia, tabela, OUT))
        else:
            janela = recortar_validacao(tabela, *periodo)
            suavizada = janela.set_index('timestamp')[['G_medido'] + MODELOS_PARA_GRAFICOS].resample(
                FREQUENCIAS_VISUAIS[experiencia]
            ).mean()
            estatisticas_graficos.append(calcular_dispersao_validacao(experiencia, tabela))
        tabela.to_csv(OUT/f'predicoes_15min_validacao_{experiencia}.csv', index=False)
        janela.to_csv(OUT/f'predicoes_15min_janela_{experiencia}.csv', index=False)
        suavizada.to_csv(OUT/f'predicoes_agregadas_janela_{experiencia}.csv', index=True)

    estatisticas_disp = pd.concat(estatisticas_graficos, ignore_index=True)

    estatisticas_disp.to_csv(OUT/'estatisticas_dispersoes_validacao.csv', index=False)

    print('Indicadores da validação completa (sem suavização e sem calibrar novamente):')

    print(estatisticas_disp[['experimento','modelo','N','RMSE','MAE','BIAS','NSE',
                                'R2_Pearson','slope_descritivo','intercepto_descritivo']].round(4))

    # ================= Notebook: célula 031 =================
    metricas_conjuntos, modelos_exibidos = montar_metricas_duas_amostras(
        pacotes, parametros, MODELOS_BARRAS
    )

    metricas_conjuntos.to_csv(OUT / 'metricas_calibracao_validacao_todos_modelos.csv', index=False)

    metricas_barras = metricas_conjuntos.loc[metricas_conjuntos.modelo.isin(modelos_exibidos)].copy()

    metricas_barras.to_csv(OUT / 'metricas_calibracao_validacao_modelos_graficos.csv', index=False)

    for (experimento, conjunto), bloco in metricas_conjuntos.groupby(['experimento', 'conjunto']):
        ns = bloco.loc[bloco.N.gt(0), 'N'].unique()
        assert len(ns) == 1, f'Amostras diferentes entre modelos: {experimento}/{conjunto}'

    for _, linha in metricas_conjuntos[metricas_conjuntos.conjunto.eq('Validação')].iterrows():
        linha_original = resultados.loc[
            resultados.experimento.eq(linha.experimento) & resultados.modelo.eq(linha.modelo)
        ]
        if int(linha.N) == int(linha_original.iloc[0].N):
            assert np.isclose(linha.RMSE, linha_original.iloc[0].RMSE,
                              equal_nan=True, atol=1e-7), f'RMSE inconsistente em {linha.modelo}'

    print('Métricas calculadas sem recalibração; modelos disponíveis:', metricas_conjuntos.modelo.nunique())

    print('Modelos nos gráficos:', len(modelos_exibidos))

    print(metricas_barras.loc[
        metricas_barras.experimento.eq('interanual_2024_2025'),
        ['conjunto','modelo','N','RMSE','MAE','BIAS','NSE','R2_Pearson']
    ].round(4))

    # ================= Notebook: célula 032 =================
    if gerar_figuras:
        arquivos_barras = []

        for experimento in PLANOS:
            for metrica in METRICAS_BARRAS:
                arquivos_barras.append(grafico_barras_metrica(
                    metricas_barras, experimento, metrica, modelos_exibidos, OUT
                ))

        print(f'{len(arquivos_barras)} gráficos gerados em PNG e PDF na pasta {OUT}/')

    # ================= Notebook: célula 035 =================
    diagnosticos=[]

    for plano in PLANOS:
        c,v=obter_split(dados, plano)
        for k in ['K10','Ktrap']:
            diagnosticos.append({'experimento':plano,'K':k,**diagnostico_X(c,k)})

    diagnosticos=pd.DataFrame(diagnosticos)

    print(diagnosticos)

    diagnosticos.to_csv(OUT/'diagnosticos_condicionamento.csv',index=False)

    # ================= Notebook: célula 036 =================
    if gerar_figuras:
        cal,val=obter_split(dados, 'interanual_2024_2025')

        malha_l=np.linspace(*LAMBDA_BOUNDS,40)

        malha_c=np.linspace(C_BOUNDS[0]/1e6,C_BOUNDS[1]/1e6,40)

        G=cal.G.to_numpy()

        F=cal.F_T10.to_numpy()

        K=cal.K10.to_numpy()

        A=np.mean(F*F)

        B=np.mean(K*K)

        D=np.mean(F*K)

        E=np.mean(G*F)

        H=np.mean(G*K)

        Y=np.mean(G*G)

        perda=np.empty((len(malha_c),len(malha_l)))

        for i,cm in enumerate(malha_c):
            for j,lam in enumerate(malha_l):
                C=cm*1e6; I=np.sqrt(lam*C)
                perda[i,j]=I*I*A+C*C*B+2*I*C*D-2*I*E-2*C*H+Y

        fig,ax=plt.subplots(figsize=(7,5))

        im=ax.contourf(malha_l,malha_c,perda,levels=28)

        fig.colorbar(im,ax=ax,label='Calibration MSE (W²/m⁴)')

        ax.set(xlabel='lambda (W m⁻¹ K⁻¹)',ylabel='C (MJ m⁻³ K⁻¹)',title='Unpenalized objective function surface')

        fig.tight_layout()

        fig.savefig(OUT/'superficie_inversa.pdf',format="pdf", bbox_inches="tight")

        plt.close(fig)

    # ================= Notebook: célula 038 =================
    cal,val=obter_split(dados, 'interanual_2024_2025')

    prof=[]

    for t_col in ['T1','T5','T10']:
        col='F_'+t_col
        coef=mmq(cal,[col],intercepto=False)
        pred=preditor_linear(coef,val,[col])
        prof.append({'profundidade':t_col,'I_efetivo':float(coef[0]),**metricas(val.G,pred)})

    prof=pd.DataFrame(prof)

    print(prof)

    prof.to_csv(OUT/'sensibilidade_profundidade.csv',index=False)

    # ================= Notebook: célula 040 =================
    comparacao_t0_linhas, parametros_t0_linhas, metadados_t0 = [], [], []

    candidatos_t0_linhas = []

    pares_t0 = {}

    for plano in PLANOS:
        alinhados, metas = alinhar_estrategias_t0(dados, plano)
        metadados_t0.extend(metas)
        treino_bruto = escolher_janela(dados, *PLANOS[plano][0])
        _, cand = estimar_t0_por_gradiente(treino_bruto, *JANELA_T0_GRADIENTE)
        cand['experimento'] = plano
        candidatos_t0_linhas.append(cand)
        pares_t0[plano] = alinhados
        for criterio, (treino, teste) in alinhados.items():
            for nome_modelo, (colunas, intercepto) in MODELOS_T0.items():
                beta = mmq(treino, colunas, intercepto=intercepto)
                pred = preditor_linear(beta, teste, colunas, intercepto=intercepto)
                comparacao_t0_linhas.append({
                    'experimento':plano, 'criterio_t0':criterio,
                    'modelo':nome_modelo, **metricas(teste.G, pred)
                })
                for par_nome, valor in zip(
                    (['beta0'] if intercepto else []) + colunas, beta
                ):
                    parametros_t0_linhas.append({
                        'experimento':plano, 'criterio_t0':criterio,
                        'modelo':nome_modelo, 'parametro':par_nome,
                        'valor':float(valor)
                    })
            # Inversões com propriedades físicas restringidas (sem escolher hiperparâmetros na validação).
            for k in ['K10','Ktrap']:
                modelo = f'Inverso_restrito_{k}'
                ajustados = ajustar_fisico(treino, armazenamento=k, eta=0.0)
                pred = prever_fisico(teste, ajustados)
                comparacao_t0_linhas.append({
                    'experimento':plano, 'criterio_t0':criterio,
                    'modelo':modelo, **metricas(teste.G, pred)
                })
                for par_nome in ['lambda','C','alpha','I']:
                    parametros_t0_linhas.append({
                        'experimento':plano, 'criterio_t0':criterio,
                        'modelo':modelo, 'parametro':par_nome,
                        'valor':ajustados[par_nome]
                    })

    comparacao_criterios_t0 = pd.DataFrame(comparacao_t0_linhas)

    parametros_criterios_t0 = pd.DataFrame(parametros_t0_linhas)

    diagnostico_criterios_t0 = pd.DataFrame(metadados_t0)

    candidatos_t0_gradiente = pd.concat(candidatos_t0_linhas, ignore_index=True)

    assert (comparacao_criterios_t0.groupby(['experimento','modelo'])['N'].nunique() == 1).all()

    base = comparacao_criterios_t0.pivot(index=['experimento','modelo'],
                                        columns='criterio_t0', values='RMSE')

    base['delta_RMSE_grad_menos_cron'] = base['gradiente'] - base['cronologico']

    print('Horários t0 escolhidos exclusivamente no treinamento:')

    print(diagnostico_criterios_t0[['experimento','criterio_t0',
        'horario_gradiente_treino','t0_calibracao','t0_validacao',
        'N_calibracao_comum','N_validacao_comum']])

    print('RMSE em amostras comuns (diferença negativa favorece o critério de gradiente):')

    print(base.round(4))

    comparacao_criterios_t0.to_csv(OUT/'comparacao_criterios_t0.csv', index=False)

    parametros_criterios_t0.to_csv(OUT/'parametros_criterios_t0.csv', index=False)

    diagnostico_criterios_t0.to_csv(OUT/'diagnostico_criterios_t0.csv', index=False)

    candidatos_t0_gradiente.to_csv(OUT/'candidatos_t0_gradiente_treino.csv', index=False)

    # ================= Notebook: célula 041 =================
    if gerar_figuras:
        fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))

        resumo = comparacao_criterios_t0[
            (comparacao_criterios_t0.experimento == 'interanual_2024_2025') &
            (comparacao_criterios_t0.modelo.isin(['HOD','HOD_intercepto','M3','M4']))
        ]

        mat = resumo.pivot(index='modelo',columns='criterio_t0',values='RMSE')

        x = np.arange(len(mat))

        larg = 0.36

        axes[0].bar(x-larg/2,mat['cronologico'],larg,label='Chronological + warm-up')

        axes[0].bar(x+larg/2,mat['gradiente'],larg,label='Gradient (calibration-based time)')

        axes[0].set_xticks(x,mat.index)

        axes[0].set(ylabel='RMSE (W/m²)',title='Validation in 2025 — same observations')

        axes[0].legend(fontsize=8)

        cand = candidatos_t0_gradiente[
            candidatos_t0_gradiente.experimento == 'interanual_2024_2025'
        ]

        axes[1].hist(cand.horario_min/60,
                     bins=np.arange(5.875,10.25,0.25),edgecolor='white')

        med_t = diagnostico_criterios_t0.query(
            'experimento == "interanual_2024_2025" and criterio_t0 == "gradiente"'
        ).horario_gradiente_treino.iloc[0]

        axes[1].axvline(int(med_t[:2])+int(med_t[3:])/60,
                        linestyle='--',color='black',label=f'Rounded median: {med_t}')

        axes[1].set(xlabel='Time of daily minimum |gradient| (h)',
                    ylabel='Number of days',title='Candidate times — 2024 calibration')

        axes[1].legend(fontsize=8)

        fig.tight_layout()

        fig.savefig(OUT/'comparacao_criterios_t0.pdf',format="pdf", bbox_inches="tight")

        plt.close(fig)

    # ================= Notebook: célula 043 =================
    variantes={}

    for off in [0,6,12,18]:
        tc,tv=obter_split(dados, 'interanual_2024_2025',warmup_dias=8,t0_deslocamento_h=off)
        variantes[off]=(tc,tv)

    comum=set(variantes[0][1].timestamp)

    for off,(tc,tv) in variantes.items(): comum &= set(tv.timestamp)

    comum=sorted(comum)

    sens=[]

    for off,(tc,tv) in variantes.items():
        pred=preditor_linear(mmq(tc,['F_T10']),tv,['F_T10'])
        aux=pd.DataFrame({'timestamp':tv.timestamp,'G':tv.G,'pred':pred}).set_index('timestamp').loc[comum]
        sens.append({'t0_deslocamento_h':off,**metricas(aux.G,aux.pred)})

    sens=pd.DataFrame(sens)

    print(sens)

    sens.to_csv(OUT/'sensibilidade_t0.csv',index=False)

    # ================= Notebook: célula 045 =================
    result_warm={}

    for dias in [1,8,15]:
        tr,te=obter_split(dados, 'interanual_2024_2025',warmup_dias=dias)
        cf=mmq(tr,['F_T10'])
        pp=preditor_linear(cf,te,['F_T10'])
        result_warm[dias]=pd.DataFrame({'timestamp':te.timestamp,'G':te.G,'pred':pp}).set_index('timestamp')

    tempos=set(result_warm[1].index)

    for frame in result_warm.values():tempos.intersection_update(frame.index)

    tempos=sorted(tempos)

    warm=[]

    for dias,frame in result_warm.items():
        v=frame.loc[tempos]
        warm.append({'warmup_dias':dias,**metricas(v.G,v.pred)})

    warm=pd.DataFrame(warm)

    print(warm)

    warm.to_csv(OUT/'sensibilidade_warmup.csv',index=False)

    # ================= Notebook: célula 047 =================
    p, treino, teste = pacotes[EXPERIMENTO_RESIDUOS]

    if teste['RG'].isna().any():
        raise ValueError('RG possui valores ausentes: definir tratamento antes de classificar dia/noite.')

    dia = teste['RG'].to_numpy(float) > 10

    noite = ~dia

    G_observado = teste['G'].to_numpy(float)

    print(f'Experimento: {EXPERIMENTO_RESIDUOS}')

    print('Conjunto analisado: VALIDAÇÃO (parâmetros já calibrados somente no treinamento)')

    print(f'Calibração: {treino.timestamp.min():%d/%m/%Y %H:%M} a {treino.timestamp.max():%d/%m/%Y %H:%M}')

    print(f'Validação: {teste.timestamp.min():%d/%m/%Y %H:%M} a {teste.timestamp.max():%d/%m/%Y %H:%M}')

    print(f'Total: {len(teste):,} | Diurno (RG > 10): {dia.sum():,} | Noturno (RG <= 10): {noite.sum():,}')

    selecionados = ['HOD', 'HOD_intercepto', 'M3', 'M4', 'M3_multicamadas']

    linhas = []

    for nome in selecionados:
        pred = np.asarray(p[nome], dtype=float)
        for grupo, mascara in [('diurno', dia), ('noturno', noite)]:
            linhas.append({
                'experimento': EXPERIMENTO_RESIDUOS,
                'conjunto': 'validacao',
                'modelo': nome,
                'periodo': grupo,
                **metricas(G_observado[mascara], pred[mascara]),
            })

    res_dia = pd.DataFrame(linhas)

    print('\nTabela: métricas da VALIDAÇÃO separadas por classe de iluminação (RG).')

    print(res_dia)

    res_dia.to_csv(OUT/'metricas_dia_noite.csv', index=False)

    residuos_horarios = {}

    for nome in MODELOS_RESIDUOS_HORARIOS:
        if nome not in p:
            raise KeyError(f'Missing prediction for {nome} in {EXPERIMENTO_RESIDUOS}.')
        y_hat = np.asarray(p[nome], dtype=float)
        if len(y_hat) != len(G_observado):
            raise ValueError(f'Prediction and measurement lengths differ for {nome}.')
        serie = pd.DataFrame({
            'hora': teste['hora'].to_numpy(float),
            'residuo': y_hat - G_observado,
        })
        residuos_horarios[nome] = serie.groupby('hora', sort=True)['residuo'].mean()

    if gerar_figuras:
        fig, (ax_geral, ax_detalhe) = plt.subplots(
            2, 1, figsize=(12.2, 7.4), sharex=True,
            gridspec_kw={'height_ratios': [1.15, 1.0]}
        )

        for nome in MODELOS_RESIDUOS_HORARIOS:
            medias = residuos_horarios[nome]
            ax_geral.plot(medias.index.to_numpy(), medias.to_numpy(),
                          label=nome, lw=1.75, **ESTILOS_RESIDUOS[nome])

        for nome in MODELOS_RESIDUOS_DETALHE:
            medias = residuos_horarios[nome]
            ax_detalhe.plot(medias.index.to_numpy(), medias.to_numpy(),
                            label=nome, lw=2.0, **ESTILOS_RESIDUOS[nome])

        for ax in (ax_geral, ax_detalhe):
            ax.axhline(0, color='#444444', lw=0.9, ls='--')
            ax.set_xlim(0, 24)
            ax.set_ylabel(r'Mean bias (W m$^{-2}$)')
            ax.grid(alpha=0.23, linewidth=0.6)

        ax_geral.set_title('All models: M1, M2, HOD, M3, M4', fontsize=11)

        ax_geral.legend(loc='upper left', ncol=5, fontsize=9, frameon=False)

        ax_detalhe.set_title('Detail: HOD, M3 and M4 (expanded vertical scale)', fontsize=11)

        ax_detalhe.set_xlabel('Time of day (h)')

        ax_detalhe.set_xticks(np.arange(0, 25, 2))

        valores_detalhe = np.concatenate([
            residuos_horarios[nome].to_numpy(float)
            for nome in MODELOS_RESIDUOS_DETALHE
        ])

        valores_detalhe = valores_detalhe[np.isfinite(valores_detalhe)]

        if valores_detalhe.size:
            lo, hi = float(valores_detalhe.min()), float(valores_detalhe.max())
            margem = max(0.8, (hi - lo) * 0.12)
            ax_detalhe.set_ylim(lo - margem, hi + margem)

        fig.suptitle(
            f'Mean hourly residuals | VALIDATION: {experiment_title(EXPERIMENTO_RESIDUOS)}',
            fontsize=13, y=0.99
        )

        fig.tight_layout(rect=[0, 0, 1, 0.96], h_pad=2.0)

        fig.savefig(OUT/'residuos_por_hora.pdf', format='pdf', bbox_inches='tight')

        fig.savefig(OUT/'residuos_por_hora.png', dpi=210, bbox_inches='tight')

        plt.close(fig)

    pd.DataFrame(residuos_horarios).rename_axis('hora_decimal').to_csv(
        OUT/f'residuos_medios_por_hora_{EXPERIMENTO_RESIDUOS}.csv'
    )

    print('Both panels use all validation dates and aggregate by clock time (not RG).')

    # ================= Notebook: célula 049 =================
    if gerar_figuras:
        estatisticas_dispersao_dia_noite = figura_dispersao_combinada_dia_noite(
            p, G_observado, dia, noite, OUT
        )
    else:
        estatisticas_dispersao_dia_noite = calcular_dispersao_dia_noite(
            p, G_observado, dia, noite, EXPERIMENTO_RESIDUOS
        )

    print(estatisticas_dispersao_dia_noite.round(4))

    estatisticas_dispersao_dia_noite.to_csv(OUT / 'estatisticas_dispersao_dia_noite_combinado.csv', index=False)

    # ================= Notebook: célula 051 =================
    bs=[]

    for nome,(pred,treino,teste) in pacotes.items():
        for A,B in [('M3','HOD'),('M4','HOD_intercepto'),('M3_multicamadas','M3')]:
            bs.append({'experimento':nome,'A':A,'B_ref':B,
                       **bootstrap_rmse_dias(teste,pred[A],pred[B])})

    bs=pd.DataFrame(bs)

    print(bs)

    bs.to_csv(OUT/'bootstrap_dias.csv',index=False)

    # ================= Notebook: célula 053 =================
    param_json = {
        'seed':SEED,'dt_s':DT,'profundidades_m':Z,'warmup_dias':WARMUP_DIAS,
        'lambda_bounds_exploratorios':LAMBDA_BOUNDS,'C_bounds_exploratorios':C_BOUNDS,
        'etas_prescritos':ETAS,'planos':PLANOS,
        't0_comparacao':{
            'criterios':['cronologico','gradiente'],
            'janela_gradiente_h':JANELA_T0_GRADIENTE,
            'regra_gradiente':'mediana do horário do menor abs((T10-T5)/0.05) por dia do treino',
            'aplicacao_validacao':'mesmo horario determinado pelo treino',
            'comparacao':'intersecao dos timestamps de calibracao e validacao',
            'selecao_por_G_validacao':False
        },
        'avisos':['Profundidade do sensor G precisa de confirmação instrumental.',
                  'Precipitação mensal não representa umidade volumétrica.',
                  'Propriedades estimadas podem ser apenas coeficientes efetivos.',
                  'Pesos eta e intervalos de parâmetros são exploratórios.']
    }

    (OUT/'protocolo.json').write_text(json.dumps(param_json,ensure_ascii=False,indent=2),encoding='utf-8')

    print('Arquivos salvos em:', OUT.resolve())

    print(f'Total de arquivos: {len(list(OUT.iterdir()))}')

    manifesto = {
        'software': 'FluxoSolo GL',
        'versao': __version__,
        'origem': 'Notebook científico convertido para programa Python',
        'arquivo_dados': str(arquivo_dados),
        'sha256_dados': hashlib.sha256(arquivo_dados.read_bytes()).hexdigest(),
        'linhas_entrada': int(len(dados)),
        'arquivos_saida': sorted(p.name for p in OUT.iterdir() if p.is_file()),
        'nota': 'Comparações reproduzem exatamente o protocolo do notebook; confirmar validade física e metadados instrumentais.',
    }
    (OUT / 'manifesto_execucao.json').write_text(
        json.dumps(manifesto, ensure_ascii=False, indent=2), encoding='utf-8'
    )
    logger.info('Execução concluída: %d arquivos', len(list(OUT.iterdir())))
    return OUT
