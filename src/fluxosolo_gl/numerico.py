"""Rotinas matemáticas e de preparação de dados derivadas do notebook fornecido."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, lsq_linear
from scipy.signal import fftconvolve
from .constantes import *

# Proveniência: célula 003
def importar_dados(caminho):
    caminho = Path(caminho)
    if not caminho.exists():
        raise FileNotFoundError(f'Arquivo CSV não encontrado: {caminho}')
    d = pd.read_csv(caminho, encoding='ISO-8859-1', low_memory=False)
    d.columns = d.columns.str.strip()
    requeridas = ['timestamp', 'RG', 'Prec', 'G', 'T1', 'T5', 'T10']
    if set(requeridas) - set(d):
        raise ValueError(f'Colunas ausentes: {set(requeridas) - set(d)}')
    d['timestamp'] = pd.to_datetime(d['timestamp'], format='%d/%m/%Y %H:%M', errors='raise')
    for c in requeridas[1:]:
        d[c] = pd.to_numeric(d[c], errors='coerce')
    d = d.sort_values('timestamp', kind='stable').reset_index(drop=True)
    if d.timestamp.duplicated().any():
        raise ValueError('O CSV contém timestamps duplicados; corrija antes da análise.')
    return d

# Proveniência: célula 005
def relatorio_qualidade(d):
    deltas = d['timestamp'].diff().dt.total_seconds()
    por_ano = []
    for ano, p in d.groupby(d.timestamp.dt.year):
        dt_s = p.timestamp.diff().dt.total_seconds().dropna()
        por_ano.append({'ano': int(ano), 'registros':len(p), 'passos_900s':int((dt_s==900).sum()),
                        'passos_1800s':int((dt_s==1800).sum()),
                        'outros_intervalos':int(((dt_s!=900)&(dt_s!=1800)).sum()),
                        'NA_medidas':int(p[['RG','Prec','G','T1','T5','T10']].isna().sum().sum())})
    return pd.DataFrame(por_ano), {'timestamps_duplicados':int(d.timestamp.duplicated().sum()),
         'intervalos_irregulares':int((deltas.dropna()!=900).sum())}

def validar_protocolos_temporais(dados):
    """Confere as janelas configuradas sem modificar observações nem imputar lacunas.

    Intervalos irregulares fora dos períodos experimentais não invalidam
    as janelas de calibração e validação configuradas.
    """
    registros = []
    for plano, periodos in PLANOS.items():
        for conjunto, (inicio, fim) in zip(('Calibração', 'Validação'), periodos):
            esperado = pd.date_range(inicio, fim, freq=f'{int(DT)}s', inclusive='left')
            bloco = escolher_janela(dados, inicio, fim)
            observados = pd.DatetimeIndex(bloco['timestamp'])
            faltantes = esperado.difference(observados)
            extras = observados.difference(esperado)
            invalidos = int((~np.isfinite(bloco[['G','T1','T5','T10']].to_numpy(float))).sum())
            registros.append({
                'experimento': plano,
                'conjunto': conjunto,
                'inicio': inicio,
                'fim_exclusivo': fim,
                'registros': int(len(bloco)),
                'esperados': int(len(esperado)),
                'timestamps_faltantes': int(len(faltantes)),
                'timestamps_fora_grade': int(len(extras)),
                'valores_essenciais_invalidos': invalidos,
                'valido': bool(not len(faltantes) and not len(extras) and not invalidos),
            })
    return pd.DataFrame(registros)


# Proveniência: célula 009
def gl_half(T, dt=DT):
    T = np.asarray(T, dtype=float)
    if not np.isfinite(T).all(): raise ValueError('Temperaturas faltantes ou inválidas no histórico do GL.')
    n=len(T)
    if n < 2: raise ValueError('Série muito curta para o GL.')
    w=np.empty(n, dtype=float);w[0]=1.
    for j in range(1,n):w[j]=(1.-1.5/j)*w[j-1]
    return fftconvolve(T-T[0], w, mode='full')[:n] / np.sqrt(dt)

# Proveniência: célula 009
def teste_gl():
    erros = []

    for dt in [3600., 1800., 900., 450.]:
        t = np.arange(0, 2*86400 + dt, dt)

        calculado = gl_half(t, dt=dt)
        exato = 2*np.sqrt(t)/np.sqrt(np.pi)

        mask = t >= 12*3600

        erro = (
            np.linalg.norm(calculado[mask] - exato[mask])
            / np.linalg.norm(exato[mask])
        )

        erros.append({
            'passo_s': dt,
            'erro_relativo': float(erro)
        })

    v = pd.DataFrame(erros)

    # Ordem observada de convergência
    v['ordem_p'] = np.nan

    for i in range(1, len(v)):
        v.loc[i, 'ordem_p'] = np.log2(
            v.loc[i-1, 'erro_relativo'] /
            v.loc[i, 'erro_relativo']
        )

    assert np.all(np.diff(v.erro_relativo) < 0), (
        'Teste de convergência do GL não passou.'
    )

    return v

# Proveniência: célula 014
def escolher_janela(d, a, b):
    return d[(d.timestamp >= pd.Timestamp(a)) & (d.timestamp < pd.Timestamp(b))].copy().reset_index(drop=True)

# Proveniência: célula 014
def estimar_t0_por_gradiente(treino_bruto, inicio_h=6, fim_h=10):
    """Obtém horário t0 apenas das TEMPERATURAS do conjunto de calibração.

    Para cada dia com observações completas no intervalo horário indicado, encontra
    o mínimo de |(T10-T5)/(z10-z5)|. A mediana dos horários selecionados é
    arredondada ao passo de amostragem (15 min). Nenhuma medição de G é usada.
    """
    if not (0 <= inicio_h < fim_h < 24):
        raise ValueError('A janela de busca deve estar em 0-23 h, com início < fim.')
    passo_min = int(DT / 60)
    minutos = treino_bruto.timestamp.dt.hour * 60 + treino_bruto.timestamp.dt.minute
    w = treino_bruto.loc[(minutos >= inicio_h*60) & (minutos <= fim_h*60),
                        ['timestamp', 'T5', 'T10']].copy()
    w['dia'] = w.timestamp.dt.floor('D')
    w['grad_5_10'] = (w.T10 - w.T5) / (Z['T10'] - Z['T5'])
    w = w.replace([np.inf, -np.inf], np.nan).dropna(subset=['grad_5_10'])
    n_esperado = 1 + int((fim_h-inicio_h)*3600/DT)
    dias_ok = w.groupby('dia').size()
    dias_ok = dias_ok[dias_ok == n_esperado].index
    w = w[w.dia.isin(dias_ok)].copy()
    if w.empty:
        raise ValueError('Nenhum dia com janela de gradiente completa no treinamento.')
    indices = w.groupby('dia')['grad_5_10'].apply(lambda x: x.abs().idxmin())
    candidatos = w.loc[indices.to_numpy()].sort_values('dia').copy()
    candidatos['horario_min'] = (
        candidatos.timestamp.dt.hour*60 + candidatos.timestamp.dt.minute
    ).astype(int)
    mediana_min = float(np.median(candidatos.horario_min))
    t0_min = int(np.floor(mediana_min/passo_min + 0.5)*passo_min)
    horario = f'{t0_min//60:02d}:{t0_min%60:02d}'
    candidatos['horario_mediano_treino'] = horario
    return t0_min, candidatos.reset_index(drop=True)

# Proveniência: célula 014
def preparar_segmento(seg, warmup_dias=8, t0_deslocamento_h=0,
                       t0_horario_min=None):
    if seg.empty: raise ValueError('Intervalo vazio.')
    if t0_horario_min is None:
        ini = seg.timestamp.iloc[0] + pd.Timedelta(hours=t0_deslocamento_h)
    else:
        if t0_deslocamento_h != 0:
            raise ValueError('Não misturar deslocamento cronológico e horário de gradiente.')
        ini = seg.timestamp.iloc[0].normalize() + pd.Timedelta(minutes=int(t0_horario_min))
    seg = seg[seg.timestamp >= ini].copy().reset_index(drop=True)
    if seg.empty:
        raise ValueError('Segmento vazio após selecionar t0.')
    passos = seg.timestamp.diff().dt.total_seconds().dropna()
    if not (passos == DT).all():
        raise ValueError('Segmento irregular. Corrigir ou dividir sem concatenar trechos.')
    if seg[['T1','T5','T10']].isna().any().any():
        raise ValueError('Temperaturas ausentes: separar trechos antes de GL.')
    for c in ['T1','T5','T10']:
        seg['F_'+c] = gl_half(seg[c].to_numpy(), DT)
        seg['d_'+c] = seg[c].diff()/DT
    seg['K10'] = DELTA_Z*seg['d_T10']
    seg['Ktrap'] = (Z['T5']-Z['T1'])/2*(seg['d_T1']+seg['d_T5']) + (Z['T10']-Z['T5'])/2*(seg['d_T5']+seg['d_T10'])
    seg['grad_T'] = (seg['T10']-seg['T1'])/DELTA_Z
    seg['Dzz_T5'] = (2/DELTA_Z)*((seg['T10']-seg['T5'])/(Z['T10']-Z['T5']) - (seg['T5']-seg['T1'])/(Z['T5']-Z['T1']))
    seg['mes'] = seg.timestamp.dt.to_period('M').astype(str)
    seg['dia'] = seg.timestamp.dt.floor('D')
    seg['hora'] = seg.timestamp.dt.hour + seg.timestamp.dt.minute/60
    inicio_util = seg.timestamp.iloc[0] + pd.Timedelta(days=warmup_dias)
    seg = seg[seg.timestamp >= inicio_util].copy()
    col = ['G','F_T1','F_T5','F_T10','K10','Ktrap','grad_T','Dzz_T5','d_T5']
    seg = seg.replace([np.inf,-np.inf],np.nan).dropna(subset=col)
    if seg.empty: raise ValueError('Sem observações válidas após warm-up.')
    return seg.reset_index(drop=True)

# Proveniência: célula 014
def obter_split(dados, nome, warmup_dias=WARMUP_DIAS, t0_deslocamento_h=0,
                 criterio_t0='cronologico', retornar_metadados=False):
    """Preserva a interface anterior; gradiente é inferido apenas no TREINO bruto."""
    if nome not in PLANOS:
        raise KeyError(f'Plano não encontrado: {nome}')
    (ac,bc),(av,bv) = PLANOS[nome]
    bruto_cal = escolher_janela(dados, ac, bc)
    bruto_val = escolher_janela(dados, av, bv)
    candidatos = None
    if criterio_t0 == 'cronologico':
        horario_grad = None
        instante_cal = bruto_cal.timestamp.iloc[0] + pd.Timedelta(hours=t0_deslocamento_h)
        instante_val = bruto_val.timestamp.iloc[0] + pd.Timedelta(hours=t0_deslocamento_h)
    elif criterio_t0 == 'gradiente':
        if t0_deslocamento_h:
            raise ValueError('Deslocamento cronológico não se aplica ao critério de gradiente.')
        horario_grad, candidatos = estimar_t0_por_gradiente(
            bruto_cal, *JANELA_T0_GRADIENTE
        )
        instante_cal = bruto_cal.timestamp.iloc[0].normalize() + pd.Timedelta(minutes=horario_grad)
        instante_val = bruto_val.timestamp.iloc[0].normalize() + pd.Timedelta(minutes=horario_grad)
    else:
        raise ValueError("criterio_t0 deve ser 'cronologico' ou 'gradiente'.")
    cal = preparar_segmento(bruto_cal,warmup_dias,t0_deslocamento_h,horario_grad)
    val = preparar_segmento(bruto_val,warmup_dias,t0_deslocamento_h,horario_grad)
    if cal.timestamp.max() >= val.timestamp.min():
        raise AssertionError('Treino deve preceder validação!')
    if not retornar_metadados:
        return cal, val
    meta = {
        'experimento':nome, 'criterio_t0':criterio_t0,
        't0_calibracao':str(instante_cal), 't0_validacao':str(instante_val),
        'horario_gradiente_treino':f'{horario_grad//60:02d}:{horario_grad%60:02d}' if horario_grad is not None else None,
        'dias_candidatos_gradiente_treino':len(candidatos) if candidatos is not None else 0,
        'warmup_dias':warmup_dias,
    }
    return cal, val, meta

# Proveniência: célula 016
def difusividade_amplitude(cal):
    w=cal.copy();w['data']=w.timestamp.dt.floor('D')
    dias=w.groupby('data')[['T1','T10']].agg(lambda x:(x.max()-x.min())/2)
    # dias com amostras quase completos; descarta dias parciais decorrentes do recorte
    conta=w.groupby('data').size();dias=dias.loc[conta[conta>=92].index]
    meses=dias.groupby(dias.index.to_period('M')).mean()
    razao=meses['T1']/meses['T10']
    validos=(meses['T1']>0)&(meses['T10']>0)&(razao>1.02)
    alpha=(2*np.pi/86400)*DELTA_Z**2/(2*np.log(razao[validos])**2)
    if len(alpha)<1:raise ValueError('Sem meses válidos para estimar alfa por amplitude.')
    return float(alpha.mean()), pd.DataFrame({'A1':meses.T1,'A10':meses.T10,'razao':razao,
                                              'alpha_m2_s':(2*np.pi/86400)*DELTA_Z**2/(2*np.log(razao)**2),
                                              'aceito':validos})

# Proveniência: célula 016
def lambda_gradiente(cal, metodo='M2', limiar_grad=0.5):
    grad=cal.grad_T.to_numpy();G=cal.G.to_numpy()
    mask=np.isfinite(grad)&np.isfinite(G)&(np.abs(grad)>=limiar_grad)
    if mask.sum() < 100:raise ValueError('Gradientes insuficientes para estimação de lambda.')
    if metodo=='M1':
        return float(np.mean(-G[mask]/grad[mask])), int(mask.sum())
    return float(-np.dot(grad[mask],G[mask])/np.dot(grad[mask],grad[mask])),int(mask.sum())

# Proveniência: célula 016
def mmq(cal, cols, intercepto=False, limites_positivos=False):
    X=cal[cols].to_numpy(dtype=float)
    if intercepto:X=np.column_stack([np.ones(len(X)),X])
    y=cal.G.to_numpy(dtype=float)
    if limites_positivos:
        # mantém intercepto livre se existir; exige I>=0, C>=0
        lo=np.zeros(X.shape[1]);hi=np.full(X.shape[1],np.inf)
        if intercepto:lo[0]=-np.inf
        coef=lsq_linear(X,y,bounds=(lo,hi)).x
    else:
        coef=np.linalg.lstsq(X,y,rcond=None)[0]
    return np.asarray(coef)

# Proveniência: célula 016
def preditor_linear(coef, dados_, cols, intercepto=False):
    X=dados_[cols].to_numpy(float)
    if intercepto:X=np.column_stack([np.ones(len(X)),X])
    return X@coef

# Proveniência: célula 016
def modelos_referencia(cal,val):
    preds={};param={}
    for met in ['M1','M2']:
        lam,n=lambda_gradiente(cal,met)
        alpha,tab=difusividade_amplitude(cal)
        if lam>0 and alpha>0:
            C=lam/alpha;I=np.sqrt(lam*C)
            preds[met]=I*val.F_T10.to_numpy()+C*val.K10.to_numpy()
        else: preds[met]=np.full(len(val),np.nan)
        param[met]={'lambda':lam,'alpha':alpha,'N_grad':n,'C':float(lam/alpha) if lam>0 else np.nan,
                    'validade_fisica':bool(lam>0)}
    defs={
        'HOD':(['F_T10'],False), 'HOD_intercepto':(['F_T10'],True),
        'Armazenamento':(['K10'],False),
        'M3':(['F_T10','K10'],False), 'M4':(['F_T10','K10'],True),
        'M3_multicamadas':(['F_T10','Ktrap'],False),
        'M4_multicamadas':(['F_T10','Ktrap'],True)
    }
    for nome,(cols,inter) in defs.items():
        coef=mmq(cal,cols,intercepto=inter)
        preds[nome]=preditor_linear(coef,val,cols,intercepto=inter)
        param[nome]={k:float(c) for k,c in zip((['beta0'] if inter else [])+cols,coef)}
    # Coeficientes positivos: estimativa de I e C >= 0 (sem intercepto)
    for nome,colunas in {'M3_positivo':['F_T10','K10'],
                         'M3_multicamadas_positivo':['F_T10','Ktrap']}.items():
        coef=mmq(cal,colunas,intercepto=False,limites_positivos=True)
        preds[nome]=preditor_linear(coef,val,colunas)
        param[nome]={col:float(b) for col,b in zip(colunas,coef)}
    return preds,param

# Proveniência: célula 020
def ajustar_fisico(cal, armazenamento='K10', eta=0.0):
    f=cal.F_T10.to_numpy(float);k=cal[armazenamento].to_numpy(float)
    g=cal.G.to_numpy(float)
    dT=cal.d_T5.to_numpy(float);d2T=cal.Dzz_T5.to_numpy(float)
    log_min=np.log([LAMBDA_BOUNDS[0], C_BOUNDS[0]/1e6])
    log_max=np.log([LAMBDA_BOUNDS[1], C_BOUNDS[1]/1e6])
    L=DELTA_Z
    def residual(p):
        lam,c_m=np.exp(p); C=c_m*1e6
        rec=np.sqrt(lam*C)*f+C*k-g
        if eta<=0:return rec
        edp=L*(C*dT-lam*d2T)
        return np.r_[rec, np.sqrt(eta)*edp]
    ot=least_squares(residual, x0=np.log([1.0,2.0]), bounds=(log_min,log_max),
                     max_nfev=250, ftol=1e-9,xtol=1e-9)
    lam,c_m=np.exp(ot.x);C=c_m*1e6
    borda=bool(np.any(np.isclose(ot.x,log_min,atol=1e-3)) or np.any(np.isclose(ot.x,log_max,atol=1e-3)))
    return {'lambda':float(lam),'C':float(C),'alpha':float(lam/C),
            'I':float(np.sqrt(lam*C)),'na_borda':borda,'eta':eta,
            'armazenamento':armazenamento,'convergiu':bool(ot.success)}

# Proveniência: célula 020
def prever_fisico(v,par):
    return par['I']*v.F_T10.to_numpy()+par['C']*v[par['armazenamento']].to_numpy()

# Proveniência: célula 022
def metricas(y,yhat):
    y=np.asarray(y,float);yhat=np.asarray(yhat,float)
    ok=np.isfinite(y)&np.isfinite(yhat)
    if ok.sum()==0:return {'N':0,'RMSE':np.nan,'MAE':np.nan,'BIAS':np.nan,'NSE':np.nan,'R2_Pearson':np.nan}
    y=y[ok];p=yhat[ok];res=p-y
    sse=np.sum(res*res);denom=np.sum((y-y.mean())**2)
    r2=float(np.corrcoef(y,p)[0,1]**2) if len(y)>2 and np.std(p)>0 and np.std(y)>0 else np.nan
    return {'N':len(y),'RMSE':float(np.sqrt(np.mean(res**2))),'MAE':float(np.mean(np.abs(res))),
            'BIAS':float(np.mean(res)), 'NSE':float(1-sse/denom) if denom>0 else np.nan,'R2_Pearson':r2}

# Proveniência: célula 025
def executar_protocolo(dados, nome):
    treino,teste=obter_split(dados, nome)
    pred,coef=modelos_referencia(treino,teste)
    for k in ['K10','Ktrap']:
        for eta in ETAS:
            nome_m=f'Inverso_{k}_eta{eta:g}'
            coef[nome_m]=ajustar_fisico(treino,k,eta)
            pred[nome_m]=prever_fisico(teste,coef[nome_m])
    linhas=[{'experimento':nome,'modelo':m,**metricas(teste.G,p)} for m,p in pred.items()]
    params=[{'experimento':nome,'modelo':m,**cp} for m,cp in coef.items()]
    return pd.DataFrame(linhas),pd.DataFrame(params),pred,treino,teste

# Proveniência: célula 027
def tabela_predicoes_validacao(teste, predicoes, modelos=MODELOS_PARA_GRAFICOS):
    """Preserva o G de 15 min e os timestamps, sem recalibrar nenhum modelo."""
    df = teste[['timestamp', 'G']].copy().reset_index(drop=True)
    df = df.rename(columns={'G': 'G_medido'})
    assert df.timestamp.is_unique and df.timestamp.is_monotonic_increasing
    for modelo in modelos:
        if modelo not in predicoes:
            raise KeyError(f'Modelo ausente: {modelo}')
        previsao = np.asarray(predicoes[modelo], dtype=float)
        if len(previsao) != len(df):
            raise AssertionError(f'Comprimento incompatível para {modelo}')
        df[modelo] = previsao
    return df

# Proveniência: célula 027
def recortar_validacao(df, inicio, fim):
    w = df.loc[(df.timestamp >= pd.Timestamp(inicio)) &
               (df.timestamp < pd.Timestamp(fim))].copy()
    if w.empty:
        raise ValueError(f'Sem validação entre {inicio} e {fim}')
    passos = w.timestamp.diff().dt.total_seconds().dropna()
    assert (passos == DT).all(), 'A janela não é contínua em passo de 15 min.'
    return w

# Proveniência: célula 031
def prever_com_parametros_ajustados(d, modelo, par):
    """Reutiliza parâmetros calibrados; não utiliza d.G e não faz novo ajuste."""
    n = len(d)
    if modelo in ('M1', 'M2'):
        lam = par.get('lambda', np.nan)
        alpha = par.get('alpha', np.nan)
        if not (np.isfinite(lam) and np.isfinite(alpha) and lam > 0 and alpha > 0):
            return np.full(n, np.nan)
        C = lam / alpha
        I = np.sqrt(lam * C)
        return I * d.F_T10.to_numpy(float) + C * d.K10.to_numpy(float)

    if modelo.startswith('Inverso_'):
        I = par.get('I', np.nan)
        C = par.get('C', np.nan)
        armazenamento = par.get('armazenamento', np.nan)
        if not (np.isfinite(I) and np.isfinite(C) and armazenamento in ('K10', 'Ktrap')):
            return np.full(n, np.nan)
        return I * d.F_T10.to_numpy(float) + C * d[armazenamento].to_numpy(float)

    termos = ('F_T10', 'K10', 'Ktrap')
    presentes = [termo for termo in termos if np.isfinite(par.get(termo, np.nan))]
    if not presentes:
        raise ValueError(f'Coeficientes não identificados para o modelo {modelo}')
    pred = np.zeros(n, dtype=float)
    intercepto = par.get('beta0', np.nan)
    if np.isfinite(intercepto):
        pred += float(intercepto)
    for termo in presentes:
        pred += float(par[termo]) * d[termo].to_numpy(float)
    return pred

# Proveniência: célula 031
def montar_metricas_duas_amostras(pacotes, parametros, modelos_grafico):
    """Produz tabela completa e verifica previsões da validação existente."""
    linhas = []
    for experimento, (pred_val_orig, treino, validacao) in pacotes.items():
        coef_experimento = parametros.loc[parametros.experimento.eq(experimento)].set_index('modelo')
        previstos = {'Calibração': {}, 'Validação': {}}
        for modelo, linha in coef_experimento.iterrows():
            par = linha.to_dict()
            previstos['Calibração'][modelo] = prever_com_parametros_ajustados(treino, modelo, par)
            previsto_val = prever_com_parametros_ajustados(validacao, modelo, par)
            # Validação da equivalência das previsões, com tolerância numérica estrita.
            if not np.allclose(previsto_val, np.asarray(pred_val_orig[modelo], dtype=float),
                               rtol=1e-8, atol=1e-8, equal_nan=True):
                raise AssertionError(f'Previsões incompatíveis: {experimento} / {modelo}')
            previstos['Validação'][modelo] = previsto_val

        for conjunto, tabela in (('Calibração', treino), ('Validação', validacao)):
            modelos_validos = [m for m, p in previstos[conjunto].items()
                               if np.isfinite(np.asarray(p, dtype=float)).any()]
            if not modelos_validos:
                raise ValueError(f'Sem previsões numéricas: {experimento}/{conjunto}')
            y = tabela.G.to_numpy(float)
            mascara = np.isfinite(y)
            for m in modelos_validos:
                mascara &= np.isfinite(previstos[conjunto][m])
            if not mascara.any():
                raise AssertionError(f'Nenhuma amostra comum: {experimento}/{conjunto}')
            for modelo, p in previstos[conjunto].items():
                p = np.asarray(p, dtype=float)
                medidas = metricas(y[mascara], p[mascara]) if modelo in modelos_validos else metricas([], [])
                linhas.append({'experimento': experimento, 'conjunto': conjunto,
                               'modelo': modelo, **medidas})
    completo = pd.DataFrame(linhas)
    conjunto_modelos = list(completo.modelo.unique()) if modelos_grafico == 'todos' else list(modelos_grafico)
    ausentes = sorted(set(conjunto_modelos) - set(completo.modelo))
    if ausentes:
        raise KeyError(f'Modelos ausentes: {ausentes}')
    return completo, conjunto_modelos

# Proveniência: célula 035
def diagnostico_X(cal,k):
    X=cal[['F_T10',k]].to_numpy()
    sd=X.std(axis=0)
    if np.any(sd<=0):return {'corr':np.nan,'cond_padronizado':np.inf,'rank':0}
    Xp=(X-X.mean(axis=0))/sd
    return {'corr':float(np.corrcoef(X.T)[0,1]),
            'cond_padronizado':float(np.linalg.cond(Xp)),
            'rank':int(np.linalg.matrix_rank(Xp))}

# Proveniência: célula 040
def alinhar_estrategias_t0(dados, plano, warmup_dias=WARMUP_DIAS):
    """Mantém estritamente iguais as linhas usadas para ajustar e validar."""
    dados_criterio = {}
    metas = []
    for criterio in ['cronologico', 'gradiente']:
        cal, val, meta = obter_split(dados, 
            plano, warmup_dias=warmup_dias,
            criterio_t0=criterio, retornar_metadados=True
        )
        dados_criterio[criterio] = (cal, val)
        metas.append(meta)

    inter_cal = pd.Index(dados_criterio['cronologico'][0].timestamp)
    inter_val = pd.Index(dados_criterio['cronologico'][1].timestamp)
    for cal, val in dados_criterio.values():
        inter_cal = inter_cal.intersection(pd.Index(cal.timestamp), sort=False)
        inter_val = inter_val.intersection(pd.Index(val.timestamp), sort=False)
    inter_cal = inter_cal.sort_values()
    inter_val = inter_val.sort_values()
    if len(inter_cal) < 100 or len(inter_val) < 100:
        raise ValueError('Interseção muito pequena para comparação de t0.')

    alinhados = {}
    for criterio, (cal, val) in dados_criterio.items():
        cal = cal.set_index('timestamp').loc[inter_cal].reset_index()
        val = val.set_index('timestamp').loc[inter_val].reset_index()
        assert pd.Index(cal.timestamp).equals(inter_cal)
        assert pd.Index(val.timestamp).equals(inter_val)
        alinhados[criterio] = (cal, val)
    # Controle: MESMOS G e timestamps nos dois critérios.
    c0, v0 = alinhados['cronologico']
    c1, v1 = alinhados['gradiente']
    np.testing.assert_array_equal(c0.G.to_numpy(), c1.G.to_numpy())
    np.testing.assert_array_equal(v0.G.to_numpy(), v1.G.to_numpy())
    for meta in metas:
        meta['N_calibracao_comum'] = len(inter_cal)
        meta['N_validacao_comum'] = len(inter_val)
        meta['primeiro_instante_val_comum'] = str(inter_val.min())
        meta['ultimo_instante_val_comum'] = str(inter_val.max())
    return alinhados, metas

# Proveniência: célula 051
def bootstrap_rmse_dias(teste, pred_a, pred_b, repeticoes=400, seed=SEED):
    # Delta = RMSE(modelo A) - RMSE(modelo B); negativo favorece A
    g=teste.G.to_numpy(float);a=np.asarray(pred_a);b=np.asarray(pred_b)
    if not (np.isfinite(g).all() and np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError('Valores ausentes: alinhar máscaras antes do bootstrap')
    resumo=pd.DataFrame({'dia':teste.dia,'eA':(a-g)**2,'eB':(b-g)**2})
    dias=resumo.groupby('dia').agg(sA=('eA','sum'),sB=('eB','sum'),n=('eA','size'))
    ar=dias[['sA','sB','n']].to_numpy()
    ger=np.random.default_rng(seed)
    sims=[]
    for rep in range(repeticoes):
        z=ar[ger.integers(0,len(ar),len(ar))].sum(axis=0)
        sims.append(np.sqrt(z[0]/z[2])-np.sqrt(z[1]/z[2]))
    dif=np.sqrt(np.mean((a-g)**2))-np.sqrt(np.mean((b-g)**2))
    return {'dif_RMSE_A_menos_B':float(dif),'IC95_inf':float(np.quantile(sims,.025)),
            'IC95_sup':float(np.quantile(sims,.975)),'dias':len(ar),'B':repeticoes}



def calcular_dispersao_validacao(experimento, df, modelos=None):
    """Calcula estatísticas de dispersão em 15 minutos sem criar figura."""
    if modelos is None:
        from .constantes import MODELOS_PARA_GRAFICOS
        modelos = MODELOS_PARA_GRAFICOS
    linhas = []
    for modelo in modelos:
        x = df.G_medido.to_numpy(float)
        y = df[modelo].to_numpy(float)
        mascara = np.isfinite(x) & np.isfinite(y)
        x, y = x[mascara], y[mascara]
        medidas = metricas(x, y)
        if len(x) >= 3:
            a, b = np.polyfit(x, y, 1)
            linhas.append({'experimento': experimento, 'modelo':modelo,
                           'slope_descritivo':float(a), 'intercepto_descritivo':float(b), **medidas})
        else:
            linhas.append({'experimento':experimento,'modelo':modelo,
                           'slope_descritivo':np.nan,'intercepto_descritivo':np.nan,**medidas})
    return pd.DataFrame(linhas)


def calcular_dispersao_dia_noite(previsoes, observado, dia, noite, experimento):
    """Calcula as mesmas estatísticas da figura diurna/noturna sem renderizar."""
    from .constantes import MODELOS_DIA_NOITE
    linhas = []
    for nome in MODELOS_DIA_NOITE:
        previsto = np.asarray(previsoes[nome], float)
        for classe, mascara in [('dia',dia),('noite',noite)]:
            x, y = np.asarray(observado,float)[mascara], previsto[mascara]
            valido = np.isfinite(x) & np.isfinite(y)
            x, y = x[valido], y[valido]
            valores = metricas(x,y)
            a,b = np.polyfit(x,y,1) if len(x)>=3 else (np.nan,np.nan)
            linhas.append({'experimento':experimento,'modelo':nome,'periodo':classe,
                           'N':len(x),'RMSE':valores['RMSE'],'NSE':valores['NSE'],
                           'R2_Pearson':valores['R2_Pearson'],
                           'slope_descritivo':float(a),'intercepto_descritivo':float(b)})
    return pd.DataFrame(linhas)
