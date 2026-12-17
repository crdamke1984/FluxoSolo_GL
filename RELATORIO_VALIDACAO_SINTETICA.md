# Relatório de verificação — FluxoSolo GL v1.2

**Conjunto:** `dados/dados_sinteticos.csv`, totalmente simulado e independente de observações de estações.

## Integridade da série

- 70.176 registros com frequência fixa de 15 minutos (01/01/2024 a 31/12/2025).
- Nenhum horário repetido, lacuna ou valor ausente nas seis variáveis.
- Seis janelas (calibração/validação) aprovadas para os três protocolos.
- Valores não negativos de RG e Prec; RG igual a zero em horários de noite.

## Faixas dos valores sintéticos

| Variável | Mínimo | Máximo | Unidade |
|---|---:|---:|---|
| RG | 0,00 | 926,32 | W/m² |
| Prec | 0,00 | 14,58 | mm por 15 min |
| G | -96,26 | 96,00 | W/m² |
| T1 | 15,65 | 34,79 | °C |
| T5 | 17,63 | 33,29 | °C |
| T10 | 19,40 | 31,87 | °C |

Os intervalos descrevem **apenas os valores simulados**, não limites universais de plausibilidade.
O módulo de temperatura conduz calor com α = 6×10⁻⁷ m²/s e λ = 1,20 W/(m K).
Os ciclos térmicos sofrem redução de amplitude com o aumento da profundidade.
Foi verificada correlação de aproximadamente -0,953 entre G e o gradiente
(T10−T1)/0,09 m, consistente com o sinal da lei de Fourier.

## Testes executados

- 14 testes automáticos aprovados (cálculos, figuras essenciais e propriedades físicas dos dados simulados).
- Execução completa do pipeline **sem figuras** concluída e tabelas CSV/JSON produzidas.
- A execução de todas as figuras em lote foi iniciada e produziu arquivos gráficos,
  mas excedeu o tempo disponível no ambiente de verificação antes de ser concluída;
  por isso, não é declarada integralmente validada nesta edição.

## Importante

Os parâmetros simulados e as métricas estatísticas geradas por esse CSV não
constituem resultados empíricos. Para trabalho científico com a estação real,
utilize os dados observados em ambiente próprio e não os incorpore a este pacote.
