# Metodologia dos dados simulados (FluxoSolo GL v1.2)

**Origem:** 100% sintética, sem utilização ou derivação de dados meteorológicos observados.
**Finalidade:** teste funcional, demonstração, distribuição de código-fonte sem dados sigilosos/restritos.

## Variáveis e dimensões

| Variável | Unidade | Significado | Simulação |
|---|---|---|---|
| timestamp | horário local, sem fuso | Intervalos de 15 min | Sequência de dias civis |
| RG | W/m² | Irradiância solar global horizontal | Geometria solar a ~20°S, nuvens e chuva |
| Prec | mm por 15 min | Chuva acumulada no intervalo | Eventos probabilísticos sazonais |
| G | W/m² | Calor que entra no solo positivo | Fourier em z=0,01 m, mais ruído |
| T1 | °C | Solo a 0,01 m | Equação 1D de condução |
| T5 | °C | Solo a 0,05 m | Equação 1D de condução |
| T10 | °C | Solo a 0,10 m | Equação 1D de condução |

## Modelo e parâmetros

Equação de calor unidimensional: `C ∂T/∂t = λ ∂²T/∂z²`.

- λ = 1,20 W/(m K); C = 2,00×10⁶ J/(m³ K); α = λ/C = 6,00×10⁻⁷ m²/s.
- 0 a 0,75 m de profundidade; passo espacial Δz = 0,01 m e temporal Δt = 900 s.
- Discretização de Euler implícito para o interior; condições prescritas nas extremidades.
- Condição superficial sazonal-diurna de temperatura com amplitude modulada por insolação e resfriamento por chuva.
- Condição a 0,75m com onda térmica anual amortecida/defasada.
- 90 dias de pré-simulação para reduzir efeitos da condição inicial.
- O fluxo `G = −λ ∂T/∂z` em 1 cm é computado por diferenças centradas.
- Ruído sintético independente e pequeno é acrescentado a G/T1/T5/T10 apenas após o cálculo.
- Semente do gerador padrão `20261117` para reprodutibilidade.

## Limitações importantes

Trata-se de um modelo **homogêneo, puramente condutivo e ilustrativo**.
Não representa balanço energético de superfície completo; não simula de modo
explícito evapotranspiração, armazenamento de água, propriedades variáveis
com teor de umidade, nem incertezas instrumentais reais. As nuvens/chuvas
são aleatórias; não reproduzem a climatologia exata de nenhuma estação.
Apenas o *formato e a coerência física aproximada* das variáveis são
pretendidos. Não interpretar métricas, modelos ajustados e validações de
2024–2025 como achados observacionais.

## Privacidade do conjunto observado

Nenhuma linha, valor histórico, estatística, parâmetro ajustado ou saída de
execução com os dados reais é incluído nesta edição. Todo o CSV é regenerável
exclusivamente a partir do código aberto no próprio pacote e da semente.
