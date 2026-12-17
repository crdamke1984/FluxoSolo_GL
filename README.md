# FluxoSolo GL — Edição demonstrativa com dados sintéticos (v1.0)

Software de análise do fluxo de calor do solo em Python, com modelos
fracionários e identificação inversa.
**Esta distribuição não contém dados reais da estação meteorológica.**
Todos os valores do arquivo `dados/dados_sinteticos.csv` são gerados
artificialmente pelo programa, sem amostrar, ajustar ou reutilizar as
observações históricas da estação.

## O que esta edição realiza

- Lê CSV com `timestamp`, `RG` (radiação global, W/m²), `Prec` (precipitação acumulada em 15 min, mm), `G` (fluxo de calor para dentro do solo, W/m²), `T1`, `T5`, `T10` (temperatura em °C a 1, 5 e 10 cm).
- Simula cenário meteorológico tropical ilustrativo do hemisfério sul de 01/01/2024 a 31/12/2025, com grade de 15 minutos e semente aleatória fixa.
- Gera irradiância diurna ligada à geometria solar, nuvens e chuva, episódios pluviométricos sazonais, e temperaturas do solo relacionadas entre si pela equação 1D de condução do calor.
- Calcula `G` pela lei de Fourier (`G = -λ ∂T/∂z`) com λ = 1,20 W m⁻¹ K⁻¹, α = 6×10⁻⁷ m² s⁻¹ e C = 2,0×10⁶ J m⁻³ K⁻¹. Adiciona ruído instrumental pequeno às séries.
- Mantém os modelos e protocolos analíticos de calibração 2024 / validação 2025, janelas chuvosa e seca, GL 1/2, parâmetros efetivos, bootstrap e gráficos.

As hipóteses climáticas são apenas ilustrativas; **os dados e métricas simulados NÃO descrevem a estação real e NÃO devem ser usados como evidência empírica em artigo científico**. A simulação não resolve todos os processos físicos do solo (evaporação, infiltração, heterogeneidade, variação de propriedades térmicas com a água etc.).

## Instalação

Requer Python 3.10+.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

Se o ambiente Ubuntu não possuir `venv`, instale o pacote apropriado com as permissões necessárias.

## Recriar e usar os dados simulados

O arquivo CSV de demonstração já está incluído. Para regenerá-lo a partir do código
com a mesma semente e parâmetros:

```bash
fluxosolo-gl gerar-sinteticos --saida dados/dados_sinteticos.csv
```

Para validar o arquivo de exemplo:

```bash
fluxosolo-gl validar --dados dados/dados_sinteticos.csv
```

Para gerar todas as tabelas e figuras com dados *sintéticos*:

```bash
fluxosolo-gl executar --dados dados/dados_sinteticos.csv --saida resultados_sinteticos
```

É possível executar sem instalação de atalhos:

```bash
python3 executar_com_dados.py
```

Ou apenas tabelas (sem imagens):

```bash
python3 executar_fluxosolo.py executar --dados dados/dados_sinteticos.csv --saida resultados_sinteticos --sem-figuras
```

Para simular outro período, use `--inicio AAAA-MM-DD --fim AAAA-MM-DD` (fim incluso),
mas a análise integral exige os períodos de 2024/2025 definidos no protocolo.
Semente alternativa: `--semente 123`.

## Conteúdo

- `dados/dados_sinteticos.csv`: **somente dados sintéticos**.
- `src/fluxosolo_gl/sintetico.py`: gerador meteorológico/ térmico determinístico.
- `src/fluxosolo_gl/{numerico,constantes,pipeline,graficos,cli}.py`: pipeline científico.
- `executar_com_dados.py`: execução do exemplo incluído.
- `tests/`: testes numéricos, gráficos e plausibilidade físico-temporal da simulação.
- `METODOLOGIA_SINTETICA.md`: hipóteses e limitações do simulador.

Os arquivos produzidos na execução (PNG, PDF, CSV e JSON) são resultados
**de demonstração**; não foram gerados a partir de dados reais.

## Testes

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

## Notas técnicas

- O classificador de dia/noite usa radiação global, e o experimento considera limiar operacional de 80 mm/mês.
- Todas as janelas experimentais de 2024–2025 têm a frequência de 15 minutos.
- A série foi simulada de forma independente do histórico observado.
- Não se definiu uma licença de código aberto nesta distribuição.

## Licença

O FluxoSolo GL é distribuído sob a licença MIT.

Consulte o arquivo LICENSE para conhecer as condições
de utilização, modificação e distribuição.
