# FluxoSolo GL — Demonstration Edition with Synthetic Data (v1.0)

Python software for soil heat flux analysis using
fractional-order models and inverse parameter identification.
**This distribution does not contain any real data from the weather station.**
All values in the `dados/dados_sinteticos.csv` file are generated
artificially by the software, without sampling, fitting to, or reusing
the station's historical observations.

## What This Edition Does

- Reads CSV files containing `timestamp`, `RG` (global solar radiation, W/m²), `Prec` (precipitation accumulated over 15 min, mm), `G` (heat flux into the soil, W/m²), `T1`, `T5`, and `T10` (temperature in °C at depths of 1, 5, and 10 cm).
- Simulates an illustrative tropical meteorological scenario in the Southern Hemisphere from January 1, 2024, to December 31, 2025, using a 15-minute time grid and a fixed random seed.
- Generates daytime irradiance governed by solar geometry, clouds, and rainfall, seasonal rainfall events, and soil temperatures interrelated through the one-dimensional heat conduction equation.
- Calculates `G` using Fourier's law (`G = -λ ∂T/∂z`), with λ = 1.20 W m⁻¹ K⁻¹, α = 6×10⁻⁷ m² s⁻¹, and C = 2.0×10⁶ J m⁻³ K⁻¹. Adds a small amount of instrumental noise to the time series.
- Retains the analytical models and protocols for calibration in 2024 and validation in 2025, wet and dry periods, the GL half-order derivative, effective parameters, bootstrap resampling, and plots.

The climatic assumptions are illustrative only; **the simulated data and metrics DO NOT describe the actual station and MUST NOT be used as empirical evidence in a scientific article**. The simulation does not account for all physical soil processes (evaporation, infiltration, heterogeneity, variation in thermal properties with soil water content, etc.).

## Installation

Requires Python 3.10+.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

If `venv` is not available in your Ubuntu environment, install the appropriate package with the necessary permissions.

## Recreating and Using the Simulated Data

The demonstration CSV file is already included. To regenerate it from the source code
using the same seed and parameters:

```bash
fluxosolo-gl gerar-sinteticos --saida dados/dados_sinteticos.csv
```

To validate the sample file:

```bash
fluxosolo-gl validar --dados dados/dados_sinteticos.csv
```

To generate all tables and figures using *synthetic* data:

```bash
fluxosolo-gl executar --dados dados/dados_sinteticos.csv --saida resultados_sinteticos
```

The software can also be run without installing command-line entry points:

```bash
python3 executar_com_dados.py
```

Or to generate tables only (without figures):

```bash
python3 executar_fluxosolo.py executar --dados dados/dados_sinteticos.csv --saida resultados_sinteticos --sem-figuras
```

To simulate a different period, use `--inicio YYYY-MM-DD --fim YYYY-MM-DD` (inclusive end date),
but the full analysis requires the 2024/2025 periods defined in the protocol.
Alternative random seed: `--semente 123`.

## Contents

- `dados/dados_sinteticos.csv`: **synthetic data only**.
- `src/fluxosolo_gl/sintetico.py`: deterministic meteorological and thermal data generator.
- `src/fluxosolo_gl/{numerico,constantes,pipeline,graficos,cli}.py`: scientific pipeline.
- `executar_com_dados.py`: runs the included example.
- `tests/`: numerical and plotting tests, and tests of the physical and temporal plausibility of the simulation.
- `METODOLOGIA_SINTETICA.md`: simulator assumptions and limitations.

The files produced during execution (PNG, PDF, CSV, and JSON) are
**demonstration outputs**; they were not generated from real data.

## Tests

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

## Technical Notes

- The day/night classifier uses global solar radiation, and the experiment adopts an operational threshold of 80 mm/month.
- All experimental periods in 2024–2025 have a 15-minute sampling interval.
- The time series was simulated independently of the historical observations.
- No open-source license has been specified for this distribution.

## License

FluxoSolo GL is distributed under the MIT License.

See the LICENSE file for the terms of
use, modification, and distribution.
