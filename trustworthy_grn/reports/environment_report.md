# Environment Report

Generated: 2026-07-30T12:01:51.442373

## System
- **python_version**: 3.12.4 | packaged by Anaconda, Inc. | (main, Jun 18 2024, 15:03:56) [MSC v.1929 64 bit (AMD64)]
- **platform**: Windows-11-10.0.26200-SP0
- **processor**: AMD64 Family 25 Model 97 Stepping 2, AuthenticAMD
- **cpu_count**: 32
- **total_ram_gb**: 31.05

## Python environment
Python 3.11 was requested by the study protocol because current Pertpy releases require a modern Python. No Python 3.11 interpreter was available in this execution environment (only 3.12.4 and 3.12.10 were installed system-wide, plus the `py` launcher reported no 3.11 build registered). **Decision**: proceed with the system default `python` (3.12.4) inside a dedicated `.venv`, since 3.12 satisfies the underlying requirement ("a modern Python version") at least as well as 3.11 and all target packages (anndata, scanpy, pertpy, arboreto, dask) declare 3.12 support. This deviation is recorded here per instruction #6 (record every assumption).

## Installed package versions

| Package | Version |
|---|---|
| anndata | 0.13.2 |
| scanpy | 1.12.3 |
| pertpy | 1.1.1 |
| numpy | 2.4.6 |
| pandas | 3.0.5 |
| scipy | 1.18.0 |
| sklearn | 1.9.0 |
| statsmodels | 0.14.6 |
| matplotlib | 3.11.1 |
| pyarrow | 25.0.0 |
| yaml | 6.0.3 |
| requests | 2.34.2 |
| tqdm | 4.70.0 |
| networkx | 3.6.1 |
| dask | 2026.7.1 |
| distributed | 2026.7.1 |
| arboreto | unknown |
| decoupler | 2.2.0 |
| omnipath | 1.0.12 |
| pytest | 9.1.1 |
| ruff | unknown |

## GRNBoost2 synthetic smoke test
Passed. 57 edges returned with columns ['TF', 'target', 'importance'].
Output saved to `results/diagnostics/grnboost2_smoke_test.csv`.
