# IIQ3843-proyecto-individual

## Reproducir figuras

Intérprete: `~/CryoEvap/.venv/bin/python`. Ejecutar desde la raíz del repo. Cada script guarda primero
los datos crudos en `results/` (CSV) y luego escribe `figs/*.pdf` y `figs/*.png` (300 dpi).
Estado: figuras PRELIMINARES (no pasan aún por el revisor numérico). El tanque es el de
`LH2_example.py`; para amoníaco es SUPUESTO.

```bash
~/CryoEvap/.venv/bin/python scripts/fig01_perfiles.py              # figs/fig01_perfiles.{pdf,png}
~/CryoEvap/.venv/bin/python scripts/fig05_convergencia_malla.py    # figs/fig05_convergencia_malla.{pdf,png}
~/CryoEvap/.venv/bin/python scripts/tab01_balance_vapor.py         # results/tab01_balance_vapor.csv (balance del vapor)
~/CryoEvap/.venv/bin/python scripts/tab02_epsilon_bor.py           # results/tab02_epsilon_bor.csv (eps_BOR por propiedad, N=1281; ~2 min)
~/CryoEvap/.venv/bin/python -m pytest tests/ -v                    # 50 tests
```

Pendientes (esperan al tanque de amoníaco real): fig02 (barras de ε_BOR), fig03 (LF), fig04 (presión), fig06 (Rayleigh).
