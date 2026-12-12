# Photobioreactor Simulator (CyanoTwin)

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad I(z,t) = I_0(t)\,e^{-k_a(10^3 X_{\text{tot}})z}$$

A modular Python framework for modeling engineered cyanobacterial photobioreactors from intracellular reactions up to full plant scale. It links curated metabolic networks, reaction thermodynamics, finite cellular protein budgets, day and night survival, gas transfer, and multi-cycle plant economics in one testable codebase.

### Quick Access (No Setup Required)

- **Live Web Workbench:** [Interactive Photobioreactor Simulator](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Mathematical Formulation and Benchmarks](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Equation Reference:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Why This Project Exists

Two common shortcuts distort photobioreactor projections. On the cellular side, basic flux models assume unlimited enzyme capacity. They miss how slow catalysts crowd out photosynthesis and growth once a cell hits its physical protein ceiling.

On the process side, scale-up studies often multiply a single midday lab measurement across an entire year. Real outdoor reactors lose output to darkness, dense self-shading, trapped dissolved oxygen, culture aging, cleaning downtime, and separation losses.

This framework connects both scales and checks the physics automatically. Each metabolic model must pass a **4-Point Physical Sanity Gate** before running, and every dynamic campaign undergoes a **6-Point Conservation Audit** closing carbon and product mass balances within `0.03%`.

## Core Capabilities

- **Swappable Species, Products, and Reactors:** Switch between published cyanobacterial models (*Synechocystis* PCC 6803 and *Synechococcus* PCC 7942), volatile gas products (isoprene, isobutyraldehyde) or secreted liquids (L-lactate), and reactor layouts (flat-panel, tubular, LED panel, or raceway pond) through typed configuration files.
- **Practical Biophysical Properties:** Computes pathway thermodynamic feasibility via `eQuilibrator` Component Contribution instead of DFT. Active-site enzyme costs combine molecular weight and turnover rate, with clean CSV hooks for `CatPred` sequence kinetics.
- **Automated Strain Screening:** Evaluates 300+ combinations of enzyme variants, expression boosts, and knockouts. Multi-objective ranking isolates balanced designs that survive outdoor darkness rather than failing overnight.
- **Coupled Day and Night Reactor Dynamics:** Simulates light decay with depth, photoinhibition, daytime starch storage and overnight respiration, dissolved oxygen buildup, carbonate pH, implicit gas stripping, off-gas flammability limits, culture aging, and trait drift.
- **Multi-Cycle Plant Scale-Up:** Sizes commercial plants (e.g., 100 t/yr) using true sustained output after cleaning downtime, seed-reactor overhead, and recovery losses. Built-in tools sweep cleaning intervals, rank parameter sensitivity, and propagate kinetic uncertainty.
- **Dual-Mode Interactive GUI:** Runs locally against the live Python COBRApy solver via `gui/server.py`, or directly in the browser on GitHub Pages with side-by-side baseline pinning and custom controls.

## Benchmark Summary

Results for *Synechocystis* PCC 6803 producing isoprene in a 5 cm outdoor flat-panel reactor (21-day semi-continuous schedule, 14 h daylight):

| Strain Configuration | Active Run (d) | Dark Starvation (h) | Sustained Yield (g/m²/d) | Solar Efficiency (%) | Peak Vapor (% LEL) | Carbon Closure Err (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Unmodified Baseline | 18.0 | 0.0 | 3.83 | 2.87 | 2.17 | 0.028 |
| **Recommended Balanced Design** | **19.3** | **0.0** | **8.09** | **6.00** | **4.19** | **0.022** |
| No Night Energy Storage (Knockout) | 2.6 | 15.0 | 0.76 | 0.73 | 0.41 | 0.000 |
| Extreme 20x Overexpression | 17.8 | 0.0 | 7.72 | 5.73 | 4.10 | 0.019 |

At 100 t/yr capacity, the balanced design requires `3.75 ha` of illuminated panels (`5.99 ha` total land), captures `762 t/yr` of CO₂, and reaches an energy return ratio (EROI) of `1.36`. Naive peak-rate extrapolation overstates annual capacity by `3.93x`.

## Repository Layout

```text
CyanoTwin/
├── .github/workflows/pages.yml      # Compiles LaTeX PDF and deploys the web GUI
├── cyanotwin/
│   ├── cli.py                       # Command-line runner (sanity, screen, simulate, export-web)
│   ├── config/                      # Organism, product, reactor, and campaign presets
│   ├── core/                        # SBML adapter, kinetics, ecFBA, screening, PBR, audit, scale-up
│   └── viz/                         # Matplotlib figure helpers
├── data/
│   ├── models/                      # Cached SBML reconstructions (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-ready enzyme CSV export
├── docs/
│   ├── technical_report.tex         # Full LaTeX derivation and verification report
│   └── MATHEMATICAL_FORMULATION.md  # Quick-reference governing equations
├── gui/
│   ├── server.py                    # Local stdlib HTTP server + live Python COBRApy API
│   └── static/                      # Interactive Plotly.js workbench and precomputed libraries
├── tests/
│   └── test_cyanotwin.py            # Stoichiometry, dynamics, conservation, and API tests
├── LICENSE                          # MIT License
└── requirements.txt                 # Python dependencies
```

## Running Locally

### Windows (PowerShell)

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python -m pytest tests\test_cyanotwin.py -v
```

### Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m pytest tests/test_cyanotwin.py -v
```

## Launching the Local Web GUI

Start the local server to connect the browser interface to your live Python COBRApy solver:

```powershell
python gui/server.py --port 8080 --open
```

## Command-Line Usage

```powershell
# Verify model stoichiometry, dark respiration, and pathway energy feasibility
python -m cyanotwin.cli sanity --organism synechocystis_pcc6803 --product isoprene

# Screen 300 genetic combinations and rank balanced candidates
python -m cyanotwin.cli screen --organism synechocystis_pcc6803 --product isoprene --max-candidates 300 --out outputs/screen.csv

# Run a 21-day outdoor campaign with conservation audit and 100 t/yr sizing
python -m cyanotwin.cli simulate --organism synechocystis_pcc6803 --product isoprene --reactor flat_panel_diel --campaign semi_continuous_21d --strain top_balanced --out-dir outputs/

# Regenerate static web data after adding new organisms or products
python -m cyanotwin.cli export-web --out gui/static/precomputed_data.json
```

## Technical Report

The mathematical derivation, numerical discretization, and verification benchmarks live in [`docs/technical_report.tex`](docs/technical_report.tex). GitHub Actions compiles this file automatically into `technical_report.pdf` on every push to `main`.

## License

MIT License. See [`LICENSE`](LICENSE) for details.
