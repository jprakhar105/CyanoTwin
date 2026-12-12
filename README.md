# Photobioreactor Simulator (CyanoTwin)

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad I(z,t) = I_0(t)\,e^{-k_a(10^3 X_{\text{tot}})z}$$

A modular Python framework for evaluating multiple genetic engineering strategies in cyanobacteria, selecting the strongest candidate for dynamic photobioreactor simulation, inspecting intracellular carbon routing and pathway energetics, and projecting realistic scale-up from a 5 L bench unit to a 10,000 L modular bay.

### Quick Access (No Setup Required)

- **Live Web Workbench:** [Interactive Photobioreactor Simulator](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Mathematical Formulation and Benchmarks](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Equation Reference:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Core Idea

Genetic engineering studies in photosynthetic microbes often fail when moved into a real reactor. Pushing a single enzyme to 20x expression looks promising in unconstrained flux models, yet crowds out photosynthesis once cellular protein space runs out. Deleting starch storage raises daytime carbon flux under continuous lab LEDs, yet causes overnight starvation outdoors.

This project compares competing edit strategies side by side under identical reactor physics before committing to a design. Each candidate is screened through a curated metabolic network, ranked on multi-objective performance, overlaid on coupled day/night reactor trajectories, inspected at the cell and pathway level, and scaled across realistic bench, pilot, and demonstration vessel sizes.

Every metabolic model passes a **4-Point Physical Sanity Gate** before running. Every dynamic campaign passes a **6-Point Conservation Audit** closing carbon and product mass balances within `0.03%`.

## What the Framework Does

- **Multi-Strategy Screening and Selection:** Generates and scores 300+ combinations of enzyme speed variants, pathway boosts, competing-sink knockouts, and storage edits. Side-by-side cards and Pareto maps isolate balanced winners from strategies that overload cellular protein capacity or fail overnight.
- **Overlaid Dynamic Reactor Plots:** Simulates selected strategies together across cell density, daytime starch charging and night respiration, cumulative product collection, dissolved oxygen, broth pH, culture aging, and off-gas flammability margins.
- **Cell and Pathway Breakdown:** Visualizes intracellular carbon routing (Sankey flows from captured CO₂ into product, growth, night reserves, and losses), cellular protein budget allocation, step-by-step pathway driving force, and local single-cell light activity across reactor depth.
- **Practical Bench-to-Pilot Scale-Up:** Translates sustained multi-cycle output (after darkness, cleaning downtime, and separation losses) into tangible engineering numbers for 5 L bench, 200 L pilot, 2,000 L demo, and 10,000 L modular bays, including daily yield, CO₂ consumption, nutrient feed, and blower power.
- **Swappable Species and Products:** Supports *Synechocystis* PCC 6803 and *Synechococcus* PCC 7942 producing volatile gases (isoprene, isobutyraldehyde) or secreted liquids (L-lactate), using `eQuilibrator` thermodynamics and `CatPred`-compatible enzyme turnover costs.

## Strategy Comparison Benchmark

21-day outdoor flat-panel run (5 cm depth, 14 h daylight) for *Synechocystis* PCC 6803 producing isoprene, evaluated at a **200 L Pilot Skid** (`4.0 m²` lit surface area):

| Genetic Strategy | Active Run (d) | Dark Starved (h) | Sustained Yield (g/m²/d) | Pilot Output (kg/yr) | Peak Vapor (% LEL) | Carbon Err (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Unmodified Baseline | 18.0 | 0.0 | 3.83 | 5.06 | 2.17 | 0.028 |
| **Recommended Balanced Strategy** | **19.3** | **0.0** | **8.09** | **10.68** | **4.19** | **0.022** |
| No Night Energy Reserve (Knockout) | 2.6 | 15.0 | 0.76 | 1.00 | 0.41 | 0.000 |
| Extreme 20x Overexpression | 17.8 | 0.0 | 7.72 | 10.19 | 4.10 | 0.019 |

Across a practical scale ladder for the balanced strategy, sustained output grows from `0.27 kg/yr` (5 L bench) to `10.7 kg/yr` (200 L pilot), `106.8 kg/yr` (2,000 L demo bay), and `533.9 kg/yr` (10,000 L modular bay). Extrapolating from peak midday lab rates overstates real multi-cycle yield by `3.93x`.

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
│   ├── models/                      # Cached SBML models (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-ready enzyme CSV export
├── docs/
│   ├── technical_report.tex         # Full LaTeX derivation and verification report
│   └── MATHEMATICAL_FORMULATION.md  # Quick-reference governing equations
├── gui/
│   ├── server.py                    # Local stdlib HTTP server + live Python COBRApy API
│   └── static/                      # Interactive Plotly.js GUI and precomputed libraries
├── tests/
│   └── test_cyanotwin.py            # Automated stoichiometry, dynamics, conservation, and API tests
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

Running the local server pairs the interactive browser interface with your live Python COBRApy solver:

```powershell
python gui/server.py --port 8080 --open
```

## Command-Line Examples

```powershell
# Verify model stoichiometry, dark respiration, and pathway energy feasibility
python -m cyanotwin.cli sanity --organism synechocystis_pcc6803 --product isoprene

# Screen 300 genetic strategies and rank balanced candidates
python -m cyanotwin.cli screen --organism synechocystis_pcc6803 --product isoprene --max-candidates 300 --out outputs/screen.csv

# Simulate a 21-day outdoor campaign with conservation audit and scale-up metrics
python -m cyanotwin.cli simulate --organism synechocystis_pcc6803 --product isoprene --reactor flat_panel_diel --campaign semi_continuous_21d --strain top_balanced --out-dir outputs/

# Regenerate static web data after adding new organisms or products
python -m cyanotwin.cli export-web --out gui/static/precomputed_data.json
```

## Technical Report

Full derivations, numerical discretization, and verification benchmarks are written in [`docs/technical_report.tex`](docs/technical_report.tex) and compiled automatically to `technical_report.pdf` via GitHub Actions.

## License

MIT License. See [`LICENSE`](LICENSE) for details.
