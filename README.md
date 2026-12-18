# Photobioreactor Simulator (`CyanoTwin`)

This project is a Python modeling framework, command-line tool, and interactive web workbench for testing genetic engineering strategies in cyanobacteria inside realistic photobioreactors. It couples curated genome-scale metabolism with cellular protein limits and three-phase day/night reactor transport:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad I(z,t) = I_0(t)\,e^{-k_a(10^3 X_{\text{tot}})z}$$

Pushing a single enzyme to 20x expression often looks attractive in unconstrained pathway models, yet stalls once cellular protein capacity runs out. Deleting daytime starch storage raises midday yield under constant lab LEDs, yet causes overnight collapse outdoors. CyanoTwin screens competing genetic strategies side by side under identical cellular and lifecycle physics, then applies the winning design directly to lab and pilot photobioreactor sizing (`5 L` to `2,000 L`).

### Quick Access (No Setup Required)

- **Live Interactive Web Workbench:** [jprakhar105.github.io/CyanoTwin](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Download or read technical_report.pdf](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Equation Summary:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## What It Can Do

**Multi-Strategy Screening and Selection.**
The screening engine generates and scores up to 300 combinations of enzyme speed variants, pathway boosts, competing-sink knockouts, and nighttime storage edits. Multi-objective Pareto analysis and TOPSIS ranking separate balanced performers from strains that crowd out photosynthesis or fail in the dark.

**Overlaid Day and Night Reactor Dynamics.**
Selected strategies run together through coupled sunlight cycles, Beer-Lambert depth shading, dissolved CO2 speciation, oxygen inhibition, gas stripping, culture aging, and periodic bleed-and-feed harvests. You can zoom into any 48-hour window to inspect daytime starch charging and overnight respiration directly.

**Cell and Pathway Analysis.**
Rather than treating the culture as a black box, the workbench breaks down how 100 units of captured CO2 split among target product, structural growth, night reserves, and maintenance losses. It also maps cellular protein allocation, step-by-step thermodynamic driving forces, and single-cell photosynthetic activity from the sunlit wall to the rear wall.

**Lab and Pilot Photobioreactor Design.**
Once a winning strategy is selected, the workbench translates its kinetics into practical process engineering specs for tangible vessel sizes (`5 L` lab bench, `50 L` bench-pilot, `200 L` pilot skid, and `2,000 L` demonstration bay). Outputs cover optical attenuation `I(z, t)`, sparging volumetric flow, `k_L a`, dissolved oxygen and pH swings, off-gas flammability margins, daily nutrient dosing, and blower power.

**Swappable Species, Products, and Verification.**
The modular configuration supports *Synechocystis* PCC 6803 and *Synechococcus* PCC 7942 producing volatile gases (isoprene, isobutyraldehyde) or secreted liquids (L-lactate), using `eQuilibrator` thermodynamics and `CatPred`-compatible enzyme turnover costs. Every metabolic model passes a 4-point physical sanity gate, and every dynamic run passes a 6-point conservation audit closing carbon and product mass balances within `0.03%`.

---

## Strategy Comparison Benchmark

Results below compare four genetic strategies for *Synechocystis* PCC 6803 producing isoprene over a 21-day outdoor semi-continuous run (5 cm flat-panel reactor, 14 h daylight), evaluated on a **200 L Pilot Skid** (`4.0 m²` illuminated surface):

| Candidate | Edit Configuration | Active Run (d) | Starved (h) | Sustained Yield (g/m²/d) | 200 L Pilot (kg/yr) | Peak % LEL | C Err (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Strategy 1 | Wild-type reference | 18.0 | 0.0 | 3.83 | 5.06 | 2.17 | 0.028 |
| **Strategy 2** | **Fast variant + 2.5x path + sink KO** | **19.3** | **0.0** | **8.09** | **10.68** | **4.19** | **0.022** |
| Strategy 3 | 20x overexpression (82% protein load) | 17.8 | 0.0 | 7.72 | 10.19 | 4.10 | 0.019 |
| Strategy 4 | Night reserve knockout (0% starch) | 2.6 | 15.0 | 0.76 | 1.00 | 0.41 | 0.000 |

Scaling Strategy 2 across lab and pilot vessel sizes gives `0.27 kg/yr` (5 L lab bench), `2.67 kg/yr` (50 L bench-pilot), `10.68 kg/yr` (200 L pilot skid), and `106.8 kg/yr` (2,000 L demonstration bay). Naive extrapolation from peak midday lab rates overstates sustained multi-cycle output by `3.93x`.

---

## Repository Layout

```text
CyanoTwin/
├── .github/workflows/pages.yml      # Automated LaTeX PDF build and GitHub Pages deploy
├── cyanotwin/
│   ├── cli.py                       # Unified CLI (sanity, screen, simulate, export-web)
│   ├── config/                      # Organism, product, reactor, and campaign presets
│   ├── core/                        # SBML adapter, kinetics, ecFBA, screening, PBR, audit, scale-up
│   └── viz/                         # Matplotlib figure helpers
├── data/
│   ├── models/                      # Cached SBML models (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-compatible enzyme turnover CSV
├── docs/
│   ├── technical_report.tex         # Source for the compiled technical_report.pdf
│   └── MATHEMATICAL_FORMULATION.md  # Concise equation summary
├── gui/
│   ├── server.py                    # Local Python HTTP server + live COBRApy API
│   └── static/                      # Interactive Plotly.js workbench (index.html + pbr_engine.js)
├── tests/
│   └── test_cyanotwin.py            # Automated stoichiometry, dynamics, conservation, and API tests
├── LICENSE                          # MIT License
└── requirements.txt                 # Python dependencies
```

---

## Running Locally

### Windows (PowerShell)

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python -m pytest tests\test_cyanotwin.py -v
```

### Linux and macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m pytest tests/test_cyanotwin.py -v
```

---

## Launching the Local Web Workbench

Start the local server to connect the browser workbench directly to your Python COBRApy solver:

```powershell
python gui/server.py --port 8080 --open
```

Your browser opens at `http://127.0.0.1:8080`. On GitHub Pages (with no backend server), the workbench runs the matching browser-native 3-phase PBR solver automatically and supports live custom strategy editing, multi-strategy overlays, cell-level pathway charts, and CSV export.

---

## Command-Line Examples

Check metabolic mass balance, dark respiration, and pathway energy feasibility:
```bash
python -m cyanotwin.cli sanity --organism synechocystis_pcc6803 --product isoprene
```

Screen 300 genetic strategies under the cellular protein ceiling:
```bash
python -m cyanotwin.cli screen --organism synechocystis_pcc6803 --product isoprene --max-candidates 300 --out outputs/screen.csv
```

Simulate a 21-day outdoor flat-panel campaign with conservation audit and scale-up metrics:
```bash
python -m cyanotwin.cli simulate --organism synechocystis_pcc6803 --product isoprene --reactor flat_panel_diel --campaign semi_continuous_21d --strain top_balanced --out-dir outputs/
```

Rebuild static web libraries after adding new organisms or target chemicals:
```bash
python -m cyanotwin.cli export-web --out gui/static/precomputed_data.json
```

---

## Technical Report and Math Notes

The full mathematical derivations, numerical scheme, verification benchmarks, and practical scope are available in the compiled **[Technical Report (PDF)](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)**, which GitHub Actions builds automatically from [docs/technical_report.tex](docs/technical_report.tex). A shorter equation summary lives in [docs/MATHEMATICAL_FORMULATION.md](docs/MATHEMATICAL_FORMULATION.md).

## License

Released under the [MIT License](LICENSE).
