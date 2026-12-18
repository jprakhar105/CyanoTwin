# Photobioreactor Workbench (`CyanoTwin`)

This project is a Python modeling framework, command-line tool, and interactive web workbench for evaluating photosynthetic bioproduction of isoprene ($\text{C}_5\text{H}_8$) from $\text{CO}_2$ inside realistic lab-to-pilot photobioreactors. It couples curated *Synechocystis* genome-scale metabolism with cellular protein limits, standard microbial growth kinetics, and spatial reactor transport:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad \mathbf{u}\cdot\nabla C = D_t\nabla^2 C + k_L a(C^* - C) + R(I, C, T)$$

Pushing a single enzyme far above native expression looks promising in unconstrained pathway models, yet stalls once cellular protein capacity runs out. Deleting daytime energy reserves boosts midday yield under continuous laboratory LEDs, yet causes overnight starvation outdoors. This workbench connects pathway thermodynamics and enzyme kinetics directly to multi-week cell growth curves and scaled 2D/3D reactor coordinate fields (`5 L` lab bench to `2,000 L` demonstration scale).

### Quick Access (No Setup Required)

- **Live Interactive Web Workbench:** [jprakhar105.github.io/CyanoTwin](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Download or read technical_report.pdf](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Equation Summary:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Three-Stage Engineering Pipeline

**Stage 1: Reaction Kinetics and Thermodynamics.**
Step-by-step Gibbs free energy profiles compare standard-state reaction energetics ($\Delta G^{\circ\prime}$) against physiological intracellular driving forces ($\Delta G'$), pinpointing thermodynamic bottlenecks before sizing equipment. Clicking any reaction step cross-highlights its catalytic turnover speed ($k_{\text{cat}}$) and protein mass share across both charts, while switching between three donor enzyme variants (`Fast`, `Medium`, `Slow`) shows how catalyst selection reshapes cellular protein cost alongside Rosso thermal kinetics and van 't Hoff Henry volatility $H(T)$.

**Stage 2: Multi-Host Strain Screening and Standard Bioprocess Growth Curve.**
The screening engine evaluates 240+ genetic edit combinations across four cyanobacterial host chassis (`Standard Freshwater` at 32 °C, `Fast Carboxysome` at 35 °C, `High-Light Coastal` at 38 °C, and `Thermophilic High-Temp` at 45 °C), tracing a connected growth-vs-yield Pareto frontier with six named engineering archetypes (`Baseline`, `High-Growth`, `Balanced Best`, `Max-Yield`, `Over-Pushed`, and `No Reserve`). Clicking any candidate displays live trade-off deltas versus the baseline and loads its textbook microbial growth curve (Lag, Exponential, Light-Limited Deceleration, and Stationary or Bleed-and-Feed phases) with Linear and Semi-Log ($\ln X$) axes.

**Stage 3: Scaled 2D/3D Reactor Conversion and Pilot Sizing.**
Physical reactor dimensions scale automatically across `5 L`, `50 L`, `200 L`, and `2,000 L` for both flat-panel and tubular geometries, defaulting to a high-conversion `200 L` pilot panel (`3.5 cm` optical depth, `0.18 vvm` sparge) where sunlit photoinhibition, mid-depth conversion bands, bubble-plume $\text{O}_2$/pH gradients, and rear photic limits are immediately visible. Actual coordinate-resolved fields map local $\text{CO}_2$ conversion, volumetric productivity, light intensity, dissolved $\text{O}_2$, broth pH, kinetic activity, and local thermodynamic driving force onto 2D cross-sections and 3D reactor grids, complete with movable 1D slices, coordinate CSV export, an automated safe-optimum finder (`LEL <= 25%`), and a closed pilot mass-and-energy spec sheet.

**Automated Verification and Extensibility.**
The underlying Python package (`cyanotwin/`) supports additional species (*Synechococcus* PCC 7942) and secreted liquid products (L-lactate, isobutyraldehyde) via modular configuration files. Every metabolic model passes a 4-point physical sanity gate, and every dynamic run passes a 6-point conservation audit closing carbon and product mass balances within `0.03%`.

---

## Strategy Comparison Benchmark

Results below compare four candidate strategies producing isoprene over a 21-day outdoor semi-continuous run (5 cm flat-panel reactor, 14 h daylight), sized to a **200 L Pilot Skid** (`4.0 m²` illuminated surface):

| Candidate | Edit Configuration | Active Run (d) | Starved (h) | Sustained Yield (g/m²/d) | 200 L Pilot (kg/yr) | Peak % LEL | C Err (%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Strategy 1 | Unedited baseline | 18.0 | 0.0 | 3.83 | 5.06 | 2.17 | 0.028 |
| **Strategy 2** | **Balanced best (fast variant + 2.5x path + sink KO)** | **19.3** | **0.0** | **8.09** | **10.68** | **4.19** | **0.022** |
| Strategy 3 | Over-pushed (20x overexpression, 82% protein load) | 17.8 | 0.0 | 7.72 | 10.19 | 4.10 | 0.019 |
| Strategy 4 | Night reserve knockout (0% reserve) | 2.6 | 15.0 | 0.76 | 1.00 | 0.41 | 0.000 |

Scaling Strategy 2 across vessel sizes yields `0.27 kg/yr` (`5 L` lab bench), `2.67 kg/yr` (`50 L` bench-pilot), `10.68 kg/yr` (`200 L` pilot skid), and `106.8 kg/yr` (`2,000 L` demonstration bay). Naive extrapolation from peak midday laboratory rates overstates sustained multi-cycle output by `3.93x`.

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
│   └── static/                      # Interactive 3-stage web workbench (index.html + pbr_engine.js)
├── tests/
│   └── test_cyanotwin.py            # Automated stoichiometry, dynamics, conservation, and API tests
├── LICENSE                          # MIT License
└── requirements.txt                 # Python dependencies
```

---

## Building and Testing Locally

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

Start the local server to open the adaptive 3-stage workbench directly in your browser:

```powershell
python gui/server.py --port 8080 --open
```

Your browser opens at `http://127.0.0.1:8080`. On GitHub Pages (with no backend server), the workbench runs the matching browser-native simulation and spatial coordinate engine automatically, supporting live parameter sweeps, 2D/3D reactor coordinate inspection, and CSV export.

---

## Command-Line Examples

Verify metabolic mass balance, dark respiration, and pathway energy feasibility:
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

Rebuild static web libraries after updating organisms or target chemicals:
```bash
python -m cyanotwin.cli export-web --out gui/static/precomputed_data.json
```

---

## Technical Report and Math Notes

The full mathematical derivations, spatial transport discretization, verification benchmarks, and modeling boundaries are documented in the compiled **[Technical Report (PDF)](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)**, built automatically by GitHub Actions from [docs/technical_report.tex](docs/technical_report.tex). A compact equation reference lives in [docs/MATHEMATICAL_FORMULATION.md](docs/MATHEMATICAL_FORMULATION.md).

## License

Released under the [MIT License](LICENSE).
