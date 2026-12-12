# CyanoTwin

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad I(z,t) = I_0(t)\,e^{-k_a(10^3 X_{\text{tot}})z}$$

A modular, pure-Python multi-scale framework for simulating genetically engineered cyanobacterial photobioreactors—connecting curated genome-scale metabolic models (SBML), non-DFT thermodynamics (`eQuilibrator`) and ML-compatible kinetics (`CatPred`), enzyme-constrained flux balance analysis (ecFBA), diurnal culture lifecycles, three-phase gas stripping, and sustained industrial plant scale-up.

### Quick Access (No Setup Required)

- **Live Web Workbench:** [Interactive CyanoTwin Simulator](https://jprakhar105.github.io/CyanoTwin/) *(client-side diel PBR & 300-strain Pareto explorer)*
- **Technical Report (PDF):** [Full Mathematical Derivation & Benchmarks](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Math Notes:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Why This Exists

Standard metabolic engineering pipelines break down at two ends when applied to photosynthetic microbes. On the biology side, classical Flux Balance Analysis assumes infinite enzyme capacity and ignores the heavy proteome crowding cost of slow catalysts like RuBisCO and terpene synthases (`ispS`). On the chemical engineering side, bioreactor projections routinely extrapolate industrial tonnage from peak instantaneous lab rates—ignoring nighttime dark respiration, Beer–Lambert self-shading, dissolved $\text{O}_2$ photorespiration, off-gas flammability limits (LEL), culture senescence, and CIP turnaround downtime.

CyanoTwin bridges both worlds in a single conservation-audited codebase. Every model must pass a **4-Point Physical Sanity Gate** before running, and every dynamic campaign is checked by a **6-Point Conservation Audit** closing carbon and product mass balances to $<0.03\%$.

## What It Can Do

- **Organism- & Product-Agnostic Plug-In Architecture:** Swap curated BiGG SBML reconstructions (*Synechocystis* sp. PCC 6803 `iJN678`, *Synechococcus elongatus* PCC 7942 `iJB785`), target product phases (`volatile_gas` isoprene and isobutyraldehyde vs. `secreted_liquid` L-lactate), and reactor geometries (`flat_panel_diel`, `tubular_diel`, `flat_panel_continuous`) through typed config adapters without touching solver code.
- **No-DFT, No-Scraping Biophysical Properties:** Computes pathway Max–Min Driving Force (MDF) and thermodynamic efficiencies $\eta^{\text{thermo}}_j$ via `eQuilibrator` Component Contribution, paired with active-site enzyme costs ($\text{MW}/k_{\text{cat}}$) and clean CSV export/ingestion for on-the-fly `CatPred` kinetic predictions.
- **Combinatorial Pareto Screening & TOPSIS Ranking:** Generates and screens 300+ combinations of ortholog swaps, promoter/RBS overexpressions, competing-sink knockouts (`ΔphaEC`), and glycogen knockdowns (`glgC↓`), automatically extracting the Pareto frontier and ranking balanced, diel-viable winners.
- **Complete Diel Lifecycle & 3-Phase Gas Stripping:** Integrates lag acclimation, Beer–Lambert light attenuation, photoinhibition, daytime glycogen charging and nighttime dark respiration (exposing why full `ΔglgC` knockouts survive 24h LED labs yet collapse in 2.6 days outdoors), carbonate/pH speciation, implicit mass-conserving gas stripping, headspace % LEL safety tracking, senescence, and genetic reversion.
- **Honest Multi-Cycle Scale-Up & Sensitivity:** Sizes $100\text{ t/yr}$ plants on a true sustained basis (including CIP downtime, seed-train area, harvest losses, and recovery energy), optimizes harvest/reset intervals, runs global OAT Tornado sensitivity, and propagates `CatPred` $k_{\text{cat}}$ uncertainty via Monte Carlo sampling.
- **Dual-Mode Interactive Web Workbench:** Runs live against the full Python COBRApy backend locally via `gui/server.py`, and runs purely client-side on GitHub Pages via `gui/static/pbr_engine.js` + precomputed ecFBA libraries.

## Repository Layout

```text
CyanoTwin/
├── .github/workflows/pages.yml      # Compiles LaTeX PDF & deploys static workbench to GitHub Pages
├── cyanotwin/
│   ├── cli.py                       # Reproducible CLI (sanity, screen, simulate, export-web)
│   ├── config/                      # Plug-in schemas & presets (organisms, products, reactors, campaigns)
│   ├── core/                        # SBML adapter, MDF/CatPred kinetics, ecFBA, screening, diel PBR, audit, scale-up
│   └── viz/                         # Headless Matplotlib plotting helpers
├── data/
│   ├── models/                      # Locally cached curated BiGG SBML models (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-ready enzyme/substrate CSV export
├── docs/
│   ├── technical_report.tex         # Complete LaTeX mathematical derivation & verification report
│   └── MATHEMATICAL_FORMULATION.md  # GitHub-rendered governing equations summary
├── gui/
│   ├── server.py                    # Zero-dependency stdlib HTTP server + live Python COBRApy API
│   └── static/                      # Cobalt-blue Plotly.js workbench (index.html, pbr_engine.js, precomputed_data.json)
├── tests/
│   └── test_cyanotwin.py            # Automated unit, stoichiometry, and conservation-closure tests
├── LICENSE                          # MIT License
└── requirements.txt                 # Pure-Python scientific dependencies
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

## Launching the Local Web Workbench

Running the local server connects the Plotly.js interface directly to your live Python COBRApy ecFBA + dFBA engine (automatically displaying the green `Local Python COBRApy` badge in the header):

```powershell
python gui/server.py --port 8080 --open
```

## Command-Line Examples

```powershell
# 1. Verify SBML stoichiometry, dark respiration RQ, and pathway MDF
python -m cyanotwin.cli sanity --organism synechocystis_pcc6803 --product isoprene

# 2. Screen 300 combinatorial genetic designs and export TOPSIS ranking
python -m cyanotwin.cli screen --organism synechocystis_pcc6803 --product isoprene --max-candidates 300 --out outputs/screen.csv

# 3. Run a 21-day solar diel semi-continuous PBR campaign + conservation audit + 100 t/yr sizing
python -m cyanotwin.cli simulate --organism synechocystis_pcc6803 --product isoprene --reactor flat_panel_diel --campaign semi_continuous_21d --strain top_balanced --out-dir outputs/

# 4. Regenerate the precomputed ecFBA JSON bundle for GitHub Pages after adding new organisms/products
python -m cyanotwin.cli export-web --out gui/static/precomputed_data.json
```

## Technical Report and Math Notes

The complete mathematical formulation—covering transcription–translation balances, `eQuilibrator` MDF, `CatPred` active-site enzyme costs, ecFBA proteome constraints, implicit gas stripping, diel glycogen respiration, and scale-up closure—is maintained in [`docs/technical_report.tex`](docs/technical_report.tex) and compiled automatically to `technical_report.pdf` by GitHub Actions on every push to `main`.

## License

MIT License — see [`LICENSE`](LICENSE).
