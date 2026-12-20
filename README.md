# Photobioreactor Workbench (`CyanoTwin`)

This project is a generalizable Python CLI framework and interactive web workbench for evaluating photoautotrophic isoprene ($\text{C}_5\text{H}_8$) production from $\text{CO}_2$ across any cyanobacterial species. Given a registered species ID or an arbitrary genome-scale SBML (`.xml`) file, the framework checks whether the cell can synthesize isoprene, audits which genetic edit targets actually exist in that genome, recommends the optimal proteome-constrained edits, and verifies the edited strain in real time inside a practical small-scale photobioreactor:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad \mathbf{u}\cdot\nabla C = D_t\nabla^2 C + k_L a(C^* - C) + R(I, C, T)$$

Standard flux models often propose edits for genes that do not exist in a target species, ignore cellular protein crowding, or extrapolate industrial yields from thin boundary-layer lab snapshots. CyanoTwin enforces species-level feasibility first, recommends only genome-verified edits, and tests the resulting culture across day/night lifecycles and practical small benchtop reactors (`2 L` to `100 L`, `2.2 cm` thin optical path so reactions span the bulk vessel rather than a narrow wall layer).

### Quick Access (No Setup Required)

- **Live Interactive Web Workbench:** [jprakhar105.github.io/CyanoTwin](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Download or read technical_report.pdf](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Equation Summary:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Primary CLI Framework Workflow

Pass either a built-in host ID (`synechocystis_pcc6803`, `synechococcus_pcc7942`, `synechococcus_pcc7002`, `thermosynechococcus_bp1`) or any local cyanobacterial SBML `.xml` model directly to the CLI.

### 1. Check Species & Gene Feasibility (Any Species or SBML File)

Verify whether a species can fix $\text{CO}_2$ into isoprene and whether specific target genes exist in its genome:

```powershell
python -m cyanotwin.cli feasibility --species synechococcus_pcc7942 --check-genes dxs,phaEC,glgC
python -m cyanotwin.cli feasibility --species data/models/iJB785.xml --check-genes dxs,phaEC
```

For *Synechococcus* PCC 7942 (`iJB785`), the audit confirms photoautotrophy (`PASS`), DMAPP precursor synthesis (`PASS`), and pathway thermodynamics (`MDF = 14.8 kJ/mol`), while explicitly flagging `phaEC` (PHB bioplastic synthase) as absent from that genome and excluding it automatically.

### 2. Recommend Valid Gene Edits & Verify in a Small Bioreactor

Run the complete species audit, valid-gene combinatorial screen, ranked recommendation, and real-time small-reactor verification (`10 L` bench panel, `2.2 cm` optical depth by default) in one command:

```powershell
python -m cyanotwin.cli recommend --species synechocystis_pcc6803 --volume 10 --path-cm 2.2 --out-dir outputs/
```

Add `--open-gui` to inspect the verified growth curve and 2D/3D reactor coordinate fields in the live browser workbench immediately after CLI verification. To test manual gene edits directly from the CLI (raising an explicit error if an edit is impossible in the selected species or reactor):

```bash
python -m cyanotwin.cli simulate --organism synechococcus_pcc7942 --edits "ispS:ORTHOLOG:EgIspS,ispS:OE:2.5,phaEC:KO"
```

---

## Interactive Web Workbench (Three Stages)

**Stage 1: Reaction Kinetics and Thermodynamics.**
Click any step along the cumulative Gibbs free energy profile ($\Delta G^{\circ\prime}$ vs. intracellular $\Delta G'$) to cross-highlight its turnover speed ($k_{\text{cat}}$) and protein mass cost across both plots. Switch between three donor catalyst variants (`Fast`, `Medium`, `Slow`) and inspect host-specific Rosso thermal kinetics paired with van 't Hoff Henry volatility $H(T)$ for spontaneous isoprene gas stripping.

**Stage 2: Species-Validated Gene Controls & Standard Cell Lifecycle.**
Choose among four validated cyanobacterial species (*Synechocystis* sp. PCC 6803, *Synechococcus elongatus* PCC 7942, *Synechococcus* sp. PCC 7002, and *Thermosynechococcus elongatus* BP-1). Use one-click presets or toggle **Manual gene controls** to edit expression levels, enzyme variants, competing-sink knockouts, and night storage directly. Every plot across all three stages is generated strictly from your active edits and nothing else. If a requested edit is impossible (gene absent from that species' genome, cellular proteome ceiling exceeded, night glycogen eliminated under solar day/night operation, growth arrest, or lethal temperature), the workbench raises an explicit error and halts plotting. Stage 2 renders the full-width **Standard Bioprocess Growth Curve** (`Linear X` / `Semi-Log`) with selectable edit-driven overlays (Isoprene Output, Growth Rate, Night Reserve, Nitrate, and Vitality & Stability).

**Stage 3: Small-Reactor 2D/3D Coordinate Conversion & Bench Sizing.**
Defaulted to a practical `10 L` benchtop flat-panel (`2.2 cm` optical path, `0.22 vvm` sparge, bulk biomass controlled near `0.7` to `1.1 g/L`) so light and conversion span the bulk vessel rather than collapsing into a thin boundary layer. Toggle between 2D cross-sections and 3D volumetric coordinate grids across `CO2 Conversion (%)`, `Productivity`, `Light Field`, `Dissolved O2`, `Broth pH`, `Thermo Drive (-ΔG)`, and `Kinetic Activity`, extract 1D slices, export raw coordinate `.csv` files, and inspect the closed mass-and-energy bench spec sheet (`2 L` to `100 L`).

---

## Verification Benchmark (10 L Bench Photobioreactor)

Results below compare strategies for *Synechocystis* PCC 6803 producing isoprene over a 21-day outdoor semi-continuous run inside a **10 L thin benchtop flat-panel** (`2.2 cm` optical depth, `0.46 m²` lit area):

| Strategy | Valid Gene Summary | Active Run (d) | Starved (h) | Sustained (g/d) | Gain vs. Base | Peak % LEL | Mass Audit |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Baseline | Unedited chassis + fast IspS | 18.0 | 0.0 | 0.84 | 0.0% | 2.6% | PASS |
| **Recommended** | **Fast IspS (2.5x) + dxs (3.5x), reserve intact** | **20.5** | **0.0** | **1.80** | **+114.2%** | **5.2%** | **PASS** |
| Over-Pushed | Heavy >15x expression (crowded proteome) | 17.8 | 0.0 | 1.62 | +92.9% | 4.8% | PASS |
| No Reserve | Full `glgC` knockout (0% night storage) | 2.6 | 15.0 | 0.16 | -81.0% | 0.5% | FAIL (starved) |

---

## Repository Layout

```text
CyanoTwin/
├── .github/workflows/pages.yml      # Automated LaTeX PDF build and GitHub Pages deploy
├── cyanotwin/
│   ├── cli.py                       # Unified CLI (recommend, feasibility, sanity, screen, simulate, export-web)
│   ├── config/                      # Organism, product, reactor, and campaign presets
│   ├── core/                        # SBML adapter, recommender, kinetics, ecFBA, screening, PBR, audit, scale-up
│   └── viz/                         # Matplotlib figure helpers
├── data/
│   ├── models/                      # Cached SBML models (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-compatible enzyme turnover CSV
├── docs/
│   ├── technical_report.tex         # Source for the compiled technical_report.pdf
│   └── MATHEMATICAL_FORMULATION.md  # Concise equation summary
├── gui/
│   ├── server.py                    # Local Python HTTP server + live COBRApy API
│   └── static/                      # Adaptive 3-stage web workbench (index.html + pbr_engine.js)
├── tests/
│   └── test_cyanotwin.py            # Automated stoichiometry, recommender, dynamics, audit, and API tests
├── LICENSE                          # MIT License
└── requirements.txt                 # Python dependencies
```

---

## Installation, Testing, and Local Web Server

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

### Launch Local Web Workbench

```powershell
python gui/server.py --port 8080 --open
```

Opens at `http://127.0.0.1:8080`. On GitHub Pages, the workbench executes the matching browser-native simulation and 2D/3D coordinate engine directly in the browser.

---

## Technical Report and License

Full mathematical derivations, feasibility rules, spatial transport equations, and practical boundaries are compiled into **[Technical Report (PDF)](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)** from [docs/technical_report.tex](docs/technical_report.tex). Released under the [MIT License](LICENSE).
