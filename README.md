# Photobioreactor Workbench (`CyanoTwin`)

CyanoTwin is a Python CLI framework and interactive web workbench for evaluating photosynthetic isoprene ($\text{C}_5\text{H}_8$) production from $\text{CO}_2$ across cyanobacterial species. Point it at a built-in host or any genome-scale SBML (`.xml`) file. It checks whether the organism can synthesize isoprene, verifies which target genes actually exist in that genome, recommends balanced genetic edits under a finite cellular protein budget, and tests the resulting culture inside a practical benchtop photobioreactor:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j} \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j}\,\sigma_j\,\eta_j^{\text{thermo}}\,f_T(T)}\,|v_j| \le P_{\text{met}}, \qquad \mathbf{u}\cdot\nabla C = D_t\nabla^2 C + k_L a(C^* - C) + R(I, C, T)$$

Many flux models suggest knocking out genes a species does not even encode, ignore the protein mass cost of heavy overexpression, or scale midday lab snapshots straight to commercial plants. CyanoTwin blocks impossible edits up front. Every plot and reactor spec is generated strictly from valid active edits, tested across full day/night runs inside thin-path bench vessels (`2 L` to `100 L`, `2.2 cm` default thickness) where light reaches across the bulk culture instead of dying in a narrow wall layer.

### Quick Links

- **Live Web Workbench:** [jprakhar105.github.io/CyanoTwin](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Read or download technical_report.pdf](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Equation Summary:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Command-Line Framework

Use any of the four registered species (`synechocystis_pcc6803`, `synechococcus_pcc7942`, `synechococcus_pcc7002`, `thermosynechococcus_bp1`) or pass a local SBML `.xml` path directly.

### 1. Audit Species and Gene Feasibility

Check whether a host can turn $\text{CO}_2$ into isoprene and confirm whether specific gene edits exist in its metabolic network:

```powershell
python -m cyanotwin.cli feasibility --species synechococcus_pcc7942 --check-genes dxs,phaEC,glgC
python -m cyanotwin.cli feasibility --species data/models/iJB785.xml --check-genes dxs,phaEC
```

For *Synechococcus elongatus* PCC 7942 (`iJB785`), the audit confirms photosynthetic growth, precursor supply, and favorable reaction energy (`14.8 kJ/mol` margin). At the same time, it flags `phaEC` (native bioplastic synthase) as absent from that genome so it cannot be edited by mistake.

### 2. Recommend Valid Edits and Verify in a Bench Reactor

Run the full species audit, valid-gene screen, balanced recommendation, and real-time bench reactor check (`10 L` panel, `2.2 cm` thickness by default) in one step:

```powershell
python -m cyanotwin.cli recommend --species synechocystis_pcc6803 --volume 10 --path-cm 2.2 --out-dir outputs/
```

Add `--open-gui` to inspect the verified growth curve and 2D/3D reactor fields in your browser immediately after the CLI finishes.

### 3. Test Custom Manual Edits (Strict Error Gate)

Pass explicit genetic edits directly via `--edits`. If an edit is impossible (missing gene in that species, protein ceiling exceeded above `65%`, night reserve removed under solar day/night lighting, or lethal temperature), the CLI raises an `InfeasibleEditError` and exits with code `1`:

```powershell
python -m cyanotwin.cli simulate --organism synechococcus_pcc7942 --edits "ispS:ORTHOLOG:EgIspS,ispS:OE:2.5,phaEC:KO"
```

---

## Interactive Web Workbench

Every figure across all three stages is generated strictly from your active genetic edits and operating settings. Requesting an impossible edit clears the plots and displays a blocking error detailing which biological or physical limit was violated.

**Stage 1: Pathway Energy and Enzyme Speed.**
Inspect the nine-step energy drop ($\Delta G'$) for your active edits and daytime temperature. Click any step on the left to highlight its cellular protein share and effective reaction speed on the right, or switch to the temperature curve pairing enzyme survival with Henry gas-stripping volatility $H(T)$.

**Stage 2: Culture Growth Curve.**
Choose among four cyanobacterial hosts (*Synechocystis* sp. PCC 6803, *Synechococcus elongatus* PCC 7942, *Synechococcus* sp. PCC 7002, and *Thermosynechococcus elongatus* BP-1). Use presets or open **Manual gene controls** to tune enzyme variants, expression levels, competing-sink knockouts, night starch reserves, and carbon pull. The full-width bioprocess growth curve (`Linear X` or `Semi-Log`) tracks lag, exponential growth, light limitation, and harvest or stationary phases alongside selectable right-axis overlays.

**Stage 3: Bench Reactor Flow and Sizing.**
Defaulted to a `10 L` flat-panel unit (`2.2 cm` thick, `0.22 vvm` sparge) so light penetrates cleanly across the bulk broth. Switch between 2D cross-sections and 3D coordinate grids for $\text{CO}_2$ conversion, local production rate, light decay, dissolved $\text{O}_2$, broth pH, energy drive, and reaction speed. Extract 1D profile cuts, export raw coordinate CSV files, and inspect the closed mass-and-energy bench spec sheet across `2 L`, `10 L`, `25 L`, and `100 L` vessels.

---

## Bench Verification Summary (10 L Outdoor Panel)

Results below summarize *Synechocystis* sp. PCC 6803 producing isoprene over a 21-day outdoor semi-continuous run inside a **10 L thin bench panel** (`2.2 cm` optical depth, `0.45 m²` lit area):

| Edit Case | Genetic Setup | Active Run (d) | Starved (h) | Output (g/d) | Peak % LEL | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Baseline | Fast `ispS` (1.0x), native background | 18.0 | 0.0 | 0.84 | 2.6% | Valid (PASS) |
| **Recommended** | **Fast `ispS` (2.5x), `dxs` (2.5x), `phaEC` KO, full night reserve** | **20.5** | **0.0** | **1.80** | **5.2%** | **Valid (PASS)** |
| Over-Pushed | Slow `ispS` (22x), `rbcLS` (14x) (>65% protein load) | 0.0 | 0.0 | Blocked | -- | Rejected (`PROTEOME_OVERLOAD`) |
| No Reserve | `glgC` knockout (0% night starch, outdoor solar) | 0.0 | 0.0 | Blocked | -- | Rejected (`NIGHT_STARVATION`) |

---

## Repository Structure

```text
CyanoTwin/
├── .github/workflows/pages.yml      # Builds technical_report.pdf and deploys GitHub Pages
├── cyanotwin/
│   ├── cli.py                       # CLI commands (recommend, feasibility, simulate, sanity, screen, export-web)
│   ├── config/                      # Species, product, reactor, and campaign configurations
│   ├── core/                        # SBML adapter, recommender, kinetics, ecFBA, screening, PBR, audit, scale-up
│   └── viz/                         # Matplotlib plotting helpers
├── data/
│   ├── models/                      # Local SBML models (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-compatible enzyme turnover data
├── docs/
│   ├── technical_report.tex         # LaTeX source for technical_report.pdf
│   └── MATHEMATICAL_FORMULATION.md  # Concise governing equations
├── gui/
│   ├── server.py                    # Local Python server with live COBRApy API
│   └── static/                      # Adaptive 3-stage web workbench (index.html + pbr_engine.js)
├── tests/
│   └── test_cyanotwin.py            # Automated stoichiometry, error-gate, dynamic, and API tests
├── LICENSE                          # MIT License
└── requirements.txt                 # Python dependencies
```

---

## Local Setup and Testing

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

### Launch the Local Web Workbench

```powershell
python gui/server.py --port 8080 --open
```

The app opens at `http://127.0.0.1:8080`. On GitHub Pages, the same three-stage interface runs the matching browser-native simulation and spatial solver with zero backend setup.

---

## Technical Report and License

Full mathematical derivations, edit-feasibility gates, spatial transport equations, and practical boundaries are compiled into **[Technical Report (PDF)](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)** from [docs/technical_report.tex](docs/technical_report.tex). Released under the [MIT License](LICENSE).
