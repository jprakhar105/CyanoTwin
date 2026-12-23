# Photobioreactor Workbench (`CyanoTwin`)

CyanoTwin is a Python CLI framework and interactive web workbench for evaluating photosynthetic isoprene ($\text{C}_5\text{H}_8$) production from $\text{CO}_2$ across cyanobacterial species. Point it at a built-in host or any genome-scale SBML (`.xml`) model. It checks whether the organism can make isoprene, verifies which target genes actually exist in that genome, recommends balanced genetic edits under a finite cellular protein ceiling, and tests the culture inside a practical benchtop photobioreactor:

$$5\,\text{CO}_2 + 4\,\text{H}_2\text{O} \xrightarrow{\text{light}} \text{C}_5\text{H}_8(\text{g}) + 7\,\text{O}_2$$

Many flux models suggest deleting genes a host does not encode, ignore the heavy protein cost of overexpressing slow enzymes, or scale a midday lab snapshot straight to a commercial plant. CyanoTwin blocks impossible edits before solving. Every chart and bench spec comes strictly from valid active edits, tested over full multi-week day/night runs inside thin-path bench vessels (`2 L` to `100 L`, `2.2 cm` default thickness) where light penetrates across the bulk broth instead of dying in a narrow front wall layer.

### Quick Links

- **Live Web Workbench:** [jprakhar105.github.io/CyanoTwin](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Read or download technical_report.pdf](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Complete Equation Reference:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Modeling Equations and Physical Rationales

CyanoTwin connects four coupled scales inside one closed mass balance. Each governing equation addresses a specific failure mode of simplified bioprocess models:

### 1. Pathway Energy, Enzyme Speed, and Volatility

Reaction speed depends on catalyst mass, substrate saturation, and how far each step sits from equilibrium. Inverting the factored modular rate law converts enzyme speed ($k_{\text{cat},j}$) and subunit mass ($\text{MW}_{j,\text{site}}$) directly into protein cost per unit flux:

$$a_j(T) = \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\text{thermo}} \cdot f_T(T)} \qquad \left[\frac{\text{g protein}}{\text{mmol}\cdot\text{h}^{-1}}\right]$$

- **Why this matters:** Swapping to a faster donor synthase (*Eucalyptus globulus* `EgIspS`, $1.70\text{ s}^{-1}$) cuts final-step protein demand by $3.8\times$ compared with slower kudzu synthase (`PmIspS`, $0.45\text{ s}^{-1}$).
- **Thermodynamic pull:** Solving the Max-Min Driving Force linear program with `eQuilibrator` free energies confirms all nine MEP-to-isoprene steps stay strongly downhill ($14.71\text{ kJ/mol}$ minimum driving force, pinched at DXP reduction `DXPRIi`) because gas stripping keeps dissolved isoprene near $10\,\mu\text{M}$.
- **Thermal survival and stripping:** Enzyme activity follows the asymmetric Rosso cardinal temperature curve $f_T(T) \in [0, 1]$ (capturing sharp denaturation near $T_{\max}$), while van 't Hoff scaling of Henry's constant $H_i(T)$ pushes isoprene above $100\text{ bar}\cdot\text{L/mol}$ past $31^\circ\text{C}$, stripping product continuously into the off-gas without broth toxicity.
- **How each term is obtained:** $\Delta_r G'^\circ_j$ comes from `eQuilibrator 3.0` (pH 7.5, $0.25\text{ M}$ ionic strength); $\text{MW}_{j,\text{site}}$ and $k_{\text{cat},j}$ combine BRENDA, SABIO-RK, quantitative proteomics, and `CatPred` predictions (with median priors $45\text{ kDa}$, $65\text{ s}^{-1}$ for unannotated background steps); $\sigma_j \in [0.55, 0.70]$ reflects measured in-cell saturation; thermal limits $(T_{\min}, T_{\text{opt}}, T_{\max})$ come from host growth literature; and Henry constants $(H_{25}, \Delta H_{\text{sol}}/R)$ come from NIST / Sander (2023) tables.

### 2. Finite Cellular Protein Budget and Strict Edit Gate

Inside each timestep, steady-state fluxes satisfy stoichiometric balance, a finite catalytic protein pool $P_{\text{met}}$, and oxygen-driven RuBisCO photorespiration:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\text{opt}})\bigl(v_j^{\text{fwd}} + v_j^{\text{rev}}\bigr) \le \bigl(P_{\text{met}} - m_{\text{OE,fixed}}\bigr)\, f_T(T)\, V(t), \qquad v_{\text{ox}} \ge \frac{C_{\text{O}_2}}{S_{c/o}\,\alpha_{\text{CCM}}\,[\text{CO}_2(\text{aq})]}\,v_{\text{carb}}$$

- **Why this matters:** Overexpressing an enzyme by fold-change $\beta > 1$ physically reserves $m_{\text{OE,fixed}} = \max(0, 0.88\sum(\beta-1)m_{\text{base}} - m_{\text{saved}})$ of protein mass and adds a peptide-turnover ATP cost ($3.5\text{ mmol ATP/g protein/h}$), even if upstream carbon supply cannot saturate it.
- **Six hard error gates:** Before solving, CyanoTwin rejects edits targeting genes absent from the host SBML, zero `ispS` expression, synthetic overexpression above $65\%$ of $P_{\text{met}}$, night starch reserve $\le 10\%$ under outdoor solar cycles, lethal operating temperatures outside $(T_{\min}, T_{\max})$, or growth collapse below $0.004\text{ h}^{-1}$.
- **How each term is obtained:** Stoichiometry $S$ and biomass carbon content $c_{\text{bio}}$ ($41.88\text{ mmol C/gDW}$ in `iJN678`) are parsed straight from the host SBML XML; $P_{\text{met}}$ ($0.38$ to $0.44\text{ g/gDW}$) and basal enzyme levels $m_{k,\text{base}}$ come from quantitative proteomics (`Jahn et al., 2018`); the $3.5\text{ mmol ATP/g protein/h}$ turnover cost derives from peptide-bond synthesis stoichiometry; and $S_{c/o} \approx 55$ and $\alpha_{\text{CCM}}$ ($150$ to $220$) come from carboxysome RuBisCO kinetics.

### 3. Diel Culture Lifecycle and Bleed-and-Feed Dynamics

Biomass growth, daytime glycogen charging, overnight respiration, culture aging, and genetic trait drift evolve over 7 to 35 day runs under Beer-Lambert light attenuation ($\tau = k_a 10^3 X_{\text{tot}} L$):

$$\frac{dX_s}{dt} = \bigl(\mu - k_d\bigr) X_s - \text{bleed}, \qquad V(t) = \bigl(1 - 0.6 e^{-t/\tau_{\text{lag}}}\bigr)\cdot\frac{1}{1 + (a/\tau_{\text{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\text{IC}_{50})^2}\cdot e^{-0.35 S_{\text{starve}}}$$

- **Why this matters:** Outdoor cyanobacteria face 10 hours of darkness every night (`14 h / 10 h` solar cycle). Knocking out night starch (`glgC`) boosts midday flux on paper, yet kills the culture overnight. Semi-continuous bleed-and-feed harvests (`35%` dilution) replenish nitrate and phosphate, keep broth optically thin, and partially rejuvenate mean culture age.
- **How each term is obtained:** Incident light $I_0(t)$ follows a half-sine solar arc (or fixed LED setpoint), optical absorption $k_a$ ($0.20$ to $0.22\text{ m}^2\text{/g}$) and $\eta_{\text{opt}} = 0.64$ come from cyanobacterial photobiology, broth carbonate fractions follow freshwater Harned-Davis $\text{p}K_{a1,2}(T)$ correlations starting from supplemented BG-11 medium, and $\mu$, $k_d$, age $a(t)$, generations $N_{\text{gen}}(t)$, and vitality $V(t)$ are integrated dynamically every `0.5 h` timestep.

### 4. Implicit Gas-Liquid Transfer, Spatial Field, and Sustained Accounting

Because interfacial gas transfer ($k_L a \sim 10\text{ to }50\text{ h}^{-1}$) moves far faster than cell division, dissolved $\text{CO}_2/\text{DIC}$, $\text{O}_2$, and volatile isoprene are solved jointly with headspace mole fractions via an unconditionally stable $2\times 2$ implicit system over $N_{\text{sub}} \ge 20$ sub-steps, closing carbon and product mass balances within $0.03\%$. Inside the bench vessel, steady 2D advection-diffusion-reaction relaxation maps local conversion, dissolved $\text{O}_2$, broth pH, and active Lit Zone fraction ($I \ge 15\,\mu\text{mol/m}^2/\text{s}$) across real vessel coordinates:

$$\mathbf{u}\cdot\nabla C_i = D_t \nabla^2 C_i + k_L a_i(z, y)\bigl(C_i^*(y) - C_i\bigr) + R_i(I, C_{\text{O}_2}, C_{\text{CO}_2}, T)$$

Sustained productivity averages recovered product across active run days plus clean-in-place downtime ($t_{\text{CIP}} = 1.5\text{ d}$), deducting seed-train footprint ($8\%$), harvest loss ($3\%$), and gas recovery efficiency ($85\%$):

$$\bar{P}_{\text{vol}} = \frac{m_{P,\text{raw}}\,\eta_{\text{rec}}(1 - f_{\text{loss}})}{t_{\text{active}} + t_{\text{CIP}}}\,(1 - f_{\text{seed}})$$

- **How each term is obtained:** Reference $k_L a_{\text{O}_2}$ comes from flat-panel ($45\text{ h}^{-1}$) and tubular ($22\text{ h}^{-1}$) bench correlations scaled by $(\text{vvm}/\text{vvm}_0)^{0.72}$, with $\text{CO}_2$ and isoprene coefficients set by penetration-theory diffusivity ratios; gas flow $F_{G,\text{in}}$ and headspace moles $N_G$ come from sparge rate, vessel volume, pressure, and the ideal gas law; spatial velocities $\mathbf{u}$ and turbulent diffusivity $D_t$ come analytically from vessel dimensions and sparge rate; and cumulative transfers ($m_{P,\text{raw}}$, $N_{\text{CO}_2,\text{tr}}$) are integrated directly from the implicit solver and paired with standard process allowances ($t_{\text{CIP}} = 1.5\text{ d}$, $f_{\text{seed}} = 8\%$, $f_{\text{loss}} = 3\%$, $\eta_{\text{rec}} = 85\%$, $330\text{ d/yr}$).

---

## Command-Line Framework

Use any of the four registered species (`synechocystis_pcc6803`, `synechococcus_pcc7942`, `synechococcus_pcc7002`, `thermosynechococcus_bp1`) or pass a local SBML `.xml` path directly.

### 1. Audit Species and Gene Feasibility

Check whether a host can turn $\text{CO}_2$ into isoprene and confirm which target genes exist in its metabolic network:

```powershell
python -m cyanotwin.cli feasibility --species synechococcus_pcc7942 --check-genes dxs,phaEC,glgC
python -m cyanotwin.cli feasibility --species data/models/iJB785.xml --check-genes dxs,phaEC
```

For *Synechococcus elongatus* PCC 7942 (`iJB785`), the audit confirms photoautotrophic growth, precursor supply, and a `14.71 kJ/mol` thermodynamic margin, while flagging `phaEC` (native bioplastic synthase) as absent from that genome so it cannot be edited by mistake.

### 2. Recommend Valid Edits and Verify in a Bench Reactor

Run the full species audit, valid-gene TOPSIS screen, balanced recommendation, and real-time bench reactor check (`10 L` panel, `2.2 cm` thickness by default) in one command:

```powershell
python -m cyanotwin.cli recommend --species synechocystis_pcc6803 --volume 10 --path-cm 2.2 --out-dir outputs/
```

Add `--open-gui` to inspect the verified growth curve and 2D/3D reactor fields in your browser immediately after the CLI completes.

### 3. Test Custom Manual Edits (Strict Error Gate)

Pass explicit edits directly via `--edits`. If an edit violates genome presence, the `65%` protein ceiling, night starch survival, or thermal bounds, the CLI raises an `InfeasibleEditError` and exits with code `1`:

```powershell
python -m cyanotwin.cli simulate --organism synechococcus_pcc7942 --edits "ispS:ORTHOLOG:EgIspS,ispS:OE:2.5,phaEC:KO"
```

---

## Interactive Web Workbench

Every plot across all three views is computed strictly from your active genetic edits and operating settings. Requesting an impossible edit clears the figures and displays a plain-English blocking diagnostic explaining which limit was violated and how to fix it.

- **Pathway Energy and Enzyme Speed:** Inspect the nine-step energy drop ($\Delta G'$) for your active edits and daytime temperature. Click any step on the chart or in the pathway explanation cards below to highlight its cellular protein share and reaction speed on the right, or switch to the temperature curve pairing thermal survival with gas-stripping volatility $H(T)$.
- **Culture Growth Curve:** Select among four cyanobacterial hosts, pick an edit preset or open **Manual gene controls**, and run the full bioprocess growth curve (`Linear X` or `Semi-Log`) showing lag, exponential growth, light limitation, and harvest or stationary phases with selectable right-axis overlays.
- **Bench Reactor Flow and Sizing:** Defaulted to a `10 L` thin flat-panel unit (`2.2 cm` thick, `0.22 vvm` sparge). Switch between 2D cross-sections and 3D coordinate grids for $\text{CO}_2$ conversion, production rate, light field, dissolved $\text{O}_2$, broth pH, energy drive, and reaction speed. Inspect the Lit Zone fraction, take 1D depth or height cuts, export coordinate CSVs, and check daily/yearly isoprene output, daily/yearly $\text{CO}_2$ captured, nutrients, flammability margin, and energy intensity across `2 L`, `10 L`, `25 L`, and `100 L` units.

---

## Live-Verified Bench Benchmarks (10 L Outdoor Panel)

Results below are live-verified directly from `cyanotwin.core` for *Synechocystis* sp. PCC 6803 over a 21-day outdoor semi-continuous run (`14 h / 10 h` solar cycle) in a **10 L thin bench panel** (`2.2 cm` thickness, `0.45 m²` lit area, `0.22 vvm` sparge with `2.5% CO2`):

| Edit Case | Genetic Setup | Active (d) | Isoprene (g/d) | CO2 Captured (g/d / kg/yr) | Peak % LEL | Gate / Audit |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| Baseline | Fast `ispS` (`1.0x`), native host | 21.0 | 0.89 | 16.1 / 5.30 | 2.42% | PASS (`0.024%` C err) |
| **Recommended** | **Fast `ispS` (`2.5x`), `dxs` (`2.5x`), `phaEC` KO** | **21.0** | **1.80** | **19.7 / 6.50** | **4.78%** | **PASS (`0.019%` C err)** |
| Over-Pushed | Slow `ispS` (`22x`), `rbcLS` (`14x`) (`78.4%` load) | -- | Blocked | -- | -- | Rejected (`PROTEOME_OVERLOAD`) |
| No Reserve | `glgC` knockout (`0%` night starch, solar) | -- | Blocked | -- | -- | Rejected (`NIGHT_STARVATION`) |

Key engineering takeaways from the verified runs:
- **Peak vs. sustained gap:** Midday peak volumetric output overstates sustained multi-cycle output by **$3.36\times$** once nights, self-shading, aging, CIP turnaround, and recovery losses are counted.
- **Single-pass sparging trade-off:** Operating at `0.22 vvm` captures `14.3%` of fed $\text{CO}_2$ in a single pass (`19.7 g/d`, `6.50 kg/yr` at `10 L`; `196.9 g/d`, `64.99 kg/yr` at `100 L`) while deliberately keeping dissolved $\text{O}_2$ low and headspace vapor safely under `5%` of LEL.

---

## Repository Structure

```text
CyanoTwin/
├── .github/workflows/pages.yml      # Builds technical_report.pdf and deploys GitHub Pages
├── cyanotwin/
│   ├── cli.py                       # CLI commands (recommend, feasibility, simulate, sanity, screen, export-web)
│   ├── config/                      # Host species, products, reactors, and campaign presets
│   ├── core/                        # SBML adapter, properties, ecFBA, screening, diel PBR, audit, scale-up, recommender
│   └── viz/                         # Matplotlib plotting helpers
├── data/
│   ├── models/                      # Local SBML models (iJN678.xml, iJB785.xml)
│   └── kinetics/                    # CatPred-compatible enzyme turnover data
├── docs/
│   ├── technical_report.tex         # LaTeX source for technical_report.pdf
│   └── MATHEMATICAL_FORMULATION.md  # Full governing equations and parameter notes
├── gui/
│   ├── server.py                    # Local Python server with live COBRApy API
│   └── static/                      # Adaptive 3-stage web workbench (index.html + pbr_engine.js)
├── tests/
│   └── test_cyanotwin.py            # 10 automated stoichiometry, error-gate, dynamic, and API tests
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

The app opens at `http://127.0.0.1:8080`. On GitHub Pages, the same three-stage interface runs the matching browser-native simulation and spatial solver with zero backend installation.

---

## Technical Report and License

Complete derivations, physical rationales, edit-feasibility rules, and live-verified bench sizing tables are compiled into **[Technical Report (PDF)](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)** from [docs/technical_report.tex](docs/technical_report.tex). Released under the [MIT License](LICENSE).
