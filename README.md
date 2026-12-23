# Photobioreactor Workbench (`CyanoTwin`)

CyanoTwin is a Python CLI framework and interactive web workbench for evaluating photosynthetic isoprene (C₅H₈) production from CO₂ across cyanobacterial species. Point it at a built-in host or any genome-scale SBML (`.xml`) model. It checks whether the organism can make isoprene, verifies which target genes actually exist in that genome, recommends balanced genetic edits under a finite cellular protein ceiling, and tests the culture inside a practical benchtop photobioreactor:

$$
5\,\mathrm{CO_2} + 4\,\mathrm{H_2O} \xrightarrow{\text{light}} \mathrm{C_5H_8(g)} + 7\,\mathrm{O_2}
$$

Many flux models suggest deleting genes a host does not encode, ignore the heavy protein cost of overexpressing slow enzymes, or scale a midday lab snapshot straight to a commercial plant. CyanoTwin blocks impossible edits before solving. Every chart and bench spec comes strictly from valid active edits, tested over full multi-week day/night runs inside thin-path bench vessels (`2 L` to `100 L`, `2.2 cm` default thickness) where light penetrates across the bulk broth instead of dying in a narrow front wall layer.

### Quick Links

- **Live Web Workbench:** [jprakhar105.github.io/CyanoTwin](https://jprakhar105.github.io/CyanoTwin/)
- **Technical Report (PDF):** [Read or download technical_report.pdf](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)
- **Complete Equation Reference:** [`docs/MATHEMATICAL_FORMULATION.md`](docs/MATHEMATICAL_FORMULATION.md)

---

## Modeling Equations and Physical Rationales

CyanoTwin connects four coupled scales inside one closed mass balance. Each governing equation addresses a specific failure mode of simplified bioprocess models.

### 1. Pathway Energy, Enzyme Speed, and Volatility

Reaction speed depends on catalyst mass, substrate saturation, and how far each step sits from equilibrium. Inverting the factored modular rate law converts enzyme turnover (`k_cat,j`) and active-site molecular weight (`MW_site,j`) directly into protein cost per unit flux:

$$
a_j(T) = \frac{\mathrm{MW}_{j,\mathrm{site}}}{k_{\mathrm{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\mathrm{thermo}} \cdot f_T(T)} \qquad \left[\frac{\mathrm{g\ protein}}{\mathrm{mmol}\cdot\mathrm{h}^{-1}}\right]
$$

- **Parameter grounding:** Active-site masses (`MW_site,j`) come from UniProt subunit weights divided by catalytic sites per complex, turnover speeds (`k_cat,j`) combine curated cyanobacterial assays (`BRENDA`, `SABIO-RK`) with sequence-based `CatPred` predictions (defaulting to median priors of `45 kDa` and `65 s⁻¹` for background reactions), and in-cell saturations (`σ_j` between `0.55` and `0.75`) reflect measured cyanobacterial metabolite-to-`K_m` ratios. Swapping to a faster donor synthase (*Eucalyptus globulus* `EgIspS`, `1.70 s⁻¹`) cuts final-step protein demand by `3.8×` compared with slower kudzu synthase (`PmIspS`, `0.45 s⁻¹`).
- **Thermodynamic pull:** Standard reaction free energies from `eQuilibrator` Component Contribution (`pH 7.5`, ionic strength `0.25 M`, `pMg 3.0`) feed the Max-Min Driving Force linear program over physiological concentrations (`1 μM` to `10 mM`) and cyanobacterial cofactor pools. Because gas stripping keeps dissolved isoprene near `10 μM`, all nine MEP-to-isoprene steps remain downhill (`14.71 kJ/mol` margin, pinched at DXP reduction `DXPRIi`), giving `η_thermo > 0.997`.
- **Thermal survival and stripping:** Enzyme activity `f_T(T)` in `[0, 1]` follows the Rosso cardinal temperature curve anchored to species growth limits (`T_min`, `T_opt`, `T_max`), while van 't Hoff scaling of NIST/Sander Henry constants `H_i(T)` pushes isoprene past `100 bar·L/mol` above `31 °C`, stripping product continuously into the off-gas without broth toxicity.

### 2. Finite Cellular Protein Budget and Strict Edit Gate

Inside each timestep, steady-state fluxes satisfy stoichiometric balance, a finite catalytic protein pool (`P_met`), and oxygen-driven RuBisCO photorespiration:

$$
S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\mathrm{opt}})\bigl(v_j^{\mathrm{fwd}} + v_j^{\mathrm{rev}}\bigr) \le \bigl(P_{\mathrm{met}} - m_{\mathrm{OE,fixed}}\bigr)\, f_T(T)\, V(t)
$$

$$
v_{\mathrm{ox}} \ge \frac{C_{\mathrm{O_2}}}{S_{c/o}\,\alpha_{\mathrm{CCM}}\,[\mathrm{CO_2(aq)}]}\,v_{\mathrm{carb}}
$$

- **Protein and oxygen coupling:** The stoichiometric matrix `S` is parsed directly from the host SBML model, catalytic protein capacity `P_met` (`0.38` to `0.44 g/gDW`) and basal enzyme levels `m_base,k` come from quantitative cyanobacterial proteomics (`Jahn et al. 2018`), and dissolved gases (`C_O2`, `[CO₂(aq)]`) arrive live from the gas-transfer solver paired with literature Form IB RuBisCO specificity (`S_c/o ≈ 55`) and carboxysome enrichment (`α_CCM = 150` to `220`). Overexpressing an enzyme by fold-change `β > 1` physically reserves `m_OE,fixed = max(0, 0.88 Σ(β − 1) m_base,k − m_saved)` of protein mass and adds a peptide-turnover ATP cost (`3.5 mmol ATP/g protein/h`), even if upstream carbon cannot saturate it.
- **Six hard error gates:** Before solving, CyanoTwin rejects edits targeting genes absent from the host SBML, zero `ispS` expression, synthetic overexpression above `65%` of `P_met`, night starch reserve `≤ 10%` under outdoor solar cycles, lethal operating temperatures outside `(T_min, T_max)`, or growth collapse below `0.004 h⁻¹`.

### 3. Diel Culture Lifecycle and Bleed-and-Feed Dynamics

Biomass growth, daytime glycogen charging, overnight respiration, culture aging, and genetic trait drift evolve over 7 to 35 day runs under Beer-Lambert light attenuation (`τ = k_a · 10³ · X_tot · L`, using species optical cross-section `k_a = 0.20` to `0.22 m²/g` and optical efficiency `η_opt = 0.64`):

$$
\frac{dX_s}{dt} = (\mu - k_d) X_s - \mathrm{bleed}, \qquad V(t) = \bigl(1 - 0.6 e^{-t/\tau_{\mathrm{lag}}}\bigr)\cdot\frac{1}{1 + (a/\tau_{\mathrm{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\mathrm{IC}_{50})^2}\cdot e^{-0.35 S_{\mathrm{starve}}}
$$

- **Day/night survival and aging:** Growth rate `μ` solves at each `0.5 h` step from ecFBA constrained by half-sine solar irradiance (`14 h / 10 h`), Haldane photoinhibition, Harned-Davis/Millero carbonate speciation, and Monod nutrient uptake caps, while mortality `k_d` sums basal decay, Hill senescence (`n_s = 3.0`), and starvation mortality when dark starch runs empty. Knocking out night starch (`glgC`) boosts midday flux on paper, yet kills the culture overnight. Semi-continuous bleed-and-feed harvests (`35%` dilution) replenish nitrate and phosphate, keep broth optically thin, and partially rejuvenate mean culture age `a(t)`.

### 4. Implicit Gas-Liquid Transfer, Spatial Field, and Sustained Accounting

Because interfacial gas transfer (`k_L a_O2` scaled with sparge rate via a `0.72` aeration exponent, with `k_L a_CO2` and `k_L a_P` from penetration-theory diffusivity ratios) moves far faster than cell division, dissolved CO₂/DIC, O₂, and volatile isoprene are solved jointly with headspace mole fractions via an unconditionally stable `2 × 2` implicit system over `N_sub ≥ 20` sub-steps using ideal-gas molar flow and headspace holdup, closing carbon and product balances within `0.03%`. Inside the bench vessel, steady 2D advection-diffusion-reaction relaxation pairs analytical bubble-plume recirculation `u`, sparge-scaled eddy diffusivity `D_t`, axial bubble gas depletion `C*(y)`, and local reaction rates `R_i` to map conversion, dissolved O₂, broth pH, and active Lit Zone fraction (`I ≥ 15 μmol/m²/s`) across real coordinates:

$$
\mathbf{u}\cdot\nabla C_i = D_t \nabla^2 C_i + k_L a_i(z, y)\bigl(C_i^*(y) - C_i\bigr) + R_i(I, C_{\mathrm{O_2}}, C_{\mathrm{CO_2}}, T)
$$

Sustained productivity converts cumulative recovered product (`m_P,raw` from the dynamic run) across active days plus clean-in-place downtime (`t_CIP = 1.5 d`), deducting seed-train footprint (`f_seed = 8%`), harvest loss (`f_loss = 3%`), and off-gas condensation/polishing recovery (`η_rec = 85%`):

$$
\bar{P}_{\mathrm{vol}} = \frac{m_{P,\mathrm{raw}}\,\eta_{\mathrm{rec}}(1 - f_{\mathrm{loss}})}{t_{\mathrm{active}} + t_{\mathrm{CIP}}}\,(1 - f_{\mathrm{seed}})
$$

---

## Command-Line Framework

Use any of the four registered species (`synechocystis_pcc6803`, `synechococcus_pcc7942`, `synechococcus_pcc7002`, `thermosynechococcus_bp1`) or pass a local SBML `.xml` path directly.

### 1. Audit Species and Gene Feasibility

Check whether a host can turn CO₂ into isoprene and confirm which target genes exist in its metabolic network:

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

- **Pathway Energy and Enzyme Speed:** Inspect the nine-step energy drop (`ΔG'`) for your active edits and daytime temperature. Click any step on the chart or in the pathway explanation cards below to highlight its cellular protein share and reaction speed on the right, or switch to the temperature curve pairing thermal survival with gas-stripping volatility `H(T)`.
- **Culture Growth Curve:** Select among four cyanobacterial hosts, pick an edit preset or open **Manual gene controls**, and run the full bioprocess growth curve (`Linear X` or `Semi-Log`) showing lag, exponential growth, light limitation, and harvest or stationary phases with selectable right-axis overlays.
- **Bench Reactor Flow and Sizing:** Defaulted to a `10 L` thin flat-panel unit (`2.2 cm` thick, `0.22 vvm` sparge). Switch between 2D cross-sections and 3D coordinate grids for CO₂ conversion, production rate, light field, dissolved O₂, broth pH, energy drive, and reaction speed. Inspect the Lit Zone fraction, take 1D depth or height cuts, export coordinate CSVs, and check daily/yearly isoprene output, daily/yearly CO₂ captured, nutrients, flammability margin, and energy intensity across `2 L`, `10 L`, `25 L`, and `100 L` units.

---

## Live-Verified Bench Benchmarks (10 L Outdoor Panel)

Results below are live-verified directly from `cyanotwin.core` for *Synechocystis* sp. PCC 6803 over a 21-day outdoor semi-continuous run (`14 h / 10 h` solar cycle) in a **10 L thin bench panel** (`2.2 cm` thickness, `0.45 m²` lit area, `0.22 vvm` sparge with `2.5% CO₂`):

| Edit Case | Genetic Setup | Active (d) | Isoprene (g/d) | CO₂ Captured (g/d / kg/yr) | Peak % LEL | Gate / Audit |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| Baseline | Fast `ispS` (`1.0x`), native host | 21.0 | 0.89 | 16.1 / 5.30 | 2.42% | PASS (`0.024%` C err) |
| **Recommended** | **Fast `ispS` (`2.5x`), `dxs` (`2.5x`), `phaEC` KO** | **21.0** | **1.80** | **19.7 / 6.50** | **4.78%** | **PASS (`0.019%` C err)** |
| Over-Pushed | Slow `ispS` (`22x`), `rbcLS` (`14x`) (`78.4%` load) | -- | Blocked | -- | -- | Rejected (`PROTEOME_OVERLOAD`) |
| No Reserve | `glgC` knockout (`0%` night starch, solar) | -- | Blocked | -- | -- | Rejected (`NIGHT_STARVATION`) |

Key engineering takeaways from the verified runs:
- **Peak vs. sustained gap:** Midday peak volumetric output overstates sustained multi-cycle output by **3.36×** once nights, self-shading, aging, CIP turnaround, and recovery losses are counted.
- **Single-pass sparging trade-off:** Operating at `0.22 vvm` captures `14.3%` of fed CO₂ in a single pass (`19.7 g/d`, `6.50 kg/yr` at `10 L`; `196.9 g/d`, `64.99 kg/yr` at `100 L`) while deliberately keeping dissolved O₂ low and headspace vapor safely under `5%` of LEL.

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

Complete derivations, parameter origins, physical rationales, edit-feasibility rules, and live-verified bench sizing tables are compiled into **[Technical Report (PDF)](https://jprakhar105.github.io/CyanoTwin/technical_report.pdf)** from [docs/technical_report.tex](docs/technical_report.tex). Released under the [MIT License](LICENSE).
