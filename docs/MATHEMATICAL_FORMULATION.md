# Mathematical Formulation and Physical Rationales

This reference gathers every governing equation implemented across `cyanotwin/core/` and mirrored in `gui/static/pbr_engine.js`. Full context, host parameter tables, and live-verified bench sizing benchmarks are compiled in [`docs/technical_report.tex`](technical_report.tex) (published as `technical_report.pdf`).

---

## 1. Pathway Energy, Enzyme Speed, and Volatility

### Factored Modular Rate Law and Protein Mass Cost

Reaction rate combines enzyme abundance, substrate saturation $\sigma_j \in (0, 1]$, and thermodynamic drive $\eta_j^{\text{thermo}} \in [0, 1]$:

$$v_j = k_{\text{cat},j}^{+}\,[E_j] \cdot \sigma_j \cdot \left(1 - \exp\!\left(\frac{\Delta_r G'_j}{RT}\right)\right)$$

Because $1\text{ kDa} = 1.0\text{ g/mmol}$, inverting this rate law gives the active-site protein mass required per unit reaction flux:

$$a_j(T) = \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\text{thermo}} \cdot f_T(T)} \qquad \left[\frac{\text{g protein}}{\text{mmol}\cdot\text{h}^{-1}}\right]$$

**Rationale:** Expressing enzyme cost linearly in $|v_j|$ lets a genome-scale linear program penalize slow catalysts directly, showing why a faster donor synthase (`EgIspS`, $1.70\text{ s}^{-1}$) cuts protein demand $3.8\times$ versus `PmIspS` ($0.45\text{ s}^{-1}$).

**How each term is obtained:** $\Delta_r G'^\circ_j$ comes from `eQuilibrator 3.0` Component Contribution (pH 7.5, $I = 0.25\text{ M}$, $\text{pMg } 3.0$); $\text{MW}_{j,\text{site}}$ and $k_{\text{cat},j}$ combine BRENDA, SABIO-RK, quantitative proteomics (`Jahn et al., 2018`), and `CatPred` predictions (with median priors $45\text{ kDa}$ and $65\text{ s}^{-1}$ for unannotated background reactions); $\sigma_j \in [0.55, 0.70]$ reflects typical in-cell substrate saturation; $(T_{\min}, T_{\text{opt}}, T_{\max})$ come from species thermal literature; and Henry constants $(H_{25}, \Delta H_{\text{sol}}/R)$ come from NIST / Sander (2023) tables.

### Max-Min Driving Force (MDF) Linear Program

Standard transformed free energies $\Delta_r G'^\circ_j$ (via `eQuilibrator` at $\text{pH } 7.5$, $I = 0.25\text{ M}$, $\text{pMg } 3.0$) are tested across realistic metabolite bounds $c_i \in [1\,\mu\text{M}, 10\text{ mM}]$ with physiological cyanobacterial cofactor anchors:

$$\max_{B,\,\mathbf{x}} \; B \quad \text{subject to} \quad -\!\left(\Delta_r G'^\circ_j + RT \sum_i S_{ij} x_i\right) \ge B \;\;\forall j, \qquad \ln c_{\min} \le x_i \le \ln c_{\max}$$

Continuous gas stripping keeps dissolved isoprene near $10\,\mu\text{M}$, pulling the nine-step MEP-to-isoprene pathway downhill with $B = 14.71\text{ kJ/mol}$ (bottleneck: `DXPRIi`).

### Rosso Thermal Curve and Van 't Hoff Volatility

Thermal survival uses the Cardinal Temperature Model with Inflection (Rosso et al., 1993), anchored at $f_T(T_{\min}) = f_T(T_{\max}) = 0$ and $f_T(T_{\text{opt}}) = 1$:

$$f_T(T) = \frac{(T - T_{\max})(T - T_{\min})^2}{(T_{\text{opt}} - T_{\min})\bigl[(T_{\text{opt}} - T_{\min})(T - T_{\text{opt}}) - (T_{\text{opt}} - T_{\max})(T_{\text{opt}} + T_{\min} - 2T)\bigr]}$$

Volatile gas-liquid partitioning obeys Henry's law $p_i = H_i(T) C_{i,L}$:

$$H_i(T) = H_{i,25}\exp\!\left[-\frac{\Delta H_{\text{sol},i}}{R}\left(\frac{1}{T} - \frac{1}{298.15}\right)\right]$$

For isoprene ($T_{\text{bp}} = 34.07^\circ\text{C}$, $H_{25} = 76.9\text{ bar}\cdot\text{L/mol}$, $\Delta H_{\text{sol}}/R = 4000\text{ K}$), $H$ exceeds $100\text{ bar}\cdot\text{L/mol}$ above $31^\circ\text{C}$, stripping product continuously into the off-gas without broth toxicity.

---

## 2. Protein-Constrained ecFBA, Screening, and Edit Validation

At every timestep, reversible fluxes split as $v_j = v_j^{\text{fwd}} - v_j^{\text{rev}}$ inside a sMOMENT-style enzyme-constrained linear program:

$$\max_{\mathbf{v}} \; (1 - w)\, c_{\text{bio}}\, v_{\text{bio}} + 1.15\, w\, n_C\, v_{\text{prod}} \quad (\text{light phase};\; \max v_{\text{glyc}} \text{ in darkness})$$

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\text{opt}})\bigl(v_j^{\text{fwd}} + v_j^{\text{rev}}\bigr) \le \bigl(P_{\text{met}} - m_{\text{OE,fixed}}\bigr)\, f_T(T)\, V(t)$$

$$v_{\text{ox}} \ge \frac{C_{\text{O}_2}}{S_{c/o}\,\alpha_{\text{CCM}}\,[\text{CO}_2(\text{aq})]}\,v_{\text{carb}}, \qquad v_{\text{bio}} \le \mu_{\max,\text{lit}}, \qquad v_{\text{ATPM}} \ge v_{\text{ATPM}}^{\text{req}}$$

Mandatory overexpression overhead and protein-turnover ATP surcharge are charged explicitly:

$$m_{\text{OE,fixed}} = \max\!\left(0,\; 0.88\sum_k (\beta_k - 1) m_{k,\text{base}} - m_{\text{saved}}\right), \qquad \Delta v_{\text{ATPM}} = 3.5\sum_k (\beta_k - 1) m_{k,\text{base}}$$

**Strict six-rule error gate:** Before solving, edits are rejected if a target gene is absent from the host SBML, `ispS` is set to $0\times$, $m_{\text{OE,fixed}}/P_{\text{met}} \ge 0.65$, night starch reserve is $\le 10\%$ in outdoor solar mode, $T_{\text{day}} \notin (T_{\min}, T_{\max})$, or $\mu_{\max} < 0.004\text{ h}^{-1}$.

**Multi-objective TOPSIS ranking:** During CLI strain recommendation, feasible candidates are vector-normalized ($r_{ik} = x_{ik}/\sqrt{\sum_m x_{mk}^2}$), weighted across $(q_P, \mu, Y_C, M_P, S_g) = (0.30, 0.20, 0.15, 0.15, 0.20)$, and ranked by Euclidean closeness $C_i = \|\mathbf{u}_i - \mathbf{u}^-\|_2 / (\|\mathbf{u}_i - \mathbf{u}^+\|_2 + \|\mathbf{u}_i - \mathbf{u}^-\|_2)$ with a $0.25\times$ penalty on diel-inviable strains.

**How each term is obtained:** Stoichiometry $S$ and biomass carbon $c_{\text{bio}}$ ($41.88\text{ mmol C/gDW}$ in `iJN678`) are parsed directly from the host SBML XML; $P_{\text{met}}$ ($0.38$ to $0.44\text{ g/gDW}$) and basal abundances $m_{k,\text{base}}$ come from quantitative proteomics; the $3.5\text{ mmol ATP/g protein/h}$ turnover cost derives from peptide-bond synthesis stoichiometry; $\mu_{\max,\text{lit}}$, $S_{c/o} \approx 55$, and $\alpha_{\text{CCM}}$ ($150$ to $220$) come from chemostat and carboxysome literature; and $\beta_k, w$ are user or screening inputs.

---

## 3. Radiative Transfer, Carbonate Speciation, and Culture Lifecycle

Structural biomass $X_s$ and intracellular glycogen $G$ evolve over multi-week runs ($\Delta t = 0.5\text{ h}$) with total optically absorbing biomass $X_{\text{tot}} = X_s + G$:

$$\frac{dX_s}{dt} = (\mu - k_d) X_s - \text{bleed}, \qquad \frac{dG}{dt} = q_g M_g \cdot 10^{-3}\, X_s - k_d G - \text{bleed}$$

Beer-Lambert light decay across vessel thickness $L$ with optical efficiency $\eta_{\text{opt}} = 0.64$ and Haldane photoinhibition gives usable specific photon flux:

$$\tau(t) = k_a \bigl(10^3 X_{\text{tot}}(t)\bigr) L, \qquad q_{\text{photon}}^{\text{abs}}(t) = \frac{3.6 \times 10^{-3}\, I_0(t)(1 - e^{-\tau})\,\eta_{\text{opt}}}{X_s(t)\,L}, \qquad f_{\text{PI}} = \frac{1}{1 + \beta_{\text{PI}}\bigl[\max(0, I_{\text{avg}}/I_{\text{opt}} - 1)\bigr]^2}$$

Dissolved inorganic carbon splits across $\text{CO}_2(\text{aq})$, $\text{HCO}_3^-$, and $\text{CO}_3^{2-}$ via freshwater $\text{p}K_{a1}(T)$ and $\text{p}K_{a2}(T)$ equilibria, constraining carbon, nitrate, and phosphate uptake through Monod bounds. Genetic stability and physiological vitality track multi-week drift, aging, toxicity, and dark starvation:

$$f_{\text{gen}}(t) = \exp\!\bigl(-k_{\text{rev}}\, N_{\text{gen}}(t)\,(1 + 6\phi_{\text{OE}})\bigr)$$

$$V(t) = \bigl(1 - 0.6 e^{-t/\tau_{\text{lag}}}\bigr)\cdot\frac{1}{1 + (a/\tau_{\text{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\text{IC}_{50})^2}\cdot e^{-0.35 S_{\text{starve}}}$$

**How each term is obtained:** $I_0(t)$ follows the half-sine solar profile (`14 h` photoperiod) or constant LED setpoint; $k_a$ ($0.20$ to $0.22\text{ m}^2\text{/g}$), $I_{\text{opt}}$, $\beta_{\text{PI}}$, and $\eta_{\text{opt}} = 0.64$ come from cyanobacterial photobiology; $\text{p}K_{a1,2}(T)$ follow freshwater Harned-Davis / Millero empirical correlations; initial medium concentrations follow supplemented BG-11 ($17.6\text{ mM}$ $\text{NO}_3^-$, $1.0\text{ mM}$ $\text{PO}_4^{3-}$); and $X_s$, $G$, $a(t)$, $N_{\text{gen}}(t)$, $S_{\text{starve}}(t)$, and $V(t)$ are integrated forward every `0.5 h`.

---

## 4. Implicit Gas-Liquid Transfer, Spatial Field, and Sustained Accounting

Dissolved $\text{CO}_2/\text{DIC}$, $\text{O}_2$, and volatile product are coupled with headspace gas mole fractions over $N_{\text{sub}} = \max(20, \lceil \Delta t / 0.05 \rceil)$ implicit sub-steps so interfacial flux leaving the liquid identically equals flux entering the gas (closing carbon balances within $0.03\%$):

$$\begin{bmatrix} 1 + k_L a_i\,\gamma_i\,\Delta t_{\text{sub}} & -k_L a_i\,\Delta t_{\text{sub}}\,K_{H,i} \\ -\beta_i\,\gamma_i & 1 + \alpha_G + \beta_i\,K_{H,i} \end{bmatrix} \begin{bmatrix} C_{i,L}^{n+1} \\ y_i^{n+1} \end{bmatrix} = \begin{bmatrix} C_{i,L}^n + s_i\, q_i X_s \Delta t_{\text{sub}} \\ y_i^n + \alpha_G y_{i,\text{in}} \end{bmatrix}$$

Headspace vapor safety enforces $y_{\text{prod}}\% \le 0.25\,\text{LEL}_{\text{eff}}$, where $\text{LEL}_{\text{eff}} = \text{LEL}_{\text{air}}\cdot\min(1, 0.21/\max(y_{\text{O}_2}, 0.21))$.

Across the bench vessel (`2 L` to `100 L`, `2.2 cm` default path), 40 upwind Gauss-Seidel sweeps solve steady 2D advection-diffusion-reaction transport with axial gas depletion and diffuse rear-wall scatter:

$$\mathbf{u}\cdot\nabla C_i = D_t \nabla^2 C_i + k_L a_i(z, y)\bigl(C_i^*(y) - C_i\bigr) + R_i(I, C_{\text{O}_2}, C_{\text{CO}_2}, T)$$

True sustained output and daily/annual $\text{CO}_2$ capture average across active days plus clean-in-place turnaround ($t_{\text{CIP}} = 1.5\text{ d}$) over $D_{\text{op}} = 330$ operating days/year:

$$\bar{P}_{\text{vol}} = \frac{m_{P,\text{raw}}\,\eta_{\text{rec}}(1 - f_{\text{loss}})}{t_{\text{active}} + t_{\text{CIP}}}\,(1 - f_{\text{seed}}), \qquad \dot{m}_{\text{CO}_2,\text{day}} = \frac{N_{\text{CO}_2,\text{tr}}\, M_{\text{CO}_2}\cdot 10^{-3}\, V_L}{t_{\text{active}} + t_{\text{CIP}}}, \qquad M_{\text{CO}_2,\text{yr}} = \frac{\dot{m}_{\text{CO}_2,\text{day}}\, D_{\text{op}}}{1000}$$

**How each term is obtained:** Reference $k_L a_{\text{O}_2}$ comes from bench panel ($45\text{ h}^{-1}$) and tubular ($22\text{ h}^{-1}$) correlations scaled by $(\text{vvm}/\text{vvm}_0)^{0.72}$, with $\text{CO}_2$ ($0.90\times$) and isoprene ($\sqrt{D_P/D_{\text{O}_2}}$) from penetration theory; $F_{G,\text{in}}$ and $N_G$ follow from sparge rate, working volume, pressure, and the ideal gas law; $\text{LEL}_{\text{air}} = 1.5\text{ vol}\%$ comes from standard combustion handbooks; spatial velocity $\mathbf{u}$ and turbulent diffusivity $D_t$ come analytically from vessel dimensions and sparge rate; cumulative transfers ($m_{P,\text{raw}}, N_{\text{CO}_2,\text{tr}}$) come directly from the implicit solver; and downtime/recovery parameters ($t_{\text{CIP}} = 1.5\text{ d}$, $f_{\text{seed}} = 8\%$, $f_{\text{loss}} = 3\%$, $\eta_{\text{rec}} = 85\%$, $D_{\text{op}} = 330\text{ d/yr}$) are standard bioprocess allowances.
