# Mathematical Formulation and Physical Rationales

This reference gathers every governing equation implemented across `cyanotwin/core/` and mirrored in `gui/static/pbr_engine.js`. Full context, host parameter tables, and live-verified bench sizing benchmarks are compiled in [`docs/technical_report.tex`](technical_report.tex) (published as `technical_report.pdf`).

---

## 1. Pathway Energy, Enzyme Speed, and Volatility

### Factored Modular Rate Law and Protein Mass Cost

Reaction rate combines enzyme abundance $[E_j]$, effective in-cell substrate saturation $\sigma_j \in (0, 1]$, and thermodynamic drive $\eta_j^{\text{thermo}} \in [0, 1]$:

$$v_j = k_{\text{cat},j}^{+}\,[E_j] \cdot \sigma_j \cdot \left(1 - \exp\!\left(\frac{\Delta_r G'_j}{RT}\right)\right)$$

Because $1\text{ kDa} = 1.0\text{ g/mmol}$, inverting this rate law gives the active-site protein mass required per unit reaction flux:

$$a_j(T) = \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\text{thermo}} \cdot f_T(T)} \qquad \left[\frac{\text{g protein}}{\text{mmol}\cdot\text{h}^{-1}}\right]$$

Active-site masses $\text{MW}_{j,\text{site}}$ come from UniProt subunit weights divided by catalytic sites per oligomer (`68.8 kDa/site` for $\text{L}_8\text{S}_8$ RuBisCO), while turnover rates $k_{\text{cat},j}$ combine curated cyanobacterial assays (`BRENDA`, `SABIO-RK`) with sequence-based `CatPred` predictions (defaulting to conservative `45 kDa` and `65 s^-1` median priors for uncurated background steps). Saturations $\sigma_j \in [0.55, 0.75]$ reflect measured cyanobacterial metabolite-to-$K_m$ ratios, and $\eta_j^{\text{thermo}}$ comes from the MDF solution below (`0.85` for background reactions). Expressing enzyme cost linearly in $|v_j|$ lets a genome-scale linear program penalize slow catalysts directly, showing why a faster donor synthase (`EgIspS`, $1.70\text{ s}^{-1}$) cuts protein demand $3.8\times$ versus `PmIspS` ($0.45\text{ s}^{-1}$).

### Max-Min Driving Force (MDF) Linear Program

Standard transformed free energies $\Delta_r G'^\circ_j$ are evaluated via `eQuilibrator` Component Contribution at $\text{pH } 7.5$, $I = 0.25\text{ M}$, and $\text{pMg } 3.0$, then tested across realistic metabolite bounds $c_i \in [1\,\mu\text{M}, 10\text{ mM}]$ using the nine-step stoichiometric matrix $S_{ij}$, gas constant $R = 8.3145\times 10^{-3}\text{ kJ/mol/K}$, and Kelvin temperature $T$:

$$\max_{B,\,\mathbf{x}} \; B \quad \text{subject to} \quad -\!\left(\Delta_r G'^\circ_j + RT \sum_i S_{ij} x_i\right) \ge B \;\;\forall j, \qquad \ln c_{\min} \le x_i \le \ln c_{\max}$$

Core cofactors (`ATP/ADP`, `NADPH/NADP+`, ferredoxin, `PPi`) are pinned to measured cyanobacterial pool concentrations, while continuous gas stripping holds dissolved isoprene near $10\,\mu\text{M}$. That product removal pulls the nine-step MEP-to-isoprene chain downhill with $B = 14.71\text{ kJ/mol}$ (bottleneck: `DXPRIi`).

### Rosso Thermal Curve and Van 't Hoff Volatility

Thermal survival uses the Cardinal Temperature Model with Inflection (Rosso et al., 1993), parameterized solely by species thermal growth assays ($T_{\min}, T_{\text{opt}}, T_{\max}$) so $f_T(T_{\min}) = f_T(T_{\max}) = 0$ and $f_T(T_{\text{opt}}) = 1$:

$$f_T(T) = \frac{(T - T_{\max})(T - T_{\min})^2}{(T_{\text{opt}} - T_{\min})\bigl[(T_{\text{opt}} - T_{\min})(T - T_{\text{opt}}) - (T_{\text{opt}} - T_{\max})(T_{\text{opt}} + T_{\min} - 2T)\bigr]}$$

Volatile gas-liquid partitioning obeys Henry's law $p_i = H_i(T) C_{i,L}$ using NIST and Sander (2023) reference constants $H_{i,25}$ and enthalpy slopes $\Delta H_{\text{sol},i}/R$:

$$H_i(T) = H_{i,25}\exp\!\left[-\frac{\Delta H_{\text{sol},i}}{R}\left(\frac{1}{T} - \frac{1}{298.15}\right)\right]$$

For isoprene ($T_{\text{bp}} = 34.07^\circ\text{C}$, $H_{25} = 76.9\text{ bar}\cdot\text{L/mol}$, $\Delta H_{\text{sol}}/R = 4000\text{ K}$), $H$ exceeds $100\text{ bar}\cdot\text{L/mol}$ above $31^\circ\text{C}$, stripping product continuously into the off-gas without broth toxicity.

---

## 2. Protein-Constrained ecFBA, Screening, and Edit Validation

At every timestep, reversible fluxes split as $v_j = v_j^{\text{fwd}} - v_j^{\text{rev}}$ inside a sMOMENT-style enzyme-constrained linear program built directly on the host SBML matrix $S$:

$$\max_{\mathbf{v}} \; (1 - w)\, c_{\text{bio}}\, v_{\text{bio}} + 1.15\, w\, n_C\, v_{\text{prod}} \quad (\text{light phase};\; \max v_{\text{glyc}} \text{ in darkness})$$

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\text{opt}})\bigl(v_j^{\text{fwd}} + v_j^{\text{rev}}\bigr) \le \bigl(P_{\text{met}} - m_{\text{OE,fixed}}\bigr)\, f_T(T)\, V(t)$$

$$v_{\text{ox}} \ge \frac{C_{\text{O}_2}}{S_{c/o}\,\alpha_{\text{CCM}}\,[\text{CO}_2(\text{aq})]}\,v_{\text{carb}}, \qquad v_{\text{bio}} \le \mu_{\max,\text{lit}}, \qquad v_{\text{ATPM}} \ge v_{\text{ATPM}}^{\text{req}}$$

Biomass carbon stoichiometry $c_{\text{bio}}$ (`41.88 mmol C/gDW` in `iJN678`) is read directly from the SBML biomass equation, $n_C = 5$ is the product carbon count, and $w \in [0, 1]$ sets carbon partitioning. Catalytic protein capacity $P_{\text{met}}$ ($0.38$ to $0.44\text{ g/gDW}$) and wild-type basal enzyme levels $m_{k,\text{base}}$ come from quantitative cyanobacterial proteomics (`Jahn et al. 2018`), while dissolved gases ($C_{\text{O}_2}$, $[\text{CO}_2(\text{aq})]$) arrive live from the gas-transfer solver paired with Form IB RuBisCO specificity ($S_{c/o} \approx 55$), carboxysome enrichment ($\alpha_{\text{CCM}} = 150\text{ to }220$), and species literature growth limits $\mu_{\max,\text{lit}}$. Mandatory overexpression overhead and peptide-turnover ATP surcharge ($3.5\text{ mmol ATP/g protein/h}$, from amino-acid polymerization cost times protein turnover) are charged explicitly:

$$m_{\text{OE,fixed}} = \max\!\left(0,\; 0.88\sum_k (\beta_k - 1) m_{k,\text{base}} - m_{\text{saved}}\right), \qquad \Delta v_{\text{ATPM}} = 3.5\sum_k (\beta_k - 1) m_{k,\text{base}}$$

Deleting native overflow sinks (`phaEC`, `ldh`) recovers $m_{\text{saved}} = 0.0015\text{ g/gDW}$. Before solving, the strict six-rule error gate rejects edits if a target gene is absent from the host SBML, `ispS` is set to $0\times$, $m_{\text{OE,fixed}}/P_{\text{met}} \ge 0.65$, night starch reserve is $\le 10\%$ in outdoor solar mode, $T_{\text{day}} \notin (T_{\min}, T_{\max})$, or $\mu_{\max} < 0.004\text{ h}^{-1}$.

During CLI strain recommendation, screened candidate metrics $x_{ik}$ across $(q_P, \mu, Y_C, M_P, S_g)$ are vector-normalized ($r_{ik} = x_{ik}/\sqrt{\sum_m x_{mk}^2}$), weighted by $(0.30, 0.20, 0.15, 0.15, 0.20)$, and ranked by TOPSIS Euclidean closeness $C_i = \|\mathbf{u}_i - \mathbf{u}^-\|_2 / (\|\mathbf{u}_i - \mathbf{u}^+\|_2 + \|\mathbf{u}_i - \mathbf{u}^-\|_2)$ relative to column-wise ideal best/worst vectors $\mathbf{u}^+$ and $\mathbf{u}^-$, with a $0.25\times$ penalty on diel-inviable strains.

---

## 3. Radiative Transfer, Carbonate Speciation, and Culture Lifecycle

Structural biomass $X_s$ and intracellular glycogen $G$ evolve over multi-week runs ($\Delta t = 0.5\text{ h}$) from each step's ecFBA growth rate $\mu$ and glycogen flux $q_g$, using glucosyl molar mass $M_g = 162.14\text{ g/mol}$ and total optically absorbing dry weight $X_{\text{tot}} = X_s + G$:

$$\frac{dX_s}{dt} = (\mu - k_d) X_s - \text{bleed}, \qquad \frac{dG}{dt} = q_g M_g \cdot 10^{-3}\, X_s - k_d G - \text{bleed}$$

Beer-Lambert light decay across vessel thickness $L$ uses species optical absorption $k_a$ ($0.20$ to $0.22\text{ m}^2/\text{g}$), half-sine diurnal irradiance $I_0(t)$ (`14 h / 10 h` outdoor solar), optical efficiency $\eta_{\text{opt}} = 0.64$ (wall reflection, debris absorption, and fluorescence losses), and species Haldane photoinhibition parameters ($I_{\text{opt}}, \beta_{\text{PI}}$):

$$\tau(t) = k_a \bigl(10^3 X_{\text{tot}}(t)\bigr) L, \qquad q_{\text{photon}}^{\text{abs}}(t) = \frac{3.6 \times 10^{-3}\, I_0(t)(1 - e^{-\tau})\,\eta_{\text{opt}}}{X_s(t)\,L}, \qquad f_{\text{PI}} = \frac{1}{1 + \beta_{\text{PI}}\bigl[\max(0, I_{\text{avg}}/I_{\text{opt}} - 1)\bigr]^2}$$

Dissolved inorganic carbon splits across $\text{CO}_2(\text{aq})$, $\text{HCO}_3^-$, and $\text{CO}_3^{2-}$ via Harned-Davis/Millero freshwater $\text{p}K_{a1}(T)$ and $\text{p}K_{a2}(T)$ correlations, constraining carbon, nitrate, and phosphate uptake through species Monod bounds. Genetic trait retention and composite vitality evolve from cumulative cell doublings $N_{\text{gen}}(t) = \int (\mu/\ln 2)\,dt$, fractional overexpression load $\phi_{\text{OE}} = m_{\text{OE}}/P_{\text{met}}$, harvest-rejuvenated culture age $a(t)$, accumulated dark starvation stress $S_{\text{starve}}$, and species aging/reversion/toxicity constants ($\tau_{\text{lag}}, \tau_{\text{sen}}, n_s, k_{\text{rev}}, \text{IC}_{50}$):

$$f_{\text{gen}}(t) = \exp\!\bigl(-k_{\text{rev}}\, N_{\text{gen}}(t)\,(1 + 6\phi_{\text{OE}})\bigr)$$

$$V(t) = \bigl(1 - 0.6 e^{-t/\tau_{\text{lag}}}\bigr)\cdot\frac{1}{1 + (a/\tau_{\text{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\text{IC}_{50})^2}\cdot e^{-0.35 S_{\text{starve}}}$$

---

## 4. Implicit Gas-Liquid Transfer, Spatial Field, and Sustained Accounting

Dissolved $\text{CO}_2/\text{DIC}$, $\text{O}_2$, and volatile product are coupled with headspace mole fractions over $N_{\text{sub}} = \max(20, \lceil \Delta t / 0.05 \rceil)$ implicit sub-steps so interfacial flux leaving the liquid identically equals flux entering the gas (closing carbon balances within $0.03\%$):

$$\begin{bmatrix} 1 + k_L a_i\,\gamma_i\,\Delta t_{\text{sub}} & -k_L a_i\,\Delta t_{\text{sub}}\,K_{H,i} \\ -\beta_i\,\gamma_i & 1 + \alpha_G + \beta_i\,K_{H,i} \end{bmatrix} \begin{bmatrix} C_{i,L}^{n+1} \\ y_i^{n+1} \end{bmatrix} = \begin{bmatrix} C_{i,L}^n + s_i\, q_i X_s \Delta t_{\text{sub}} \\ y_i^n + \alpha_G y_{i,\text{in}} \end{bmatrix}$$

Transfer rates scale from vessel $k_L a_{\text{O}_2}$ (adjusted with sparging $\text{vvm}$ via a $0.72$ aeration exponent) using penetration-theory diffusivity ratios ($k_L a_{\text{CO}_2} = 0.90\,k_L a_{\text{O}_2}$, $k_L a_P = \sqrt{D_P/D_{\text{O}_2}}\,k_L a_{\text{O}_2}$), $K_{H,i} = (P/H_i(T))\cdot 10^3$ converts gas mole fraction to $\text{mM}$, $\gamma_i = \alpha_0$ for DIC ($1$ otherwise), and $\alpha_G = (F_{G,\text{in}}/N_G)\Delta t_{\text{sub}}$ and $\beta_i = (V_L / N_G)\,k_L a_i\,\Delta t_{\text{sub}}$ come directly from ideal-gas sparge flow and headspace holdup. Headspace safety enforces $y_{\text{prod}}\% \le 0.25\,\text{LEL}_{\text{eff}}$, where $\text{LEL}_{\text{eff}} = \text{LEL}_{\text{air}}\cdot\min(1, 0.21/\max(y_{\text{O}_2}, 0.21))$ conservatively derates the $1.5\text{ vol}\%$ air limit under photosynthetic $\text{O}_2$ enrichment.

Across the bench vessel (`2 L` to `100 L`, `2.2 cm` default path), 40 upwind Gauss-Seidel sweeps solve steady 2D advection-diffusion-reaction transport coupling analytical bubble-plume recirculation $\mathbf{u}$ (or parabolic tube flow), sparge-scaled eddy diffusivity $D_t$, axial bubble depletion $C_i^*(y)$, diffuse rear-wall scatter, and local photosynthetic reaction sources $R_i$:

$$\mathbf{u}\cdot\nabla C_i = D_t \nabla^2 C_i + k_L a_i(z, y)\bigl(C_i^*(y) - C_i\bigr) + R_i(I, C_{\text{O}_2}, C_{\text{CO}_2}, T)$$

True sustained output and daily/annual $\text{CO}_2$ capture convert cumulative recovered product $m_{P,\text{raw}}$ and cumulative interfacial $\text{CO}_2$ transfer $N_{\text{CO}_2,\text{tr}}$ across active days plus clean-in-place turnaround ($t_{\text{CIP}} = 1.5\text{ d}$), deducting seed-train footprint ($f_{\text{seed}}$), harvest loss ($f_{\text{loss}} = 3\%$), and condensation/polishing recovery ($\eta_{\text{rec}} = 85\%$) over $D_{\text{op}} = 330$ operating days/year:

$$\bar{P}_{\text{vol}} = \frac{m_{P,\text{raw}}\,\eta_{\text{rec}}(1 - f_{\text{loss}})}{t_{\text{active}} + t_{\text{CIP}}}\,(1 - f_{\text{seed}}), \qquad \dot{m}_{\text{CO}_2,\text{day}} = \frac{N_{\text{CO}_2,\text{tr}}\, M_{\text{CO}_2}\cdot 10^{-3}\, V_L}{t_{\text{active}} + t_{\text{CIP}}}, \qquad M_{\text{CO}_2,\text{yr}} = \frac{\dot{m}_{\text{CO}_2,\text{day}}\, D_{\text{op}}}{1000}$$
