# Mathematical Formulation and Physical Rationales

This reference gathers every governing equation implemented across `cyanotwin/core/` and mirrored in `gui/static/pbr_engine.js`. Full context, host parameter tables, and live-verified bench sizing benchmarks are compiled in [`docs/technical_report.tex`](technical_report.tex) (published as `technical_report.pdf`).

---

## 1. Pathway Energy, Enzyme Speed, and Volatility

### Factored Modular Rate Law and Protein Mass Cost

Reaction rate combines enzyme abundance `[E_j]`, effective in-cell substrate saturation (`σ_j` in `(0, 1]`), and thermodynamic drive (`η_thermo,j` in `[0, 1]`):

$$
v_j = k_{\mathrm{cat},j}^{+}\,[E_j] \cdot \sigma_j \cdot \left(1 - \exp\left(\frac{\Delta_r G'_j}{RT}\right)\right)
$$

Because `1 kDa = 1.0 g/mmol`, inverting this rate law gives the active-site protein mass required per unit reaction flux:

$$
a_j(T) = \frac{\mathrm{MW}_{j,\mathrm{site}}}{k_{\mathrm{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\mathrm{thermo}} \cdot f_T(T)} \qquad \left[\frac{\mathrm{g\ protein}}{\mathrm{mmol}\cdot\mathrm{h}^{-1}}\right]
$$

Active-site masses (`MW_site,j`) come from UniProt subunit weights divided by catalytic sites per oligomer (`68.8 kDa/site` for L₈S₈ RuBisCO), while turnover rates (`k_cat,j`) combine curated cyanobacterial assays (`BRENDA`, `SABIO-RK`) with sequence-based `CatPred` predictions (defaulting to conservative `45 kDa` and `65 s⁻¹` median priors for uncurated background steps). Saturations (`σ_j` between `0.55` and `0.75`) reflect measured cyanobacterial metabolite-to-`K_m` ratios, and `η_thermo,j` comes from the MDF solution below (`0.85` for background reactions). Expressing enzyme cost linearly in `|v_j|` lets a genome-scale linear program penalize slow catalysts directly, showing why a faster donor synthase (`EgIspS`, `1.70 s⁻¹`) cuts protein demand `3.8×` versus `PmIspS` (`0.45 s⁻¹`).

### Max-Min Driving Force (MDF) Linear Program

Standard transformed free energies (`Δ_r G'°_j`) are evaluated via `eQuilibrator` Component Contribution at `pH 7.5`, ionic strength `0.25 M`, and `pMg 3.0`, then tested across realistic metabolite bounds (`1 μM` to `10 mM`) using the nine-step stoichiometric matrix `S_ij`, gas constant `R = 8.3145 × 10⁻³ kJ/mol/K`, and Kelvin temperature `T`:

$$
\max_{B,\,\mathbf{x}} \; B \quad \mathrm{subject\ to} \quad -\left(\Delta_r G'^\circ_j + RT \sum_i S_{ij} x_i\right) \ge B \;\;\forall j, \qquad \ln c_{\min} \le x_i \le \ln c_{\max}
$$

Core cofactors (`ATP/ADP`, `NADPH/NADP+`, ferredoxin, `PPi`) are pinned to measured cyanobacterial pool concentrations, while continuous gas stripping holds dissolved isoprene near `10 μM`. That product removal pulls the nine-step MEP-to-isoprene chain downhill with `B = 14.71 kJ/mol` (bottleneck: `DXPRIi`).

### Rosso Thermal Curve and Van 't Hoff Volatility

Thermal survival uses the Cardinal Temperature Model with Inflection (Rosso et al., 1993), parameterized solely by species thermal growth assays (`T_min`, `T_opt`, `T_max`) so `f_T(T_min) = f_T(T_max) = 0` and `f_T(T_opt) = 1`:

$$
f_T(T) = \frac{(T - T_{\max})(T - T_{\min})^2}{(T_{\mathrm{opt}} - T_{\min})\bigl[(T_{\mathrm{opt}} - T_{\min})(T - T_{\mathrm{opt}}) - (T_{\mathrm{opt}} - T_{\max})(T_{\mathrm{opt}} + T_{\min} - 2T)\bigr]}
$$

Volatile gas-liquid partitioning obeys Henry's law `p_i = H_i(T) C_i,L` using NIST and Sander (2023) reference constants `H_i,25` and enthalpy slopes `ΔH_sol,i / R`:

$$
H_i(T) = H_{i,25}\exp\left[-\frac{\Delta H_{\mathrm{sol},i}}{R}\left(\frac{1}{T} - \frac{1}{298.15}\right)\right]
$$

For isoprene (`T_bp = 34.07 °C`, `H_25 = 76.9 bar·L/mol`, `ΔH_sol/R = 4000 K`), `H` exceeds `100 bar·L/mol` above `31 °C`, stripping product continuously into the off-gas without broth toxicity.

---

## 2. Protein-Constrained ecFBA, Screening, and Edit Validation

At every timestep, reversible fluxes split as `v_j = v_j^fwd − v_j^rev` inside a sMOMENT-style enzyme-constrained linear program built directly on the host SBML matrix `S`:

$$
\max_{\mathbf{v}} \; (1 - w)\, c_{\mathrm{bio}}\, v_{\mathrm{bio}} + 1.15\, w\, n_C\, v_{\mathrm{prod}} \quad (\mathrm{light\ phase};\; \max v_{\mathrm{glyc}} \mathrm{\ in\ darkness})
$$

$$
S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\mathrm{opt}})\bigl(v_j^{\mathrm{fwd}} + v_j^{\mathrm{rev}}\bigr) \le \bigl(P_{\mathrm{met}} - m_{\mathrm{OE,fixed}}\bigr)\, f_T(T)\, V(t)
$$

$$
v_{\mathrm{ox}} \ge \frac{C_{\mathrm{O_2}}}{S_{c/o}\,\alpha_{\mathrm{CCM}}\,[\mathrm{CO_2(aq)}]}\,v_{\mathrm{carb}}, \qquad v_{\mathrm{bio}} \le \mu_{\max,\mathrm{lit}}, \qquad v_{\mathrm{ATPM}} \ge v_{\mathrm{ATPM}}^{\mathrm{req}}
$$

Biomass carbon stoichiometry `c_bio` (`41.88 mmol C/gDW` in `iJN678`) is read directly from the SBML biomass equation, `n_C = 5` is the product carbon count, and `w` in `[0, 1]` sets carbon partitioning. Catalytic protein capacity `P_met` (`0.38` to `0.44 g/gDW`) and wild-type basal enzyme levels `m_base,k` come from quantitative cyanobacterial proteomics (`Jahn et al. 2018`), while dissolved gases (`C_O2`, `[CO₂(aq)]`) arrive live from the gas-transfer solver paired with Form IB RuBisCO specificity (`S_c/o ≈ 55`), carboxysome enrichment (`α_CCM = 150` to `220`), and species literature growth limits `μ_max,lit`. Mandatory overexpression overhead and peptide-turnover ATP surcharge (`3.5 mmol ATP/g protein/h`, from amino-acid polymerization cost times protein turnover) are charged explicitly:

$$
m_{\mathrm{OE,fixed}} = \max\left(0,\; 0.88\sum_k (\beta_k - 1) m_{k,\mathrm{base}} - m_{\mathrm{saved}}\right), \qquad \Delta v_{\mathrm{ATPM}} = 3.5\sum_k (\beta_k - 1) m_{k,\mathrm{base}}
$$

Deleting native overflow sinks (`phaEC`, `ldh`) recovers `m_saved = 0.0015 g/gDW`. Before solving, the strict six-rule error gate rejects edits if a target gene is absent from the host SBML, `ispS` is set to `0×`, `m_OE,fixed / P_met ≥ 0.65`, night starch reserve is `≤ 10%` in outdoor solar mode, `T_day` lies outside `(T_min, T_max)`, or `μ_max < 0.004 h⁻¹`.

During CLI strain recommendation, screened candidate metrics `x_ik` across `(q_P, μ, Y_C, M_P, S_g)` are vector-normalized, weighted by `(0.30, 0.20, 0.15, 0.15, 0.20)`, and ranked by TOPSIS Euclidean closeness relative to column-wise ideal best/worst vectors (`u⁺`, `u⁻`), with a `0.25×` penalty on diel-inviable strains:

$$
r_{ik} = \frac{x_{ik}}{\sqrt{\sum_m x_{mk}^2}}, \qquad u_{ik} = w_k r_{ik}, \qquad C_i = \frac{\|\mathbf{u}_i - \mathbf{u}^-\|_2}{\|\mathbf{u}_i - \mathbf{u}^+\|_2 + \|\mathbf{u}_i - \mathbf{u}^-\|_2}
$$

---

## 3. Radiative Transfer, Carbonate Speciation, and Culture Lifecycle

Structural biomass `X_s` and intracellular glycogen `G` evolve over multi-week runs (`Δt = 0.5 h`) from each step's ecFBA growth rate `μ` and glycogen flux `q_g`, using glucosyl molar mass `M_g = 162.14 g/mol` and total optically absorbing dry weight `X_tot = X_s + G`:

$$
\frac{dX_s}{dt} = (\mu - k_d) X_s - \mathrm{bleed}, \qquad \frac{dG}{dt} = q_g M_g \cdot 10^{-3}\, X_s - k_d G - \mathrm{bleed}
$$

Beer-Lambert light decay across vessel thickness `L` uses species optical absorption `k_a` (`0.20` to `0.22 m²/g`), half-sine diurnal irradiance `I_0(t)` (`14 h / 10 h` outdoor solar), optical efficiency `η_opt = 0.64` (wall reflection, debris absorption, and fluorescence losses), and species Haldane photoinhibition parameters (`I_opt`, `β_PI`):

$$
\tau(t) = k_a \bigl(10^3 X_{\mathrm{tot}}(t)\bigr) L, \qquad q_{\mathrm{photon}}^{\mathrm{abs}}(t) = \frac{3.6 \times 10^{-3}\, I_0(t)(1 - e^{-\tau})\,\eta_{\mathrm{opt}}}{X_s(t)\,L}
$$

$$
f_{\mathrm{PI}} = \frac{1}{1 + \beta_{\mathrm{PI}}\bigl[\max(0, I_{\mathrm{avg}}/I_{\mathrm{opt}} - 1)\bigr]^2}
$$

Dissolved inorganic carbon splits across CO₂(aq), HCO₃⁻, and CO₃²⁻ via Harned-Davis/Millero freshwater `pK_a1(T)` and `pK_a2(T)` correlations, constraining carbon, nitrate, and phosphate uptake through species Monod bounds. Genetic trait retention and composite vitality evolve from cumulative cell doublings `N_gen(t) = ∫(μ / ln 2) dt`, fractional overexpression load `φ_OE = m_OE / P_met`, harvest-rejuvenated culture age `a(t)`, accumulated dark starvation stress `S_starve`, and species aging/reversion/toxicity constants (`τ_lag`, `τ_sen`, `n_s`, `k_rev`, `IC_50`):

$$
f_{\mathrm{gen}}(t) = \exp\bigl(-k_{\mathrm{rev}}\, N_{\mathrm{gen}}(t)\,(1 + 6\phi_{\mathrm{OE}})\bigr)
$$

$$
V(t) = \bigl(1 - 0.6 e^{-t/\tau_{\mathrm{lag}}}\bigr)\cdot\frac{1}{1 + (a/\tau_{\mathrm{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\mathrm{IC}_{50})^2}\cdot e^{-0.35 S_{\mathrm{starve}}}
$$

---

## 4. Implicit Gas-Liquid Transfer, Spatial Field, and Sustained Accounting

Dissolved CO₂/DIC, O₂, and volatile product are coupled with headspace mole fractions over `N_sub = max(20, ceil(Δt / 0.05))` implicit sub-steps so interfacial flux leaving the liquid identically equals flux entering the gas (closing carbon balances within `0.03%`):

$$
\begin{bmatrix}
1 + k_L a_i\,\gamma_i\,\Delta t_{\mathrm{sub}} & -k_L a_i\,\Delta t_{\mathrm{sub}}\,K_{H,i} \\
-\beta_i\,\gamma_i & 1 + \alpha_G + \beta_i\,K_{H,i}
\end{bmatrix}
\begin{bmatrix}
C_{i,L}^{n+1} \\
y_i^{n+1}
\end{bmatrix}
=
\begin{bmatrix}
C_{i,L}^n + s_i\, q_i X_s \Delta t_{\mathrm{sub}} \\
y_i^n + \alpha_G y_{i,\mathrm{in}}
\end{bmatrix}
$$

Transfer rates scale from vessel `k_L a_O2` (adjusted with sparging `vvm` via a `0.72` aeration exponent) using penetration-theory diffusivity ratios (`k_L a_CO2 = 0.90 k_L a_O2`, `k_L a_P = sqrt(D_P / D_O2) k_L a_O2`), `K_H,i = (P / H_i(T)) · 10³` converts gas mole fraction to `mM`, `γ_i = α_0` for DIC (`1` otherwise), and `α_G = (F_G,in / N_G) Δt_sub` and `β_i = (V_L / N_G) k_L a_i Δt_sub` come directly from ideal-gas sparge flow and headspace holdup. Headspace safety enforces `y_prod% ≤ 0.25 LEL_eff`, where `LEL_eff = LEL_air · min(1, 0.21 / max(y_O2, 0.21))` conservatively derates the `1.5 vol%` air limit under photosynthetic O₂ enrichment.

Across the bench vessel (`2 L` to `100 L`, `2.2 cm` default path), 40 upwind Gauss-Seidel sweeps solve steady 2D advection-diffusion-reaction transport coupling analytical bubble-plume recirculation `u` (or parabolic tube flow), sparge-scaled eddy diffusivity `D_t`, axial bubble depletion `C*(y)`, diffuse rear-wall scatter, and local photosynthetic reaction sources `R_i`:

$$
\mathbf{u}\cdot\nabla C_i = D_t \nabla^2 C_i + k_L a_i(z, y)\bigl(C_i^*(y) - C_i\bigr) + R_i(I, C_{\mathrm{O_2}}, C_{\mathrm{CO_2}}, T)
$$

True sustained output and daily/annual CO₂ capture convert cumulative recovered product `m_P,raw` and cumulative interfacial CO₂ transfer `N_CO2,tr` across active days plus clean-in-place turnaround (`t_CIP = 1.5 d`), deducting seed-train footprint (`f_seed`), harvest loss (`f_loss = 3%`), and condensation/polishing recovery (`η_rec = 85%`) over `D_op = 330` operating days/year:

$$
\bar{P}_{\mathrm{vol}} = \frac{m_{P,\mathrm{raw}}\,\eta_{\mathrm{rec}}(1 - f_{\mathrm{loss}})}{t_{\mathrm{active}} + t_{\mathrm{CIP}}}\,(1 - f_{\mathrm{seed}}), \qquad \dot{m}_{\mathrm{CO_2},\mathrm{day}} = \frac{N_{\mathrm{CO_2},\mathrm{tr}}\, M_{\mathrm{CO_2}}\cdot 10^{-3}\, V_L}{t_{\mathrm{active}} + t_{\mathrm{CIP}}}, \qquad M_{\mathrm{CO_2},\mathrm{yr}} = \frac{\dot{m}_{\mathrm{CO_2},\mathrm{day}}\, D_{\mathrm{op}}}{1000}
$$
