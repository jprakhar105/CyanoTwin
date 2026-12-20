# Mathematical Formulation Summary

This note lists the governing equations implemented across `cyanotwin/core/`. Full derivations, edit-feasibility gates, and bench reactor tables are compiled in [`docs/technical_report.tex`](technical_report.tex) (published as `technical_report.pdf` on the web workbench).

---

## 1. Pathway Energy, Enzyme Speed, and Protein Cost

Enzyme abundance, substrate saturation, and reaction energy combine via the factored modular rate law:

$$v_j = k_{\text{cat},j}^{+}\,[E_j] \cdot \eta_j^{\text{kin}}(\mathbf{c}, \mathbf{K}_m) \cdot \left(1 - \exp\!\left(\frac{\Delta_r G'_j}{RT}\right)\right)$$

Pathway feasibility is checked by solving the minimum driving force (MDF) linear program over realistic cell concentrations $c_i \in [1\,\mu\text{M}, 10\text{ mM}]$ using `eQuilibrator` standard free energies. Each enzyme's active-site protein mass cost per unit reaction flux is:

$$a_j(T) = \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\text{thermo}} \cdot f_T(T)} \qquad \left[\frac{\text{g protein}}{\text{mmol}\cdot\text{h}^{-1}}\right]$$

where $f_T(T) \in [0, 1]$ is the host's Rosso cardinal temperature curve.

## 2. Protein-Constrained Flux Balance and Strict Edit Gate

At each timestep, steady-state intracellular fluxes $\mathbf{v}$ satisfy mass conservation and the finite catalytic protein budget $P_{\text{met}}$:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\text{opt}})\left(v_j^{\text{fwd}} + v_j^{\text{rev}}\right) \le \left(P_{\text{met}} - m_{\text{OE,fixed}}\right)\, f_T(T)\, V(t)$$

subject to nutrient uptake caps, species growth limits $v_{\text{bio}} \le \mu_{\max,\text{lit}}$, and photorespiration coupling. Before any simulation runs, edits are validated against six hard rules: target gene existence in the host SBML, active `ispS` insertion, synthetic overexpression ceiling ($m_{\text{OE,fixed}} / P_{\text{met}} < 0.65$), night starch survival ($> 10\%$ under solar day/night lighting), viable operating temperature ($T_{\min} < T_{\text{day}} < T_{\max}$), and washout growth floor ($\mu_{\max} \ge 0.004\text{ h}^{-1}$).

## 3. Radiative Transfer and Coupled Implicit Gas-Liquid Transfer

Beer-Lambert light attenuation across thickness $\tau = k_a (10^3 X_{\text{tot}}) L$ gives exact absorbed specific photon flux:

$$I(z, t) = I_0(t)\,e^{-k_a(10^3 X_{\text{tot}}) z}, \qquad q_{\text{photon}}^{\text{abs}}(t) = \frac{3.6 \times 10^{-3}\, I_0(t)(1 - e^{-\tau})\,\eta_{\text{opt}}}{X_s(t)\,L}$$

Dissolved $\text{CO}_2$, $\text{O}_2$, and volatile isoprene are integrated jointly with headspace gas mole fractions via a coupled $2\times 2$ implicit linear solve over $N_{\text{sub}} = \max(20, \lceil \Delta t / 0.05 \rceil)$ sub-steps, guaranteeing unconditional stability and closing carbon and product mass balances within $0.03\%$:

$$\begin{bmatrix} 1 + k_L a_i\,\Delta t_{\text{sub}} & -k_L a_i\,\Delta t_{\text{sub}}\,(P/H_i)\cdot 10^3 \\ -\beta_i & 1 + \alpha_G + \beta_i\,(P/H_i)\cdot 10^3 \end{bmatrix} \begin{bmatrix} C_{i,L}^{n+1} \\ y_i^{n+1} \end{bmatrix} = \begin{bmatrix} C_{i,L}^n + q_i X_s \Delta t_{\text{sub}} \\ y_i^n + \alpha_G y_{i,\text{in}} \end{bmatrix}$$

## 4. Culture Health and Sustained Multi-Cycle Output

$$V(t) = \left(1 - 0.6 e^{-t/\tau_{\text{lag}}}\right)\cdot\frac{1}{1 + (a/\tau_{\text{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\text{IC}_{50})^2}\cdot e^{-0.35 S_{\text{starve}}}$$

$$\bar{P}_{\text{areal}} = \frac{m_{P,\text{raw}}\,\eta_{\text{rec}}(1 - f_{\text{loss}})}{t_{\text{active}} + t_{\text{CIP}}}\,(1 - f_{\text{seed}})\,\frac{V_L}{A_{\text{illum}}}$$
