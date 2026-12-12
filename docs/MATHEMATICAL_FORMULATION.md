# Mathematical Formulation Summary

This note summarizes the governing equations implemented across `cyanotwin/core/`. Full derivations, parameter tables, and validation benchmarks are compiled in [`docs/technical_report.tex`](technical_report.tex) (published as `technical_report.pdf` on the web workbench).

---

## 1. Thermodynamics, Kinetics, and Proteome Mass Cost

Combining enzyme catalysis, substrate saturation, and thermodynamic driving force via the factored modular rate law:

$$v_j = k_{\text{cat},j}^{+}\,[E_j] \cdot \eta_j^{\text{kin}}(\mathbf{c}, \mathbf{K}_m) \cdot \left(1 - \exp\!\left(\frac{\Delta_r G'_j}{RT}\right)\right)$$

Pathway thermodynamic viability is checked by solving the Max–Min Driving Force (MDF) linear program over physiological metabolite bounds $c_i \in [1\,\mu\text{M}, 10\text{ mM}]$ using `eQuilibrator` Component Contribution $\Delta_r G'^\circ_j$ values. Each enzyme's active-site mass cost per unit reaction flux is:

$$a_j(T) = \frac{\text{MW}_{j,\text{site}}}{k_{\text{cat},j} \cdot 3600 \cdot \sigma_j \cdot \eta_j^{\text{thermo}} \cdot f_T(T)} \qquad \left[\frac{\text{g protein}}{\text{mmol}\cdot\text{h}^{-1}}\right]$$

where $f_T(T) \in [0,1]$ is the Rosso cardinal temperature function.

## 2. Enzyme-Constrained FBA (ecFBA / sMOMENT)

At each timestep, steady-state intracellular fluxes $\mathbf{v}$ satisfy:

$$S \cdot \mathbf{v} = \mathbf{0}, \qquad \sum_{j \in \mathcal{E}} a_j(T_{\text{opt}})\left(v_j^{\text{fwd}} + v_j^{\text{rev}}\right) \le \left(P_{\text{met}} - m_{\text{OE,fixed}}\right)\, f_T(T)\, V(t)$$

subject to environmental uptake caps, physiological growth limit $v_{\text{bio}} \le \mu_{\max,\text{lit}}$, and photorespiration ratio coupling $v_{\text{ox}} \ge \frac{C_{\text{O}_2}}{S_{c/o}\,\alpha_{\text{CCM}}\,[\text{CO}_2(\text{aq})]}\,v_{\text{carb}}$.

## 3. Radiative Transfer and Implicit 3-Phase Transport

Beer–Lambert attenuation across optical depth $\tau = k_a (10^3 X_{\text{tot}}) L$ yields exact absorbed specific photon flux:

$$I(z, t) = I_0(t)\,e^{-k_a(10^3 X_{\text{tot}}) z}, \qquad q_{\text{photon}}^{\text{abs}}(t) = \frac{3.6 \times 10^{-3}\, I_0(t)(1 - e^{-\tau})\,\eta_{\text{opt}}}{X_s(t)\,L}$$

Dissolved $\text{CO}_2/\text{DIC}$, $\text{O}_2$, and volatile product stripping are integrated via 20 implicit mass-conserving sub-steps per dFBA step, closing carbon and product mass balances to $<0.03\%$:

$$C_{i,L}^{n+1} = \frac{C_{i,L}^n + \bigl(q_i X_s + k_L a_i\,C_i^*\bigr)\Delta t_{\text{sub}}}{1 + k_L a_i\,\Delta t_{\text{sub}}}, \qquad y_i^{n+1} = \frac{y_i^n + \alpha_G y_{i,\text{in}} + (V_L / N_G)\,\Delta\text{tr}_{i,\text{exact}}}{1 + \alpha_G}$$

## 4. Lifecycle Vitality and Sustained Multi-Cycle Productivity

$$V(t) = \left(1 - 0.6 e^{-t/\tau_{\text{lag}}}\right)\cdot\frac{1}{1 + (a/\tau_{\text{sen}})^{n_s}}\cdot\frac{1}{1 + (C_{P,L}/\text{IC}_{50})^2}\cdot e^{-0.35 S_{\text{starve}}}$$

$$\bar{P}_{\text{areal}} = \frac{m_{P,\text{raw}}\,\eta_{\text{rec}}(1 - f_{\text{loss}})}{t_{\text{active}} + t_{\text{CIP}}}\,(1 - f_{\text{seed}})\,\frac{V_L}{A_{\text{illum}}}$$
