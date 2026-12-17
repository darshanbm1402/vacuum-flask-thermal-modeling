# Vacuum Flask Temperature Distribution Modeling

**Program:** VTU SEEL Virtual Simulation Internship (InternInfinity)  
**Domain:** 2D Axisymmetric Conjugate Heat Transfer & Nonlinear Thermal Modeling  
**Tools Used:** MATLAB / GNU Octave, COMSOL Reference Formulation, Finite Difference Method (SOR Solver)

---

## 1. Abstract
This project investigates the steady-state 2D axisymmetric temperature distribution inside an insulated vacuum flask containing hot coffee at 90 °C (363.15 K) exposed to ambient air at 20 °C (293.15 K). Nonlinear temperature-dependent thermal conductivities for the insulating foam and outer steel shell, coupled with an empirical Churchill–Chu natural convection boundary condition along the exterior surface, are implemented as vectorized MATLAB/Octave functions and solved numerically to evaluate insulation performance and heat leakage paths.

---

## 2. Objectives
* Formulate and verify vectorized functions for temperature-dependent thermal conductivity (`k_foam.m`) and its analytical derivative (`k_foam_dT.m`).
* Implement the empirical Churchill–Chu correlation for external natural convection (`h_nat.m`) and its analytical partial derivative (`h_nat_dT.m`).
* Solve the 2D axisymmetric steady-state heat conduction equation across the flask geometry (inner cavity, steel shell, foam insulation, and nylon cork stopper).
* Visualize the thermal property curves, 2D temperature contour field, and surface convection coefficient variation along the flask height.

---

## 3. Repository Contents
* **`scripts/`**
  * `k_foam.m` & `k_foam_dT.m` — Insulating foam thermal conductivity $k_{\text{foam}}(T)$ and analytical derivative $dk_{\text{foam}}/dT$.
  * `h_nat.m` & `h_nat_dT.m` — Natural convection coefficient $h_{\text{nat}}(T, T_{\text{amb}}, L)$ and analytical derivative $\partial h_{\text{nat}}/\partial T$.
  * `step1_verify_properties.m` — Evaluates material/convection properties across 293.2 K – 400 K and prints verification values at 350 K.
  * `step2_solve_vacuum_flask_2D.m` — Standalone 2D axisymmetric steady-state solver using Successive Over-Relaxation (SOR).
* **`results/`** — Generated property curves, 2D temperature distribution contour, and surface $h_{\text{nat}}$ plot.
* **`docs/`** — Reference benchmark documentation (`models.llmatlab.vacuum_flask_llmatlab.pdf`) and this project report.
* **`vacuum_flask_llmatlab.dxf`** — Base 2D axisymmetric flask geometry file.

---

## 4. Mathematical Formulation & Governing Equations

### 4.1 2D Axisymmetric Steady-State Heat Conduction
$$\frac{1}{r}\frac{\partial}{\partial r}\left(r\,k(T)\frac{\partial T}{\partial r}\right) + \frac{\partial}{\partial z}\left(k(T)\frac{\partial T}{\partial z}\right) = 0$$

### 4.2 Material Properties
* **Insulating Foam (`k_foam.m`):** Cubic polynomial temperature-dependent thermal conductivity $k_{\text{foam}}(T)$:
  $$k_{\text{foam}}(T) = -2.141 + 1.87\times 10^{-2}T - 5.3\times 10^{-5}T^2 + 4.945\times 10^{-8}T^3$$
* **Steel Shell:** Cubic polynomial temperature-dependent thermal conductivity $k_{\text{steel}}(T)$:
  $$k_{\text{steel}}(T) = 71.12 + 0.115T - 1.16\times 10^{-4}T^2 + 4.25\times 10^{-8}T^3$$
* **Nylon Cork Stopper:** Constant thermal conductivity $k_{\text{nylon}} = 0.25\ \text{W/(m}\cdot\text{K)}$.

### 4.3 Exterior Natural Convection Boundary Condition
Applied on the outer surfaces exposed to ambient air ($T_{\text{amb}} = 293.15\ \text{K}$, characteristic height $L = 0.38\ \text{m}$) using the Churchill–Chu vertical plate correlation:
$$h = \frac{k_{\text{air}}}{L} \left( 0.825 + \frac{0.387\,\text{Ra}_L^{1/6}}{\left[1 + (0.492/\text{Pr})^{9/16}\right]^{8/27}} \right)^2$$
where $\text{Ra}_L$ is the Rayleigh number and $\text{Pr}$ is the Prandtl number. Pointwise vector operators (`.*`, `./`, `.^`) are used throughout the `.m` files, along with a small floating-point offset (`+eps`) inside `h_nat_dT.m` to prevent division-by-zero singularities when $T = T_{\text{amb}}$.

---

## 5. Methodology & Execution
The simulation is structured into two standalone scripts executed in **MATLAB** or **GNU Octave**:
1. **Property Verification (`step1_verify_properties.m`):** Evaluates $k_{\text{foam}}(T)$ and $h_{\text{nat}}(T)$ over 293.2 K – 400 K, prints numerical checks at $T = 350\ \text{K}$, and exports Figures 2 & 3.
2. **2D Thermal Solver (`step2_solve_vacuum_flask_2D.m`):** Discretizes the axisymmetric flask domain ($N_r = 61$, $N_z = 191$) and iterates using harmonic-mean face conductivities and Successive Over-Relaxation ($\omega = 1.4$) until the maximum residual drops below $10^{-6}\ \text{K}$, exporting Figures 4 & 5.

---

## 6. Results & Discussion

### 6.1 Temperature-Dependent Foam Conductivity & Convection Coefficient
Both the foam thermal conductivity ($k_{\text{foam}}$) and the exterior convective heat transfer coefficient ($h_{\text{nat}}$) increase smoothly with temperature across the operating range (293.2 K – 400 K).

![Foam Thermal Conductivity](../results/Figure%2002%20k-foam.png)
![Natural Convection Heat Transfer Coefficient](../results/Figure%2003%20h-nat.png)

### 6.2 2D Axisymmetric Temperature Distribution (Figure 4)
Almost the entire temperature drop—from the hot coffee cavity (363.15 K) down toward ambient air (293.15 K)—occurs across the **insulating foam layer**. The outer **steel shell** remains nearly uniform in temperature due to its much higher conductivity. Primary heat leakage occurs upward around the neck and through the **nylon cork stopper**, where the foam insulation terminates.

![2D Temperature Distribution](../results/Figure%2004%20Temperature-Distribution.png)

### 6.3 Surface Heat Transfer Coefficient Along Outer Wall (Figure 5)
The convective heat transfer coefficient $h_{\text{nat}}$ varies along the axial height $z$ according to the local surface temperature. A sharp discontinuity appears precisely at the interface between the **nylon cork stopper** and the **outer steel wall**, caused by the abrupt jump in thermal conductivity across that material boundary.

![Surface Heat Transfer Coefficient](../results/Figure%2005%20Surface%20-%20h-nat.png)

---

## 7. Conclusion
The standalone MATLAB/Octave implementation successfully reproduces the nonlinear thermal behavior of the vacuum flask benchmark:
* The foam layer provides the primary thermal resistance, keeping the outer shell near ambient temperature.
* Analytical derivatives (`k_foam_dT.m`, `h_nat_dT.m`) and singularity protection (`+eps`) ensure stable numerical evaluation.
* Heat loss concentrates near the upper neck/cork interface, highlighting the importance of stopper insulation in vacuum flask design.
```[cite: 3, 7, 8]

*Verification:* Press **`Ctrl + Shift + V`** inside VS Code while `PROJECT_REPORT.md` is open—check that the headings, equations, and all 4 graph images from `results/` render properly.

---

