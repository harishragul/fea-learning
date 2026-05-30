# Lesson 5.3 — Coupled Thermo-Mechanical Analysis

## The Plain-English Hook

When you heat a metal rod, it expands. That expansion causes stresses if the rod is constrained. This is the **thermo-mechanical coupling**: temperature causes strain, strain causes stress, and in some cases stress can affect temperature. Most engineering problems use **one-way coupling**: solve thermal first, then use temperatures as input to structural FEA.

---

## Thermal Strain

When temperature changes by $\Delta T$, a material expands:

$$\varepsilon_\text{thermal} = \alpha\,\Delta T \quad \text{(1D)}$$

$$\{\varepsilon_\text{thermal}\} = \alpha\,\Delta T\begin{bmatrix}1\\1\\0\end{bmatrix} \quad \text{(2D plane stress: no thermal shear)}$$

Where $\alpha$ = coefficient of thermal expansion (e.g., 12×10⁻⁶ /°C for steel).

---

## Modified FEA Equation

The total strain = mechanical + thermal:

$$\{\varepsilon\} = \{\varepsilon_\text{mech}\} + \{\varepsilon_\text{thermal}\}$$

$$\{\sigma\} = [D](\{\varepsilon\} - \{\varepsilon_\text{thermal}\})$$

This modifies the load vector:

$$[K]\{u\} = \{F_\text{ext}\} + \{F_\text{thermal}\}$$

$$F_\text{thermal} = \int B^T D\,\{\varepsilon_\text{thermal}\}\,dV = \int B^T D\,(\alpha\,\Delta T)\begin{bmatrix}1\\1\\0\end{bmatrix}dV$$

```python
def thermal_load_vector_cst(coords, D, alpha, delta_T, t=1.0):
    """
    Thermal load vector for a CST element.
    alpha: thermal expansion coefficient
    delta_T: temperature change (uniform within element for CST)
    """
    B, A = cst_B_matrix(coords)
    eps_th = alpha * delta_T * np.array([1.0, 1.0, 0.0])   # plane stress
    F_th = t * A * B.T @ D @ eps_th
    return F_th
```

---

## One-Way Coupling Workflow

```python
# Step 1: Solve thermal problem → get T(x,y)
T_nodal = solve_thermal(mesh, k, BCs_thermal)

# Step 2: For each element, compute ΔT from reference
T_ref = 20.0   # °C (stress-free temperature)
alpha = 12e-6  # /°C

# Step 3: Add thermal loads to structural load vector
F_total = F_external.copy()
for elem in elements:
    T_elem = np.mean(T_nodal[elem.nodes])   # average temperature in element
    delta_T = T_elem - T_ref
    F_th = thermal_load_vector_cst(elem.coords, D, alpha, delta_T, thickness)
    dofs = elem.global_dofs
    F_total[dofs] += F_th

# Step 4: Solve structural problem with thermal load
u = solve_structural(K_global, F_total, constrained_dofs)

# Step 5: Recover total stress
for elem in elements:
    B, _ = cst_B_matrix(elem.coords)
    eps_total = B @ u[elem.global_dofs]
    eps_th = alpha * delta_T * np.array([1,1,0])
    eps_mech = eps_total - eps_th
    sigma = D @ eps_mech
```

---

## Worked Example: Constrained Rod Thermal Expansion

```python
import numpy as np

# Rod fixed at both ends, heated by ΔT
E = 200e9; alpha = 12e-6; L = 1.0; A = 1e-4
delta_T = 100.0   # °C temperature rise

# If free: would expand by alpha*deltaT*L
free_expansion = alpha * delta_T * L
print(f"Free expansion: {free_expansion*1000:.4f} mm")

# But both ends are fixed → thermal stress
# σ = -E * α * ΔT (compressive — expansion is constrained)
sigma_thermal = -E * alpha * delta_T
print(f"Thermal stress: {sigma_thermal/1e6:.1f} MPa")

# Check against yield (250 MPa steel)
print(f"Safety factor vs yield: {250e6/abs(sigma_thermal):.2f}")

# FEA confirms this:
n = 4; L_e = L / n
k_elem = E * A / L_e
K = np.zeros((n+1, n+1))
for i in range(n):
    ke = k_elem * np.array([[1,-1],[-1,1]])
    K[np.ix_([i,i+1],[i,i+1])] += ke

# Thermal load per element = E*A*alpha*deltaT applied as end forces
F_th = np.zeros(n+1)
for i in range(n):
    f = E * A * alpha * delta_T
    F_th[i]   -= f   # left node: force pointing left
    F_th[i+1] += f   # right node: force pointing right

# BCs: both ends fixed
free = list(range(1, n))
u_free = np.linalg.solve(K[np.ix_(free,free)], F_th[free])

u = np.zeros(n+1)
u[free] = u_free

print(f"\nFEA mid-point displacement: {u[n//2]*1000:.4f} mm (should be non-zero!)")
# Recover stress in element 0
strain_elem0 = (u[1] - u[0]) / L_e
sigma_fea = E * (strain_elem0 - alpha*delta_T)
print(f"FEA thermal stress: {sigma_fea/1e6:.1f} MPa  (analytical: {sigma_thermal/1e6:.1f} MPa)")
```

---

## Teach-Back Prompt

> "Explain why a heated-but-constrained rod is under compression, not tension. Use the expansion/constraint analogy — what 'wants' to happen vs. what is allowed to happen."

---

## Key Takeaways

- Thermal strain = $\alpha\,\Delta T$. For plane stress, thermal strain vector = $\alpha\,\Delta T\,[1,\,1,\,0]^T$.
- Thermal loads modify F, not K: $F_\text{thermal} = \int B^T D\,(\alpha\,\Delta T)\,dV$.
- One-way coupling: solve thermal → compute nodal temperatures → compute thermal loads → solve structural.
- Constrained thermal expansion → compressive stress $\sigma = -E\alpha\,\Delta T$ (or tensile if cooling).
- Always check: does the thermal stress push material above yield? This is a common cause of weld cracking, pipe failures, and PCB delamination.
