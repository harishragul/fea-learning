# Lesson 5.1 — Heat Conduction FEA: The Weak Form and Element Matrices

## The Plain-English Hook

FEA isn't just for structural problems. The same mathematical machinery — weak form, shape functions, assembly — applies to heat conduction, fluid flow, electromagnetics. The governing equation changes, but the method stays identical. Once you understand structural FEA, thermal FEA takes 30 minutes to learn.

Heat flows from hot to cold, just like water flows downhill. The governing equation (Fourier's law + energy balance) is:

```
-∇·(k ∇T) = Q   in Ω
```

Where `k` = thermal conductivity, `T` = temperature field, `Q` = heat source.

Compare to structural: `-∇·σ = b`. Same mathematical structure — divergence of a flux = source.

---

## The Weak Form

Multiply by test function `v` and integrate:

```
∫ k ∇T·∇v dΩ = ∫ Qv dΩ + ∫ q_n v dΓ
```

This gives the same `[K]{T} = {F}` structure:

```
Kij = ∫ k (∇Ni)·(∇Nj) dΩ   ← "thermal stiffness" (conductance matrix)
Fi  = ∫ Q Ni dΩ + ∫ q_n Ni dΓ  ← heat source + boundary flux
```

---

## Thermal Element Matrices

For a 2D triangular element (CST-equivalent for heat):

```python
import numpy as np

def thermal_conductance_cst(coords, k):
    """
    coords: (3,2) node coordinates
    k: scalar thermal conductivity (W/m·K)
    Returns: Ke (3x3) element conductance matrix
    """
    x = coords[:, 0]; y = coords[:, 1]
    A = 0.5 * abs((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]))
    b = [y[1]-y[2], y[2]-y[0], y[0]-y[1]]
    c = [x[2]-x[1], x[0]-x[2], x[1]-x[0]]

    # B matrix: 2×3 (2D gradient of shape functions)
    B = (1/(2*A)) * np.array([b, c])

    Ke = A * k * (B.T @ B)   # ∫ k ∇N·∇N dA = k * A * Bᵀ B
    return Ke
```

---

## Boundary Conditions

| BC type | Name | Meaning |
|---------|------|---------|
| Prescribed T | Dirichlet | Fixed temperature (e.g. T=100°C at surface) |
| Prescribed flux | Neumann | Known heat flux q_n at boundary |
| Convection | Robin | q = h(T - T_inf): heat transfer coefficient |

```python
# Convection: adds to both K and F
def convection_bc(edge_length, h, T_inf):
    """
    Adds h*(T-T_inf) convection over an edge.
    Returns: Ke_conv (2x2), fe_conv (2,)
    """
    Ke_conv = (h * edge_length / 6) * np.array([[2, 1], [1, 2]])
    fe_conv = (h * T_inf * edge_length / 2) * np.array([1, 1])
    return Ke_conv, fe_conv
```

---

## Worked Example: 1D Heat Rod

```python
# Steel rod 1m long, left end at 100°C, right end at 0°C, no internal heat source
n = 10; L = 1.0; k = 50.0   # 10 elements, steel k=50 W/m·K
L_e = L / n

K = np.zeros((n+1, n+1))
F = np.zeros(n+1)

for i in range(n):
    ke = (k/L_e) * np.array([[1,-1],[-1,1]])
    dofs = [i, i+1]
    K[np.ix_(dofs, dofs)] += ke

# BCs: T[0]=100, T[n]=0
T = np.zeros(n+1)
free = list(range(1, n))
T_0, T_n = 100.0, 0.0

# Modify F for known BCs
F_f = F[free] - K[np.ix_(free, [0])][:,0]*T_0 - K[np.ix_(free, [n])][:,0]*T_n
K_ff = K[np.ix_(free, free)]

T[free] = np.linalg.solve(K_ff, F_f)
T[0] = T_0; T[n] = T_n

# Analytical: linear profile
x = np.linspace(0, L, n+1)
T_anal = T_0 + (T_n - T_0) * x / L

import matplotlib.pyplot as plt
plt.plot(x, T, 'o-', label='FEA')
plt.plot(x, T_anal, '--', label='Analytical')
plt.xlabel('Position (m)'); plt.ylabel('Temperature (°C)')
plt.legend(); plt.title('Heat Conduction Rod'); plt.show()
```

---

## Teach-Back Prompt

> "Compare the thermal stiffness matrix `∫ k ∇N·∇N dΩ` to the structural stiffness matrix `∫ Bᵀ D B dΩ`. What is the same? What is different? What plays the role of the D matrix in thermal analysis?"

---

## Key Takeaways

- Thermal FEA: same `[K]{T} = {F}` structure as structural. Only the physics changes.
- Thermal K = conductance matrix: `Kij = ∫ k ∇Ni·∇Nj dΩ`.
- Three BC types: Dirichlet (fixed T), Neumann (fixed flux), Robin (convection).
- Convection adds both a stiffness term (to K) and a load term (to F).
- Once you master structural FEA, thermal analysis is just swapping `σ = D ε` for `q = -k ∇T`.
