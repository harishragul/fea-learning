# Lesson 2.2 — Bar Elements: Axial Deformation and the Element Stiffness Matrix

## The Plain-English Hook

A bar element models a member that carries only axial (along-the-axis) force — tension or compression, but no bending, no shear. Think of the structural members in a roof truss, the tie rods in a bridge, or the connecting rod in an engine. They're thin, long, and the only thing happening inside them is stretching or squishing along their length.

The bar element is the 1D version of the full FEA pipeline: it has shape functions, a B matrix, a D matrix, an integral to evaluate. Everything you learn here scales directly to 2D triangles and 3D bricks. Master the bar and the rest is pattern recognition.

---

## Derivation from First Principles

### Step 1: Displacement field

A 2-node bar element spans $x \in [0, L]$. The displacement $u(x)$ is approximated by linear interpolation between the two nodal values $u_1$ (at $x=0$) and $u_2$ (at $x=L$):

$$u(x) = N_1(x)\,u_1 + N_2(x)\,u_2$$

$$N_1(x) = 1 - \frac{x}{L} \quad \text{(1 at left, 0 at right)}$$

$$N_2(x) = \frac{x}{L} \quad \text{(0 at left, 1 at right)}$$

In matrix form: $u(x) = [N]\{u_e\}$ where $\{u_e\} = [u_1,\, u_2]^T$.

### Step 2: Strain-displacement (B matrix)

Axial strain = derivative of displacement:

$$\varepsilon = \frac{du}{dx} = \frac{dN_1}{dx}\,u_1 + \frac{dN_2}{dx}\,u_2 = -\frac{1}{L}\,u_1 + \frac{1}{L}\,u_2 = [B]\{u_e\}$$

$$[B] = \left[-\frac{1}{L},\;\frac{1}{L}\right] \quad \text{(1×2 matrix — 1 strain component, 2 DOFs)}$$

### Step 3: Stress (D matrix)

Hooke's law in 1D: $\sigma = E\,\varepsilon$, so $D = E$ (scalar for 1D bar).

### Step 4: Element stiffness matrix

$$k_e = \int_0^L B^T D B\, A\,dx = \int_0^L B^T E B\, A\,dx$$

$$= A E \int_0^L \begin{bmatrix}-1/L \\ 1/L\end{bmatrix} \begin{bmatrix}-1/L & 1/L\end{bmatrix} dx = \frac{AE}{L} \begin{bmatrix}1 & -1 \\ -1 & 1\end{bmatrix}$$

**Insight**: A bar is just a spring with $k = EA/L$. Young's modulus $E$ times cross-section area $A$ divided by length $L$. Stiffer material, larger area, shorter bar → higher stiffness.

```python
def bar_stiffness(E, A, L):
    """Element stiffness matrix for a 2-node linear bar."""
    k = (E * A) / L
    return k * np.array([[ 1, -1],
                          [-1,  1]])
```

---

## Multiple Bar Elements

If a bar is non-uniform (varying cross-section or material), divide it into multiple elements:

```text
Fixed ─[E1,A1,L1]─●─[E2,A2,L2]─●─[E3,A3,L3]─● → F
       elem 1    n1    elem 2    n2    elem 3   n3
```

```python
import numpy as np

def bar_stiffness(E, A, L):
    k = E * A / L
    return k * np.array([[ 1, -1], [-1,  1]])

def assemble(n_dof, elements):
    K = np.zeros((n_dof, n_dof))
    for (node_i, node_j, E, A, L) in elements:
        ke = bar_stiffness(E, A, L)
        dofs = [node_i, node_j]
        K[np.ix_(dofs, dofs)] += ke
    return K

# 3-element bar
E_steel = 200e9   # Pa
A = 5e-4          # m²

elements = [
    (0, 1, E_steel, A, 0.4),   # L=0.4 m
    (1, 2, E_steel, A, 0.3),   # L=0.3 m
    (2, 3, E_steel, A, 0.3),   # L=0.3 m
]

K = assemble(4, elements)
F = np.array([0.0, 0.0, 0.0, 5000.0])   # 5kN at right end

# BC: node 0 fixed
free = [1, 2, 3]
K_ff = K[np.ix_(free, free)]
F_f  = F[free]
u_free = np.linalg.solve(K_ff, F_f)

u = np.zeros(4)
u[free] = u_free

print("Displacements [mm]:", u * 1000)

# Stress in each element
for i, (n_i, n_j, E, A_e, L_e) in enumerate(elements):
    B = np.array([-1/L_e, 1/L_e])
    strain = B @ u[[n_i, n_j]]
    stress = E * strain
    print(f"Element {i+1}: strain = {strain:.6e}, stress = {stress/1e6:.2f} MPa")
```

---

## Worked Example: Stepped Bar

A steel bar has two sections: left half is 2× the area of the right half. Force of 10 kN applied at free end.

```python
import numpy as np
import matplotlib.pyplot as plt

E = 200e9    # Pa
A1 = 2e-4    # m² (thick section)
A2 = 1e-4    # m² (thin section)
L  = 0.5     # m each section
F  = 10000   # N

elements = [(0, 1, E, A1, L), (1, 2, E, A2, L)]
K = assemble(3, elements)
F_vec = np.array([0.0, 0.0, F])

free = [1, 2]
u_free = np.linalg.solve(K[np.ix_(free, free)], F_vec[free])
u = np.zeros(3); u[free] = u_free

# Analytical: u_total = F*L/(E*A1) + F*L/(E*A2)
u_analytical = F * L / (E * A1) + F * L / (E * A2)
print(f"FEA: {u[2]*1000:.4f} mm,  Analytical: {u_analytical*1000:.4f} mm")

# Stress in each element
for i, (ni, nj, E_e, A_e, L_e) in enumerate(elements):
    strain = (u[nj] - u[ni]) / L_e
    stress = E_e * strain
    print(f"Section {i+1}: σ = {stress/1e6:.2f} MPa")

# Plot deformed bar with stress colouring
x_orig = np.array([0, L, 2*L])
x_def  = x_orig + u
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 4))
ax1.plot(x_orig*100, [0]*3, 'b-o', lw=2)
ax1.plot(x_def*100, [0]*3, 'r-o', lw=2)
ax1.set_title('Stepped Bar: Deformation')
ax1.set_xlabel('Position (cm)'); ax1.set_yticks([])
stresses = [F/A1/1e6, F/A2/1e6]
ax2.bar([0.5*L*100, 1.5*L*100], stresses, width=L*100*0.8, color=['steelblue','tomato'])
ax2.set_title('Axial Stress per Section'); ax2.set_xlabel('x (cm)'); ax2.set_ylabel('Stress (MPa)')
plt.tight_layout(); plt.show()
```

---

## Teach-Back Prompt

> "Derive the bar stiffness matrix from scratch — without looking at this file. Start from $\varepsilon = du/dx$, write out $B$, then evaluate the integral $\int B^T E B\, A\,dx$. What do you get?"

---

## Key Takeaways

- A bar element has $k_e = (EA/L)\begin{bmatrix}1&-1\\-1&1\end{bmatrix}$ — same form as a spring, with effective stiffness $k = EA/L$.
- The B matrix for a linear bar is $[-1/L,\; 1/L]$ — constant strain (no variation within element).
- Constant strain means: for a bar under varying load, you need multiple short elements to capture the variation.
- Stress recovery: $\sigma = E \cdot [B]\{u_e\}$ — works at the element level, not node level.
- Stepped bars: just use different $E$, $A$, $L$ per element — the assembly algorithm doesn't change.
