# Lesson 3.2 — The Constant Strain Triangle (CST): Shape Functions and B Matrix

## The Plain-English Hook

The simplest 2D element is a triangle with one node at each corner — the **Constant Strain Triangle** (CST), also called the T3 or linear triangle. "Constant strain" means the strain is the same everywhere inside the element — which is simple but not very accurate. It's the 2D equivalent of the 1-element bar: right for understanding, needs many elements for accuracy.

Think of tiling a floor with triangular tiles. Each tile is flat. The floor might be curved in reality, but with enough small tiles, you can approximate any shape. The CST works the same way for stress fields.

---

## Shape Functions for CST

The CST has 3 nodes, so 3 shape functions $N_1$, $N_2$, $N_3$. Each equals 1 at its own node and 0 at the others.

For a triangle with nodes at $(x_1,y_1)$, $(x_2,y_2)$, $(x_3,y_3)$, the shape functions are linear in $x$ and $y$:

$$N_1(x,y) = \frac{a_1 + b_1 x + c_1 y}{2A}, \quad N_2(x,y) = \frac{a_2 + b_2 x + c_2 y}{2A}, \quad N_3(x,y) = \frac{a_3 + b_3 x + c_3 y}{2A}$$

where $A$ = triangle area $= \tfrac{1}{2}\left|\det\begin{bmatrix}1&x_1&y_1\\1&x_2&y_2\\1&x_3&y_3\end{bmatrix}\right|$, and

$$b_1 = y_2 - y_3, \quad b_2 = y_3 - y_1, \quad b_3 = y_1 - y_2$$

$$c_1 = x_3 - x_2, \quad c_2 = x_1 - x_3, \quad c_3 = x_2 - x_1$$

These are also called **area coordinates** $L_1$, $L_2$, $L_3$ (or barycentric coordinates). A point inside the triangle has $L_1 + L_2 + L_3 = 1$.

---

## The B Matrix for CST

The B matrix maps nodal displacements to strains. For a 2D element with DOFs $[u_1, v_1, u_2, v_2, u_3, v_3]$:

$$\{\varepsilon\} = \{\varepsilon_x,\ \varepsilon_y,\ \gamma_{xy}\} = [B]\{u_e\}$$

$$B = \frac{1}{2A} \begin{bmatrix} b_1 & 0 & b_2 & 0 & b_3 & 0 \\ 0 & c_1 & 0 & c_2 & 0 & c_3 \\ c_1 & b_1 & c_2 & b_2 & c_3 & b_3 \end{bmatrix}$$

Note: B is **constant** for a CST element (doesn't depend on x or y). That's why the strain is constant inside each element. Good: fast to compute. Bad: poor accuracy, need fine mesh.

```python
def cst_B_matrix(coords):
    """
    coords: (3,2) array [[x1,y1],[x2,y2],[x3,y3]]
    Returns: B (3x6) and area A
    """
    x = coords[:, 0]; y = coords[:, 1]
    A = 0.5 * abs((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]))
    b = [y[1]-y[2], y[2]-y[0], y[0]-y[1]]
    c = [x[2]-x[1], x[0]-x[2], x[1]-x[0]]
    B = (1/(2*A)) * np.array([
        [b[0],    0, b[1],    0, b[2],    0],
        [   0, c[0],    0, c[1],    0, c[2]],
        [c[0], b[0], c[1], b[1], c[2], b[2]]
    ])
    return B, A
```

---

## The Element Stiffness Matrix

```python
def cst_stiffness(coords, D, t=1.0):
    """
    coords: (3,2) node coordinates
    D: 3x3 constitutive matrix (plane stress or strain)
    t: thickness (default 1.0 for unit thickness)
    Returns: ke (6x6) element stiffness
    """
    B, A = cst_B_matrix(coords)
    ke = t * A * (B.T @ D @ B)   # constant B → no integration needed
    return ke
```

Because B is constant, the integral reduces to:

$$k_e = t\, A\, B^T D B$$

No Gauss quadrature needed — this is the main simplicity of the CST.

---

## Worked Example: Single CST Element

```python
import numpy as np
import matplotlib.pyplot as plt

E  = 200e9; nu = 0.3; t = 0.01   # thickness 10mm

# Node coordinates (m)
coords = np.array([[0.0, 0.0],
                   [1.0, 0.0],
                   [0.5, 1.0]])

D = D_plane_stress(E, nu)
B, A = cst_B_matrix(coords)
ke = cst_stiffness(coords, D, t)

print(f"Triangle area: {A:.4f} m²")
print(f"ke shape: {ke.shape}")
print(f"ke diagonal (stiffness): {np.diag(ke)/1e6:.2f} MN/m")

# Apply load: pull node 2 in x-direction
# DOFs: [u1,v1, u2,v2, u3,v3] = [0,1, 2,3, 4,5]
K = ke.copy()
F = np.zeros(6)
F[4] = 10000.0   # 10 kN at node 2, x-direction

# BC: fix node 0 (DOFs 0,1) and node 1 y-DOF (DOF 3)
constrained = [0, 1, 3]
free = [i for i in range(6) if i not in constrained]

u_free = np.linalg.solve(K[np.ix_(free, free)], F[free])
u = np.zeros(6)
u[free] = u_free

print("\nDisplacements [mm]:")
nodes_labels = ['Node 0', 'Node 0', 'Node 1', 'Node 1', 'Node 2', 'Node 2']
dirs = ['ux','uy','ux','uy','ux','uy']
for i, (lab, d) in enumerate(zip(nodes_labels, dirs)):
    print(f"  {lab} {d}: {u[i]*1000:.4f} mm")

# Stress recovery
u_e = u
strain = B @ u_e
stress = D @ strain
print(f"\nStrain: εx={strain[0]:.4e}, εy={strain[1]:.4e}, γxy={strain[2]:.4e}")
print(f"Stress: σx={stress[0]/1e6:.2f}, σy={stress[1]/1e6:.2f}, τxy={stress[2]/1e6:.2f} MPa")

# Von Mises
sx, sy, txy = stress
vm = np.sqrt(sx**2 - sx*sy + sy**2 + 3*txy**2)
print(f"Von Mises: {vm/1e6:.2f} MPa")
```

---

## Teach-Back Prompt

> "Why is the CST called 'constant strain triangle'? What does it mean physically, and what is its limitation? Under what condition would one CST element give the exact answer?"

---

## Key Takeaways

- CST has 3 nodes, 6 DOFs (2 per node: u and v). The stiffness matrix is $6\times6$.
- The B matrix is **constant** inside the element — strain doesn't vary within a CST.
- $k_e = t\, A\, B^T D B$ — no integration needed because B is constant.
- Stress recovery: $\varepsilon = B\, u_e$, $\sigma = D\varepsilon$, then Von Mises $= \sqrt{\sigma_x^2 - \sigma_x\sigma_y + \sigma_y^2 + 3\tau_{xy}^2}$.
- The CST is only exact for problems with uniform strain fields. For varying strain, use many small elements.
