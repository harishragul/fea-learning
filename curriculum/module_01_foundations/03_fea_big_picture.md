# Lesson 1.3 — The Big Picture: How FEA Actually Works

## The Plain-English Hook

Before writing a single line of Python, you need a mental movie of FEA from start to finish. Most students dive into code without this and get lost in details. This lesson gives you the film. Every later lesson zooms in on one scene.

Imagine you're stretching a rubber band. The rubber band is continuous — every point in the rubber is connected to its neighbours. The stretch at one point affects every other point. This is what makes PDEs hard: the solution at every point depends on the solution everywhere else, simultaneously.

FEA's solution: instead of dealing with "every point", deal with a finite number of special points (nodes). The field between nodes is approximated by smooth polynomial "blending" functions (shape functions). Now the problem has a finite number of unknowns instead of infinitely many.

---

## The Six Steps — In Detail

### Step 1: Mesh the Domain

The geometry is divided into **elements** connected at **nodes**.

- A 1D bar → divided into short segments (bar elements), each with 2 nodes.
- A 2D plate → divided into triangles or quads, each with 3–8 nodes.
- A 3D solid → divided into tetrahedra or hexahedra, each with 4–20 nodes.

```
1D:  o---o---o---o    (4 nodes, 3 elements)

2D:  o---o---o
     |\ |\ |\ |
     o--o--o--o
     |\ |\ |\ |
     o---o---o       (triangular mesh)

3D:  [imagine stacked boxes of cubes or tetrahedra]
```

The total number of unknowns = (number of nodes) × (DOFs per node).
- For 1D: 1 DOF per node (axial displacement).
- For 2D: 2 DOFs per node (x and y displacement).
- For 3D: 3 DOFs per node (x, y, z displacement).

### Step 2: Choose Element Shape Functions

Inside each element, the displacement is approximated as:

$$u(x) = N_1(x)\, u_1 + N_2(x)\, u_2 + \cdots = [N]\{u_e\}$$

The $N_i(x)$ are **shape functions** — they equal 1 at node $i$ and 0 at all other nodes. They "blend" smoothly between nodal values.

For a 2-node bar element of length $L$:

$$N_1(x) = 1 - x/L \qquad \text{(1 at left node, 0 at right node)}$$

$$N_2(x) = x/L \qquad \text{(0 at left node, 1 at right node)}$$

This is just linear interpolation. You already know how to do this.

### Step 3: Derive Element Stiffness Matrices

For each element, the stiffness matrix $k_e$ is derived from the variational principle:

$$k_e = \int B^T D B \, dV$$

Where:
- $B$ = the **B matrix** (strain-displacement matrix) = derivatives of shape functions
- $D$ = the **D matrix** (constitutive/material matrix) = $E$ for 1D, or the $3\times3$/$6\times6$ elasticity tensor for 2D/3D

For a 1D bar element:

$$B = dN/dx = [-1/L,\ 1/L] \qquad \text{(strain = } du/dx \approx (u_2-u_1)/L\text{)}$$

$$D = E \qquad \text{(Hooke's law: } \sigma = E\varepsilon\text{)}$$

$$k_e = \int B^T E B\, A\, dx = \frac{EA}{L} \begin{bmatrix} 1 & -1 \\ -1 & 1 \end{bmatrix}$$

This is the element stiffness matrix. Every element contributes one of these.

### Step 4: Assemble the Global Stiffness Matrix

Each element's $k_e$ is a small matrix. Assembly adds them all into the global $K$:

```
for each element e:
    get the DOF indices of its nodes: [dof_i, dof_j, ...]
    K[dof_i, dof_j, ...] += ke
```

This is just index-based addition. If two elements share a node, their stiffness contributions add up at that node's row/column.

```python
# Conceptual assembly
K = np.zeros((n_dof, n_dof))
for elem in elements:
    dofs = elem.global_dofs          # e.g. [2, 3]
    ke   = elem.stiffness_matrix()   # 2×2 matrix
    K[np.ix_(dofs, dofs)] += ke
```

### Step 5: Apply Boundary Conditions and Solve

Before solving, the system $K u = F$ is **singular** (K has no inverse) because the structure can move freely. Boundary conditions remove the rigid body modes:

**Dirichlet BC** (prescribed displacement): fix some DOFs to known values (usually 0).
- Remove the corresponding rows and columns from K and F.

**Neumann BC** (prescribed force): add the force value to the corresponding entry in F.
- Already included by construction.

```python
# Elimination method: keep only free (unconstrained) DOFs
free_dofs = [1, 2, 4]   # all DOFs except constrained ones
K_ff = K[np.ix_(free_dofs, free_dofs)]
F_f  = F[free_dofs]
u_f  = np.linalg.solve(K_ff, F_f)
```

### Step 6: Post-Process

From the nodal displacements $u$, recover physical quantities:

```python
# Strain at element level
epsilon = B @ u_element      # e.g. [exx, eyy, gxy] for 2D

# Stress
sigma = D @ epsilon          # [sxx, syy, txy]

# Von Mises stress (yield criterion)
sxx, syy, txy = sigma
vm = np.sqrt(sxx**2 - sxx*syy + syy**2 + 3*txy**2)
```

---

## Visual Summary

```
Geometry / CAD
    ↓  (meshing)
Mesh (nodes + elements)
    ↓  (shape functions + integration)
Element stiffness matrices [ke]
    ↓  (assembly)
Global K and F
    ↓  (apply BCs)
K_ff u_f = F_f
    ↓  (np.linalg.solve)
Displacements u
    ↓  (B @ u, D @ ε)
Strains ε, Stresses σ
    ↓  (matplotlib / ParaView)
Plots: deformed shape, stress contours
```

---

## Worked Example: 1-Element Bar

```python
import numpy as np
import matplotlib.pyplot as plt

# Material and geometry
E = 200e9   # Pa (steel)
A = 1e-4    # m² (cross-sectional area)
L = 1.0     # m (bar length)

# Element stiffness matrix (2 nodes, 1 element)
k = E * A / L
ke = k * np.array([[ 1, -1],
                    [-1,  1]])

# Global system (2 DOFs)
K = ke.copy()
F = np.array([0.0, 1000.0])   # 1000 N applied at node 1 (right end)

# Apply BC: node 0 is fixed (DOF 0 constrained)
free = [1]
K_ff = K[np.ix_(free, free)]
F_f  = F[free]

u_free = np.linalg.solve(K_ff, F_f)

u = np.zeros(2)
u[free] = u_free

print(f"Displacement at free end: {u[1]*1000:.4f} mm")

# Analytical check: u = F*L / (E*A)
u_analytical = 1000 * L / (E * A)
print(f"Analytical solution:      {u_analytical*1000:.4f} mm")

# Stress
strain = (u[1] - u[0]) / L
stress = E * strain
print(f"Stress: {stress/1e6:.2f} MPa")

# Plot
fig, ax = plt.subplots(1, 1, figsize=(8, 3))
ax.plot([0, L], [0, 0], 'k-o', linewidth=2, label='Undeformed')
scale = 1000
ax.plot([0, L + u[1]*scale], [0.05, 0.05], 'r-o', linewidth=2, label=f'Deformed (×{scale})')
ax.set_xlabel('Position (m)')
ax.set_title('1D Bar: Undeformed vs Deformed')
ax.legend()
plt.tight_layout()
plt.savefig('bar_deformation.png', dpi=150)
plt.show()
```

---

## Teach-Back Prompt

> "Walk me through the six FEA steps using the rubber band analogy. What happens at each step?"

Then:
> "What is a shape function? Explain it without using the word 'interpolation' — use an analogy instead."

---

## Key Takeaways

- FEA discretises a continuous field into nodal unknowns connected by **shape functions**.
- The core operation: $k_e = \int B^T D B \, dV$ — this maps displacements to strains ($B$), strains to stresses ($D$), then integrates to get stiffness.
- Assembly is just index-based summation: each element contributes to the rows/columns of its nodes.
- Boundary conditions make K invertible; without them, the problem has no unique solution.
- Post-processing (stress recovery) uses $\boldsymbol{\sigma} = D B u$ at the element level.
