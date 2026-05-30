# Lesson 1.2 — Math Prerequisites: Linear Algebra and the Variational Idea

## The Plain-English Hook

FEA uses two big mathematical ideas. The first you've almost certainly seen: **linear algebra** — vectors, matrices, solving $Ax = b$. The second sounds intimidating but is actually simple: the **variational principle** — the idea that nature is lazy and always chooses the configuration that minimises energy.

Think of a ball rolling into a bowl. It doesn't stop halfway up the side — it rolls to the bottom because that's the minimum energy state. Solids under load do the same thing: they deform to the shape that minimises the total potential energy stored in the system. FEA exploits this fact to turn the physics problem into a minimisation problem, which turns into a linear system.

---

## Part 1: Linear Algebra You Need

### Vectors and Matrices

A **vector** is just a list of numbers. In FEA, a displacement vector $u$ lists how much each node moves:
```
u = [u1, u2, u3, ...]  ← each entry = displacement of one DOF (degree of freedom)
```

A **matrix** is a table of numbers. The stiffness matrix $K$ relates forces to displacements:
```python
import numpy as np

K = np.array([[4, -2, 0],
              [-2, 3, -1],
              [0, -1, 1]])   # a 3×3 stiffness matrix

F = np.array([10, 0, -5])   # applied force vector

u = np.linalg.solve(K, F)   # solve K u = F
print(u)
```

### Matrix Properties You Must Know

| Property | What It Means | Why It Matters in FEA |
|----------|--------------|----------------------|
| Symmetric | `K[i,j] == K[j,i]` | Stiffness matrices are always symmetric — exploit this for efficiency |
| Positive Definite | All eigenvalues > 0 | K is PD when all BCs are applied — guarantees a unique solution |
| Sparse | Most entries are 0 | Elements only connect to neighbouring nodes → most of K is zero → use sparse solvers |
| Singular | det(K) = 0 | K is singular before BCs are applied (rigid body motion is possible) |

### Solving $K u = F$

```python
# Dense (small problems)
u = np.linalg.solve(K, F)

# Sparse (large problems — Module 06+)
from scipy.sparse.linalg import spsolve
from scipy.sparse import csr_matrix
u = spsolve(K_sparse, F)
```

---

## Part 2: Calculus of Variations — The Variational Idea

### The Principle of Minimum Potential Energy

For a linear elastic solid, the **total potential energy** is:

$$\Pi(u) = \frac{1}{2} \int \boldsymbol{\varepsilon}^T \boldsymbol{\sigma} \, dV - \int \mathbf{u}^T \mathbf{b} \, dV - \int \mathbf{u}^T \mathbf{t} \, dS$$

In plain English:
- The first term is energy stored in the deformed structure (like a compressed spring).
- The second and third terms are energy from external loads.

The actual displacement field $u$ is the one that makes $\Pi(u)$ stationary (minimum). This is the variational principle.

### The Weak Form

Mathematically, "make $\Pi$ stationary" means: for all test functions $v$ (virtual displacements):

$$\int \boldsymbol{\varepsilon}(v)^T \boldsymbol{\sigma}(u) \, dV = \int \mathbf{v}^T \mathbf{b} \, dV + \int \mathbf{v}^T \mathbf{t} \, dS$$

This is the **weak form** of the equilibrium equations. It's "weak" because it only requires the equation to hold in an averaged (integral) sense, not pointwise — which is much easier to discretise.

FEA discretises this weak form by choosing $u$ and $v$ from a finite-dimensional space of piecewise polynomials → this gives $[K]\{u\} = \{F\}$.

---

## Part 3: Index Notation (Optional but Useful)

FEA books use index notation extensively. Brief primer:

| Symbol | Meaning |
| ------ | ------- |
| $\sigma_{ij}$ | stress tensor ($i,j \in \{1,2,3\}$ for 3D) |
| $\varepsilon_{ij}$ | strain tensor |
| $u_i$ | displacement in direction $i$ |
| $(\cdot)_{,j}$ | partial derivative with respect to $x_j$ |

The three governing equations in index notation:

$$\sigma_{ij,j} + b_i = 0 \quad \text{(equilibrium — sum over repeated } j\text{)}$$

$$\varepsilon_{ij} = \tfrac{1}{2}(u_{i,j} + u_{j,i}) \quad \text{(strain-displacement)}$$

$$\sigma_{ij} = C_{ijkl}\,\varepsilon_{kl} \quad \text{(material law — sum over repeated } k,l\text{)}$$

You don't need to be fluent in this yet. It will appear in Modules 03–04 when we write B and D matrices.

---

## Python: Linear Algebra Warm-Up

Run this to verify your NumPy setup and refresh your intuition:

```python
import numpy as np

# 2-spring system:  k1 connects node 0-1, k2 connects node 1-2
# Node 0 fixed, load F applied at node 2
k1, k2 = 100.0, 200.0   # N/m
F_applied = 50.0         # N

# Global stiffness (before BCs) — 3 DOFs
K = np.array([[ k1,    -k1,     0  ],
              [-k1,  k1+k2,   -k2  ],
              [  0,    -k2,    k2  ]])

F = np.array([0.0, 0.0, F_applied])

print("K =\n", K)
print("F =", F)

# Apply BC: node 0 is fixed (u[0] = 0) — eliminate row/col 0
K_ff = K[1:, 1:]
F_f  = F[1:]

u_free = np.linalg.solve(K_ff, F_f)
u = np.array([0.0, u_free[0], u_free[1]])

print("\nDisplacements u =", u)
print("Node 2 displaces by:", u[2], "m")

# Verify: F = K u
print("K @ u =", K @ u, "  (should match F =", F, ")")
```

Expected: node 2 moves 0.75 m (F/(k1+k2 in series) ... verify this!).

---

## Teach-Back Prompt

> "Explain the variational principle to me using the ball-in-a-bowl analogy. Why does a structure settle into its deformed shape? What is it minimising?"

Then:
> "What would happen if we tried to solve $[K]\{u\} = \{F\}$ before applying boundary conditions? Why would K be singular?"

---

## Key Takeaways

- FEA requires only two mathematical ingredients: linear algebra ($K u = F$) and the variational principle (nature minimises potential energy).
- The stiffness matrix $K$ is always **symmetric** and **sparse**; exploit both properties.
- The **weak form** (variational form) is the mathematical foundation of FEA — it turns PDEs into the matrix equation.
- Before BCs are applied, $K$ is singular because rigid body motion is possible. BCs remove this singularity.
- You'll be able to derive everything in this course from energy minimisation + linear algebra.
