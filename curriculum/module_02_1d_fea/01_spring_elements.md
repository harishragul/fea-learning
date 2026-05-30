# Lesson 2.1 — Spring Elements: Stiffness, Assembly, and Boundary Conditions

## The Plain-English Hook

A spring is the simplest mechanical element you can imagine: push it, it pushes back. Pull it, it pulls back. The pushback force is proportional to how much you deform it: $F = k\,\delta$. That's Hooke's law, and it's the foundation of every FEA stiffness matrix ever written.

Now imagine a structure made of many springs connected end to end or in a network. You need to find how much every connection point (node) moves when you apply forces. That's the 1D spring FEA problem — and it has the exact same structure as a beam, a truss, a 3D solid. Spring networks are the training ground.

---

## The Single Spring Element

A spring element has:
- 2 nodes: left (node i) and right (node j)
- 1 DOF per node: axial displacement $u$
- Stiffness constant $k$

The element equilibrium equation:
```
[k  -k] {ui}   {fi}
[-k  k] {uj} = {fj}
```

In Python:
```python
def spring_stiffness(k):
    return k * np.array([[ 1, -1],
                          [-1,  1]])
```

**Why is the matrix like this?**
- If you fix $u_j = 0$ and pull $u_i$, the force at i is $k u_i$ (positive, resisting).
- The force at j is $-k u_i$ (negative — j gets pulled toward i).
- Symmetric because: the force i exerts on j equals and opposes the force j exerts on i.

---

## Two Springs in Series — Assembly

```
Fixed ──[k1]──●──[k2]──● →F
        node0   node1   node2
```

Three nodes, three DOFs. The global stiffness matrix:

$$K = \begin{bmatrix} k_1 & -k_1 & 0 \\ -k_1 & k_1+k_2 & -k_2 \\ 0 & -k_2 & k_2 \end{bmatrix}$$

Note how the middle row/column collects contributions from both springs. This is the **assembly** rule: overlapping DOFs sum.

```python
import numpy as np

k1, k2 = 200.0, 300.0   # N/m
F_applied = 150.0        # N at node 2

# Global stiffness (3×3)
K = np.zeros((3, 3))

# Spring 1 connects nodes 0-1
ke1 = spring_stiffness(k1)
dofs1 = [0, 1]
K[np.ix_(dofs1, dofs1)] += ke1

# Spring 2 connects nodes 1-2
ke2 = spring_stiffness(k2)
dofs2 = [1, 2]
K[np.ix_(dofs2, dofs2)] += ke2

print("Global K:\n", K)
```

---

## Boundary Conditions: Three Methods

### Method 1 — Elimination (recommended for learning)

Remove rows and columns of constrained DOFs:

```python
F = np.array([0.0, 0.0, F_applied])

constrained = [0]   # node 0 fixed
free = [i for i in range(3) if i not in constrained]

K_ff = K[np.ix_(free, free)]
F_f  = F[free]

u_free = np.linalg.solve(K_ff, F_f)

u = np.zeros(3)
u[free] = u_free
print("Displacements:", u)
```

### Method 2 — Penalty Method

Replace the constrained row/col diagonal with a very large number:

```python
penalty = 1e20
K_pen = K.copy()
K_pen[0, 0] = penalty
u_pen = np.linalg.solve(K_pen, F)
```

### Method 3 — Lagrange Multipliers

Adds constraint equations explicitly — used in FEniCSx for complex BCs.

---

## Reaction Forces

Once you have displacements, recover the reaction at the fixed node:

```python
reactions = K @ u     # Full system: gives F at every node
reaction_at_node0 = reactions[0]
print(f"Reaction at node 0: {reaction_at_node0:.2f} N")
# Should be -F_applied (equilibrium check)
```

---

## Full Worked Example: 3-Spring Network

```python
import numpy as np
import matplotlib.pyplot as plt

def spring_stiffness(k):
    return k * np.array([[ 1, -1], [-1,  1]])

def assemble(n_dof, spring_list):
    K = np.zeros((n_dof, n_dof))
    for (i, j, k) in spring_list:
        ke = spring_stiffness(k)
        dofs = [i, j]
        K[np.ix_(dofs, dofs)] += ke
    return K

def solve_with_bc(K, F, constrained_dofs, prescribed_values=None):
    n = len(F)
    free = [i for i in range(n) if i not in constrained_dofs]
    K_ff = K[np.ix_(free, free)]
    F_f  = F[free]
    if prescribed_values:
        for d, val in prescribed_values.items():
            F_f -= K[np.ix_(free, [d])][:, 0] * val
    u = np.zeros(n)
    u[free] = np.linalg.solve(K_ff, F_f)
    if prescribed_values:
        for d, val in prescribed_values.items():
            u[d] = val
    return u

# Springs: (node_i, node_j, k)
springs = [(0, 1, 200.0),
           (1, 2, 150.0),
           (2, 3, 300.0)]
F = np.array([0.0, 50.0, 0.0, -30.0])  # forces at nodes

K = assemble(4, springs)
u = solve_with_bc(K, F, constrained_dofs=[0, 3])  # fix both ends

print("Displacements:", u)
print("Reactions:", K @ u)

# Plot
positions = np.array([0.0, 1.0, 2.0, 3.0])
fig, ax = plt.subplots(figsize=(8, 3))
scale = 50.0
ax.plot(positions, np.zeros(4), 'k-o', ms=8, label='Original', lw=2)
ax.plot(positions + u * scale, np.ones(4)*0.05, 'r-o', ms=8, label=f'Deformed (×{scale})', lw=2)
for i, (x0, x1, ui) in enumerate(zip(positions, positions + u*scale, u)):
    ax.annotate('', xy=(x1, 0.05), xytext=(x0, 0),
                arrowprops=dict(arrowstyle='->', color='gray', lw=1))
ax.set_yticks([]); ax.legend(); ax.set_xlabel('Position (m)')
ax.set_title('3-Spring Network: Undeformed vs Deformed')
plt.tight_layout(); plt.show()
```

---

## Teach-Back Prompt

> "Explain why the middle row of a 3-spring K matrix has $k_1 + k_2$ on the diagonal. Where does that sum come from? Use the analogy of forces at that node."

---

## Key Takeaways

- A spring element has a 2×2 stiffness matrix $k \begin{bmatrix}1&-1\\-1&1\end{bmatrix}$ — symmetric, singular without BCs.
- **Assembly** = looping over elements and adding $k_e$ into the global $K$ at the right indices.
- Diagonal entries = sum of spring constants attached to that node. Off-diagonals = negative of shared spring constants.
- Three methods for BCs: elimination (clean, recommended), penalty (simple), Lagrange multipliers (for complex constraints).
- Always check equilibrium: `sum(K @ u) ≈ 0` and `reactions + applied forces = 0`.
