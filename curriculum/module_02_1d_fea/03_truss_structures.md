# Lesson 2.3 — Truss Structures: 2D Assembly and Coordinate Transformation

## The Plain-English Hook

So far our bars only stretch along the x-axis. Real trusses have members at all angles — think of a roof truss or a bridge. The challenge: each member has its own local axis (along the bar), but the global system uses one shared x-y coordinate system. How do you combine them?

The answer: **coordinate transformation**. Each bar's stiffness matrix is derived in its local frame, then rotated into the global frame before assembly. This is the same idea as rotating a picture on your phone — same object, different orientation.

---

## Local vs. Global Coordinates

A 2D bar element (truss member) has 2 nodes, each with 2 DOFs (x and y displacement):

```
Local:  [u1_local, u2_local]       (axial only)
Global: [u1x, u1y, u2x, u2y]      (x and y for both nodes)
```

The local displacement $u_\text{local}$ is the component of global displacement along the bar axis:

$$u_{1,\text{local}} = u_{1x}\cos\theta + u_{1y}\sin\theta$$

$$u_{2,\text{local}} = u_{2x}\cos\theta + u_{2y}\sin\theta$$

Where $\theta$ is the angle of the bar measured from the positive x-axis.

In matrix form: $\{u_\text{local}\} = [L]\{u_\text{global}\}$ where $L$ is the $2\times4$ transformation matrix.

---

## Derivation of 2D Truss Element Stiffness

```python
import numpy as np

def truss_element_stiffness(E, A, x1, y1, x2, y2):
    """
    2D truss element stiffness in global coordinates.
    Nodes: (x1,y1) and (x2,y2)
    Returns: 4×4 global stiffness matrix
    """
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    c = dx / L   # cos(θ)
    s = dy / L   # sin(θ)

    # Local stiffness (2×2): same as bar element
    k = E * A / L

    # Expand to global (4×4) using T @ k_local @ T^T
    # where T = [[c, s, 0, 0], [0, 0, c, s]]
    ke = k * np.array([
        [ c*c,  c*s, -c*c, -c*s],
        [ c*s,  s*s, -c*s, -s*s],
        [-c*c, -c*s,  c*c,  c*s],
        [-c*s, -s*s,  c*s,  s*s]
    ])
    return ke
```

**Why 4×4?** Because each node now has 2 DOFs (x and y), so 2 nodes → 4 DOFs per element.

---

## Assembly for a 2D Truss

Each element connects 2 nodes. In global indexing, node $i$ has DOFs $[2i,\ 2i+1]$ (x and y).

```python
def global_dofs(node_i, node_j):
    return [2*node_i, 2*node_i+1, 2*node_j, 2*node_j+1]

def assemble_truss(n_nodes, elements):
    n_dof = 2 * n_nodes
    K = np.zeros((n_dof, n_dof))
    for (node_i, node_j, E, A, x1, y1, x2, y2) in elements:
        ke = truss_element_stiffness(E, A, x1, y1, x2, y2)
        dofs = global_dofs(node_i, node_j)
        K[np.ix_(dofs, dofs)] += ke
    return K
```

---

## Worked Example: Simple 3-Bar Truss

```
    ●─────────●
    │\        │
    │  \      │
    │    \    │
    ●     \   ●
  (fixed)  \ (roller)
            ●
          (load)
```

Classic statically determinate truss — 3 nodes, 3 members:

```python
import numpy as np
import matplotlib.pyplot as plt

E = 200e9    # Pa (steel)
A = 1e-4     # m²

# Node coordinates (x, y)
nodes = np.array([
    [0.0, 1.0],   # node 0
    [1.0, 1.0],   # node 1
    [0.5, 0.0],   # node 2 — apex (load applied here)
])

# Elements: (node_i, node_j)
connectivity = [(0, 1), (0, 2), (1, 2)]

def truss_ke(E, A, ni, nj, nodes):
    x1, y1 = nodes[ni]; x2, y2 = nodes[nj]
    return truss_element_stiffness(E, A, x1, y1, x2, y2)

n_nodes = len(nodes)
n_dof   = 2 * n_nodes
K = np.zeros((n_dof, n_dof))

for (ni, nj) in connectivity:
    ke = truss_ke(E, A, ni, nj, nodes)
    dofs = [2*ni, 2*ni+1, 2*nj, 2*nj+1]
    K[np.ix_(dofs, dofs)] += ke

# Applied forces: 10 kN downward at apex (node 2)
F = np.zeros(n_dof)
F[2*2 + 1] = -10000.0   # Fy at node 2

# BCs:
#   node 0: pinned (both DOFs fixed)
#   node 1: roller (only y fixed)
constrained = [0, 1, 3]   # DOFs 0(x0), 1(y0), 3(y1)
free = [i for i in range(n_dof) if i not in constrained]

K_ff = K[np.ix_(free, free)]
F_f  = F[free]
u_f  = np.linalg.solve(K_ff, F_f)

u = np.zeros(n_dof)
u[free] = u_f
print("Displacements [mm]:")
for i in range(n_nodes):
    print(f"  Node {i}: ux={u[2*i]*1000:.4f}, uy={u[2*i+1]*1000:.4f}")

# Member forces
for ni, nj in connectivity:
    x1,y1 = nodes[ni]; x2,y2 = nodes[nj]
    dx=x2-x1; dy=y2-y1; L=np.sqrt(dx**2+dy**2)
    c=dx/L; s=dy/L
    ue = u[[2*ni, 2*ni+1, 2*nj, 2*nj+1]]
    delta_L = (-c, -s, c, s) @ ue
    strain = delta_L / L
    stress = E * strain
    force  = stress * A
    print(f"  Member ({ni},{nj}): F = {force:.1f} N ({'tension' if force>0 else 'compression'})")

# Plot
fig, ax = plt.subplots(figsize=(7, 5))
scale = 200
for ni, nj in connectivity:
    x = [nodes[ni,0], nodes[nj,0]]; y = [nodes[ni,1], nodes[nj,1]]
    xd = [nodes[ni,0]+u[2*ni]*scale, nodes[nj,0]+u[2*nj]*scale]
    yd = [nodes[ni,1]+u[2*ni+1]*scale, nodes[nj,1]+u[2*nj+1]*scale]
    ax.plot(x, y, 'b-o', lw=2, ms=8)
    ax.plot(xd, yd, 'r--o', lw=2, ms=8)
ax.arrow(nodes[2,0], nodes[2,1], 0, -0.08, head_width=0.03, color='green', lw=2)
ax.text(nodes[2,0]+0.05, nodes[2,1]-0.04, '10 kN', color='green')
ax.set_aspect('equal'); ax.set_title('2D Truss (blue=original, red=deformed ×200)')
plt.tight_layout(); plt.show()
```

---

## Teach-Back Prompt

> "Explain coordinate transformation in plain English. Why can't we just use the local 2×2 stiffness matrix directly in the global assembly?"

---

## Key Takeaways

- 2D truss elements have 4 DOFs (2 per node: x and y) — the 4×4 global stiffness matrix accounts for both.
- The transformation from local to global uses $c = \cos\theta$, $s = \sin\theta$ where $\theta$ is the bar angle.
- DOF numbering convention: node $i$ → DOFs $[2i,\ 2i+1]$. Stick to this consistently.
- Member forces: project global displacements onto the bar axis, compute strain, then $\sigma = E\varepsilon$ and $F = \sigma A$.
- Always check: sum of applied forces + reactions = 0 in both x and y.
