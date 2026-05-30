# Lesson 3.4 — Numerical Integration: Gauss Quadrature and the Q4 Element

## The Plain-English Hook

For Q4 elements (and any isoparametric element), B depends on $(\xi,\eta)$, so we can't integrate $\int B^T D B\, |\det J|\, d\xi\, d\eta$ analytically. We need numerical integration.

The naive approach: evaluate the integrand on a regular grid and sum. But there's a smarter way: **Gauss quadrature**. It chooses the integration points and weights very carefully so that a polynomial of degree $2n-1$ is integrated exactly with just $n$ points per direction. For Q4, 2 Gauss points per direction (4 total) integrate everything exactly for non-distorted elements.

Analogy: instead of taking the average of 100 equally-spaced samples across a function, Gauss quadrature uses 2 strategically chosen points that give the exact integral for any polynomial up to degree 3. It's like knowing exactly which two spots to measure to get the perfect average.

---

## Gauss Points and Weights

For 1D Gauss quadrature over $[-1, 1]$:

| n points | Points $\xi_i$ | Weights $w_i$ |
|----------|-----------|-----------|
| 1 | 0 | 2 |
| 2 | $\pm 1/\sqrt{3} \approx \pm 0.5774$ | 1, 1 |
| 3 | $0,\ \pm\sqrt{3/5}$ | 8/9, 5/9, 5/9 |

For 2D: use tensor product of 1D rules.

```python
def gauss_points_2d(n=2):
    """
    n×n Gauss points for 2D integration over [-1,1]×[-1,1].
    Returns: points (n²,2), weights (n²,)
    """
    if n == 1:
        pts1d = [0.0]; w1d = [2.0]
    elif n == 2:
        g = 1.0 / np.sqrt(3)
        pts1d = [-g, g]; w1d = [1.0, 1.0]
    elif n == 3:
        g = np.sqrt(3.0/5.0)
        pts1d = [-g, 0, g]; w1d = [5/9, 8/9, 5/9]

    points = []; weights = []
    for xi, wi in zip(pts1d, w1d):
        for eta, wj in zip(pts1d, w1d):
            points.append([xi, eta])
            weights.append(wi * wj)
    return np.array(points), np.array(weights)
```

---

## Q4 Element Stiffness via Gauss Integration

```python
def Q4_stiffness(coords, D, t=1.0, n_gauss=2):
    """
    coords: (4,2) node coordinates (in CCW order)
    D: 3×3 constitutive matrix
    t: thickness
    Returns: ke (8×8)
    """
    gp, gw = gauss_points_2d(n_gauss)
    ke = np.zeros((8, 8))

    for (xi, eta), w in zip(gp, gw):
        B, detJ = Q4_B_matrix(xi, eta, coords)
        ke += w * t * detJ * (B.T @ D @ B)

    return ke
```

That's it. The integral $\iint B^T D B\, t\, |J|\, d\xi\, d\eta$ becomes a weighted sum over Gauss points:

$$k_e = \sum_i w_i\, t\, |\det J(\xi_i, \eta_i)|\, B^T(\xi_i,\eta_i)\, D\, B(\xi_i,\eta_i)$$

---

## Full Q4 Solver

```python
import numpy as np

def assemble_Q4_mesh(nodes, elements, D, t=1.0):
    n_dof = 2 * len(nodes)
    K = np.zeros((n_dof, n_dof))

    for elem_nodes in elements:
        coords = nodes[elem_nodes]                   # (4,2) coords
        ke = Q4_stiffness(coords, D, t)
        dofs = np.array([[2*n, 2*n+1] for n in elem_nodes]).flatten()
        K[np.ix_(dofs, dofs)] += ke

    return K

# Example: 2x1 mesh of Q4 elements (1 element)
nodes = np.array([[0.0, 0.0],
                  [1.0, 0.0],
                  [1.0, 0.5],
                  [0.0, 0.5]])

elements = [np.array([0, 1, 2, 3])]  # CCW node order

E = 200e9; nu = 0.3; t = 0.01
D = D_plane_stress(E, nu)

K = assemble_Q4_mesh(nodes, elements, D, t)
F = np.zeros(8)
F[2] = 1000.0   # pull node 1 in x-direction

# Fix left edge: nodes 0 and 3 (DOFs 0,1 and 6,7)
constrained = [0, 1, 6, 7]
free = [i for i in range(8) if i not in constrained]

u_free = np.linalg.solve(K[np.ix_(free, free)], F[free])
u = np.zeros(8)
u[free] = u_free

print("Displacements [mm]:")
for i, (x, y) in enumerate(nodes):
    print(f"  Node {i} ({x:.1f},{y:.1f}): ux={u[2*i]*1000:.4f}, uy={u[2*i+1]*1000:.4f}")
```

---

## CST vs Q4 — When to Use Which

| Feature | CST | Q4 |
|---------|-----|-----|
| Nodes per element | 3 | 4 |
| DOFs per element | 6 | 8 |
| Strain variation | Constant | Linear |
| Accuracy | Low (needs fine mesh) | Better |
| Integration | Analytic (no quadrature) | Gauss quadrature |
| Meshing | Easier for complex geometry | Harder for curves |
| Common use | Learning, simple shapes | Production 2D analyses |

---

## Teach-Back Prompt

> "Explain Gauss quadrature to me using the analogy of tasting soup. How many spoons do you need to taste to get an accurate idea of the whole pot? Why does the position of the taste matter more than having many tastes?"

---

## Key Takeaways

- Gauss quadrature evaluates an integral as a weighted sum at optimally chosen points: $\int f \approx \sum_i w_i\, f(\xi_i, \eta_i)$.
- $2\times2$ Gauss rule (4 points) integrates Q4 stiffness exactly for parallelogram shapes.
- The Q4 stiffness loop: for each Gauss point, compute B and $\det(J)$, accumulate $w\, t\, \det J\, B^T D B$.
- CST is first-order accurate (constant strain). Q4 is second-order accurate (linear strain variation). Q4 is always preferred in production.
- For heavily distorted elements, use more Gauss points. $\det(J) < 0$ means inverted element — fix the mesh.
