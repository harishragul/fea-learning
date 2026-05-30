# Lesson 4.4 — scikit-fem: Real Structural Problems

## The Plain-English Hook

You've built FEA solvers from scratch. Now it's time to use a production library. scikit-fem is a lightweight, Pythonic FEM library — close enough to the maths to stay transparent, powerful enough for real problems. It uses the same concepts you already know: basis functions, assembly, BCs, solve.

---

## scikit-fem Core API

```python
from skfem import *
from skfem.helpers import grad, dot, sym_grad, ddot, eye

# 1. Mesh
m = MeshTri.load('plate_hole.msh')     # triangular 2D mesh
# or: m = MeshTri.init_circle()        # unit disc
# or: m = MeshTet.load('bracket.msh')  # 3D tet mesh

# 2. Element + Basis
e = ElementTriP2()       # P2 triangle (quadratic — recommended)
basis = Basis(m, e)

# 3. Bilinear form (stiffness)
E_val = 200e9; nu = 0.3
mu  = E_val / (2*(1+nu))
lam = E_val*nu / ((1+nu)*(1-2*nu))

@BilinearForm
def stiffness(u, v, _):
    return 2*mu * ddot(sym_grad(u), sym_grad(v)) + lam * u.div * v.div

# 4. Linear form (body force or load)
@LinearForm
def body_force(v, _):
    return -9810.0 * 7800.0 * v[1]   # gravity in y, steel density

K = stiffness.assemble(basis)
f = body_force.assemble(basis)

# 5. Boundary conditions
# Fix left edge (physical group named "left")
left_dofs = basis.get_dofs('left').all()
u = solve(*condense(K, f, D=left_dofs))

# 6. Post-process: Von Mises stress
from skfem.visuals.matplotlib import plot, draw
sig = (2*mu * sym_grad(basis.interpolate(u))
       + lam * basis.interpolate(u).div * eye(2))
# ...
```

The bilinear form $a(u,v) = 2\mu\, \text{sym\_grad}(u) : \text{sym\_grad}(v) + \lambda\, (\nabla\cdot u)(\nabla\cdot v)$ is the weak form of linear elasticity, with Lamé constants $\mu = E/(2(1+\nu))$ and $\lambda = E\nu/((1+\nu)(1-2\nu))$.

---

## Complete 2D Structural Analysis

```python
from skfem import *
from skfem.helpers import sym_grad, ddot, eye
import numpy as np
import matplotlib.pyplot as plt

# Geometry: cantilever plate 2m × 0.5m
m = MeshQuad.init_symmetric()        # unit square
m = m.refined(3)                     # refine 3 times
m = MeshTri(*m._splitall())          # convert to triangles

# Scale to 2m × 0.5m
m.p[0] *= 2.0   # x: 0 to 2
m.p[1] *= 0.5   # y: 0 to 0.5

e = ElementTriP2()
basis = Basis(m, e)

E_val = 200e9; nu = 0.3
mu  = E_val / (2*(1+nu))
lam = E_val*nu / ((1+nu)*(1-2*nu))

@BilinearForm
def stiffness(u, v, _):
    return 2*mu * ddot(sym_grad(u), sym_grad(v)) + lam * u.div * v.div

@LinearForm
def tip_load(v, w):
    # Apply shear load at right edge (x ≈ 2)
    return 0.0 * v[0] + 0.0 * v[1]   # body forces only here

K = stiffness.assemble(basis)
f = np.zeros(K.shape[0])

# Neumann load: distribute 10kN over right edge
right_basis = FacetBasis(m, e, facets=m.facets_satisfying(lambda x: x[0] > 1.99))
@LinearForm
def right_load(v, _): return -1e4 * v[1]  # shear downward
f += right_load.assemble(right_basis)

# Dirichlet BC: fix left edge
left_dofs = m.dofs_satisfying(lambda x: x[0] < 0.01, e)
u_sol = solve(*condense(K, f, D=left_dofs))

# Plot
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
ax = axes[0]
draw(m, ax=ax)
ax.set_title('Mesh')

ax2 = axes[1]
plot(basis, u_sol[basis.nodal_dofs[1]], ax=ax2, colorbar=True, shading='gouraud')
ax2.set_title('Vertical displacement (m)')
plt.tight_layout()
plt.savefig('cantilever_plate.png', dpi=150)
plt.show()
```

---

## Teach-Back Prompt

> "In scikit-fem, what does `condense(K, f, D=fixed_dofs)` do? What is it equivalent to in our hand-written solver? What would happen if you forgot this step?"

---

## Key Takeaways

- scikit-fem: `Basis` + `BilinearForm` + `LinearForm` → assemble → `condense` + `solve`.
- `condense` = apply Dirichlet BCs by eliminating constrained DOFs (same as hand-coded elimination method).
- `FacetBasis` = integrate over element faces/edges — used for Neumann (force) boundary conditions.
- P2 elements (quadratic triangles) give much better accuracy than P1 at similar computational cost.
- scikit-fem is transparent: every operation maps directly to the mathematics you learned in Modules 2–3.
