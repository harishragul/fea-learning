# Lesson 6.1 — scikit-fem Deep Dive: Mesh, Elements, Basis, Assembly

## Overview

scikit-fem is the most Pythonic production FEM library — close to the math, no boilerplate. This lesson covers the full API from mesh to post-processing.

---

## Mesh Types

```python
from skfem import *

# Built-in meshes
m = MeshTri.init_sqsymmetric()     # unit square, symmetric triangulation
m = MeshTri.init_circle(nrefs=3)   # unit disc, refined 3 times
m = MeshQuad()                     # unit square with quads
m = MeshTet.init_ball()            # 3D unit ball
m = MeshHex()                      # 3D unit cube, hex mesh

# Refinement
m = m.refined(3)      # uniform refinement (halve element size)
m = m.smoothed()      # Laplacian smoothing

# Inspect
print(m)              # summary: nodes, elements, boundary facets
print(m.p.shape)      # (2, n_nodes) for 2D
print(m.t.shape)      # (3, n_elements) for triangles
```

---

## Element Types

| skfem Element | Type | DOFs/node | Order |
|--------------|------|-----------|-------|
| `ElementTriP1` | Triangle | 1 | Linear |
| `ElementTriP2` | Triangle | 1+mid | Quadratic |
| `ElementQuad1` | Quad | 1 | Bilinear |
| `ElementTetP1` | Tet | 1 | Linear |
| `ElementTetP2` | Tet | 1+mid | Quadratic |
| `ElementVectorH1(ElementTriP2)` | Vector P2 | 2 | For elasticity |

For elasticity, always use `ElementVectorH1` to get vector-valued DOFs.

---

## Basis and Assembly

```python
from skfem import *
from skfem.helpers import grad, dot, sym_grad, ddot, eye

m = MeshTri.init_sqsymmetric().refined(3)
e = ElementVectorH1(ElementTriP2())   # vector quadratic for elasticity
basis = Basis(m, e)

E_val = 200e9; nu = 0.3
mu  = E_val / (2*(1+nu))
lam = E_val * nu / ((1+nu)*(1-2*nu))

@BilinearForm
def elasticity(u, v, _):
    return (2 * mu * ddot(sym_grad(u), sym_grad(v))
            + lam * u.div * v.div)

@LinearForm
def gravity(v, _):
    return -9810.0 * 7800.0 * v[1]   # downward body force

K = elasticity.assemble(basis)
f = gravity.assemble(basis)

# Boundary DOFs
bottom_dofs = basis.get_dofs(m.boundary_facets(lambda x: x[1] < 1e-10)).all()
u = solve(*condense(K, f, D=bottom_dofs))
```

---

## Post-Processing with scikit-fem

```python
import matplotlib.pyplot as plt
from skfem.visuals.matplotlib import plot, draw

# Displacement magnitude
disp_mag = np.linalg.norm(u[basis.nodal_dofs], axis=0)
fig, ax = plt.subplots()
plot(basis, disp_mag, ax=ax, colorbar=True, shading='gouraud')
ax.set_title('Displacement magnitude (m)')
plt.show()

# Stress recovery via interpolation
from skfem import LinearForm
@LinearForm
def von_mises_form(v, w):
    ...   # compute σ from u, then Von Mises

# Or use scipy/numpy to compute element stresses manually
```

---

## Sparse Solvers

For large problems (> ~10k DOFs), use sparse linear algebra:

```python
from scipy.sparse.linalg import spsolve
from skfem import condense

K_cond, f_cond, _, _ = condense(K, f, D=fixed_dofs, expand=True)
u = spsolve(K_cond, f_cond)
```

---

## Teach-Back Prompt

> "Compare scikit-fem's `BilinearForm` to what you wrote by hand in Module 3. What does the decorator hide? What does it still expose?"

---

## Key Takeaways

- scikit-fem is deliberately close to math: `BilinearForm` $= \int a(u,v)\,d\Omega$, `LinearForm` $= \int L(v)\,d\Omega$.
- `condense` = Dirichlet BC elimination. `FacetBasis` = integration over boundary for Neumann BCs.
- Use `ElementVectorH1` for elasticity to get proper vector DOFs.
- P2 elements give substantially better accuracy than P1 for the same mesh — default to P2 for production.
- scikit-fem returns sparse matrices by default — use `scipy.sparse.linalg.spsolve` for large problems.
