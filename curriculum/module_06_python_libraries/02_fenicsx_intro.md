# Lesson 6.2 — FEniCSx: Installation, UFL, and Variational Forms

## The Plain-English Hook

FEniCSx (dolfinx) is the most powerful open-source FEM platform. Where scikit-fem stays close to matrix operations, FEniCSx lets you write variational forms almost verbatim from a textbook — in Python. The UFL (Unified Form Language) is a mini-language for expressing weak forms symbolically.

---

## Installation

```bash
# Recommended: conda (handles MPI, PETSc dependencies)
conda create -n fenicsx -c conda-forge fenics-dolfinx mpich petsc
conda activate fenicsx

# Or: Docker (no installation issues)
docker run -ti -v $(pwd):/root/shared dolfinx/dolfinx:stable

# Verify
python -c "import dolfinx; print(dolfinx.__version__)"
```

---

## FEniCSx Core Concepts

| Concept | FEniCSx | scikit-fem equivalent |
|---------|---------|----------------------|
| Mesh | `dolfinx.mesh.Mesh` | `skfem.Mesh*` |
| Function space | `fem.functionspace(mesh, ("Lagrange", k))` | `Basis(mesh, ElementTriPk())` |
| Trial/test functions | `TrialFunction(V)`, `TestFunction(V)` | implicit in `@BilinearForm` |
| Bilinear form | `a = dot(grad(u), grad(v)) * dx` | `@BilinearForm` |
| Assemble & solve | `LinearProblem(a, L, bcs).solve()` | `solve(*condense(...))` |

---

## Hello World: Poisson Equation

Solve: $-\nabla^2 u = 1$ on unit square, $u = 0$ on boundary.

```python
from dolfinx import mesh, fem
from dolfinx.fem.petsc import LinearProblem
from ufl import TrialFunction, TestFunction, grad, dot, dx
from mpi4py import MPI
import numpy as np

# Create mesh
domain = mesh.create_unit_square(MPI.COMM_WORLD, 32, 32)
V = fem.functionspace(domain, ("Lagrange", 1))

# Define variational problem
u = TrialFunction(V)
v = TestFunction(V)
a = dot(grad(u), grad(v)) * dx
L = fem.Constant(domain, 1.0) * v * dx

# Dirichlet BC: u = 0 on all boundaries
def all_boundary(x):
    return np.ones(x.shape[1], dtype=bool)

bc = fem.dirichletbc(
    fem.Constant(domain, 0.0),
    fem.locate_dofs_geometrical(V, all_boundary),
    V
)

# Solve
problem = LinearProblem(a, L, bcs=[bc])
uh = problem.solve()

# Output
print(f"Max |u|: {np.max(np.abs(uh.x.array)):.6f}")
```

---

## Linear Elasticity in FEniCSx

The strain and stress tensors are defined as $\varepsilon(u) = \text{sym}(\nabla u)$ and

$$\sigma(u) = \lambda\,\text{tr}(\varepsilon)\,I + 2\mu\,\varepsilon$$

where the Lamé constants are $\mu = E/(2(1+\nu))$ and $\lambda = E\nu/((1+\nu)(1-2\nu))$.

The bilinear form is $a(u,v) = \int \nabla u \cdot \nabla v\,d\Omega$ for the Poisson problem, and $a(u,v) = \int \sigma(u):\varepsilon(v)\,d\Omega$ for elasticity.

```python
from dolfinx import mesh, fem
from dolfinx.fem.petsc import LinearProblem
from ufl import (TrialFunction, TestFunction, grad, sym, tr,
                 Identity, inner, dx, ds, Constant)
from mpi4py import MPI
import numpy as np

domain = mesh.create_rectangle(MPI.COMM_WORLD,
                                [[0,0],[2,0.5]], [40,10])
V = fem.functionspace(domain, ("Lagrange", 2, (2,)))   # vector P2

u = TrialFunction(V); v = TestFunction(V)

E_val = 200e9; nu = 0.3
mu  = fem.Constant(domain, E_val / (2*(1+nu)))
lam = fem.Constant(domain, E_val*nu / ((1+nu)*(1-2*nu)))

def epsilon(u): return sym(grad(u))
def sigma(u):   return lam * tr(epsilon(u)) * Identity(2) + 2*mu * epsilon(u)

a = inner(sigma(u), epsilon(v)) * dx

# Tip load
T_load = fem.Constant(domain, np.array([0.0, -1e4]))
L_form = inner(T_load, v) * ds(2)   # ds(2) = right boundary

# Fix left edge
def left_edge(x): return np.isclose(x[0], 0)
bc = fem.dirichletbc(
    np.array([0.0, 0.0]),
    fem.locate_dofs_geometrical(V, left_edge),
    V
)

problem = LinearProblem(a, L_form, bcs=[bc])
uh = problem.solve()
print(f"Max displacement: {np.max(np.abs(uh.x.array))*1000:.4f} mm")
```

---

## Teach-Back Prompt

> "Compare writing `a = inner(sigma(u), epsilon(v)) * dx` in FEniCSx to assembling `Bᵀ D B dV` by hand. What does FEniCSx hide? What are the trade-offs?"

---

## Key Takeaways

- FEniCSx uses UFL to express variational forms symbolically — almost identical to textbook notation.
- `LinearProblem(a, L, bcs)` assembles, applies BCs, and solves in one call.
- Use `("Lagrange", 2, (2,))` for 2D vector problems (displacement = 2D vector).
- `dx` = volume integration, `ds` = boundary integration. Mark boundaries with mesh tags.
- FEniCSx is MPI-parallel out of the box — scales to large 3D problems on clusters.
