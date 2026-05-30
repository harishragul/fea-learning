# Lesson 6.4 — scikit-fem vs FEniCSx: Choosing the Right Tool

## Decision Guide

| Criterion | scikit-fem | FEniCSx (dolfinx) |
|-----------|-----------|-------------------|
| Install complexity | `pip install scikit-fem` | conda + MPI + PETSc |
| Transparency | High — close to matrix operations | Medium — UFL abstracts assembly |
| Problem size | Up to ~10M DOFs on laptop | 100M+ DOFs with MPI on cluster |
| Speed | Fast for small-medium | Excellent for large (PETSc backend) |
| Learning curve | Low | Medium |
| 3D support | Yes | Yes |
| Parallel | No (single core) | Yes (MPI) |
| Nonlinear solvers | Manual | Built-in (Newton-Raphson) |
| Best for | Learning, 2D problems, quick analysis | Research, large 3D, coupled physics |

**Rule of thumb**: use scikit-fem for this course through Module 5. Switch to FEniCSx for Module 7 (nonlinear) and the capstone projects.

---

## Side-by-Side: Poisson Equation

### scikit-fem
```python
from skfem import *
from skfem.helpers import grad, dot

m = MeshTri.init_sqsymmetric().refined(4)
e = ElementTriP2()
basis = Basis(m, e)

@BilinearForm
def laplace(u, v, _): return dot(grad(u), grad(v))
@LinearForm
def rhs(v, _): return 1.0 * v

K = laplace.assemble(basis)
f = rhs.assemble(basis)
u = solve(*condense(K, f, D=m.boundary_dofs()))
```

### FEniCSx
```python
from dolfinx import mesh, fem
from dolfinx.fem.petsc import LinearProblem
from ufl import TrialFunction, TestFunction, grad, dot, dx
from mpi4py import MPI
import numpy as np

domain = mesh.create_unit_square(MPI.COMM_WORLD, 32, 32)
V = fem.functionspace(domain, ("Lagrange", 2))
u, v = TrialFunction(V), TestFunction(V)
a = dot(grad(u), grad(v)) * dx
L = fem.Constant(domain, 1.0) * v * dx

bc = fem.dirichletbc(fem.Constant(domain, 0.0),
                     fem.locate_dofs_geometrical(V,
                         lambda x: np.ones(x.shape[1], dtype=bool)), V)

uh = LinearProblem(a, L, bcs=[bc]).solve()
```

Both solve the same problem. scikit-fem is shorter for simple cases; FEniCSx scales better for complex physics.

---

## When to Use Each in This Course

| Module | Recommended |
|--------|------------|
| 01–03: Learning, from scratch | NumPy only |
| 04: Structural (2D/3D) | scikit-fem |
| 05: Thermal | scikit-fem |
| 06: Library overview | Both |
| 07: Nonlinear / dynamics | FEniCSx |
| 08: Capstone | Your choice |

---

## Teach-Back Prompt

> "If you had to pick one tool for a structural analysis of a 3D turbine blade — millions of elements, running on a supercomputer — which would you choose and why? What if it was a quick 2D plate-with-hole analysis on your laptop?"

---

## Key Takeaways

- scikit-fem: easy install, transparent, good for 2D and learning. Not parallel.
- FEniCSx: full PDE solver, parallel, production-grade. Steeper setup.
- Both use the same mathematical foundations you learned from scratch in Modules 1–3.
- For this course: scikit-fem through Module 6, FEniCSx for Module 7+.
- The best tool is the one you understand fully. Don't use FEniCSx as a black box.
