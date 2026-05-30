# Lesson 7.1 — Geometric Nonlinearity: Large Deformation and Newton-Raphson

## The Plain-English Hook

All of Module 1–6 assumed **small deformations**: the deformed shape is so close to the undeformed shape that we can write $[K]\{u\} = \{F\}$ as a linear equation with a constant K. But what about a fishing rod bending into a large arc, or a rubber seal deforming significantly? The geometry changes so much that K itself depends on u — and we have a nonlinear problem.

The standard solution: **Newton-Raphson iteration** — make an initial guess, compute residual, improve, repeat until converged.

---

## The Nonlinear Problem

Nonlinear equilibrium:

$$R(u) = F_\text{int}(u) - F_\text{ext} = 0$$

Where $F_\text{int} = K(u)\,u$ — the stiffness depends on the current displacement.

**Newton-Raphson**:

1. Start with initial guess $u_0$
2. Compute residual $R(u_n) = F_\text{int}(u_n) - F_\text{ext}$
3. Compute tangent stiffness $K_T = \partial R/\partial u$
4. Solve: $K_T\,\Delta u = -R(u_n)$
5. Update: $u_{n+1} = u_n + \Delta u$
6. Check convergence: $\|R\| / \|F_\text{ext}\| < \text{tol}$
7. Repeat from 2 until converged

```python
def newton_raphson(K_tangent_fn, residual_fn, u0, F_ext, tol=1e-6, max_iter=20):
    u = u0.copy()
    for i in range(max_iter):
        R = residual_fn(u) - F_ext
        if np.linalg.norm(R) / (np.linalg.norm(F_ext) + 1e-20) < tol:
            print(f"Converged in {i} iterations")
            return u
        Kt = K_tangent_fn(u)
        delta_u = np.linalg.solve(Kt, -R)
        u = u + delta_u
        print(f"  Iter {i+1}: ||R||/||F|| = {np.linalg.norm(R)/np.linalg.norm(F_ext):.2e}")
    raise RuntimeError(f"Newton-Raphson did not converge in {max_iter} iterations")
```

---

## Load Stepping

For highly nonlinear problems, don't apply the full load at once. Use **incremental loading**:

```python
n_steps = 10
F_total = F_ext.copy()
u = np.zeros_like(F_ext)

for step in range(1, n_steps + 1):
    F_step = (step / n_steps) * F_total
    u = newton_raphson(K_tangent_fn, residual_fn, u, F_step)
    print(f"Step {step}/{n_steps}: tip displacement = {u[-1]*1000:.3f} mm")
```

---

## Geometric Nonlinearity in FEniCSx

For large deformations the Green-Lagrange strain replaces the small-strain tensor. Starting from the deformation gradient $F = I + \nabla u$, the right Cauchy-Green tensor is $C = F^T F$, and the Green-Lagrange strain is

$$E = \tfrac{1}{2}(C - I)$$

```python
from dolfinx import mesh, fem
from dolfinx.fem.petsc import NonlinearProblem
from dolfinx.nls.petsc import NewtonSolver
from ufl import *
from mpi4py import MPI

domain = mesh.create_rectangle(MPI.COMM_WORLD, [[0,0],[1,0.1]], [20,4])
V = fem.functionspace(domain, ("Lagrange", 2, (2,)))
u = fem.Function(V)   # solution (not TrialFunction — nonlinear!)
v = TestFunction(V)

E_val = 200e9; nu = 0.3
mu  = fem.Constant(domain, E_val / (2*(1+nu)))
lam = fem.Constant(domain, E_val * nu / ((1+nu)*(1-2*nu)))

# Green-Lagrange strain (large deformation)
I   = Identity(2)
F   = I + grad(u)                   # deformation gradient
C   = F.T * F                       # right Cauchy-Green
E_strain = 0.5 * (C - I)           # Green-Lagrange strain
S   = lam * tr(E_strain) * I + 2*mu * E_strain  # 2nd Piola-Kirchhoff stress

# Weak form: ∫ S:δE dV - ∫ t·v dS = 0
psi = inner(S, E_strain)
F_form = derivative(psi * dx, u, v)   # or write explicitly

# ... add loads and BCs, then use NewtonSolver ...
```

---

## Teach-Back Prompt

> "Why does a large-deformation problem require iteration? Use the fishing rod analogy: why can't you predict the final shape from a single linear solve?"

---

## Key Takeaways

- Nonlinear FEA: K depends on u → can't solve directly. Use Newton-Raphson iteration.
- Residual = internal forces - external forces. NR drives this to zero.
- Tangent stiffness $K_T = \partial R/\partial u$ — linearisation of the residual at the current state.
- Load stepping + NR = standard strategy for convergence on highly nonlinear problems.
- In FEniCSx: use `NonlinearProblem` + `NewtonSolver` with Green-Lagrange strain $E = \tfrac{1}{2}(C - I)$ for large deformation.
