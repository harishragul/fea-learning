# Lesson 7.4 — Mesh Adaptivity and Error Estimation

## The Plain-English Hook

A fine mesh everywhere is wasteful. Near a stress concentration (a hole, a crack tip), you need many small elements. Far from it, coarse elements are fine. **Adaptive mesh refinement** (AMR) automatically puts resolution where it matters.

The idea: solve on coarse mesh → estimate error per element → refine elements with large error → repeat until converged.

---

## Error Indicators

The simplest error indicator: **stress jump** across element boundaries. In an exact solution, stress is continuous. In FEA with piecewise polynomials, stress jumps at element boundaries. Large jump = large error there.

```python
import numpy as np

def stress_jump_indicator(elements, stresses, mesh):
    """
    Simple error indicator: max stress difference across shared edges.
    Returns: eta (n_elements,) array of error estimates
    """
    eta = np.zeros(len(elements))
    for i, elem_i in enumerate(elements):
        sigma_i = stresses[i]
        for j, elem_j in enumerate(elements):
            if i == j: continue
            if shares_edge(elem_i, elem_j, mesh):
                eta[i] = max(eta[i], np.linalg.norm(sigma_i - stresses[j]))
    return eta
```

---

## Adaptive Refinement Loop

```python
def adaptive_solve(mesh, tol=0.01, max_iters=10):
    for iteration in range(max_iters):
        # Solve on current mesh
        u = solve_fea(mesh)

        # Estimate error per element
        eta = error_indicator(mesh, u)

        # Check global error
        global_error = np.sqrt(np.sum(eta**2))
        print(f"Iter {iteration+1}: {len(mesh.elements)} elements, "
              f"error = {global_error:.4f}")

        if global_error < tol:
            print("Converged!")
            return mesh, u

        # Refine elements with large error (top 20%)
        threshold = np.percentile(eta, 80)
        refine_marks = eta > threshold
        mesh = mesh.refine(refine_marks)

    print("Max iterations reached")
    return mesh, u
```

---

## scikit-fem Adaptive Refinement

```python
from skfem import *
from skfem.helpers import grad, dot

m = MeshTri.init_sqsymmetric()

for _ in range(5):
    e = ElementTriP1()
    basis = Basis(m, e)

    @BilinearForm
    def laplace(u, v, _): return dot(grad(u), grad(v))
    @LinearForm
    def rhs(v, _): return 1.0 * v

    K = laplace.assemble(basis)
    f = rhs.assemble(basis)
    u = solve(*condense(K, f, D=m.boundary_dofs()))

    # Refine elements near x=y=0.5 (peak solution)
    # (in practice: use error indicator)
    refine_criterion = (
        (m.p[0, m.t].mean(0) - 0.5)**2 +
        (m.p[1, m.t].mean(0) - 0.5)**2 < 0.1**2
    )
    m = m.refined(refine_criterion)
    print(f"Elements after refinement: {m.t.shape[1]}")
```

---

## Convergence Rates

| Element type   | Convergence rate (smooth problems)     |
|----------------|----------------------------------------|
| P1 (linear)    | $O(h^2)$: halve h, error /4            |
| P2 (quadratic) | $O(h^3)$: halve h, error /8            |
| Adaptive P1    | $O(N^{-1})$ in DOFs, nearly optimal    |

Plotting convergence:

```python
n_dofs = []; errors = []
# ... run with different mesh sizes ...
plt.loglog(n_dofs, errors, 'o-')
plt.xlabel('DOFs'); plt.ylabel('Error norm')
plt.title('Convergence Study'); plt.grid(True)
```

---

## Teach-Back Prompt

> "Why is adaptive refinement more efficient than uniform refinement? Use the analogy of photographing a painting — where do you need highest resolution and where is it wasted?"

---

## Key Takeaways

- Adaptive mesh refinement: refine where error is large, coarsen where error is small.
- Simple error indicator: stress jump across element boundaries.
- Convergence rate: P1 gives $O(h^2)$, P2 gives $O(h^3)$. Doubling elements ≠ doubling accuracy.
- Adaptive refinement achieves optimal accuracy per DOF — important for expensive 3D problems.
- scikit-fem: `m.refined(criterion)` refines specific elements. Repeat until global error < tolerance.
