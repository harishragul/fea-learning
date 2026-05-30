# Module 01 Exercises — Foundations

## Exercise 1A: Two-Spring System from Scratch

Build a 2-spring series system without looking at any lesson code.

**Setup:** Node 0 fixed. Spring k1=300 N/m connects nodes 0–1. Spring k2=500 N/m connects nodes 1–2. Force F=75 N applied at node 2.

**Tasks:**

1. Write the 3×3 global stiffness matrix K by hand. Verify it's symmetric.
2. Apply BC (node 0 fixed) using the elimination method.
3. Solve for displacements u1 and u2.
4. Compute reaction force at node 0.
5. Verify equilibrium: reaction + applied force = 0.

**Expected:** u1 ≈ 0.100 m, u2 ≈ 0.250 m, reaction = -75 N.

```python
import numpy as np
# Your code here
```

---

## Exercise 1B: Stiffness Matrix Visualisation

```python
import numpy as np
import matplotlib.pyplot as plt

# Build a 5-spring chain: node 0 fixed, node 5 loaded
k_values = [100, 200, 150, 300, 250]   # N/m

# Assemble 6×6 K matrix
# Plot K as a heatmap: plt.imshow(K, ...)
# What pattern do you see? Why is K tridiagonal?
```

**Question:** In the heatmap, all entries beyond the first off-diagonal are zero. Explain *why* this is true for a chain of springs. What physical property of the system causes this sparsity?

---

## Exercise 1C: Build a 1D FEM Solver for the Poisson Equation

This is the capstone exercise for Lessons 1.5–1.7. Build the full pipeline from weak form to convergence plot entirely from scratch.

**Problem:** Solve `-u'' = f(x)` on `[0,1]` with `u(0) = u(1) = 0`.

Use `f(x) = π² sin(πx)` so the exact solution is `u(x) = sin(πx)`.

**Tasks:**

1. **Weak form (pen and paper first):** Derive `∫₀¹ u'v' dx = ∫₀¹ fv dx` from the strong form. Show every step. Identify the bilinear form `a(u,v)` and linear form `L(v)`.
2. **Basis functions:** Write a function `hat(x, xi, h)` that returns the P1 hat function centred at `xi`. Plot all interior hat functions for `n=5` on one figure.
3. **Stiffness matrix:** Assemble `K` by computing `Kij = ∫ φi'φj' dx` analytically (each integral is either `1/h`, `-1/h`, or 0). Verify K is symmetric and tridiagonal.
4. **Load vector:** Assemble `F` by computing `Fj = ∫ f(x) φj(x) dx` numerically (use `scipy.integrate.quad` per element).
5. **Apply BCs and solve:** Eliminate DOFs 0 and N. Solve the interior system.
6. **Plot:** FEM solution vs exact `sin(πx)` for `n = 4, 8, 16`.
7. **Convergence study:** For `n = 4, 8, 16, 32, 64`, compute the L² error `‖u - u_h‖_{L²}` and H¹ error `‖u' - u_h'‖_{L²}`. Plot both on a log-log scale. Measure the slopes — do they match O(h²) for L² and O(h) for H¹?

**Starter skeleton:**

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import quad

def solve_poisson_fem(n_elem):
    """
    Solve -u'' = pi^2 sin(pi*x) on [0,1] with u(0)=u(1)=0.
    Returns: nodes (n_elem+1,), u_h (n_elem+1,)
    """
    nodes = np.linspace(0, 1, n_elem + 1)
    h = 1.0 / n_elem
    n_dof = n_elem + 1

    K = np.zeros((n_dof, n_dof))
    F = np.zeros(n_dof)

    for e in range(n_elem):
        # Your code: element stiffness ke and load fe
        # Assemble into K and F
        pass

    # Your code: apply Dirichlet BCs and solve
    u = np.zeros(n_dof)
    return nodes, u

# --- Part 6: plot solutions ---
# --- Part 7: convergence ---
```

**Self-check:** If your L² slope is not close to 2.0 and H¹ slope not close to 1.0, find the bug before moving on. The most common mistakes are wrong hat-function derivatives, missing the factor of `1/h` in the stiffness, or not integrating the load vector accurately enough.
