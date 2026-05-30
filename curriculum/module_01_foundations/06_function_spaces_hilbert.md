# Lesson 1.6 — Function Spaces, Sobolev Spaces, and Hilbert Spaces

## The Plain-English Hook

When you solve `[K]{u} = {F}`, you're looking for a vector `u`. But in the continuous problem, you're looking for a **function** `u(x)`. Not all functions are acceptable candidates — some are too rough, some blow up, some don't satisfy the BCs. The **function space** is the collection of all admissible candidate solutions.

Think of it like a job applicant pool. Not just anyone can apply — you need specific qualifications. For FEA, the "job requirements" are: the function must be square-integrable, its derivative must also be square-integrable, and it must satisfy the boundary conditions. The space of all functions meeting these requirements is called H¹₀ — the Sobolev space that FEA lives in.

Understanding this space isn't academic pedantry. It tells you:
- Why piecewise linear functions work (they're in H¹₀)
- Why discontinuous functions don't (they're not in H¹₀)
- What "convergence" means mathematically (approaching the true solution in a specific norm)
- Why some elements lock and others don't

---

## Part 1: The L² Space

The most basic function space. L²(Ω) contains all functions that are **square-integrable** on Ω:

```
L²(Ω) = { f : Ω → ℝ  |  ∫_Ω |f(x)|² dx < ∞ }
```

In plain English: the area under `f²` is finite. No blow-ups to infinity.

**Inner product on L²:**
```
(f, g)_{L²} = ∫_Ω f(x) g(x) dx
```

**Norm on L²:**
```
‖f‖_{L²} = √(f, f)_{L²} = √(∫_Ω |f|² dx)
```

L² is a **Hilbert space** — a complete inner product space. "Complete" means: if a sequence of functions is getting closer and closer to each other (a Cauchy sequence), it converges to a limit that is also in L².

```python
import numpy as np
from scipy.integrate import quad

# L² inner product and norm
def L2_inner(f, g, a=0, b=1):
    result, _ = quad(lambda x: f(x) * g(x), a, b)
    return result

def L2_norm(f, a=0, b=1):
    return np.sqrt(L2_inner(f, f, a, b))

# Example: f(x) = sin(πx), g(x) = sin(2πx)
f = lambda x: np.sin(np.pi * x)
g = lambda x: np.sin(2 * np.pi * x)

print(f"(f, g)_L² = {L2_inner(f, g):.6f}")   # ≈ 0 (orthogonal!)
print(f"‖f‖_L² = {L2_norm(f):.6f}")           # = 1/√2 ≈ 0.7071
```

---

## Part 2: The H¹ Sobolev Space

L² is not enough for FEA. The weak form requires `u'` to be integrable — but not every L² function has a well-defined derivative. Enter the **Sobolev space** H¹:

```
H¹(Ω) = { u ∈ L²(Ω)  |  u' ∈ L²(Ω) }
```

In plain English: H¹ contains functions that are square-integrable AND have square-integrable first derivatives (in the **weak** sense).

**The key point:** H¹ allows functions that are **piecewise smooth** — they can have kinks (non-smooth corners) but not jumps.

```
H¹ allows:    ╱╲ (kink — derivative exists almost everywhere)
H¹ forbids:   step function (jump — derivative is a Dirac delta, not L²)
```

**Inner product on H¹:**
```
(u, v)_{H¹} = ∫_Ω (u v  +  u' v') dx
            = (u, v)_{L²}  +  (u', v')_{L²}
```

**H¹ norm:**
```
‖u‖_{H¹} = √(‖u‖²_{L²} + ‖u'‖²_{L²})
```

```python
def H1_inner(u, u_prime, v, v_prime, a=0, b=1):
    L2_part, _ = quad(lambda x: u(x)*v(x), a, b)
    grad_part, _ = quad(lambda x: u_prime(x)*v_prime(x), a, b)
    return L2_part + grad_part

def H1_norm(u, u_prime, a=0, b=1):
    return np.sqrt(H1_inner(u, u_prime, u, u_prime, a, b))

# Piecewise linear function and its derivative
def u_hat(x):       return max(0, 1 - abs(x - 0.5) / 0.5)  # hat function
def u_hat_prime(x): return (-1/0.5 if x > 0.5 else 1/0.5) if 0 < x < 1 else 0

print(f"‖hat‖_H¹ = {H1_norm(u_hat, u_hat_prime):.4f}")
# Finite! Hat functions live in H¹
```

---

## Part 3: H¹₀ — Functions Satisfying Homogeneous Dirichlet BCs

For the Poisson problem with `u(0) = u(1) = 0`:

```
H¹₀(Ω) = { u ∈ H¹(Ω)  |  u = 0 on ∂Ω }
```

This is a **closed subspace** of H¹ — it inherits all the good properties (completeness, inner product) but adds the Dirichlet constraint.

The **Poincaré inequality** holds on H¹₀:
```
‖u‖_{L²} ≤ C ‖u'‖_{L²}    for all u ∈ H¹₀
```

This means: on H¹₀, the norm can be equivalently defined using only the gradient:
```
‖u‖_{H¹₀} = ‖u'‖_{L²} = √(∫_Ω |u'|² dx)
```

This is the **energy norm** — and it's the norm in which FEA approximations converge.

---

## Part 4: Why Hilbert Spaces Matter for FEA

A Hilbert space H has an inner product that defines:
- **Distance** between functions (how close is our FEA solution to the exact one?)
- **Orthogonality** (the Galerkin method gives an orthogonal projection — see Lesson 1.7)
- **Best approximation** (the FEA solution is the closest possible in the energy norm)

The **Lax-Milgram theorem** is the foundation of well-posedness for FEA:

```
If a(·,·) is a bounded coercive bilinear form on a Hilbert space H,
and L(·) is a bounded linear functional,
then there exists a unique solution u ∈ H such that a(u,v) = L(v) for all v ∈ H.
```

In plain English: under mild conditions that are always satisfied for linear elastic FEA, the problem has exactly one solution.

**Coercivity** of a(u,u):
```
a(u,u) ≥ α ‖u‖²_H    for some α > 0
```

For the Poisson weak form: `a(u,u) = ∫ (u')² dx = ‖u'‖²_{L²}` — this is positive whenever `u ≠ 0`. ✓

---

## Part 5: Why This Explains FEA Behaviour

| Mathematical fact | Engineering consequence |
|------------------|------------------------|
| FEA solution u_h ∈ V_h ⊂ H¹₀ | Displacements are continuous across elements (no gaps in the mesh) |
| Stresses = D B u are L²  | Stresses can be discontinuous across elements — that's normal! |
| Galerkin orthogonality | FEA error is orthogonal to V_h in energy norm |
| Poincaré inequality | The problem is well-posed without rigid body motion |
| Lax-Milgram | A unique displacement field always exists |
| h → 0 convergence in H¹ | As you refine the mesh, FEA solution converges to exact |

**Why do stresses jump across elements?** Because stress = D B u = derivative of displacement. Displacement is in H¹ (continuous). Its derivative is in L² (may be discontinuous). This is physically and mathematically correct — the FEA stress field is piecewise polynomial, and polynomials from adjacent elements won't match in general.

---

## Higher-Order Sobolev Spaces (Briefly)

| Space | Contains | Needed for |
|-------|----------|-----------|
| L²(Ω) | Square-integrable functions | Stresses, strains |
| H¹(Ω) | u and u' in L² | Displacements (Lagrange elements) |
| H²(Ω) | u, u', u'' all in L² | Euler-Bernoulli beam (requires C¹ continuity) |
| H^s (s < 1) | Fractional Sobolev | Crack tip singularities |

**Beam elements** need C¹ continuity (continuous displacement AND rotation across elements) → requires H² formulation → Hermite polynomials.

**Standard solid/plate elements** only need C⁰ continuity (displacement continuous but slope can jump) → H¹ formulation → Lagrange polynomials.

---

## Python: Visualise the Difference Between L² and H¹ Functions

```python
import numpy as np
import matplotlib.pyplot as plt

x = np.linspace(0, 1, 500)

# H¹ function: piecewise linear (kink at x=0.5, but continuous)
def hat(x): return np.maximum(0, 1 - np.abs(x - 0.5) / 0.3)

# NOT H¹: step function (discontinuous)
def step(x): return np.where(x < 0.5, 1.0, 0.0)

# Both are in L² (finite integral of square)
from scipy.integrate import quad
L2_hat  = np.sqrt(quad(lambda x: hat(x)**2,  0, 1)[0])
L2_step = np.sqrt(quad(lambda x: step(x)**2, 0, 1)[0])
print(f"‖hat‖_L² = {L2_hat:.4f}  ← in L²")
print(f"‖step‖_L² = {L2_step:.4f} ← in L²")

# Only hat is in H¹ (derivative is bounded in L²)
# Derivative of step is Dirac delta → NOT in L²
h = 1e-4
hat_prime  = np.gradient(hat(x), x)
step_prime = np.gradient(step(x), x)  # numerically blows up near 0.5

H1_hat  = np.sqrt(np.trapz(hat(x)**2 + hat_prime**2, x))
H1_step_norm = np.sqrt(np.trapz(step(x)**2 + step_prime**2, x))
print(f"\n‖hat‖_H¹  = {H1_hat:.4f}   ← in H¹ (piecewise linear)")
print(f"‖step‖_H¹ = {H1_step_norm:.1f}  ← NOT in H¹ (jump discontinuity → huge derivative)")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
ax1.plot(x, hat(x),  lw=2, label='Hat function (in H¹)')
ax1.plot(x, step(x), lw=2, label='Step function (NOT in H¹)')
ax1.set_title('Functions'); ax1.legend()
ax2.plot(x, hat_prime,  lw=2, label="Hat' (piecewise const — in L²)")
ax2.plot(x, np.clip(step_prime,-10,10), lw=2, label="Step' (spike — NOT in L²)")
ax2.set_title('Derivatives'); ax2.set_ylim(-10,10); ax2.legend()
plt.tight_layout(); plt.show()
```

---

## Teach-Back Prompt

> "Explain in plain English why a step function (like a boxcar) cannot be in H¹. What does 'the derivative must be square-integrable' mean physically? Use the plot to support your answer."

Then:

> "Why do we need H¹ for FEA specifically? Why isn't L² enough? What goes wrong in the weak form if u is only in L²?"

---

## Key Takeaways

- **L²(Ω)**: functions with finite squared integral. The weakest space in FEA.
- **H¹(Ω)**: functions AND their derivatives in L². Allows kinks but not jumps.
- **H¹₀(Ω)**: H¹ functions satisfying homogeneous Dirichlet BCs — the trial space for FEA.
- **Hilbert space**: complete inner product space — gives distance, orthogonality, best approximation.
- **Lax-Milgram theorem**: guarantees a unique solution to the FEA problem.
- Displacements live in H¹ (continuous) → elements must be C⁰ (no gaps between elements).
- Stresses live in L² (can be discontinuous) → stress jumps across element boundaries are normal.
- Beam bending lives in H² → needs C¹ elements (Hermite polynomials, not Lagrange).
