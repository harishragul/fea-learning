# Lesson 1.6 — Function Spaces, Sobolev Spaces, and Hilbert Spaces

## The Plain-English Hook

When you solve $[K]\{u\} = \{F\}$, you're looking for a vector $u$. But in the continuous problem, you're looking for a **function** $u(x)$. Not all functions are acceptable candidates — some are too rough, some blow up, some don't satisfy the BCs. The **function space** is the collection of all admissible candidate solutions.

Think of it like a job applicant pool. Not just anyone can apply — you need specific qualifications. For FEA, the "job requirements" are: the function must be square-integrable, its derivative must also be square-integrable, and it must satisfy the boundary conditions. The space of all functions meeting these requirements is called $H^1_0$ — the Sobolev space that FEA lives in.

Understanding this space isn't academic pedantry. It tells you:

- Why piecewise linear functions work (they're in $H^1_0$)
- Why discontinuous functions don't (they're not in $H^1_0$)
- What "convergence" means mathematically (approaching the true solution in a specific norm)
- Why some elements lock and others don't

---

## Part 1: The $L^2$ Space

The most basic function space. $L^2(\Omega)$ contains all functions that are **square-integrable** on $\Omega$:

$$L^2(\Omega) = \left\{ f : \Omega \to \mathbb{R} \;\middle|\; \int_\Omega |f(x)|^2\,dx < \infty \right\}$$

In plain English: the area under $f^2$ is finite. No blow-ups to infinity.

**Inner product on $L^2$:**

$$\langle f, g \rangle_{L^2} = \int_\Omega f(x)\,g(x)\,dx$$

**Norm on $L^2$:**

$$\|f\|_{L^2} = \sqrt{\langle f, f \rangle_{L^2}} = \sqrt{\int_\Omega |f|^2\,dx}$$

$L^2$ is a **Hilbert space** — a complete inner product space. "Complete" means: if a sequence of functions is getting closer and closer to each other (a Cauchy sequence), it converges to a limit that is also in $L^2$.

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

## Part 2: The $H^1$ Sobolev Space

$L^2$ is not enough for FEA. The weak form requires $u'$ to be integrable — but not every $L^2$ function has a well-defined derivative. Enter the **Sobolev space** $H^1$:

$$H^1(\Omega) = \left\{ u \in L^2(\Omega) \;\middle|\; u' \in L^2(\Omega) \right\}$$

In plain English: $H^1$ contains functions that are square-integrable AND have square-integrable first derivatives (in the **weak** sense).

**The key point:** $H^1$ allows functions that are **piecewise smooth** — they can have kinks (non-smooth corners) but not jumps.

```text
H¹ allows:    ╱╲ (kink — derivative exists almost everywhere)
H¹ forbids:   step function (jump — derivative is a Dirac delta, not L²)
```

**Inner product on $H^1$:**

$$\langle u, v \rangle_{H^1} = \int_\Omega \left( u\,v + u'\,v' \right) dx = \langle u, v \rangle_{L^2} + \langle u', v' \rangle_{L^2}$$

**$H^1$ norm:**

$$\|u\|_{H^1} = \sqrt{\|u\|^2_{L^2} + \|u'\|^2_{L^2}}$$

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

## Part 3: $H^1_0$ — Functions Satisfying Homogeneous Dirichlet BCs

For the Poisson problem with $u(0) = u(1) = 0$:

$$H^1_0(\Omega) = \left\{ u \in H^1(\Omega) \;\middle|\; u = 0 \text{ on } \partial\Omega \right\}$$

This is a **closed subspace** of $H^1$ — it inherits all the good properties (completeness, inner product) but adds the Dirichlet constraint.

The **Poincaré inequality** holds on $H^1_0$:

$$\|u\|_{L^2} \leq C\,\|u'\|_{L^2} \quad \text{for all } u \in H^1_0$$

This means: on $H^1_0$, the norm can be equivalently defined using only the gradient:

$$\|u\|_{H^1_0} = \|u'\|_{L^2} = \sqrt{\int_\Omega |u'|^2\,dx}$$

This is the **energy norm** — and it's the norm in which FEA approximations converge.

---

## Part 4: Why Hilbert Spaces Matter for FEA

A Hilbert space $H$ has an inner product that defines:

- **Distance** between functions (how close is our FEA solution to the exact one?)
- **Orthogonality** (the Galerkin method gives an orthogonal projection — see Lesson 1.7)
- **Best approximation** (the FEA solution is the closest possible in the energy norm)

The **Lax-Milgram theorem** is the foundation of well-posedness for FEA:

> If $a(\cdot,\cdot)$ is a bounded coercive bilinear form on a Hilbert space $H$, and $L(\cdot)$ is a bounded linear functional, then there exists a unique solution $u \in H$ such that $a(u,v) = L(v)$ for all $v \in H$.

In plain English: under mild conditions that are always satisfied for linear elastic FEA, the problem has exactly one solution.

**Coercivity** of $a(u,u)$:

$$a(u,u) \geq \alpha\,\|u\|^2_H \quad \text{for some } \alpha > 0$$

For the Poisson weak form: $a(u,u) = \int (u')^2\,dx = \|u'\|^2_{L^2}$ — this is positive whenever $u \neq 0$. ✓

---

## Part 5: Why This Explains FEA Behaviour

| Mathematical fact | Engineering consequence |
| --- | --- |
| FEA solution $u_h \in V_h \subset H^1_0$ | Displacements are continuous across elements (no gaps in the mesh) |
| Stresses $= D B u$ are in $L^2$ | Stresses can be discontinuous across elements — that's normal! |
| Galerkin orthogonality | FEA error is orthogonal to $V_h$ in energy norm |
| Poincaré inequality | The problem is well-posed without rigid body motion |
| Lax-Milgram | A unique displacement field always exists |
| $h \to 0$ convergence in $H^1$ | As you refine the mesh, FEA solution converges to exact |

**Why do stresses jump across elements?** Because stress = $D B u$ = derivative of displacement. Displacement is in $H^1$ (continuous). Its derivative is in $L^2$ (may be discontinuous). This is physically and mathematically correct — the FEA stress field is piecewise polynomial, and polynomials from adjacent elements won't match in general.

---

## Higher-Order Sobolev Spaces (Briefly)

| Space | Contains | Needed for |
| --- | --- | --- |
| $L^2(\Omega)$ | Square-integrable functions | Stresses, strains |
| $H^1(\Omega)$ | $u$ and $u'$ in $L^2$ | Displacements (Lagrange elements) |
| $H^2(\Omega)$ | $u$, $u'$, $u''$ all in $L^2$ | Euler-Bernoulli beam (requires $C^1$ continuity) |
| $H^s$ ($s < 1$) | Fractional Sobolev | Crack tip singularities |

**Beam elements** need $C^1$ continuity (continuous displacement AND rotation across elements) → requires $H^2$ formulation → Hermite polynomials.

**Standard solid/plate elements** only need $C^0$ continuity (displacement continuous but slope can jump) → $H^1$ formulation → Lagrange polynomials.

---

## Python: Visualise the Difference Between $L^2$ and $H^1$ Functions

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

> "Explain in plain English why a step function (like a boxcar) cannot be in $H^1$. What does 'the derivative must be square-integrable' mean physically? Use the plot to support your answer."

Then:

> "Why do we need $H^1$ for FEA specifically? Why isn't $L^2$ enough? What goes wrong in the weak form if $u$ is only in $L^2$?"

---

## Key Takeaways

- **$L^2(\Omega)$**: functions with finite squared integral. The weakest space in FEA.
- **$H^1(\Omega)$**: functions AND their derivatives in $L^2$. Allows kinks but not jumps.
- **$H^1_0(\Omega)$**: $H^1$ functions satisfying homogeneous Dirichlet BCs — the trial space for FEA.
- **Hilbert space**: complete inner product space — gives distance, orthogonality, best approximation.
- **Lax-Milgram theorem**: guarantees a unique solution to the FEA problem.
- Displacements live in $H^1$ (continuous) → elements must be $C^0$ (no gaps between elements).
- Stresses live in $L^2$ (can be discontinuous) → stress jumps across element boundaries are normal.
- Beam bending lives in $H^2$ → needs $C^1$ elements (Hermite polynomials, not Lagrange).
