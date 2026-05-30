# Lesson 1.5 — Strong Form and Weak Form

## The Plain-English Hook

There are two ways to write the same physics. The **strong form** says: "this equation must hold at every single point in the domain — exactly." The **weak form** says: "this equation needs to hold in an averaged, integral sense — over the whole domain." The strong form is demanding and exact. The weak form is forgiving and powerful.

Why does this matter? Because the strong form requires the solution to be twice differentiable everywhere — impossible for most realistic geometries and material distributions. The weak form only requires the solution to be once differentiable — a much easier bar to clear, and the one that allows piecewise polynomial approximations.

FEA lives entirely in the weak form world. Every element stiffness matrix you will ever write comes from converting a strong form PDE into a weak form integral.

---

## The Model Problem: 1D Poisson Equation

We'll use the simplest possible PDE as the running example throughout Lessons 1.5–1.7. The **1D Poisson equation** on the interval [0,1]:

**Strong form:**

$$-\frac{d^2u}{dx^2} = f(x) \quad \text{on } 0 < x < 1$$

$$u(0) = 0, \quad u(1) = 0$$

Physical meaning: $u$ is the temperature in a rod, $f(x)$ is a heat source. This is also the 1D version of structural FEA: $u$ is displacement, $f(x)$ is body force, $-d^2u/dx^2$ encodes the stiffness.

**Why is this called the "strong" form?** Because it requires $u$ to be twice differentiable at every point — a **strong** regularity requirement. If $f(x)$ jumps (say, a localised heat source), then $d^2u/dx^2$ jumps too, which means $u$ can't be a smooth classical solution everywhere.

---

## Deriving the Weak Form

### Step 1: Multiply by a test function

Introduce a **test function** $v(x)$ — any smooth function that satisfies $v(0) = v(1) = 0$ (same homogeneous BCs as $u$). Multiply both sides of the strong form by $v(x)$:

$$-v \cdot \frac{d^2u}{dx^2} = v \cdot f$$

### Step 2: Integrate over the domain

$$-\int_0^1 v \cdot \frac{d^2u}{dx^2}\,dx = \int_0^1 v \cdot f\,dx$$

### Step 3: Integrate by parts (the key step)

Left side: apply integration by parts — $\int v\,u''\,dx = [v\,u']_0^1 - \int v'\,u'\,dx$

$$-\left[v \cdot \frac{du}{dx}\right]_0^1 + \int_0^1 \frac{dv}{dx}\frac{du}{dx}\,dx = \int_0^1 v \cdot f\,dx$$

### Step 4: Apply boundary conditions

Since $v(0) = v(1) = 0$, the boundary term $\left[v \cdot \frac{du}{dx}\right]_0^1 = 0$. We get:

$$\int_0^1 \frac{dv}{dx}\frac{du}{dx}\,dx = \int_0^1 v \cdot f\,dx$$

This is the **weak form**. It only involves **first** derivatives of both $u$ and $v$ — not second derivatives. That's the whole point of the transformation.

---

## What Just Happened? (The Bridge)

Integration by parts moved one derivative from $u$ onto $v$. Instead of requiring $u''$ to exist everywhere (strong), we only need $u'$ and $v'$ to be integrable (weak). The "burden of smoothness" is shared between $u$ and $v$.

**Notation:** the weak form is often written as:

$$a(u, v) = L(v) \quad \text{for all } v \in V$$

where:

$$a(u, v) = \int_0^1 u'\,v'\,dx \quad \text{(bilinear form — left-hand side)}$$

$$L(v) = \int_0^1 f\,v\,dx \quad \text{(linear form — right-hand side)}$$

$$V = H^1_0(0,1) \quad \text{(the function space — see Lesson 1.6)}$$

$a(u,v)$ is called the **bilinear form** because it is linear in both $u$ and $v$. $L(v)$ is called the **linear form** (or linear functional) because it is linear in $v$.

---

## Types of Boundary Conditions

The integration by parts exposed a boundary term $\left[v \cdot \frac{du}{dx}\right]_0^1$. This reveals two fundamentally different types of BCs:

| Type | Name | Enforcement | How it enters the weak form |
|------|------|-------------|----------------------------|
| Prescribed $u$ | **Dirichlet (essential)** | Must be built into the function space $V$ | Disappears from integrals (boundary term = 0 by construction) |
| Prescribed $du/dx$ | **Neumann (natural)** | Appears automatically in the boundary term | Added to $L(v)$ when $du/dx \neq 0$ at boundary |

"Essential" means you must enforce it explicitly (eliminate those DOFs). "Natural" means it is naturally satisfied if you do nothing — it's the default "zero flux" condition.

**Neumann BC at $x=1$:** prescribed flux $\frac{du}{dx} = q$

The weak form becomes:

$$\int_0^1 u'\,v'\,dx = \int_0^1 f\,v\,dx + q \cdot v(1)$$

The boundary flux term $q \cdot v(1)$ appears automatically from the boundary term in the integration by parts.

---

## The Weak Form in 2D (for later)

For the 2D Poisson equation $-\nabla^2 u = f$ on $\Omega$:

**Strong form:**

$$-\frac{\partial^2 u}{\partial x^2} - \frac{\partial^2 u}{\partial y^2} = f$$

**Weak form:**

$$\iint_\Omega \nabla u \cdot \nabla v\,dA = \iint_\Omega f\,v\,dA + \int_{\Gamma_N} \frac{\partial u}{\partial n}\,v\,dS$$

For linear elasticity $-\nabla \cdot \sigma(u) = b$:

$$\iint \varepsilon(u) : D : \varepsilon(v)\,dA = \iint b \cdot v\,dA + \int_{\Gamma_N} t \cdot v\,dS$$

This is exactly $\int B^T D B\,dV$ that you'll see in Modules 2–4. The $B$ matrix contains the $\varepsilon(v)$ terms, $D$ is the material matrix.

---

## Python: Verify the Weak Form Numerically

Let's verify that the weak form integral equals the strong form integral for a known $u$:

```python
import numpy as np
from scipy.integrate import quad

# Known exact solution for f(x) = π² sin(πx): u(x) = sin(πx)
def u(x):      return np.sin(np.pi * x)
def u_prime(x): return np.pi * np.cos(np.pi * x)
def f(x):      return np.pi**2 * np.sin(np.pi * x)

# Test function: v(x) = x(1-x), v'(x) = 1 - 2x
def v(x):      return x * (1 - x)
def v_prime(x): return 1 - 2*x

# Strong form: -∫ v u'' dx (requires u'' = -π² sin(πx))
def u_second(x): return -(np.pi**2) * np.sin(np.pi * x)
strong_lhs, _ = quad(lambda x: -v(x) * u_second(x), 0, 1)

# Weak form LHS: ∫ u' v' dx
weak_lhs, _ = quad(lambda x: u_prime(x) * v_prime(x), 0, 1)

# RHS: ∫ f v dx
rhs, _ = quad(lambda x: f(x) * v(x), 0, 1)

print(f"Strong form LHS: {strong_lhs:.8f}")
print(f"Weak form LHS:   {weak_lhs:.8f}")
print(f"RHS (∫fv dx):    {rhs:.8f}")
print(f"Difference (strong vs weak LHS): {abs(strong_lhs - weak_lhs):.2e}")
print(f"LHS = RHS? {np.isclose(weak_lhs, rhs)}")
```

Both sides give the same number — that's the verification: the weak form IS the strong form, just written differently.

---

## Why the Weak Form Enables FEA

The strong form: $u''(x)$ must exist pointwise — rules out piecewise polynomials (their second derivatives are Dirac deltas at element boundaries!).

The weak form: only $u'(x)$ needs to be square-integrable — **piecewise linear functions have this property**. Their derivatives are piecewise constant — no issues at element boundaries in the integral sense.

This is why FEA uses piecewise polynomials. They live in the weak form world naturally.

---

## Teach-Back Prompt

> "Explain the step where we integrate by parts. What does it do? Why is it the most important step in deriving the weak form? Use an analogy — what is being 'transferred' from one function to the other?"

Then:

> "What is the difference between a Dirichlet and a Neumann BC? Which one is 'essential' and why is it called that? Where does the Neumann term appear in the weak form?"

---

## Key Takeaways

- The **strong form** is the PDE pointwise. Requires high smoothness. Not amenable to piecewise approximations.
- The **weak form** is derived by multiplying by a test function and integrating by parts. Requires only first derivatives.
- Integration by parts shifts one derivative from $u$ onto $v$ — the key step.
- Result: $a(u,v) = L(v)$ for all $v$ in the function space $V$.
- **Dirichlet BCs** are essential: you enforce them by restricting the function space.
- **Neumann BCs** are natural: they appear automatically as a boundary integral in $L(v)$.
- The structural FEA stiffness integral $\int B^T D B\,dV$ is exactly the bilinear form $a(u,v)$ for linear elasticity.
