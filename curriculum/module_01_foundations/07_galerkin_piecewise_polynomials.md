# Lesson 1.7 — Galerkin Method and Piecewise Polynomials

## The Plain-English Hook

The weak form says: find $u \in H^1_0$ such that $a(u,v) = L(v)$ for all $v \in H^1_0$. But $H^1_0$ is an infinite-dimensional space — we can't work with infinitely many unknowns on a computer.

The **Galerkin method** is the big idea that makes FEA computable: replace the infinite-dimensional space $H^1_0$ with a finite-dimensional subspace $V_h$. Instead of searching over all functions, search over a finite set of carefully chosen **basis functions** — the **piecewise polynomials**.

Analogy: you want to describe any face using photographs. The exact face lives in a high-dimensional space. The Galerkin method says: build a finite collection of "basis faces" (eigenfaces), and approximate any face as a linear combination of those. FEA uses hat functions (or higher-order polynomials) as the basis faces for the displacement field.

---

## Step 1: The Finite-Dimensional Subspace $V_h$

Given a mesh with $N+1$ nodes at $x_0, x_1, \ldots, x_N$ (with $x_0=0$, $x_N=1$ on the boundary):

$$V_h = \text{span}\{\varphi_1, \varphi_2, \ldots, \varphi_{N-1}\}$$

where each $\varphi_i$ is a **hat function** (piecewise linear, equals 1 at node $i$, 0 at all other nodes).

$$\varphi_i(x) = \begin{cases} \dfrac{x - x_{i-1}}{h} & x \in [x_{i-1}, x_i] \\[6pt] \dfrac{x_{i+1} - x}{h} & x \in [x_i, x_{i+1}] \\[4pt] 0 & \text{otherwise} \end{cases}$$

Key properties:

- $\varphi_i(x_j) = \delta_{ij}$ (Kronecker delta — 1 if $i=j$, 0 otherwise)
- $\sum_i \varphi_i(x) = 1$ (partition of unity — the basis functions sum to 1 everywhere)
- $\varphi_i$ is continuous and piecewise linear → in $H^1_0$ ✓

```python
import numpy as np
import matplotlib.pyplot as plt

def hat_function(x, xi, h):
    """Hat function centred at xi with mesh size h."""
    return np.maximum(0, 1 - np.abs(x - xi) / h)

# Create a mesh: n+1 nodes, n elements
n = 6   # number of elements
nodes = np.linspace(0, 1, n+1)
h = 1 / n
x = np.linspace(0, 1, 500)

fig, ax = plt.subplots(figsize=(9, 3))
for i, xi in enumerate(nodes[1:-1], 1):   # interior nodes only (Dirichlet BC: skip endpoints)
    phi = hat_function(x, xi, h)
    ax.plot(x, phi, lw=2, label=f'φ_{i}')
    ax.plot(xi, 1, 'o', ms=6)

ax.set_title('Hat (basis) functions for P1 elements on a uniform mesh')
ax.set_xlabel('x'); ax.set_ylabel('φᵢ(x)')
ax.legend(loc='upper right', ncol=3, fontsize=8)
ax.grid(True, alpha=0.3)
plt.tight_layout(); plt.show()
```

---

## Step 2: The Galerkin Approximation

The approximate solution lives in $V_h$:

$$u_h(x) = \sum_i u_i\,\varphi_i(x) \quad \text{(sum over interior nodes)}$$

The unknowns $u_i$ are the nodal values — the coefficients of the basis functions. Finding them is the FEA problem.

**Galerkin condition:** The weak form must hold for all test functions in $V_h$:

> Find $u_h \in V_h$ such that $a(u_h, v_h) = L(v_h)$ for all $v_h \in V_h$.

Since any $v_h = \sum_j v_j\,\varphi_j$, it suffices to test with each basis function $\varphi_j$ individually:

$$a(u_h, \varphi_j) = L(\varphi_j) \quad \text{for } j = 1, 2, \ldots, N-1$$

---

## Step 3: From Integrals to the Stiffness Matrix

Substitute $u_h = \sum_i u_i\,\varphi_i$ and use linearity of $a(\cdot,\cdot)$:

$$\sum_i u_i\,a(\varphi_i, \varphi_j) = L(\varphi_j) \quad \text{for each } j$$

Let $K_{ij} = a(\varphi_i, \varphi_j)$ and $F_j = L(\varphi_j)$. Then:

$$[K]\{u\} = \{F\}$$

where:

$$K_{ij} = \int_0^1 \varphi_i'(x)\,\varphi_j'(x)\,dx \quad \text{(for 1D Poisson)}$$

$$F_j = \int_0^1 f(x)\,\varphi_j(x)\,dx$$

This is **exactly** how every FEA stiffness matrix is derived. The $K$ matrix is the Gram matrix of the basis functions under the bilinear form $a(\cdot,\cdot)$.

---

## Step 4: Computing the Stiffness Matrix Analytically

For uniform P1 (hat functions) with mesh size $h$:

$$K_{ii} = \int (\varphi_i')^2\,dx = \frac{2}{h} \quad \text{(two elements share this node)}$$

$$K_{i,i+1} = \int \varphi_i'\,\varphi_{i+1}'\,dx = -\frac{1}{h} \quad \text{(only one shared element)}$$

$$K_{ij} = 0 \quad \text{if } |i-j| > 1 \quad \text{(non-overlapping supports)}$$

The stiffness matrix for $N-1$ interior nodes is **tridiagonal**:

$$K = \frac{1}{h}\,\text{tridiag}(-1,\, 2,\, -1)$$

This is the FEM discretisation of $-d^2/dx^2$ — it produces the same matrix as the finite difference central difference scheme at a uniform grid! (They coincide for P1 FEM on uniform meshes.)

---

## Step 5: Full Python Implementation — 1D FEM Solver from Scratch

```python
import numpy as np
import matplotlib.pyplot as plt

def solve_1d_fem(f, n_elem, a=0, b=1, u_left=0, u_right=0):
    """
    Solve -u'' = f on [a,b] with Dirichlet BCs using P1 FEM.

    f: source function f(x)
    n_elem: number of elements
    Returns: nodes, solution u_h
    """
    nodes = np.linspace(a, b, n_elem + 1)
    h = (b - a) / n_elem
    n_dof = n_elem + 1   # total nodes including boundary

    # ── Assemble K (tridiagonal for P1 on uniform mesh) ─────────
    K = np.zeros((n_dof, n_dof))
    F = np.zeros(n_dof)

    for e in range(n_elem):
        x_L, x_R = nodes[e], nodes[e+1]
        h_e = x_R - x_L

        # Element stiffness for -u'' = f  (Poisson 1D)
        # ke = ∫_{x_L}^{x_R} φ'_i φ'_j dx
        ke = (1/h_e) * np.array([[ 1, -1],
                                   [-1,  1]])

        # Element load vector: fe = ∫ f φᵢ dx  (midpoint rule for simplicity)
        x_mid = (x_L + x_R) / 2
        fe = f(x_mid) * h_e / 2 * np.array([1, 1])

        # Assemble into global K and F
        dofs = [e, e+1]
        K[np.ix_(dofs, dofs)] += ke
        F[dofs] += fe

    # ── Apply Dirichlet BCs (elimination method) ─────────────────
    # Modify F for known BCs at nodes 0 and n_elem
    F -= K[:, 0] * u_left
    F -= K[:, -1] * u_right

    # Extract interior system
    interior = list(range(1, n_elem))
    K_int = K[np.ix_(interior, interior)]
    F_int = F[interior]

    # ── Solve ─────────────────────────────────────────────────────
    u_int = np.linalg.solve(K_int, F_int)

    u = np.zeros(n_dof)
    u[0] = u_left; u[-1] = u_right
    u[interior] = u_int

    return nodes, u


# ── Test: f(x) = π² sin(πx), exact u(x) = sin(πx) ───────────────
f = lambda x: np.pi**2 * np.sin(np.pi * x)
u_exact = lambda x: np.sin(np.pi * x)

fig, axes = plt.subplots(1, 2, figsize=(12, 4))

# Plot: FEM solution vs exact for different mesh sizes
for n in [4, 8, 16]:
    nodes, u_h = solve_1d_fem(f, n)
    axes[0].plot(nodes, u_h, 'o-', ms=4, label=f'FEM n={n}')

x_fine = np.linspace(0, 1, 500)
axes[0].plot(x_fine, u_exact(x_fine), 'k--', lw=2, label='Exact sin(πx)')
axes[0].set_title('FEM Solution vs Exact'); axes[0].legend(); axes[0].grid(True)

# Convergence study: H¹ error vs mesh size
n_list = [4, 8, 16, 32, 64]
errors_L2 = []; errors_H1 = []
for n in n_list:
    nodes, u_h = solve_1d_fem(f, n)
    h = 1 / n
    # Compute L² and H¹ errors (trapezoidal rule)
    u_ex = u_exact(nodes)
    L2_err = np.sqrt(np.trapz((u_h - u_ex)**2, nodes))
    # H¹ error: use element-wise derivative
    H1_sq = 0
    for e in range(n):
        dudx_h   = (u_h[e+1]   - u_h[e]) / h
        dudx_ex  = np.pi * np.cos(np.pi * (nodes[e] + h/2))
        H1_sq   += (dudx_h - dudx_ex)**2 * h
    errors_L2.append(L2_err)
    errors_H1.append(np.sqrt(H1_sq))

h_vals = [1/n for n in n_list]
axes[1].loglog(h_vals, errors_L2, 'o-', label='L² error (slope ≈ 2)')
axes[1].loglog(h_vals, errors_H1, 's-', label='H¹ error (slope ≈ 1)')
# Reference lines
axes[1].loglog(h_vals, [h**2 * 2 for h in h_vals], '--', color='gray', label='O(h²)')
axes[1].loglog(h_vals, [h**1 * 2 for h in h_vals], ':',  color='gray', label='O(h¹)')
axes[1].set_xlabel('Mesh size h'); axes[1].set_ylabel('Error')
axes[1].set_title('Convergence: P1 FEM on Poisson problem')
axes[1].legend(); axes[1].grid(True)

plt.tight_layout(); plt.savefig('galerkin_convergence.png', dpi=150); plt.show()

# Print convergence rates
print("h\t\tL² error\tH¹ error")
for h, eL2, eH1 in zip(h_vals, errors_L2, errors_H1):
    print(f"{h:.4f}\t\t{eL2:.2e}\t{eH1:.2e}")
```

Expected output:

- $L^2$ error decreases as $O(h^2)$ — slope ≈ 2 on log-log plot
- $H^1$ error decreases as $O(h^1)$ — slope ≈ 1 on log-log plot

This is Cea's lemma in action: the FEA error in $H^1$ is proportional to the best approximation error in $V_h$, which is $O(h)$ for P1 elements.

---

## The Galerkin Orthogonality Property

Subtracting the exact weak form from the discrete one:

$$a(u - u_h,\, v_h) = 0 \quad \text{for all } v_h \in V_h$$

The **error** $e = u - u_h$ is **orthogonal** to $V_h$ in the $a(\cdot,\cdot)$ inner product. This is the most important property of Galerkin methods.

Geometric picture: $u_h$ is the **orthogonal projection** of the true solution $u$ onto $V_h$ — in the energy inner product. This guarantees $u_h$ is the best possible approximation to $u$ in $V_h$ (Cea's lemma).

---

## Higher-Order Elements: P2, P3

P1 = hat functions (linear on each element). P2 = quadratic on each element. P3 = cubic.

For P2: each element has 3 nodes (two endpoints + one midpoint). Basis functions are quadratic Lagrange polynomials:

```python
def lagrange_P2(xi, node_xi, all_nodes):
    """
    Lagrange basis function for node node_xi among all_nodes.
    all_nodes: [x1, x2, x3] for a P2 element
    """
    L = 1.0
    for xj in all_nodes:
        if xj != node_xi:
            L *= (xi - xj) / (node_xi - xj)
    return L
```

Convergence rates for $P_k$ elements:

- $L^2$ error: $O(h^{k+1})$
- $H^1$ error: $O(h^k)$

P2 → $H^1$ error $= O(h^2)$ (vs $O(h)$ for P1). Same mesh, much better accuracy.

---

## The Galerkin Method Applied to Elasticity

Everything you've learned here applies directly to elasticity. The only change: the bilinear form becomes:

$$a(u, v) = \int \varepsilon(v) : D : \varepsilon(u)\,d\Omega \quad \text{(instead of } \int \nabla u \cdot \nabla v\,d\Omega\text{)}$$

where $\varepsilon(u) = \tfrac{1}{2}(\nabla u + \nabla u^T)$ (symmetric gradient = strain tensor).

The basis functions are now vector-valued (each node has DOFs for each spatial direction). The stiffness matrix is assembled the same way: $K_{ij} = a(\varphi_i, \varphi_j)$. This is exactly what the $B$ and $D$ matrices compute element by element.

---

## Teach-Back Prompt

> "Explain the Galerkin method in one paragraph — as if explaining to someone who knows calculus but has never heard of FEA. What does 'project onto a finite-dimensional subspace' mean? What are we searching for?"

Then run the convergence code and explain:

> "The $L^2$ error converges as $O(h^2)$ and $H^1$ error as $O(h)$. Why does halving $h$ improve $L^2$ by $4\times$ but $H^1$ only by $2\times$? What determines the convergence rate?"

---

## Key Takeaways

- The **Galerkin method**: replace the infinite-dimensional problem with a finite-dimensional one by restricting to $V_h = \text{span}\{\varphi_1,\ldots,\varphi_{N-1}\}$.
- **Piecewise polynomials** (hat functions) are the natural choice: they are in $H^1_0$, they are locally supported (sparse $K$), and they are easy to integrate.
- $K_{ij} = a(\varphi_i, \varphi_j)$ — the stiffness matrix is the Gram matrix of basis functions under the bilinear form.
- **Galerkin orthogonality**: the FEA error is orthogonal to $V_h$ in the energy inner product → $u_h$ is the best possible approximation to $u$ in $V_h$.
- **Convergence**: P1 → $H^1$ error $O(h)$, $L^2$ error $O(h^2)$. P2 → $O(h^2)$ in $H^1$.
- This entire framework applies to elasticity by replacing the scalar bilinear form with $\int \varepsilon(v):D:\varepsilon(u)$ — everything else is the same.
