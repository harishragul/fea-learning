# Lesson 4.1 — Euler-Bernoulli Beam Elements

## The Plain-English Hook

A bar element only stretches. A beam element can also bend. Think of a diving board: it deflects downward and rotates at the tip. To capture bending, each beam node needs two DOFs: **transverse displacement** ($v$) and **rotation** ($\theta$). This doubles the complexity but captures the physics of every beam, frame, and skeleton structure.

---

## Degrees of Freedom

For a 2-node Euler-Bernoulli beam element in 2D:

- Node i: $v_i$ (transverse deflection), $\theta_i$ (rotation = $dv/dx$)
- Node j: $v_j$, $\theta_j$
- 4 DOFs total per element

The displacement field uses **cubic Hermite polynomials** (not linear like the bar):

$$v(x) = N_1(x)\,v_1 + N_2(x)\,\theta_1 + N_3(x)\,v_2 + N_4(x)\,\theta_2$$

---

## Element Stiffness Matrix

For a beam of length $L$, Young's modulus $E$, and second moment of area $I$:

```python
import numpy as np

def beam_stiffness(E, I, L):
    """
    Euler-Bernoulli beam element stiffness matrix.
    DOF order: [v1, theta1, v2, theta2]
    """
    k = E * I / L**3
    return k * np.array([
        [ 12,   6*L,  -12,   6*L],
        [6*L, 4*L**2, -6*L, 2*L**2],
        [-12,  -6*L,   12,  -6*L],
        [6*L, 2*L**2, -6*L, 4*L**2]
    ])
```

The prefactor is $EI/L^3$. The $12$ terms resist transverse forces; the $4L^2$ terms resist moments.

---

## Worked Example: Cantilever Beam

```python
# Cantilever: fixed at left, tip load P at right
E = 200e9; I = 1e-6; L = 1.0; P = 1000.0

ke = beam_stiffness(E, I, L)

# DOFs: [v1, t1, v2, t2]. BC: v1=0, t1=0 (fixed end)
K = ke.copy()
F = np.array([0.0, 0.0, P, 0.0])

free = [2, 3]   # v2 and theta2 are free
u_free = np.linalg.solve(K[np.ix_(free, free)], F[free])

v_tip     = u_free[0]
theta_tip = u_free[1]

print(f"Tip deflection: {v_tip*1000:.4f} mm")
print(f"Tip rotation:   {np.degrees(theta_tip):.4f} deg")

# Analytical: v_tip = P*L³/(3*E*I)
v_anal = P * L**3 / (3 * E * I)
print(f"Analytical:     {v_anal*1000:.4f} mm")
```

The analytical tip deflection is $v_\text{tip} = PL^3/(3EI)$. A single Euler-Bernoulli beam element matches this exactly because cubic Hermite polynomials are the exact solution to the beam equation.

---

## Frame Elements (Combined Axial + Bending)

For a full 2D frame element, combine bar (axial) and beam (bending):

- 6 DOFs per element: $[u_1, v_1, \theta_1, u_2, v_2, \theta_2]$
- Stiffness matrix combines $EA/L$ (axial) and $EI$ terms (bending) on the block diagonal
- Coordinate transformation needed for inclined members (same T matrix as truss, extended to $6\times6$)

---

## Teach-Back Prompt

> "Why does a beam element need rotation as a DOF? What would happen if we only used transverse displacement like a bar element — what physics would we miss?"

---

## Key Takeaways

- Beam element has 4 DOFs: $[v_1, \theta_1, v_2, \theta_2]$. Stiffness matrix is $4\times4$.
- The $12$ terms resist transverse forces; the $4L^2$ terms resist moments; cross terms couple force and moment.
- For a single-element cantilever, FEA matches the analytical solution **exactly** because the cubic shape functions are exact for Euler-Bernoulli theory.
- Frame elements add axial DOFs, giving 6 DOFs per 2D element.
- Always check the sign convention: positive rotation = counterclockwise, positive displacement = upward.
