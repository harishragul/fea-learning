# Lesson 5.2 — Transient Thermal Analysis: Time Integration

## The Plain-English Hook

So far we've solved steady-state: temperature doesn't change with time. Real problems are often transient: a hot component cooling down, a weld heating up. The governing equation gains a time derivative:

$$\rho c_p \frac{\partial T}{\partial t} - \nabla\cdot(k\nabla T) = Q$$

FEA discretisation gives:

$$[C]\{\dot{T}\} + [K]\{T\} = \{F\}$$

Where $[C]$ is the **heat capacity matrix** — the thermal equivalent of the mass matrix in dynamics.

---

## The Heat Capacity (Mass) Matrix

```python
def thermal_capacity_cst(coords, rho, cp, t=1.0):
    """Consistent mass/capacity matrix for CST thermal element."""
    x = coords[:, 0]; y = coords[:, 1]
    A = 0.5 * abs((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]))
    # Consistent: Ce = rho*cp*A*t/12 * [[2,1,1],[1,2,1],[1,1,2]]
    Ce = (rho * cp * A * t / 12) * np.array([[2,1,1],[1,2,1],[1,1,2]])
    return Ce

def thermal_capacity_lumped(coords, rho, cp, t=1.0):
    """Lumped (diagonal) capacity matrix — simpler, often preferred."""
    x = coords[:, 0]; y = coords[:, 1]
    A = 0.5 * abs((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]))
    # Distribute capacity equally to 3 nodes
    C_node = rho * cp * A * t / 3
    return C_node * np.eye(3)
```

---

## Time Integration Schemes

Given $[C]\{\dot{T}\} + [K]\{T\} = \{F\}$, discretise in time with step $\Delta t$:

### Explicit (Forward Euler) — $\theta=0$

$$[C]\frac{T_{n+1} - T_n}{\Delta t} = F_n - [K]T_n$$

$$T_{n+1} = T_n + \Delta t\,C^{-1}(F_n - K T_n)$$

- Simple, no system solve per step.
- **Conditionally stable**: requires

$$\Delta t < \Delta t_\text{crit} \approx \frac{2\,\rho\,c_p\,L^2}{2k}$$

- Use lumped C (diagonal) so the "solve" is just elementwise division.

### Implicit (Backward Euler) — $\theta=1$

$$\left(\frac{[C]}{\Delta t} + [K]\right)T_{n+1} = \frac{[C]}{\Delta t}\,T_n + F_{n+1}$$

- Unconditionally stable — any $\Delta t$ works.
- Requires solving a linear system at each step (but same K structure throughout).

### Crank-Nicolson — $\theta=0.5$

$$\left(\frac{[C]}{\Delta t} + \frac{K}{2}\right)T_{n+1} = \left(\frac{[C]}{\Delta t} - \frac{K}{2}\right)T_n + \frac{F_n + F_{n+1}}{2}$$

- Second-order accurate in time.
- Unconditionally stable.
- Generally preferred.

---

## Worked Example: Transient 1D Rod

```python
import numpy as np
import matplotlib.pyplot as plt

# Steel rod: initially at 0°C, left end suddenly set to 100°C
n = 20; L = 0.1; L_e = L/n
k = 50.0; rho = 7800.0; cp = 500.0   # steel
t_end = 10.0; dt = 0.1; n_steps = int(t_end/dt)

# Assemble K and C (lumped)
K = np.zeros((n+1, n+1))
C = np.zeros(n+1)

for i in range(n):
    ke = (k/L_e) * np.array([[1,-1],[-1,1]])
    dofs = [i, i+1]
    K[np.ix_(dofs, dofs)] += ke
    C[i]   += rho*cp*L_e/2
    C[i+1] += rho*cp*L_e/2

C_diag = np.diag(C)   # lumped capacity matrix

# BCs: left end T=100, right end insulated (natural BC)
T = np.zeros(n+1)   # initial condition: T=0

# Implicit time stepping (backward Euler)
A_mat = C_diag/dt + K
A_free = A_mat[1:, 1:]   # fix left end at 100°C

history = [T.copy()]
times = [0.0]

for step in range(n_steps):
    rhs = (C_diag/dt) @ T
    rhs[0] = 100.0    # enforce left BC = 100

    rhs_free = rhs[1:] - A_mat[1:, 0] * 100.0
    T_new = np.zeros(n+1)
    T_new[0] = 100.0
    T_new[1:] = np.linalg.solve(A_free, rhs_free)

    T = T_new.copy()
    if step % 20 == 0:
        history.append(T.copy())
        times.append((step+1)*dt)

x = np.linspace(0, L, n+1)
fig, ax = plt.subplots(figsize=(8, 5))
for t_label, T_hist in zip(times, history):
    ax.plot(x*100, T_hist, label=f't={t_label:.1f}s')
ax.set_xlabel('Position (cm)'); ax.set_ylabel('Temperature (°C)')
ax.set_title('Transient Heat Conduction in a Rod')
ax.legend(loc='upper right', fontsize=8)
plt.tight_layout(); plt.show()
```

---

## Teach-Back Prompt

> "Explain the difference between explicit and implicit time integration using an analogy. Why is the explicit method faster per step but potentially dangerous? What does 'conditionally stable' mean physically?"

---

## Key Takeaways

- Transient FEA adds a capacity matrix C: $[C]\{\dot{T}\} + [K]\{T\} = \{F\}$.
- Explicit (Forward Euler): no solve per step, but requires tiny $\Delta t$ for stability.
- Implicit (Backward Euler): solve per step, any $\Delta t$ works — preferred for stiff systems.
- Lumped C (diagonal): makes explicit steps trivial (no matrix inverse). Consistent C is more accurate.
- Crank-Nicolson ($\theta=0.5$) is the best of both: 2nd-order accurate and unconditionally stable.
