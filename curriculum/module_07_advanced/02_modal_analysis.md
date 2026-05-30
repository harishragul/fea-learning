# Lesson 7.2 — Structural Dynamics: Modal Analysis and Transient Response

## The Plain-English Hook

Static FEA finds how much a structure bends under a constant load. Dynamic FEA asks: how does it vibrate? Every structure has natural frequencies — the rates at which it likes to oscillate. Hit a tuning fork at its natural frequency and it rings loudly. Hit a bridge at its natural frequency with periodic loads (wind, traffic) and it can oscillate to failure. **Modal analysis** finds those frequencies.

---

## The Dynamic Equation

$$[M]\{\ddot{u}\} + [C]\{\dot{u}\} + [K]\{u\} = \{F(t)\}$$

- M = mass matrix (resists acceleration)
- C = damping matrix (dissipates energy)
- K = stiffness matrix (resists deformation)

---

## The Mass Matrix

For a bar element (consistent mass matrix):

```python
def bar_mass(rho, A, L):
    """Consistent mass matrix for 2-node bar element."""
    return (rho * A * L / 6) * np.array([[2, 1], [1, 2]])

def bar_mass_lumped(rho, A, L):
    """Lumped (diagonal) mass matrix."""
    return (rho * A * L / 2) * np.eye(2)
```

---

## Modal Analysis: Natural Frequencies

For free vibration (no damping, no forcing): $[M]\{\ddot{u}\} + [K]\{u\} = 0$.

Assume $\{u\} = \{\varphi\}\sin(\omega t)$:

$$[K]\{\varphi\} = \omega^2[M]\{\varphi\} \quad \text{(generalised eigenvalue problem)}$$

```python
from scipy.linalg import eigh

# Solve K phi = lambda M phi, with lambda = omega^2
eigenvalues, eigenvectors = eigh(K_free, M_free)

omega = np.sqrt(np.maximum(eigenvalues, 0))   # angular freq (rad/s)
freq  = omega / (2 * np.pi)                   # Hz

print("Natural frequencies:")
for i, f in enumerate(freq[:5]):
    print(f"  Mode {i+1}: {f:.2f} Hz")
```

---

## Worked Example: 3-DOF Lumped Mass System

```python
import numpy as np
from scipy.linalg import eigh
import matplotlib.pyplot as plt

# 3 masses connected by springs: k1─M1─k2─M2─k3─M3─wall
m = 1.0; k = 1000.0   # kg, N/m

M = np.diag([m, m, m])
K = k * np.array([[ 2, -1,  0],
                   [-1,  2, -1],
                   [ 0, -1,  1]])

eigenvalues, modes = eigh(K, M)
omega = np.sqrt(eigenvalues)
freq  = omega / (2*np.pi)

print("Natural frequencies:", np.round(freq, 3), "Hz")

# Plot mode shapes
fig, axes = plt.subplots(1, 3, figsize=(10, 4))
positions = [0, 1, 2]
for i, ax in enumerate(axes):
    phi = modes[:, i]
    phi /= np.max(np.abs(phi))   # normalize
    ax.plot([0]+positions+[3], [0]+list(phi)+[0], 'o-', lw=2)
    ax.axhline(0, color='gray', lw=1, linestyle='--')
    ax.set_title(f'Mode {i+1}: {freq[i]:.2f} Hz')
    ax.set_xlabel('Node'); ax.set_ylabel('Normalised displacement')
plt.tight_layout(); plt.show()
```

---

## Transient Response: Newmark-β Method

For time-domain response to dynamic loads:

```python
def newmark_beta(M, C, K, F_history, dt, u0, v0,
                 beta=0.25, gamma=0.5):
    """
    Newmark-β constant acceleration integration.
    beta=0.25, gamma=0.5 → unconditionally stable.
    """
    n = len(u0); n_steps = len(F_history)
    u = np.zeros((n_steps+1, n)); v = np.zeros_like(u); a = np.zeros_like(u)

    u[0] = u0; v[0] = v0
    a[0] = np.linalg.solve(M, F_history[0] - C@v[0] - K@u[0])

    K_eff = M/(beta*dt**2) + gamma*C/(beta*dt) + K

    for i in range(n_steps):
        F_eff = (F_history[i]
                 + M @ (u[i]/(beta*dt**2) + v[i]/(beta*dt) + a[i]*(0.5/beta - 1))
                 + C @ (gamma*u[i]/(beta*dt) - v[i]*(1-gamma/beta)
                        - dt*a[i]*(1 - gamma/(2*beta))))
        u[i+1] = np.linalg.solve(K_eff, F_eff)
        a[i+1] = (u[i+1]-u[i])/(beta*dt**2) - v[i]/(beta*dt) - a[i]*(0.5/beta-1)
        v[i+1] = v[i] + dt*((1-gamma)*a[i] + gamma*a[i+1])

    return u, v, a
```

---

## Teach-Back Prompt

> "What is a natural frequency? Explain it using the tuning fork analogy. What happens structurally if an external load oscillates at a natural frequency?"

---

## Key Takeaways

- Modal analysis = generalised eigenvalue problem: $[K]\{\varphi\} = \omega^2[M]\{\varphi\}$.
- The eigenvalues $\lambda$ give $\omega = \sqrt{\lambda}$ (rad/s); natural frequencies in Hz are $f = \omega/(2\pi)$.
- Resonance occurs when excitation frequency ≈ natural frequency → amplitudes grow uncontrolled.
- Newmark-$\beta$ integration for time-domain: $\beta=0.25$, $\gamma=0.5$ is unconditionally stable.
- Always check the first few natural frequencies before trusting a static FEA result for structures under dynamic loads.
