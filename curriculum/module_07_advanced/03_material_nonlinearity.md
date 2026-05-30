# Lesson 7.3 — Material Nonlinearity: Plasticity

## The Plain-English Hook

Hooke's law is linear: stress is proportional to strain. But metals yield — past the yield point, they deform permanently. A bent car door doesn't spring back to flat. This is **plasticity**, the most important material nonlinearity in structural engineering.

---

## The Yield Criterion

The Von Mises yield criterion: material yields when:

$$\sigma_\text{vm} = \sqrt{\sigma_x^2 - \sigma_x\sigma_y + \sigma_y^2 + 3\tau_{xy}^2} \geq \sigma_\text{yield}$$

Below this: elastic (reversible). Above: plastic (permanent deformation + hardening).

---

## Incremental Plasticity: Return Mapping

The standard algorithm for rate-independent plasticity. The trial yield function is

$$f_\text{trial} = |\sigma_\text{trial}| - (\sigma_y + H\alpha)$$

where $\alpha$ is the accumulated plastic strain $\varepsilon^p$ and $H$ is the hardening modulus. If $f_\text{trial} > 0$, the plastic increment is $\Delta\gamma = f_\text{trial}/(E + H)$.

```python
def return_mapping_1d(E, sigma_y, H, eps_total, eps_p_prev, alpha_prev):
    """
    1D elastic-plastic return mapping with linear isotropic hardening.
    H: hardening modulus, alpha: accumulated plastic strain
    """
    # Trial stress (assume elastic)
    eps_el_trial = eps_total - eps_p_prev
    sigma_trial  = E * eps_el_trial

    # Check yield
    f_trial = abs(sigma_trial) - (sigma_y + H * alpha_prev)

    if f_trial <= 0:
        # Elastic: no plastic correction needed
        return sigma_trial, eps_p_prev, alpha_prev

    # Plastic: compute plastic increment
    delta_gamma = f_trial / (E + H)
    sigma   = sigma_trial - E * delta_gamma * np.sign(sigma_trial)
    eps_p   = eps_p_prev + delta_gamma * np.sign(sigma_trial)
    alpha   = alpha_prev + delta_gamma

    return sigma, eps_p, alpha
```

---

## Elastic-Plastic Stress-Strain Curve

```python
import numpy as np
import matplotlib.pyplot as plt

E = 200e9; sigma_y = 250e6; H = 10e9   # Pa

# Monotonic loading to 0.5% strain, then unloading
eps_values = list(np.linspace(0, 0.005, 50)) + list(np.linspace(0.005, 0, 50))
sigmas = []; eps_p = 0.0; alpha = 0.0

for eps in eps_values:
    sig, eps_p, alpha = return_mapping_1d(E, sigma_y, H, eps, eps_p, alpha)
    sigmas.append(sig)

plt.figure(figsize=(7, 5))
plt.plot([e*100 for e in eps_values], [s/1e6 for s in sigmas], 'b-', lw=2)
plt.axhline(sigma_y/1e6, color='r', linestyle='--', label=f'σ_y = {sigma_y/1e6:.0f} MPa')
plt.xlabel('Strain (%)'); plt.ylabel('Stress (MPa)')
plt.title('Elastic-Plastic Loading/Unloading')
plt.legend(); plt.grid(True); plt.show()
```

---

## Plasticity in FEniCSx

For 2D/3D plasticity, FEniCSx implements return mapping inside a Newton loop. The key: update `eps_p` and `alpha` as internal variables at each integration point.

The structure:

```python
# Nonlinear problem with plastic constitutive update
# 1. Outer Newton loop (equilibrium)
# 2. Inner loop at each Gauss point: return mapping
# 3. Update plastic strain and yield surface
```

This is covered in advanced FEniCSx tutorials (dolfinx demos: plasticity).

---

## Teach-Back Prompt

> "Explain the return mapping algorithm using a rubber band analogy that has a snap-back (plastic) behaviour. What is the 'trial stress'? Why do we 'return' it to the yield surface?"

---

## Key Takeaways

- Von Mises yield: material yields when $\sigma_\text{vm} \geq \sigma_\text{yield}$. Below = elastic. Above = plastic.
- Return mapping: compute trial (elastic) stress → if $f_\text{trial} > 0$ → project back with $\Delta\gamma = f_\text{trial}/(E+H)$.
- Hardening: yield surface expands with plastic strain $\varepsilon^p$ (isotropic) or translates (kinematic); $\alpha$ tracks accumulated $\varepsilon^p$.
- FEA with plasticity: nonlinear → Newton-Raphson outer loop + return mapping at each Gauss point.
- Permanent deformation after unloading is the hallmark of plastic response.
