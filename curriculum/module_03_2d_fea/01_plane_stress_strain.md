# Lesson 3.1 — 2D Plane Stress vs. Plane Strain

## The Plain-English Hook

So far our elements only stretch along one axis. Real structures are 2D or 3D. Before diving into 2D elements, you need to answer one question: which 2D simplification applies to your problem?

The two choices are **plane stress** and **plane strain**. Both turn a 3D problem into 2D — but for different reasons:

- **Plane stress**: the structure is thin (like a sheet metal panel). It's so thin that stresses through the thickness are negligible — the sheet is free to change thickness.
- **Plane strain**: the structure is very long (like a dam or a long pipe). It's so long that nothing changes in the out-of-plane direction — the structure is constrained from deforming through its length.

Analogy: plane stress = a paper cutout (thin, stress-free through thickness). Plane strain = a road tunnel cross-section (long, strain-free along tunnel axis).

---

## The Stress and Strain States

### Plane Stress (thin plate, free surfaces top and bottom)

$$\sigma_z = 0, \quad \tau_{xz} = 0, \quad \tau_{yz} = 0$$

$$\varepsilon_z \neq 0 \quad \text{(thickness can change)}$$

Active stress: $\sigma_x$, $\sigma_y$, $\tau_{xy}$

Active strain: $\varepsilon_x$, $\varepsilon_y$, $\gamma_{xy}$ (and $\varepsilon_z$, but no stress)

### Plane Strain (long structure, no out-of-plane strain)

$$\varepsilon_z = 0, \quad \gamma_{xz} = 0, \quad \gamma_{yz} = 0$$

$$\sigma_z \neq 0 \quad \text{(out-of-plane stress exists)}$$

Active stress: $\sigma_x$, $\sigma_y$, $\tau_{xy}$ (and $\sigma_z$, but no strain)

Active strain: $\varepsilon_x$, $\varepsilon_y$, $\gamma_{xy}$

---

## The D Matrix (Constitutive Matrix)

The $3\times3$ D matrix relates the 3 active stress components to 3 active strain components.

### Plane Stress D matrix:
```python
def D_plane_stress(E, nu):
    factor = E / (1 - nu**2)
    return factor * np.array([
        [1,   nu,        0],
        [nu,  1,         0],
        [0,   0,  (1-nu)/2]
    ])
```

### Plane Strain D matrix:
```python
def D_plane_strain(E, nu):
    factor = E / ((1 + nu) * (1 - 2*nu))
    return factor * np.array([
        [1-nu,   nu,        0],
        [nu,   1-nu,        0],
        [0,      0,  (1-2*nu)/2]
    ])
```

**Key difference**: plane strain is stiffer (larger values) because the material cannot expand in z, so it resists more.

The plane stress D matrix uses the prefactor $E/(1-\nu^2)$, while plane strain uses $E/((1+\nu)(1-2\nu))$.

---

## Which to Use?

| Problem | Appropriate Model |
|---------|------------------|
| Sheet metal under load | Plane stress |
| Pressure vessel wall (thin) | Plane stress |
| Dam cross-section | Plane strain |
| Long underground pipe | Plane strain |
| PCB circuit board | Plane stress |
| Road tunnel lining | Plane strain |

When in doubt: if thickness $\ll$ other dimensions → plane stress. If length $\gg$ other dimensions → plane strain.

---

## Python: Compare D Matrices

```python
import numpy as np

E  = 200e9   # Pa
nu = 0.3

D_ps  = D_plane_stress(E, nu)
D_pe  = D_plane_strain(E, nu)

print("Plane Stress D:\n", D_ps / 1e9, "GPa")
print("Plane Strain D:\n", D_pe / 1e9, "GPa")

# Ratio of diagonal stiffness terms
ratio = np.diag(D_pe) / np.diag(D_ps)
print("Plane strain / Plane stress stiffness ratio:", ratio)
```

---

## Teach-Back Prompt

> "Give me a real engineering example where you would use plane stress, and one where you would use plane strain. Explain *why* for each — what physical constraint forces the simplification?"

---

## Key Takeaways

- **Plane stress**: thin structure, $\sigma_z = 0$. D matrix uses $E/(1-\nu^2)$. Thickness-free.
- **Plane strain**: long structure, $\varepsilon_z = 0$. D matrix uses $E/((1+\nu)(1-2\nu))$. Stiffer.
- Both reduce a 3D problem to a 2D problem with 3 stress/strain components: $\sigma_x$, $\sigma_y$, $\tau_{xy}$.
- The D matrix is the material's "translation table" between strain and stress.
- Choosing wrong between plane stress and plane strain gives the wrong stiffness and wrong stress results.
