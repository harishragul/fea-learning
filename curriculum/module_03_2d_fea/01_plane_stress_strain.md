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
```
σz  = 0     τxz = 0     τyz = 0
εz  ≠ 0     (thickness can change)

Active stress: σx, σy, τxy
Active strain: εx, εy, γxy  (and εz, but no stress)
```

### Plane Strain (long structure, no out-of-plane strain)
```
εz  = 0     γxz = 0     γyz = 0
σz  ≠ 0     (out-of-plane stress exists)

Active stress: σx, σy, τxy  (and σz, but no strain)
Active strain: εx, εy, γxy
```

---

## The D Matrix (Constitutive Matrix)

The 3×3 D matrix relates the 3 active stress components to 3 active strain components.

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

When in doubt: if thickness << other dimensions → plane stress. If length >> other dimensions → plane strain.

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

- **Plane stress**: thin structure, σz = 0. D matrix uses `E/(1-ν²)`. Thickness-free.
- **Plane strain**: long structure, εz = 0. D matrix uses `E/((1+ν)(1-2ν))`. Stiffer.
- Both reduce a 3D problem to a 2D problem with 3 stress/strain components: σx, σy, τxy.
- The D matrix is the material's "translation table" between strain and stress.
- Choosing wrong between plane stress and plane strain gives the wrong stiffness and wrong stress results.
