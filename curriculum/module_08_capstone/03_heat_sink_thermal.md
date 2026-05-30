# Capstone Project 8.3 — PCB Heat Sink Thermal Analysis

## Objective

Model a simplified aluminium heat sink cooling a power electronics component. Find the maximum junction temperature and the optimal fin geometry (height, spacing) to keep Tj < 85°C.

---

## Problem Setup

**Geometry:** Base plate 50mm × 50mm × 3mm. Three fins, each 50mm × 20mm × 2mm.
**Heat source:** 10W uniformly distributed over the 20mm × 20mm base contact area.
**Convection:** $h = 25\ \text{W/m}^2\text{K}$ (natural convection), $T_\text{amb} = 25°\text{C}$ on all fin surfaces and top of base; boundary flux $q = h(T - T_\infty)$.
**Material:** Aluminium, k = 200 W/m·K

---

## Tasks

### Task 1: 2D Simplification

Model a cross-section (fin + base) in 2D with effective BC:

```
   ─────────────────    ← top surface: convection
   ║  fin  ║  fin  ║
   ─────────────────    ← fin base
   ══════════════════   ← base plate
   ░░ heat source ░░    ← bottom: prescribed heat flux q = P/(A_contact)
```

Governing equation: $-\nabla\cdot(k\nabla T) = Q$ (with $Q=0$ in the fin, heat flux at base and convection at surfaces).

```python
# FEniCSx formulation
from ufl import TrialFunction, TestFunction, grad, dot, dx, ds

T = TrialFunction(V); v = TestFunction(V)
a = k * dot(grad(T), grad(v)) * dx + h * T * v * ds(fin_surfaces)
L = h * T_amb * v * ds(fin_surfaces) + q_flux * v * ds(heat_source)
```

### Task 2: 3D Analysis with scikit-fem or FEniCSx

Use gmsh to build the 3D heat sink geometry. Run steady-state thermal FEA.

Key outputs:
- Maximum temperature (junction temperature Tj)
- Temperature distribution along fin height
- Thermal resistance $R_\text{th} = (T_j - T_\text{amb})/P$

### Task 3: Parametric Fin Study

Vary fin height H = [10, 15, 20, 25, 30] mm (keeping number of fins = 3, thickness = 2mm).

For each H: compute Tj. Plot Tj vs. H. Find optimal H where Tj < 85°C with minimum material.

```python
fin_heights = [10e-3, 15e-3, 20e-3, 25e-3, 30e-3]
T_max_list = []

for H in fin_heights:
    # Rebuild mesh, solve, extract max T
    T_max = solve_heat_sink(H)
    T_max_list.append(T_max)
    print(f"H = {H*1000:.0f} mm: Tj = {T_max:.1f} °C")

plt.plot([H*1000 for H in fin_heights], T_max_list, 'o-')
plt.axhline(85, color='r', linestyle='--', label='85°C limit')
plt.xlabel('Fin height (mm)'); plt.ylabel('Max junction temperature (°C)')
plt.title('Fin Height vs. Junction Temperature')
plt.legend(); plt.grid(True); plt.show()
```

---

## Expected Results

| Fin height | $T_j$  | $R_\text{th}$ |
|------------|--------|---------------|
| 10 mm      | ~95°C  | 7.0 K/W       |
| 20 mm      | ~78°C  | 5.3 K/W       |
| 30 mm      | ~71°C  | 4.6 K/W       |

---

## Deliverables

1. gmsh mesh of heat sink geometry
2. Temperature contour plot (show gradient from base to fin tip)
3. Tj vs. fin height plot with 85°C design limit
4. Recommended fin height with justification
5. Discussion: why do fins help? At what height do they stop helping much?
6. Extension: what if you increase the number of fins from 3 to 5?

---

## Bonus: Thermo-Mechanical Coupling

Use the thermal results as input to a structural FEA (Module 5.3). Compute the thermal stresses due to the temperature gradient in the heat sink base. Are they significant?
