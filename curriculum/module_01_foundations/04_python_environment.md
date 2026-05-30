# Lesson 1.4 — Setting Up Your Python Environment

## The Plain-English Hook

Before you can build anything, you need the right tools. A carpenter doesn't start sawing without setting up a workbench. This lesson sets up your FEA workbench: Python with NumPy, SciPy, Matplotlib, and scikit-fem. You'll verify everything works by running a tiny FEA problem — the 1-spring test.

---

## Installation

### Minimal Stack (Modules 1–5)

```bash
pip install numpy scipy matplotlib scikit-fem meshio gmsh
```

### FEniCSx (Module 6+)

FEniCSx (dolfinx) is best installed with conda to get all MPI dependencies:

```bash
# Option 1: conda (recommended for Mac/Linux)
conda create -n fenicsx -c conda-forge fenics-dolfinx
conda activate fenicsx
pip install scikit-fem meshio gmsh   # add these too

# Option 2: Docker (works everywhere, no installation issues)
docker run -ti -v $(pwd):/home/user dolfinx/dolfinx:stable
```

### Verify Your Installation

```python
# Run this to check everything is ready
import numpy as np
import scipy
import matplotlib
import skfem

print("NumPy:", np.__version__)
print("SciPy:", scipy.__version__)
print("Matplotlib:", matplotlib.__version__)
print("scikit-fem:", skfem.__version__)
print("\nAll good — FEA workbench ready.")
```

---

## Recommended Project Structure

Your FEA projects should follow this layout:

```
my_fea_project/
├── mesh/           ← .msh, .vtk, .xdmf mesh files
├── results/        ← output files (displacement, stress)
├── plots/          ← saved figures
├── src/
│   ├── elements.py     ← element stiffness matrices
│   ├── assembly.py     ← global assembly
│   ├── solver.py       ← BC application + solve
│   └── postprocess.py  ← stress recovery + plotting
└── main.py         ← run the full analysis
```

In this course, exercises live under `exercises/` and follow this structure.

---

## The One-Spring Verification

This is the "Hello World" of FEA. A single spring with one fixed end and a force at the other. Analytical answer: $u = F/k$.

```python
import numpy as np
import matplotlib.pyplot as plt

# ── Problem setup ──────────────────────────────────────────
k = 500.0    # N/m (spring constant)
F = 100.0    # N  (applied force at free end)

# ── Element stiffness (1 spring = 1 element, 2 nodes) ──────
ke = k * np.array([[ 1, -1],
                    [-1,  1]])

# ── Global stiffness (same as ke here — 1 element) ─────────
K = ke.copy()
F_vec = np.array([0.0, F])

# ── Apply BC: node 0 fixed (DOF 0 = 0) ─────────────────────
free = [1]
K_ff = K[np.ix_(free, free)]
F_f  = F_vec[free]

# ── Solve ───────────────────────────────────────────────────
u_free = np.linalg.solve(K_ff, F_f)
u = np.zeros(2)
u[free] = u_free

# ── Verify ──────────────────────────────────────────────────
u_analytical = F / k
print(f"FEA result:       u = {u[1]:.6f} m")
print(f"Analytical:       u = {u_analytical:.6f} m")
assert np.isclose(u[1], u_analytical), "Mismatch!"
print("PASS: FEA matches analytical solution.")

# ── Reaction force ───────────────────────────────────────────
reaction = (K @ u)[0]
print(f"Reaction at fixed end: {reaction:.2f} N (should be {-F:.2f} N)")

# ── Plot ─────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 3))
for i, (label, pos, color) in enumerate([
        ('Undeformed', [0, 1], 'steelblue'),
        ('Deformed',   [0, 1 + u[1]], 'tomato')]):
    ax.plot(pos, [i*0.1]*2, '-o', color=color, lw=2, ms=8, label=label)

ax.annotate('', xy=(1 + u[1], 0.1), xytext=(1, 0.1),
            arrowprops=dict(arrowstyle='->', color='tomato', lw=2))
ax.text(1 + u[1]/2, 0.13, f'δ = {u[1]*1000:.1f} mm', ha='center', color='tomato')
ax.set_yticks([])
ax.set_xlabel('Position (m)')
ax.set_title('Spring FEA — Hello World')
ax.legend(loc='upper left')
plt.tight_layout()
plt.savefig('plots/spring_hello_world.png', dpi=150)
plt.show()
```

---

## Jupyter Notebooks vs. Scripts

Both work for this course. Recommendation:

| Use case | Format |
|----------|--------|
| Exploring concepts, plotting | Jupyter notebook (`.ipynb`) |
| Reusable solvers, larger projects | Python scripts (`.py`) |
| Production FEM with FEniCSx | Python scripts |

To open a notebook:
```bash
jupyter lab   # or: jupyter notebook
```

---

## Teach-Back Prompt

Run the spring verification above, then answer:

> "What does each line in `ke = k * np.array([...])` mean? Why is the matrix 2×2? Why are the off-diagonal entries negative?"

---

## Hands-On Exercise

Modify the spring verification:

1. Change `k = 500` and `F = 100` to values of your choice. Confirm FEA still matches $u = F/k$.
2. Add a second spring in series: node 0 fixed, spring 1 ($k_1$) between nodes 0-1, spring 2 ($k_2$) between nodes 1-2, force $F$ at node 2. Build K by hand (3×3), apply BCs, solve, verify against $u_\text{total} = F(1/k_1 + 1/k_2)$.
3. Plot the deformed configuration for the 2-spring system.

If you can do step 2 from scratch without looking at notes, you understand the FEA assembly process.

---

## Key Takeaways

- Install `numpy scipy matplotlib scikit-fem` for Modules 1–5; add `fenics-dolfinx` via conda for Module 6+.
- The one-spring problem is the minimal test — always verify new solver code against an analytical solution.
- The stiffness matrix for a spring is 2×2 because it has 2 nodes, each with 1 DOF.
- Negative off-diagonal entries mean: if node 1 moves right, node 2 gets pulled right (force in the positive direction). The matrix encodes coupling between nodes.
- Always save your plots — you'll use them to spot bugs visually.
