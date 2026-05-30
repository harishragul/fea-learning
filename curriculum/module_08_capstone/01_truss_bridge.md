# Capstone Project 8.1 — Truss Bridge Stress Analysis

## Objective

Design and analyse a 2D Warren truss bridge using your from-scratch FEA solver (Module 2). Find the critical member (maximum stress), verify against the method of sections analytical solution, and produce an engineering report with plots.

---

## Problem Specification

**Bridge geometry:**

- Span: 10 m
- Height: 2 m
- 5 panels, Warren truss (alternating triangles)
- Steel: E = 200 GPa, $\sigma_\text{yield} = 250\ \text{MPa}$

**Loading:**

- Self-weight: ignore (conservative)
- Live load: 50 kN applied at each bottom chord node
- Support conditions: pinned at left abutment, roller at right abutment

**Deliverables:**

1. Nodal coordinate and connectivity table
2. Global K matrix (verify symmetry)
3. Deformed shape plot (scale ×100)
4. Member force bar chart (tension red, compression blue)
5. Safety factor for each member
6. Identify: which member fails first as load increases?

---

## Starter Code

```python
import numpy as np
import matplotlib.pyplot as plt

# ── Geometry ─────────────────────────────────────────────────
panel_width = 2.0   # m
height      = 2.0   # m

# Bottom chord nodes (y=0): nodes 0–5
# Top chord nodes (y=2):    nodes 6–10 (4 nodes, offset by half panel)
nodes = np.array([
    # Bottom chord
    [0*panel_width, 0], [1*panel_width, 0], [2*panel_width, 0],
    [3*panel_width, 0], [4*panel_width, 0], [5*panel_width, 0],
    # Top chord
    [0.5*panel_width, height], [1.5*panel_width, height],
    [2.5*panel_width, height], [3.5*panel_width, height],
    [4.5*panel_width, height],
])

# Members: (node_i, node_j)
# Bottom chord
connectivity = [(0,1),(1,2),(2,3),(3,4),(4,5)]
# Top chord
connectivity += [(6,7),(7,8),(8,9),(9,10)]
# Verticals and diagonals (Warren pattern)
connectivity += [(0,6),(1,6),(1,7),(2,7),(2,8),(3,8),(3,9),(4,9),(4,10),(5,10)]

E = 200e9; A = 5e-4   # m²

# ── Your task: build the solver ───────────────────────────────
# 1. Define truss_element_stiffness(E, A, x1, y1, x2, y2)
# 2. Assemble global K
# 3. Apply loads: 50 kN downward at nodes 1,2,3,4 (bottom chord)
# 4. Apply BCs: pin node 0, roller at node 5 (fix y only)
# 5. Solve for displacements
# 6. Compute member forces
# 7. Plot deformed shape + member force diagram
# 8. Compute safety factor = sigma_yield / |sigma_member|
```

---

## Validation

Use the **method of sections** for a simple check:

For a symmetric Warren truss under uniform load P at each bottom chord node:

$$F_\text{top} \approx \frac{n}{2} \cdot \frac{P L}{2h} \quad \text{(compression)}$$

$$F_\text{bottom} \approx \frac{n}{2} \cdot \frac{P L}{2h} \quad \text{(tension)}$$

$$F_\text{diagonal} \approx \frac{P L}{2h \sin\theta}$$

where $\theta$ is the diagonal angle and $F = \sigma A$ relates member force to stress.

Your FEA result should match these within 5%.

---

## Extend (Optional)

- Add a moving load (position the 50 kN load on different nodes) and find the influence lines.
- Replace Warren with Pratt or Howe truss. Which is lighter for the same load?
- Find the minimum cross-sectional area A for a safety factor of 2 everywhere.

---

## Marking Criteria

| Task                                  | Points |
|---------------------------------------|--------|
| Correct K assembly                    | 20     |
| Correct deformed shape                | 15     |
| Member forces match analytical (±5%)  | 25     |
| Safety factor table                   | 15     |
| Deformed shape plot (quality)         | 15     |
| Extension / discussion                | 10     |
