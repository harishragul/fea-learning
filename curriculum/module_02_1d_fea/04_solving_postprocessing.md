# Lesson 2.4 — Solving and Post-Processing: Displacements, Reactions, Stresses

## The Plain-English Hook

You've built K, assembled it, applied BCs, and called `np.linalg.solve`. Now what? You have a vector of numbers called `u`. But what do they *mean*? This lesson is about turning raw numbers into engineering insight: Where does the structure move most? Which members are under highest stress? Is anything going to yield?

Post-processing is where FEA becomes useful. And it's where most beginners skip too quickly — they get displacements and stop. The real engineering lives in the stresses.

---

## Step 1: Displacements

The solution vector `u` has one entry per DOF. For a 2D truss with n nodes: `u = [u0x, u0y, u1x, u1y, ...]`.

Extract and reshape:
```python
# Reshape into (n_nodes, 2) for easy access
U = u.reshape(n_nodes, 2)
print(f"Max displacement: {np.max(np.linalg.norm(U, axis=1))*1000:.3f} mm")
print(f"Worst node: {np.argmax(np.linalg.norm(U, axis=1))}")
```

---

## Step 2: Reaction Forces

Reactions at constrained nodes are found by multiplying the full K by the full u:

```python
reactions = K @ u   # forces at ALL nodes

# Only constrained nodes have non-zero reactions:
for dof in constrained_dofs:
    print(f"Reaction at DOF {dof}: {reactions[dof]:.2f} N")

# Equilibrium check:
print("Sum of all forces (should ≈ 0):", np.sum(reactions + applied_F))
```

---

## Step 3: Element Strains and Stresses

For each element, the stress is:

$$\sigma = E \varepsilon = E \cdot B\, u_\text{element}$$

For a 1D bar:
```python
for i, elem in enumerate(elements):
    ni, nj = elem.nodes
    L = elem.length
    B = np.array([-1/L, 1/L])
    u_e = np.array([u[ni], u[nj]])   # 1D
    strain = B @ u_e
    stress = elem.E * strain
    print(f"Element {i}: σ = {stress/1e6:.2f} MPa")
```

For a 2D truss:
```python
for ni, nj in connectivity:
    x1,y1 = nodes[ni]; x2,y2 = nodes[nj]
    dx=x2-x1; dy=y2-y1; L=np.sqrt(dx**2+dy**2)
    c=dx/L; s=dy/L
    # Project global displacements onto local axis
    u_e = u[[2*ni, 2*ni+1, 2*nj, 2*nj+1]]
    elongation = np.array([-c, -s, c, s]) @ u_e
    strain = elongation / L
    stress = E * strain
    axial_force = stress * A
```

---

## Step 4: Safety Factor and Yield Check

```python
sigma_yield = 250e6   # Pa (steel yield stress)

for member_stress in stresses:
    safety_factor = sigma_yield / abs(member_stress)
    status = "OK" if safety_factor > 1.5 else "WARN" if safety_factor > 1 else "FAIL"
    print(f"σ = {member_stress/1e6:.1f} MPa | SF = {safety_factor:.2f} | {status}")
```

---

## Step 5: Visualisation

### Deformed Shape Plot

```python
import matplotlib.pyplot as plt
import matplotlib.cm as cm

def plot_truss(nodes, connectivity, u, forces=None, scale=100, title="Truss"):
    fig, ax = plt.subplots(figsize=(9, 6))

    for ni, nj in connectivity:
        # Compute member force for colouring
        x1,y1=nodes[ni]; x2,y2=nodes[nj]
        dx=x2-x1; dy=y2-y1; L=np.sqrt(dx**2+dy**2)
        c=dx/L; s=dy/L
        ue = u[[2*ni,2*ni+1,2*nj,2*nj+1]]
        elong = np.array([-c,-s,c,s]) @ ue
        strain = elong/L

        color = 'tomato' if strain > 0 else 'steelblue'
        lw_orig, lw_def = 1.5, 2.5

        # Original
        ax.plot([x1,x2],[y1,y2], '-o', color='gray', lw=lw_orig, ms=5, alpha=0.4)
        # Deformed
        x1d=x1+u[2*ni]*scale; y1d=y1+u[2*ni+1]*scale
        x2d=x2+u[2*nj]*scale; y2d=y2+u[2*nj+1]*scale
        ax.plot([x1d,x2d],[y1d,y2d], '-o', color=color, lw=lw_def, ms=6,
                label=f'{"tension" if strain>0 else "compression"}')

    if forces is not None:
        for dof, fval in forces.items():
            node = dof // 2; comp = dof % 2
            x, y = nodes[node]
            dx_a = fval/abs(fval)*0.1 if comp==0 else 0
            dy_a = fval/abs(fval)*0.1 if comp==1 else 0
            ax.annotate('', xy=(x+dx_a, y+dy_a), xytext=(x, y),
                        arrowprops=dict(arrowstyle='->', color='green', lw=2))

    # Legend: remove duplicate labels
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(), loc='upper right')
    ax.set_aspect('equal')
    ax.set_title(f'{title} (deformed ×{scale})')
    ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
    plt.tight_layout()
    return fig
```

### Bar Chart: Member Forces

```python
member_forces = []
member_labels = []
for ni, nj in connectivity:
    # ... compute force as above ...
    member_forces.append(axial_force)
    member_labels.append(f"({ni},{nj})")

fig, ax = plt.subplots(figsize=(8, 4))
colors = ['tomato' if f > 0 else 'steelblue' for f in member_forces]
ax.bar(member_labels, [f/1000 for f in member_forces], color=colors)
ax.axhline(0, color='k', lw=1)
ax.set_ylabel('Axial Force (kN)')
ax.set_title('Member Forces (red=tension, blue=compression)')
plt.tight_layout()
plt.show()
```

---

## Convergence Check

For any FEA result, run a quick convergence study:

```python
# Refine mesh and check if result converges
n_elements_list = [1, 2, 4, 8, 16]
tip_disp = []

for n in n_elements_list:
    u = solve_bar_with_n_elements(n, E, A, L, F)
    tip_disp.append(u[-1] * 1000)   # tip displacement in mm

plt.semilogx(n_elements_list, tip_disp, 'o-')
plt.axhline(tip_disp[-1], color='r', linestyle='--', label='Reference')
plt.xlabel('Number of elements'); plt.ylabel('Tip displacement (mm)')
plt.title('Mesh Convergence'); plt.legend(); plt.grid(True); plt.show()
```

---

## Teach-Back Prompt

> "I have a 2D truss solved. I print `u`. What are the units? How do I know which node moved the most? How do I recover the force in one specific member?"

---

## Key Takeaways

- Post-processing order: displacements → reactions (equilibrium check) → element strains/stresses → safety factor.
- Reaction = `(K @ u)[constrained_dof]`. Equilibrium check: reactions + applied forces = 0 in every direction.
- Element stress for truss: project displacements onto bar axis, divide by length (strain $\varepsilon$), multiply by $E$ (stress $\sigma$), multiply by $A$ (force).
- Visualise with colour: red = tension, blue = compression. This makes load paths instantly visible.
- Always run a convergence study: halve the element size and check if the answer stops changing.
