# Lesson 4.3 — Meshing with gmsh

## The Plain-English Hook

You have a CAD geometry. You need a mesh. gmsh is the open-source tool that bridges the gap. It takes geometry (points, curves, surfaces, volumes) and produces a mesh file (.msh) that scikit-fem and FEniCSx can read. Think of gmsh as the sculptor's knife that slices your geometry into elements.

---

## gmsh Basics

```python
import gmsh

gmsh.initialize()
gmsh.model.add("my_model")

# --- Define geometry ---
# Points
p1 = gmsh.model.geo.addPoint(0, 0, 0, meshSize=0.1)
p2 = gmsh.model.geo.addPoint(1, 0, 0, meshSize=0.1)
p3 = gmsh.model.geo.addPoint(1, 0.5, 0, meshSize=0.1)
p4 = gmsh.model.geo.addPoint(0, 0.5, 0, meshSize=0.1)

# Lines (curves)
l1 = gmsh.model.geo.addLine(p1, p2)
l2 = gmsh.model.geo.addLine(p2, p3)
l3 = gmsh.model.geo.addLine(p3, p4)
l4 = gmsh.model.geo.addLine(p4, p1)

# Surface
loop = gmsh.model.geo.addCurveLoop([l1, l2, l3, l4])
surf = gmsh.model.geo.addPlaneSurface([loop])

gmsh.model.geo.synchronize()

# --- Physical groups (for BCs in FEniCSx/scikit-fem) ---
gmsh.model.addPhysicalGroup(1, [l4], tag=1, name="left_edge")
gmsh.model.addPhysicalGroup(1, [l2], tag=2, name="right_edge")
gmsh.model.addPhysicalGroup(2, [surf], tag=3, name="domain")

# --- Mesh ---
gmsh.model.mesh.generate(2)      # 2D mesh
gmsh.model.mesh.setOrder(1)      # linear elements

gmsh.write("plate.msh")
gmsh.finalize()
print("Mesh written to plate.msh")
```

---

## Plate with a Hole

```python
import gmsh, math

gmsh.initialize()
gmsh.model.add("plate_with_hole")

# Plate: 2x1 m. Circular hole radius 0.1m at centre
lc = 0.05   # coarse mesh size
lc_hole = 0.01   # fine mesh near hole

# Plate corners
pts = [gmsh.model.geo.addPoint(x, y, 0, lc)
       for x, y in [(0,0),(2,0),(2,1),(0,1)]]

# Hole centre and perimeter
cx, cy, r = 1.0, 0.5, 0.1
hole_pts = [
    gmsh.model.geo.addPoint(cx+r, cy, 0, lc_hole),
    gmsh.model.geo.addPoint(cx, cy+r, 0, lc_hole),
    gmsh.model.geo.addPoint(cx-r, cy, 0, lc_hole),
    gmsh.model.geo.addPoint(cx, cy-r, 0, lc_hole),
    gmsh.model.geo.addPoint(cx, cy, 0, lc_hole),  # centre
]

# Plate outline
lines = [gmsh.model.geo.addLine(pts[i], pts[(i+1)%4]) for i in range(4)]
# Hole arcs
arcs = [gmsh.model.geo.addCircleArc(hole_pts[i], hole_pts[4], hole_pts[(i+1)%4])
        for i in range(4)]

outer_loop = gmsh.model.geo.addCurveLoop(lines)
inner_loop = gmsh.model.geo.addCurveLoop(arcs)
surf = gmsh.model.geo.addPlaneSurface([outer_loop, inner_loop])  # hole excluded

gmsh.model.geo.synchronize()
gmsh.model.addPhysicalGroup(1, [lines[3]], name="left")
gmsh.model.addPhysicalGroup(1, [lines[1]], name="right")
gmsh.model.addPhysicalGroup(2, [surf], name="domain")

gmsh.model.mesh.generate(2)
gmsh.write("plate_hole.msh")
gmsh.finalize()
```

---

## Reading gmsh in scikit-fem

```python
import meshio
from skfem import MeshTri

# Convert .msh to skfem mesh
mesh = meshio.read("plate_hole.msh")
# Extract triangle cells and node coordinates
m = MeshTri(mesh.points[:,:2].T,
            mesh.cells_dict['triangle'].T)
print(m)
```

---

## Teach-Back Prompt

> "What is a 'physical group' in gmsh? Why do you need to label boundaries before meshing? What happens to your FEA if you forget to add physical groups?"

---

## Key Takeaways

- gmsh workflow: add points → lines → surfaces → volumes → mesh. Physical groups label boundaries for BCs.
- `meshSize` controls local element size ($lc$, $lc\_\text{hole}$, etc.). Smaller near stress concentrations.
- Physical groups are **mandatory** for FEniCSx/scikit-fem to identify where to apply BCs.
- Mesh quality: avoid thin slivers. Check with `gmsh.model.mesh.check()` or `checkMesh` equivalents.
- Always visualise the mesh before running FEA: `gmsh.fltk.run()` opens the GUI.
