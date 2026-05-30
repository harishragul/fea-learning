# Lesson 6.3 — meshio and gmsh: Complete Mesh Workflows

## Mesh File Formats

| Format | Tool | Used for |
|--------|------|---------|
| `.msh` | gmsh | gmsh native output |
| `.xdmf` | FEniCSx preferred | Large meshes + HDF5 data |
| `.vtk` / `.vtu` | ParaView | Visualisation |
| `.med` | Salome | OpenFOAM, Code_Aster |

`meshio` converts between all of these.

---

## gmsh → FEniCSx Workflow

```python
import gmsh, meshio, numpy as np
from mpi4py import MPI
from dolfinx.io import gmshio

# --- Step 1: Create mesh in gmsh ---
gmsh.initialize()
gmsh.model.add("bracket")

# Simple L-bracket
p = [gmsh.model.geo.addPoint(*xy, 0, 0.02) for xy in
     [(0,0),(1,0),(1,0.5),(0.5,0.5),(0.5,1),(0,1)]]
l = [gmsh.model.geo.addLine(p[i], p[(i+1)%6]) for i in range(6)]
loop = gmsh.model.geo.addCurveLoop(l)
surf = gmsh.model.geo.addPlaneSurface([loop])
gmsh.model.geo.synchronize()

# Physical groups (required!)
gmsh.model.addPhysicalGroup(1, [l[0]], tag=1, name="bottom")
gmsh.model.addPhysicalGroup(1, [l[3]], tag=2, name="inner_horiz")
gmsh.model.addPhysicalGroup(2, [surf], tag=3, name="domain")

gmsh.model.mesh.generate(2)
gmsh.model.mesh.setOrder(2)   # quadratic elements
gmsh.write("bracket.msh")
gmsh.finalize()

# --- Step 2: Read directly into FEniCSx ---
domain, cell_tags, facet_tags = gmshio.read_from_msh(
    "bracket.msh", MPI.COMM_WORLD, gdim=2
)
print(f"Mesh: {domain.topology.index_map(2).size_local} cells")
```

---

## meshio Conversion

```python
import meshio

# Read gmsh .msh
m = meshio.read("bracket.msh")
print(m.cells_dict.keys())   # triangle, line, etc.

# Write VTK for ParaView
meshio.write("bracket.vtk", m)

# Write XDMF for FEniCSx (large meshes)
meshio.write("bracket.xdmf", meshio.Mesh(
    points=m.points,
    cells=[("triangle", m.cells_dict["triangle"])]
))
```

---

## Saving FEA Results for ParaView

```python
from dolfinx.io import VTKFile, XDMFFile
from mpi4py import MPI

# XDMF (preferred — supports time series)
with XDMFFile(MPI.COMM_WORLD, "results.xdmf", "w") as xdmf:
    xdmf.write_mesh(domain)
    xdmf.write_function(uh)   # displacement field

# VTK (simpler, one-shot)
with VTKFile(MPI.COMM_WORLD, "displacement.pvd", "w") as vtk:
    vtk.write_function(uh)
```

---

## scikit-fem + meshio

```python
import meshio
from skfem import MeshTri

# Read .msh, extract only triangles
m_io = meshio.read("bracket.msh")
points = m_io.points[:, :2]   # drop z-coordinate
cells  = m_io.cells_dict["triangle"]

m = MeshTri(points.T, cells.T)
print(m)
```

---

## Teach-Back Prompt

> "Why do you need 'physical groups' in gmsh before meshing? What happens without them when you try to apply boundary conditions in FEniCSx?"

---

## Key Takeaways

- gmsh → FEniCSx: use `gmshio.read_from_msh` for direct import with facet/cell tags preserved.
- `meshio` converts between any mesh format — essential for switching between tools.
- Physical groups in gmsh = boundary labels in FEniCSx/scikit-fem. Without them, you can't identify which facets to apply BCs to.
- Save results as XDMF for FEniCSx (supports time series and parallel I/O). VTK/VTU for quick ParaView visualization.
- Always check mesh quality before running FEA: aspect ratios, Jacobians, element count.
