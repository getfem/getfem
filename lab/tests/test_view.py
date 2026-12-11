# Copyright (C) 2026 Yves Renard, Konstantinos Poulios.
#
# This file is a part of GetFEM
#
# GetFEM  is  free software;  you  can  redistribute  it  and/or modify it
# under  the  terms  of the  GNU  Lesser General Public License as published
# by  the  Free Software Foundation;  either version 3 of the License,  or
# (at your option) any later version along with the GCC Runtime Library
# Exception either version 3.1 or (at your option) any later version.
# This program  is  distributed  in  the  hope  that it will be useful,  but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or  FITNESS  FOR  A PARTICULAR PURPOSE.  See the GNU Lesser General Public
# License and GCC Runtime Library Exception for more details.
# You  should  have received a copy of the GNU Lesser General Public License
# along  with  this program. If not, see https://www.gnu.org/licenses/.

"""The views of the meshes and of the results: curved (quadratic) elements,
meshes of curves, quality of the elements, layers of the graphics.

- The display of curved (quadratic) elements: faces subdivided and placed
  by the quadratic interpolation, edges drawn on their parabolas, the
  selections of a curved mesh refined; the subdivision control of the view.

- The view of the meshes of curves (elements of dimension 1, in 2D or 3D):
  the mesh (thick lines, the ends of the elements as dots, a selection
  highlighted), a field on it, its vector export; no quality controls.

- The quality of the elements of a mesh (quality.py) and its display:
  the measures on regular, distorted and flat elements of each kind; the
  view (all the elements colored in 2D, only the worst ones in 3D); the
  Quality button of the viewer; the vector export of the 2D display.

- The layers of a graphic, drawn over its field: arrows of a vector field
  (their number, their length), isolines of another field (its component, the
  number of levels; on the boundary surface in 3D), in a color; their
  validation, the settings panel (Add arrows, Add isolines, a setting, Remove),
  the example of the busbar.

    python -m pytest tests/test_view.py      (or: python tests/test_view.py)
"""

import copy
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    import pyvista as pv
except ImportError:  # pragma: no cover
    pv = None

from getfem_lab import editing as E, mesher, model as M, quality as Q, runner  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


# ----------------------------------------------------------------------
# The display of curved (quadratic) elements
# ----------------------------------------------------------------------

DISK = {"type": "ball", "center": [0, 0], "radius": 1.0}


def disk_model(order=2, h=0.5):
    m = M.default_model()
    m["geometries"][0]["source"] = {"type": "csg", "dim": 2, "shape": copy.deepcopy(DISK)}
    m["geometries"][0]["selections"] = {"rim": {"kind": "boundary", "criteria": {
        "type": "edges", "edges": [{"shape": [], "side": "circle"}]}}}
    m["meshes"][0] = {"name": "mesh", "geometry": "geometry", "mesher": "getfem", "h": h, "order": order}
    return m


def _pv():
    try:
        import pyvista as pv
        from getfem_lab.app import scene
    except ImportError:
        return None, None
    return pv, scene


def test_quadratic_display():
    """A coarse disk of order 2: the faces and the edges drawn closer to the
    circle as the subdivision level grows; level 0, the corners only."""
    pv, scene = _pv()
    if pv is None:
        return
    with tempfile.TemporaryDirectory() as tmp:
        res = mesher.ensure_mesh(disk_model(), "mesh", tmp)
        assert res.ok, res.error
        ds = pv.read(str(res.view_file()))
        rim = pv.read(str(res.view_file("rim")))
    assert scene.is_curved(ds)
    gaps, edges = [], []
    for level in (0, 1, 2, 3):
        surf = scene.surface(ds, level)
        out = surf.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False)
        gaps.append(float(np.max(1 - np.linalg.norm(out.cell_centers().points[:, :2], axis=1))))
        wire = scene._wire(ds, level)
        edges.append(wire.n_cells)
        k = 2 ** level if level else 1
        assert wire.n_points == wire.n_cells * (k + 1)           # each edge: 2^level segments
    assert gaps[0] > 0.05 and gaps[0] > gaps[1] > gaps[2] > gaps[3] and gaps[3] < 5e-3    # (order 2: not exact)
    assert len(set(edges)) == 1                                  # the same edges, more or less finely
    # level 0: from corner to corner (the points of the faces drawn)
    corners = np.asarray(scene.surface(ds, 0).points, float)
    W = np.asarray(scene._wire(ds, 0).points, float)
    assert np.max(np.min(np.linalg.norm(W[:, None] - corners[None], axis=2), axis=1)) < 1e-6
    # a mesh of solid elements: the edges of its boundary only (the inner ones would show
    # through the faces near the surface); a tetrahedron cut in four at an inner point
    import pyvista as pv
    X = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.25, 0.25, 0.25]], float)
    C = np.array([[0, 1, 2, 4], [0, 2, 3, 4], [0, 3, 1, 4], [1, 3, 2, 4]])
    lin = pv.UnstructuredGrid({pv.CellType.TETRA: C}, X)
    assert lin.extract_all_edges().n_cells == 10 and scene._wire(lin, 0).n_cells == 6
    pairs = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]          # the edges of a quadratic tetrahedron
    mids, Q = {}, list(X)
    conn = []
    for c in C:
        row = list(c)
        for i, j in pairs:
            key = tuple(sorted((c[i], c[j])))
            if key not in mids:
                mids[key] = len(Q)
                Q.append((X[c[i]] + X[c[j]]) / 2)
            row.append(mids[key])
        conn.append(row)
    quad = pv.UnstructuredGrid({pv.CellType.QUADRATIC_TETRA: np.array(conn)}, np.array(Q))
    assert scene.is_curved(quad) and scene._wire(quad, 2).n_cells == 6
    # the selection of a curved mesh: refined (4 segments for each face), on the circle
    assert rim.n_cells > 30 and np.max(np.abs(np.linalg.norm(rim.points[:, :2], axis=1) - 1)) < 1e-2
    # a linear mesh: unchanged
    with tempfile.TemporaryDirectory() as tmp:
        lin = pv.read(str(mesher.ensure_mesh(disk_model(order=1), "mesh", tmp).view_file()))
    assert not scene.is_curved(lin) and scene.surface(lin, 3) is lin


def test_curved_subdivision_control():
    """The Curved control of the view: shown for a curved mesh, it redraws
    with its level; hidden for a geometry."""
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])  # noqa: F841
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "disk.gflab"
        M.save(disk_model(), path)
        win = MainWindow(path)
        try:
            v = win.viewer
            win.select(("meshes", 0))
            win.build_mesh()
            t0 = time.time()
            while win.jobs.running and time.time() - t0 < 120:
                app.processEvents()
                time.sleep(0.01)            # (not millions of calls: a PySide6 of Python 3.10 lost
                                            # a reference to None at each, then aborted)
            assert not win.jobs.running, win.log.toPlainText()
            win.select(("meshes", 0))
            assert not v.curved_box.isHidden() and v.curved_box.value() == 2
            n2 = v.plotter.actors["edges"].GetMapper().GetInput().GetNumberOfPoints()
            v.curved_box.setValue(4)
            n4 = v.plotter.actors["edges"].GetMapper().GetInput().GetNumberOfPoints()
            assert n4 > 3 * n2
            # the faces drawn behind the edges (no edges hidden by the faces as the view turns)
            mapper = v.plotter.actors["mesh"].GetMapper()
            assert mapper.GetResolveCoincidentTopology() == 1                       # polygon offset
            from vtkmodules.vtkCommonCore import reference
            factor, units = reference(0.0), reference(0.0)
            mapper.GetRelativeCoincidentTopologyPolygonOffsetParameters(factor, units)
            assert float(factor) > 0 and float(units) > 0
            win.select(("geometries", 0))
            assert v.curved_box.isHidden()
        finally:
            win.setWindowModified(False)
            win.close()


# ----------------------------------------------------------------------
# The view of the meshes of curves
# ----------------------------------------------------------------------


def curve_model(kind, order=1):
    m = M.default_model()
    m["geometries"][0]["source"] = E._default_source("curve", int(kind[-1]))
    m["geometries"][0]["selections"] = {}
    m["meshes"][0] = {"name": "mesh", "geometry": m["geometries"][0]["name"], "mesher": "getfem", "h": 0.1,
                      "order": order}
    m["models"][0]["modules"][0]["conditions"] = [{"type": "temperature", "selection": "start", "value": "0"},
                                                  {"type": "temperature", "selection": "end", "value": "1"}]
    m["models"][0]["outputs"] = []
    return m


def test_curve_scene():
    """Each curve (2D, 3D; linear, quadratic): its elements drawn as lines,
    their ends as dots (one more than the elements of an open curve), the
    selection of an end highlighted; the temperature on it."""
    try:
        import pyvista as pv
        import getfem  # noqa: F401
    except ImportError:
        return
    from getfem_lab.app import scene
    for kind, order in (("curve2", 1), ("curve2", 2), ("curve3", 1), ("curve3", 2)):
        m = curve_model(kind, order)
        assert M.validate(m) == []
        with tempfile.TemporaryDirectory() as tmp:
            res = mesher.ensure_mesh(m, "mesh", tmp)
            assert res.ok, res.error
            mesh = scene.read(res.view_file())
            assert scene.is_curve(mesh) and not scene.is_curve(pv.Sphere().cast_to_unstructured_grid())
            pl = pv.Plotter(off_screen=True, window_size=(300, 200))
            scene.show_mesh(pl, mesh, scene.read(res.view_file("end")))
            assert pl.actors["mesh"].mapper.dataset.n_points >= mesh.n_points
            n = res.info["nb_elements"]
            assert pl.actors["edges"].mapper.dataset.n_points == n + 1
            assert pl.actors["selection"].mapper.dataset.n_points == 1
            result = runner.run(m, tmp)
            assert result.ok, result.error
            ds = scene.read(Path(tmp) / "heat.vtu")
            scene.show_field(pl, ds, "T", None, edges=True)
            assert "field" in pl.actors and pl.actors["edges"].mapper.dataset.n_points == n + 1
            pl.close()


def test_curve_viewer():
    """In the viewer: the mesh of a curve shown (no quality controls), and
    exported as vector graphics."""
    try:
        from PySide6.QtWidgets import QApplication
        import pyvista  # noqa: F401
        import getfem  # noqa: F401
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM=os.environ.get("QT_QPA_PLATFORM", "offscreen"), GETFEM_LAB_NO_3D="",
                      GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.viewer import Viewer
    app = QApplication.instance() or QApplication([])  # noqa: F841
    with tempfile.TemporaryDirectory() as tmp:
        res = mesher.ensure_mesh(curve_model("curve2"), "mesh", tmp)
        v = Viewer()
        try:
            if v.plotter is None:
                return
            v.show_mesh(res.view_file(), status="Mesh")
            assert "mesh" in v.plotter.actors and v.quality_button.isHidden()
            assert v.status.text() == "Mesh"
            svg = Path(tmp) / "curve.svg"
            assert v.export_view(svg) == "vector" and b"<path" in svg.read_bytes()
        finally:
            v.close_plotter()


# ----------------------------------------------------------------------
# The quality of the elements
# ----------------------------------------------------------------------

S3 = np.sqrt(3) / 2


def one(points, vtk_type, n=None):
    pts = np.asarray(points, float)
    return float(Q.cell_quality(pts, [vtk_type], [list(range(n or len(pts)))])[0])


def test_quality_of_regular_elements():
    """1 for the regular element of each kind, whatever its size, position
    and the orientation of its numbering."""
    R = np.array([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1]])          # a rotation
    for kind, t in (("quad", 9), ("hex", 12), ("wedge", 13), ("pyramid", 14)):
        X = Q._REGULAR[kind][0]
        assert abs(one(3.0 * X @ R.T + [1, 2, 3], t) - 1) < 1e-12, kind
        assert abs(one(X * [1, 1, -1], t) - 1) < 1e-12, kind          # mirrored: the other orientation
    assert abs(one([[0, 0], [1, 0], [0.5, S3]], 5) - 1) < 1e-12
    assert abs(one([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], 10) - 1) < 1e-12
    assert one([[0, 0], [1, 0]], 3) == 1                               # a segment: no measure


def test_quality_of_distorted_elements():
    """Below 1 for a distorted element, 0 for a flat or folded one."""
    assert abs(one([[0, 0], [1, 0], [0, 1]], 5) - 2 * (np.sqrt(2) - 1)) < 1e-12   # right isosceles: 0.828
    assert one([[0, 0], [1, 0], [2, 0]], 5) == 0                       # flat
    assert one([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], 10) == 0  # flat tetrahedron
    assert 0 < one([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], 10) < 1
    assert one([[0, 0], [2, 0], [0.4, 0.4], [0, 2]], 9) == 0           # a quadrangle not convex
    assert abs(one([[0, 0], [2, 0], [2, 1], [0, 1]], 9) - 1) < 1e-12   # a rectangle: right angles
    X = Q._REGULAR["hex"][0].copy()
    X[4:, 0] += 1                                                      # sheared by 45 degrees
    assert abs(one(X, 12) - np.sqrt(0.5)) < 1e-12
    # quadratic cells: measured by their corners
    tri6 = [[0, 0], [1, 0], [0.5, S3], [0.5, 0], [0.75, S3 / 2], [0.25, S3 / 2]]
    assert abs(one(tri6, 22) - 1) < 1e-12
    # a quadrangle in 3D (a surface mesh), and a cell of a kind not measured
    q = Q.cell_quality([[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1], [5, 5, 5]], [9, 1], [[0, 1, 2, 3], [4]])
    assert abs(q[0] - 1) < 1e-12 and np.isnan(q[1])
    assert Q.summary(np.array([0.2, 0.9, np.nan]), 0.3) == "quality min 0.2, mean 0.55; 1 of 2 elements below 0.3"


def _meshes(tmp):
    """A 2D mesh of triangles with one flat triangle, a 3D mesh of
    tetrahedra (a cube in 6) with a distorted one, written as VTU files."""
    import pyvista as pv
    P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.02, 0]], float)
    tris = [[0, 4, 3], [4, 2, 3], [4, 1, 2], [0, 1, 4]]                # the last one nearly flat
    m2 = pv.UnstructuredGrid(np.hstack([[3] + t for t in tris]), np.full(4, 5, np.uint8), P)
    C = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
    tets = [[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]]
    C = np.vstack([C, [[0.5, 0.5, 0.02]]])
    tets.append([0, 1, 2, 8])                                         # nearly flat
    m3 = pv.UnstructuredGrid(np.hstack([[4] + t for t in tets]), np.full(len(tets), 10, np.uint8), C)
    f2, f3 = Path(tmp) / "m2.vtu", Path(tmp) / "m3.vtu"
    m2.save(str(f2))
    m3.save(str(f3))
    return f2, f3


def test_quality_scene():
    """2D: all the elements colored by their quality, the worst outlined;
    3D: the mesh translucent, only the worst elements drawn."""
    try:
        import pyvista as pv
    except ImportError:
        return
    from getfem_lab.app import scene
    with tempfile.TemporaryDirectory() as tmp:
        f2, f3 = _meshes(tmp)
        pl = pv.Plotter(off_screen=True, window_size=(400, 300))
        m2 = scene.read(f2)
        q = scene.mesh_quality(m2)
        assert q.shape == (4,) and q[3] < 0.1 < 0.5 < q[:3].min()
        text = scene.show_quality(pl, m2, 0.3)
        assert text.endswith("1 of 4 elements below 0.3") and "quality_worst" in pl.actors
        assert np.allclose(pl.actors["mesh"].mapper.dataset.cell_data["quality"], q)
        assert scene.show_quality(pl, m2, 0.001).endswith("0 of 4 elements below 0.001")
        assert "quality_worst" not in pl.actors
        m3 = scene.read(f3)
        text = scene.show_quality(pl, m3, 0.3)
        assert text.endswith("1 of 7 elements below 0.3")
        worst = pl.actors["quality_worst"].mapper.dataset
        assert worst.n_cells == 1 and pl.actors["mesh"].prop.opacity < 0.5
        pl.close()


def test_quality_viewer():
    """The Quality button of the view: shown with a mesh, the threshold
    with it; the summary in the status line; the 2D display exported as
    vector graphics (one color per element)."""
    try:
        from PySide6.QtWidgets import QApplication
        import pyvista  # noqa: F401
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM=os.environ.get("QT_QPA_PLATFORM", "offscreen"), GETFEM_LAB_NO_3D="",
                      GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.viewer import Viewer
    from getfem_lab.app import vector2d
    app = QApplication.instance() or QApplication([])  # noqa: F841
    with tempfile.TemporaryDirectory() as tmp:
        f2, f3 = _meshes(tmp)
        v = Viewer()
        try:
            if v.plotter is None:
                return
            v.show_mesh(f2, status="Mesh m2")
            assert not v.quality_button.isHidden() and v.quality_box.isHidden()
            assert "quality_worst" not in v.plotter.actors
            v.quality_button.setChecked(True)
            assert not v.quality_box.isHidden() and "quality_worst" in v.plotter.actors
            assert v.status.text() == "Mesh m2 — quality min 0.00319, mean 0.598; 1 of 4 elements below 0.3"
            v.quality_box.setValue(0.0)
            assert v.status.text().endswith("0 of 4 elements below 0")
            parts = vector2d.planar_parts(v.plotter)
            faces = next(p for p in parts if p[0] == "faces")
            assert faces[3] is not None and len(faces[3]) == 3 * len(faces[1])     # a value per corner
            svg = Path(tmp) / "q.svg"
            assert v.export_view(svg) == "vector" and svg.stat().st_size > 0
            v.show_mesh(f3, status="Mesh m3")
            assert v.status.text().startswith("Mesh m3 — quality") and "quality_worst" not in v.plotter.actors
            v.quality_box.setValue(0.3)
            assert "quality_worst" in v.plotter.actors
            v.show_message("nothing")
            assert v.quality_button.isHidden() and v.quality_box.isHidden()
            v.show_mesh(f3, status="Mesh m3")
            assert not v.quality_button.isHidden()
            import pyvista as pv
            field = Path(tmp) / "field.vtu"                       # a result field: no quality controls
            ds = pv.read(str(f2))
            ds.point_data["u"] = ds.points[:, 0]
            ds.save(str(field))
            assert v.edges_button.isHidden()                      # a mesh: always its edges
            v.show_field(field, "u")
            assert v.quality_button.isHidden() and v.quality_box.isHidden()
            assert not v.edges_button.isHidden()                  # a field: edges or not
        finally:
            v.close_plotter()


# ----------------------------------------------------------------------
# The layers of a graphic
# ----------------------------------------------------------------------


def graphic(layers):
    m = M.default_model()
    m["models"][0]["graphics"] = [{"name": "T", "field": "T", "layers": layers}]
    return m


def test_layers_validation():
    """The errors of the layers; a default setting not stored."""
    assert M.validate(graphic([{"type": "arrows", "field": "heat_flux", "count": 20, "scale": 2.0,
                                "color": "red"},
                               {"type": "isolines", "field": "T", "component": None, "count": 5}])) == []
    errors = M.validate(graphic([{"type": "streamlines", "field": "q"},
                                 {"type": "arrows", "field": "", "count": 0, "scale": -1, "color": "pink"},
                                 {"type": "isolines", "field": "T", "scale": 1.0, "component": -1}]))
    for text in ("layers[0]: a layer of type arrows, isolines", "layers[1].field: name of a result field",
                 "layers[1].count", "layers[1].scale: positive", "layers[1].color: black, white",
                 "layers[2].scale: unknown setting of isolines", "layers[2].component"):
        assert any(text in e for e in errors), (text, errors)
    assert any("layers: list expected" in e for e in M.validate(graphic({"type": "arrows"})))
    g = {"name": "T", "field": "T", "layers": [{"type": "arrows", "field": "q"}]}
    E.set_graphic(g, {"layers": []})
    assert "layers" not in g
    m = M.load(EXAMPLES / "busbar_joule.gflab")
    assert M.validate(m) == [] and [lay["type"] for lay in m["models"][0]["graphics"][0]["layers"]] == \
        ["arrows", "isolines"]


def square(three_d=False):
    """The unit square (cube) of tetrahedra/triangles: T = x, V = y, J = (1, 0)."""
    if three_d:
        ds = pv.ImageData(dimensions=(6, 6, 6), spacing=(0.2, 0.2, 0.2)).triangulate()
    else:
        ds = pv.Plane(center=(0.5, 0.5, 0), i_size=1, j_size=1, i_resolution=8,
                      j_resolution=8).triangulate().cast_to_unstructured_grid()
    p = np.asarray(ds.points)
    ds.point_data["T"] = p[:, 0]
    ds.point_data["V"] = p[:, 1]
    ds.point_data["J"] = np.c_[np.ones(len(p)), np.zeros(len(p))]
    return ds


def test_layers_scene():
    """Over T: arrows of J (about count along the side, all along x, their
    length scaled), isolines of V (horizontal, count levels), a missing
    field skipped; in 3D, the isolines on the boundary."""
    if pv is None:
        return
    from getfem_lab.app import scene
    ds = square()
    pl = pv.Plotter(off_screen=True, window_size=(300, 200))
    scene.show_field(pl, ds, "T", layers=[
        {"type": "arrows", "field": "J", "count": 5, "scale": 2.0, "color": "red"},
        {"type": "isolines", "field": "V", "count": 3, "color": "white"},
        {"type": "isolines", "field": "nowhere"}])
    assert "layer0" in pl.actors and "layer1" in pl.actors and "layer2" not in pl.actors
    shown, _ = scene._with_values(ds, "T", None, None, 1.0)
    one = scene._arrows(shown, ds, "J", 5, 1.0)
    two = scene._arrows(shown, ds, "J", 5, 2.0)
    assert one.n_points and np.ptp(np.asarray(two.points)[:, 0]) > np.ptp(np.asarray(one.points)[:, 0])
    lines = pl.actors["layer1"].mapper.dataset
    y = np.round(np.asarray(lines.points)[:, 1], 6)
    assert sorted(set(y)) == [0.25, 0.5, 0.75]
    names = scene.add_layers(pl, shown, ds, [{"type": "isolines", "field": "J", "component": 0, "count": 2}])
    assert names == []                                        # (a constant: no level)
    ds3 = square(True)
    pl3 = pv.Plotter(off_screen=True, window_size=(300, 200))
    scene.show_field(pl3, ds3, "T", layers=[{"type": "isolines", "field": "V", "count": 4}])
    lines = pl3.actors["layer0"].mapper.dataset
    pts = np.asarray(lines.points)
    assert lines.n_points and np.all(np.min(np.minimum(pts, 1 - pts), axis=1) < 1e-9)   # (on the faces)


# ----------------------------------------------------------------------
# The section of a 3D field
# ----------------------------------------------------------------------


def test_section_validation():
    m = graphic([])
    g = m["models"][0]["graphics"][0]
    g["font_size"] = 5
    assert [e for e in M.validate(m) if "graphics[0].font_size" in e]
    g["font_size"] = 20
    g["section"] = {"mode": "slice", "origin": [0, 0, 0.5], "normal": [0, 0, 1]}
    assert M.validate(m) == []
    for bad in ({"mode": "cut", "origin": [0, 0, 0], "normal": [1, 0, 0]},
                {"mode": "clip", "origin": [0, 0], "normal": [1, 0, 0]},
                {"mode": "clip", "origin": [0, 0, 0], "normal": [0, 0, 0]},
                {"mode": "clip", "origin": [0, 0, 0], "normal": [1, 0, 0], "other": 1},
                {"mode": "slice", "origin": [0, 0, 0], "normal": [1, 0, 0], "count": 0}):
        g["section"] = bad
        assert [e for e in M.validate(m) if "graphics[0].section" in e], bad


def test_section_scene():
    """Clip: the part on the side opposite to the normal, the outline of the
    whole shape; slice: the plane only (the field interpolated on it), the
    faint surface around; a plane outside the domain: the whole field, said
    so; the plane in the undeformed configuration."""
    if pv is None:
        return
    from getfem_lab.app import scene
    ds = square(True)
    pl = pv.Plotter(off_screen=True, window_size=(300, 200))
    clip = {"mode": "clip", "origin": [0.3, 0.5, 0.5], "normal": [1, 0, 0]}
    scene.show_field(pl, ds, "T", section=clip, axes=True)
    part = pl.actors["field"].mapper.dataset
    assert np.isclose(part.bounds[1], 0.3) and np.isclose(part.bounds[0], 0.0)
    assert "section_outline" in pl.actors and "section_around" not in pl.actors
    assert np.allclose(pl.renderer.cube_axes_actor.GetBounds()[:2], (0, 1))     # (the whole shape)
    # the edges of the elements: on the cut face, their faces cut; on the boundary kept, their edges
    scene.show_field(pl, ds, "T", section=clip, edges=True)
    assert not pl.actors["field"].prop.show_edges
    wire = pv.wrap(pl.actors["edges"].GetMapper().GetInput())        # (drawn where their faces are seen)
    on = np.isclose(wire.points[:, 0], 0.3)
    assert wire.points[:, 0].max() < 0.3 + 1e-6 and on.any() and (~on).any() and "tri0" in wire.point_data
    tri = [wire.point_data[k] for k in ("tri0", "tri1", "tri2")]
    face = np.all(np.isclose(tri[0], wire.points), axis=1) & (np.linalg.norm(tri[1] - tri[0], axis=1) < 0.05)
    # (the cut face: a small triangle along x)
    n = np.cross(tri[1][face] - tri[0][face], tri[2][face] - tri[0][face])
    assert face.sum() > 50 and np.all(n[:, 0] > 0) and np.allclose(n[:, 1:], 0, atol=1e-6)
    side = (wire.points[:, 0] - 0.3)[~face]                      # the boundary: its own faces, cut
    assert np.isclose(side.max(), 0, atol=1e-6) and side.min() < -0.25
    assert len(np.unique(wire.points[~face], axis=0)) < (~face).sum()       # (a point per segment)
    assert pl.actors["section_outline"].mapper.dataset.points[:, 0].min() > 0.3 - 1e-6   # (the part removed)
    two = dict(clip, mode="slice", origin=[0.5, 0.5, 0.5], count=2)
    scene.show_field(pl, ds, "T", section=two, edges=True)
    assert np.allclose(np.unique(np.round(pl.actors["edges"].mapper.dataset.points[:, 0], 9)), [0.25, 0.75])
    assert pl.actors["section_outline"].mapper.dataset.points[:, 0].min() < 1e-6        # (the whole shape)
    scene.show_field(pl, ds, "T", section=dict(clip, normal=[-1, 0, 0]))
    assert np.isclose(pl.actors["field"].mapper.dataset.bounds[0], 0.3)
    scene.show_field(pl, ds, "T", section=dict(clip, mode="slice", normal=[1, 1, 0]))
    cut = pl.actors["field"].mapper.dataset
    p = np.asarray(cut.points)
    assert cut.n_cells and np.allclose(p[:, 0] + p[:, 1], 0.8)
    assert np.allclose(cut.point_data["_shown"], p[:, 0]) and "section_around" in pl.actors
    ds.point_data["J"] = np.tile([0.0, 0.0, 1.0], (ds.n_points, 1))
    scene.show_field(pl, ds, "T", section=dict(clip, mode="slice", normal=[1, 1, 1]), arrows="J")
    arrows = pl.actors["arrows"].mapper.dataset.n_points          # (oblique: a grid in the plane)
    scene.show_field(pl, ds, "T", section=dict(clip, mode="slice", normal=[0, 0, 1]), arrows="J")
    one = pl.actors["arrows"].mapper.dataset.n_points
    assert 0.5 * arrows < one < 2 * arrows
    scene.show_field(pl, ds, "T", section=dict(clip, mode="slice", origin=[0.5, 0.5, 0.5], count=4), arrows="J")
    p = np.asarray(pl.actors["field"].mapper.dataset.points)
    assert np.allclose(np.unique(np.round(p[:, 0], 9)), [0.125, 0.375, 0.625, 0.875])   # (x: 0 to 1)
    assert 3.5 * one < pl.actors["arrows"].mapper.dataset.n_points < 4.5 * one
    scene.show_field(pl, ds, "T", section=dict(clip, mode="slice", origin=[5, 0, 0]))
    assert pl.actors["field"].mapper.dataset.n_cells == ds.n_cells and "section_note" in pl.actors
    ds.point_data["u"] = np.c_[np.ones(ds.n_points), np.zeros((ds.n_points, 2))]
    scene.show_field(pl, ds, "T", warp="u", scale=1.0, section=clip)
    assert np.isclose(pl.actors["field"].mapper.dataset.bounds[1], 1.3)        # (cut, then deformed)
    # a quadratic prism of VTK (not subdivided by VTK): cut as it is
    tri = np.array([[0, 0], [1, 0], [0, 1]], float)
    mid = 0.5 * (tri + np.roll(tri, -1, axis=0))
    p = np.vstack([np.c_[tri, np.zeros(3)], np.c_[tri, np.ones(3)], np.c_[mid, np.zeros(3)],
                   np.c_[mid, np.ones(3)], np.c_[tri, np.full(3, 0.5)], np.c_[mid, np.full(3, 0.5)]])
    prism = pv.UnstructuredGrid({pv.CellType.BIQUADRATIC_QUADRATIC_WEDGE: np.arange(18)[None]}, p)
    prism.point_data["T"] = p[:, 2]
    assert scene.sectioned(prism, dict(clip, origin=[0.0, 0.0, 0.3], normal=[0, 0, 1])).n_cells
    scene.show_field(pl, prism, "T", section=dict(clip, mode="slice", normal=[0, 0, 1]))
    assert "section_note" not in pl.actors and np.allclose(pl.actors["field"].mapper.dataset.points[:, 2], 0.5)
    pl.close()


def test_section_viewer():
    """The Section bar of a 3D field (not of a 2D one): a mode chosen, the
    plane through the middle normal to x; X/Y/Z, Invert, the slider, typed:
    the section emitted; the plane in the view, moved with the mouse."""
    try:
        from PySide6.QtWidgets import QApplication, QToolButton
    except ImportError:
        return
    if pv is None:
        return
    os.environ.update(QT_QPA_PLATFORM=os.environ.get("QT_QPA_PLATFORM", "offscreen"), GETFEM_LAB_NO_3D="",
                      GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.viewer import Viewer
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        f3, f2 = Path(tmp) / "cube.vtu", Path(tmp) / "square.vtu"
        square(True).save(str(f3))
        square().save(str(f2))
        v = Viewer()
        try:
            if v.plotter is None:
                return
            got = []
            v.sectionChanged.connect(got.append)

            def planes():
                return len(getattr(v.plotter, "widgets", v.plotter).plane_widgets)

            def emitted(section=None):
                v.show_field(f3, "T", view={"section": section})
                app.processEvents()
                return got.pop() if got else "nothing"
            v.show_field(f2, "T")
            assert v.section_bar.isHidden()
            v.show_field(f3, "T")
            assert not v.section_bar.isHidden() and not v.section_slider.isEnabled()
            assert planes() == 0
            v.section_mode.setCurrentIndex(v.section_mode.findData("clip"))
            v.section_mode.activated.emit(v.section_mode.currentIndex())
            sec = emitted()
            assert sec == {"mode": "clip", "origin": [0.5, 0.5, 0.5], "normal": [1.0, 0.0, 0.0]}
            v.show_field(f3, "T", view={"section": sec})
            assert v.section_slider.isEnabled() and v.section_slider.value() == v.SECTION_STEPS // 2
            assert v.section_plane.text() == "0.5, 0.5, 0.5; 1, 0, 0"
            assert planes() == 1
            v.section_handle.setChecked(False)
            assert planes() == 0
            v.section_handle.setChecked(True)
            assert planes() == 1
            v.findChild(QToolButton, "section_z").click()
            sec = emitted(sec)
            assert sec["normal"] == [0.0, 0.0, 1.0] and sec["origin"] == [0.5, 0.5, 0.5]
            v.show_field(f3, "T", view={"section": sec})
            v.findChild(QToolButton, "section_invert").click()
            assert emitted(sec)["normal"] == [0.0, 0.0, -1.0]
            v.show_field(f3, "T", view={"section": sec})
            v.section_slider.setValue(v.SECTION_STEPS // 4)
            assert emitted(sec)["origin"] == [0.5, 0.5, 0.25]
            v.show_field(f3, "T", view={"section": sec})
            v.section_plane.setText("0.2, 0, 0; 1, 1, 0")
            v.section_plane.editingFinished.emit()
            s = emitted(sec)
            assert s["origin"] == [0.2, 0.0, 0.0] and np.allclose(s["normal"], [2 ** -0.5, 2 ** -0.5, 0])
            v._section_dragged((0.0, 1.0, 0.0), (0.5, 0.7, 0.5))            # (the plane moved)
            assert emitted(sec) == {"mode": "clip", "origin": [0.5, 0.7, 0.5], "normal": [0.0, 1.0, 0.0]}
            assert not v.section_count.isEnabled()
            v.section_mode.setCurrentIndex(v.section_mode.findData("slice"))
            v.section_mode.activated.emit(v.section_mode.currentIndex())
            sec = emitted(sec)
            assert sec["mode"] == "slice" and "count" not in sec
            v.show_field(f3, "T", view={"section": sec})
            assert v.section_count.isEnabled()
            v.section_count.setValue(3)
            sec = emitted(sec)
            assert sec["count"] == 3
            v.show_field(f3, "T", view={"section": sec})
            assert v.section_count.value() == 3
            v.section_mode.setCurrentIndex(0)
            v.section_mode.activated.emit(0)
            assert emitted(sec) is None
        finally:
            v.close_plotter()

def test_layers_panel():
    """The settings panel: a layer row each; Add arrows, Add isolines (of
    another field than the shown one), a setting changed, Remove: the
    layers emitted."""
    try:
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from PySide6.QtWidgets import QApplication, QComboBox, QPushButton, QSpinBox, QToolButton
        from getfem_lab.app.properties import PropertiesPanel
    except ImportError:
        return
    QApplication.instance() or QApplication([])
    panel = PropertiesPanel()
    emitted = []
    panel.viewChanged.connect(emitted.append)
    comps = {"T": 1, "V": 1, "J": 2}
    layers = [{"type": "arrows", "field": "J"}, {"type": "isolines", "field": "J", "count": 4}]
    panel.show_result_field("T", 1, {"layers": layers}, False, vectors=("J",), field_comps=comps)
    find = lambda cls, name: panel.findChild(cls, name)          # noqa: E731
    assert find(QComboBox, "layer0_field").currentData() == "J" and find(QSpinBox, "layer1_count").value() == 4
    assert find(QComboBox, "layer1_component") is not None and find(QComboBox, "layer0_component") is None
    find(QPushButton, "add_isolines").click()
    assert emitted[-1] == {"layers": layers + [{"type": "isolines", "field": "V"}]}
    find(QPushButton, "add_arrows").click()
    assert emitted[-1]["layers"][-1] == {"type": "arrows", "field": "J"}
    color = find(QComboBox, "layer1_color")
    color.activated.emit(color.findData("red"))
    assert emitted[-1]["layers"][1] == {"type": "isolines", "field": "J", "count": 4, "color": "red"}
    find(QToolButton, "layer0_remove").click()
    assert emitted[-1] == {"layers": [layers[1]]}


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(name, "ok")
