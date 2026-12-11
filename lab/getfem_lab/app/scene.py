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


"""3D scenes drawn with PyVista: mesh, highlighted selection, result field.

These functions only need a PyVista plotter, so that they can be used (and
tested) off screen as well as in the Qt window.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import numpy as np
import pyvista as pv

SURFACE = "#dfe3e8"
EDGES = "#5b6472"
HIGHLIGHT = "#e4572e"
REFERENCE = "#5b9bd5"         # the section of the rest of a 3D geometry under a profile
FADED = "#eef0f3"
CMAP = "viridis"

_cache: dict[tuple[str, float], pv.DataSet] = {}


def post_file(path: str | Path) -> Path:
    """The fields computed afterwards from the saved state of a VTU file
    (post_getfem.py), in a VTU file next to it."""
    path = Path(path)
    return path.with_name(path.stem + ".post.vtu")


def read(path: str | Path) -> pv.DataSet:
    """Read a VTU file with the fields computed afterwards (post_file),
    cached as long as the files are not modified."""
    path = Path(path)
    post = post_file(path)
    stamp = post.stat().st_mtime if post.exists() else None
    key = (str(path.resolve()), path.stat().st_mtime, stamp)
    if key not in _cache:
        for k in [k for k in _cache if k[0] == key[0]]:
            del _cache[k]
        ds = oriented(pv.read(str(path)))
        if stamp is not None:
            extra = pv.read(str(post))
            if extra.n_points == ds.n_points:          # (the same export: the same points)
                for name in extra.point_data.keys():
                    if name not in ds.point_data.keys():
                        ds.point_data[name] = extra.point_data[name]
        _cache[key] = ds
    return _cache[key]


# a quadratic tetrahedron turned over: the corners 1 and 2 exchanged, with the middle nodes
_TETRA10_FLIP = np.array([0, 2, 1, 3, 6, 5, 4, 7, 9, 8])


def oriented(ds: pv.DataSet) -> pv.DataSet:
    """The quadratic tetrahedra of ds turned positively (in place): VTK's
    surface filter takes the faces of those turned over for boundary faces
    (the inner faces were drawn, the edges missing); GetFEM's structured
    meshes, for one, have tetrahedra of both orientations."""
    if not isinstance(ds, pv.UnstructuredGrid) or not ds.n_cells:
        return ds
    types = np.asarray(ds.celltypes)
    quad_tets = np.flatnonzero(types == 24)
    if not len(quad_tets):
        return ds
    from vtkmodules.util.numpy_support import vtk_to_numpy
    cells = ds.GetCells()
    off = vtk_to_numpy(cells.GetOffsetsArray())
    conn = vtk_to_numpy(cells.GetConnectivityArray())       # (a view: changed in place)
    rows = off[quad_tets][:, None] + np.arange(10)[None]
    T = conn[rows]
    X = np.asarray(ds.points, float)
    det = np.einsum("ij,ij->i", np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), X[T[:, 3]] - X[T[:, 0]])
    bad = det < 0
    if bad.any():
        conn[rows[bad]] = T[bad][:, _TETRA10_FLIP]
        cells.GetConnectivityArray().Modified()
        cells.Modified()
        ds.Modified()
    return ds


def is_planar(ds: pv.DataSet) -> bool:
    b = ds.bounds
    return abs(b[5] - b[4]) <= 1e-12 * max(abs(b[1] - b[0]), abs(b[3] - b[2]), 1e-300)


def size(ds: pv.DataSet) -> float:
    b = np.asarray(ds.bounds)
    return float(np.linalg.norm(b[1::2] - b[0::2])) or 1.0


def field_names(ds: pv.DataSet) -> dict[str, int]:
    """{name: number of components} of the point and cell arrays."""
    out = {}
    for data in (ds.point_data, ds.cell_data):
        for name in data.keys():
            if not name.startswith("vtk"):
                arr = data[name]
                out[name] = 1 if arr.ndim == 1 else arr.shape[1]
    return out


def set_style(plotter, planar: bool) -> None:
    """Mouse interaction: pan and zoom for a planar model (rotation only with
    Ctrl), free rotation in 3D. Nothing to do for an off-screen plotter."""
    try:
        plotter.enable_2d_style() if planar else plotter.enable_trackball_style()
    except (AttributeError, TypeError):
        pass


def _camera(plotter, ds, reset: bool) -> None:
    if not reset:
        return
    planar = is_planar(ds)
    if planar:
        plotter.view_xy()
        plotter.enable_parallel_projection()
    else:
        plotter.disable_parallel_projection()
        plotter.view_isometric()
    set_style(plotter, planar)
    plotter.reset_camera()


# ------------------------------------------------------------------ curved (quadratic) elements

CURVED = 2              # default subdivision level of the display of quadratic elements

# the edges of the quadratic cells of VTK: (corner, middle node, corner)
_QUADRATIC_EDGES = {
    21: [(0, 2, 1)],                                                          # edge
    22: [(0, 3, 1), (1, 4, 2), (2, 5, 0)],                                    # triangle
    23: [(0, 4, 1), (1, 5, 2), (2, 6, 3), (3, 7, 0)],                         # quadrangle
    24: [(0, 4, 1), (1, 5, 2), (2, 6, 0), (0, 7, 3), (1, 8, 3), (2, 9, 3)],   # tetrahedron
    25: [(0, 8, 1), (1, 9, 2), (2, 10, 3), (3, 11, 0), (4, 12, 5), (5, 13, 6), (6, 14, 7), (7, 15, 4),
         (0, 16, 4), (1, 17, 5), (2, 18, 6), (3, 19, 7)],                     # hexahedron
    26: [(0, 6, 1), (1, 7, 2), (2, 8, 0), (3, 9, 4), (4, 10, 5), (5, 11, 3),
         (0, 12, 3), (1, 13, 4), (2, 14, 5)],                                 # wedge
}
_QUADRATIC_EDGES[28] = _QUADRATIC_EDGES[23]          # biquadratic quadrangle
_QUADRATIC_EDGES[29] = _QUADRATIC_EDGES[25]          # triquadratic hexahedron
_QUADRATIC_EDGES[32] = _QUADRATIC_EDGES[26]          # biquadratic wedge


def is_curved(ds: pv.DataSet) -> bool:
    """The dataset has quadratic cells (a mesh of geometric order 2)."""
    types = getattr(ds, "celltypes", None)
    return types is not None and len(types) > 0 and bool(np.isin(types, list(_QUADRATIC_EDGES)).any())


def extract_surface(ds, **kw):
    """ds.extract_surface(**kw) with the same algorithm for every PyVista
    (the recent ones warn when it is not given, its default to change)."""
    method = type(ds).extract_surface
    if _takes_algorithm.setdefault(type(ds), "algorithm" in inspect.signature(method).parameters):
        kw.setdefault("algorithm", "dataset_surface")
    return ds.extract_surface(**kw)


_takes_algorithm: dict = {}


def surface(ds: pv.DataSet, level: int = CURVED) -> pv.DataSet:
    """What is drawn of a dataset: for quadratic cells, their outer surface,
    each face subdivided `level` times (its points placed by the quadratic
    interpolation, and the point data interpolated: curved faces, curved
    color maps); level 0, the faces through their corners."""
    if not is_curved(ds):
        return ds
    return extract_surface(ds, nonlinear_subdivision=max(0, int(level)))


_VOLUME_TYPES = {10, 11, 12, 13, 14, 24, 25, 26, 27, 29, 32, 33}   # VTK cells of dimension 3
_LINE_TYPES = {3, 4, 21, 35, 68}                                    # VTK cells of dimension 1
CURVE = "#2f5d8a"                                                   # the elements of a curve


def is_curve(ds: pv.DataSet) -> bool:
    """The dataset has cells of dimension 1 only (the mesh of a curve)."""
    types = getattr(ds, "celltypes", None)
    return types is not None and len(types) > 0 and bool(np.isin(types, list(_LINE_TYPES)).all())


def curve_ends(ds: pv.DataSet) -> np.ndarray:
    """The ends of the elements of a curve (not the inner nodes of the
    quadratic ones): points x 3."""
    from .vector2d import cell_rows
    ids = np.unique([r[k] for r in cell_rows(ds.GetCells()) for k in (0, 1) if len(r) >= 2])
    return np.asarray(ds.points, float)[ids] if len(ids) else np.zeros((0, 3))


def show_curve(plotter, mesh: pv.DataSet, selection: pv.DataSet | None = None, edges: bool = True,
               level: int = CURVED) -> None:
    """The mesh of a curve: its elements as thick lines (on their parabolas
    for quadratic ones), their ends as dots; a selection highlighted (its
    points or its elements)."""
    faded = selection is not None and selection.n_points > 0
    plotter.add_mesh(_wire(mesh, level), color=CURVE, opacity=0.45 if faded else 1.0, line_width=3,
                     lighting=False, name="mesh")
    ends = curve_ends(mesh)
    if edges and len(ends):
        plotter.add_mesh(pv.PolyData(ends), color=EDGES, point_size=7, render_points_as_spheres=True,
                         lighting=False, name="edges")
    if faded:
        if selection.n_cells and selection.get_cell(0).dimension == 1:
            plotter.add_mesh(_wire(selection, level), color=HIGHLIGHT, line_width=5, lighting=False,
                             name="selection")
        else:
            plotter.add_mesh(pv.PolyData(np.asarray(selection.points, float)), color=HIGHLIGHT, point_size=14,
                             render_points_as_spheres=True, lighting=False, name="selection")


def _row_codes(A: np.ndarray):
    """Rows of nonnegative integers as single integers (None if too large)."""
    A = np.asarray(A, np.int64)
    n = int(A.max()) + 1 if A.size else 1
    if n ** A.shape[1] >= 2 ** 62:
        return None
    code = np.zeros(len(A), np.int64)
    for j in range(A.shape[1]):
        code = code * n + A[:, j]
    return code


def _rows_once(A: np.ndarray) -> np.ndarray:
    """Mask of the rows seen once in A (faster than np.unique with axis)."""
    code = _row_codes(A)
    if code is None:
        _, inv, count = np.unique(A, axis=0, return_inverse=True, return_counts=True)
        return count[inv.ravel()] == 1
    _, inv, count = np.unique(code, return_inverse=True, return_counts=True)
    return count[inv] == 1


def _unique_rows(A: np.ndarray) -> np.ndarray:
    code = _row_codes(A)
    if code is None:
        return np.unique(A, axis=0)
    _, first = np.unique(code, return_index=True)
    return np.asarray(A)[first]


def _boundary_pairs(ds: pv.DataSet):
    """For a mesh of solid elements: the edges of its boundary faces, as
    lines between the corners, and their pairs of corners (indices of the
    points of ds); (None, None) for a mesh without solid elements (or with
    quadratic solid elements other than tetrahedra: all their edges)."""
    types = set(np.unique(np.asarray(getattr(ds, "celltypes", []))).tolist())
    if not types & _VOLUME_TYPES:
        return None, None
    if types <= {10, 24}:                         # tetrahedra (GetFEM, Gmsh, Netgen): their faces seen once
        cells = ds.cells_dict
        T = np.vstack([np.asarray(cells[t])[:, :4] for t in (10, 24) if t in cells])
        F = np.sort(np.vstack([T[:, list(f)] for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))]), axis=1)
        F = F[_rows_once(F)]
        pairs = _unique_rows(np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [0, 2]]]), axis=1))
    elif types & {24, 25, 26, 27, 29, 32, 33}:   # other quadratic solids: all the edges
        return None, None
    else:                                        # linear solids: the surface of VTK
        surf = extract_surface(ds, pass_pointid=True)
        edges = surf.extract_all_edges()         # (the point data follows: the indices in ds)
        ids = np.asarray(edges.point_data["vtkOriginalPointIds"])
        lines = np.asarray(edges.lines).reshape(-1, 3)[:, 1:]
        pairs = np.unique(np.sort(ids[lines], axis=1), axis=0) if len(lines) else np.zeros((0, 2), int)
    lines = np.hstack([np.full((len(pairs), 1), 2), pairs]).ravel()
    return pv.PolyData(np.asarray(ds.points, float), lines=lines), pairs


def _wire(ds: pv.DataSet, level: int = CURVED) -> pv.DataSet:
    """Edges of the elements, only those of the boundary for solid
    elements (the inner ones, just behind the faces, would show through
    them near the surface); for quadratic elements, each edge drawn by
    2^level segments on its parabola (straight between the corners for
    level 0, as the faces of surface())."""
    if not ds.n_cells:
        return ds
    surface_edges, boundary = _boundary_pairs(ds)
    if not is_curved(ds):
        if surface_edges is not None:
            return surface_edges
        return extract_surface(ds) if is_curve(ds) else ds.extract_all_edges()   # (the lines themselves)
    triples = []
    types = np.asarray(ds.celltypes)
    for t, edges in _QUADRATIC_EDGES.items():
        if not np.any(types == t):
            continue
        conn = ds.cells_dict.get(t)
        if conn is None:
            continue
        conn = np.asarray(conn)
        triples += [conn[:, list(e)] for e in edges]
    if not triples:
        return ds.extract_all_edges()
    T = np.vstack(triples)
    key = np.sort(T[:, [0, 2]], axis=1)
    _, first = np.unique(key, axis=0, return_index=True)          # each edge once
    T = T[np.sort(first)]
    if boundary is not None:                                      # solid elements: the boundary edges
        on = set(map(tuple, boundary.tolist()))
        T = T[np.array([(min(a, b), max(a, b)) in on for a, b in T[:, [0, 2]].tolist()], bool)]
    k = 2 ** int(level) if level > 0 else 1          # level 0: from corner to corner, as the faces drawn
    t = np.linspace(0.0, 1.0, k + 1)
    w = np.stack([(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)])   # quadratic Lagrange
    X = np.asarray(ds.points, float)
    P = np.einsum("jk,ejd->ekd", w, X[T])                          # edges x samples x 3
    n = len(T)
    ids = np.arange(n * (k + 1)).reshape(n, k + 1)
    lines = np.hstack([np.full((n, 1), k + 1), ids]).ravel()
    return pv.PolyData(P.reshape(-1, 3), lines=lines)


def _same_points(Y: np.ndarray, X: np.ndarray, tol: float):
    """The points of Y numbered, the same number for those within about tol
    (computed twice at the same place: Y float32 from VTK); and for each
    point of X, the number of a point of Y within tol/2 (-1 for none). Two
    roundings of the coordinates to a grid of step tol, the second shifted
    by half a step: two close points fall in the same cell of one of them."""
    def lookup(keys, K):
        if not len(keys):
            return np.full(len(K), -1)
        kv, Kv = (np.ascontiguousarray(a).view([("", np.int64)] * 3).ravel() for a in (keys, K))
        pos = np.minimum(np.searchsorted(kv, Kv), len(keys) - 1)
        return np.where(kv[pos] == Kv, pos, -1)
    Y, X = np.asarray(Y, float), np.asarray(X, float)
    keys, ids = np.unique(np.floor(Y / tol).astype(np.int64), axis=0, return_inverse=True)
    ids = ids.ravel()
    found = lookup(keys, np.floor(X / tol).astype(np.int64))
    rep = np.zeros(len(keys), int)
    rep[ids] = np.arange(len(Y))
    out = np.where(found >= 0, ids[rep[np.maximum(found, 0)]], -1)
    missing = out < 0
    if np.any(missing):                                  # the shifted grid
        keys2, ids2 = np.unique(np.floor(Y / tol + 0.5).astype(np.int64), axis=0, return_inverse=True)
        rep2 = np.zeros(len(keys2), int)
        rep2[ids2.ravel()] = np.arange(len(Y))
        f2 = lookup(keys2, np.floor(X[missing] / tol + 0.5).astype(np.int64))
        out[missing] = np.where(f2 >= 0, ids[rep2[np.maximum(f2, 0)]], -1)
    return ids, out


def _padded_lines(poly) -> np.ndarray:
    """The lines of a PolyData as [n, i0, ..., n, ...] (through VTK)."""
    from .vector2d import cell_rows
    rows = cell_rows(poly.GetLines())
    return np.concatenate([np.concatenate([[len(r)], r]) for r in rows]).astype(np.int64) if rows else np.zeros(0, np.int64)


def _segments(lines: np.ndarray) -> np.ndarray:
    """The segments (pairs of point indices) of the polylines of VTK."""
    if not len(lines):
        return np.zeros((0, 2), int)
    k = int(lines[0])
    if k >= 2 and len(lines) % (k + 1) == 0 and np.all(lines[::k + 1] == k):   # all of k points
        ids = lines.reshape(-1, k + 1)[:, 1:]
        return np.stack([ids[:, :-1], ids[:, 1:]], axis=2).reshape(-1, 2)
    segs, i = [], 0
    while i < len(lines):
        k = int(lines[i])
        ids = lines[i + 1:i + 1 + k]
        segs.append(np.stack([ids[:-1], ids[1:]], axis=1))
        i += k + 1
    return np.concatenate(segs)


def facing_wire(ds: pv.DataSet, level: int = CURVED) -> pv.PolyData | None:
    """The edges of the boundary of a mesh of solid elements (as _wire),
    each segment once per boundary triangle drawn along it, with the three
    corners of that triangle, in the order seen from outside (the boundary
    being closed), at both ends
    (point arrays tri0, tri1, tri2): the shader of cull_back_edges drops the
    copies whose triangle is turned away from the camera, so that an edge
    shows only if one of its faces does. Without that, the edges of the
    faces behind a silhouette show over the surface for a few pixels (the
    polygon offset of behind_lines lets the lines win just in front of the
    surface). None for a mesh without solid elements."""
    types = set(np.unique(np.asarray(getattr(ds, "celltypes", []))).tolist())
    if not types & _VOLUME_TYPES:
        return None
    wire = _wire(ds, level)
    if not wire.n_points or not getattr(wire, "n_lines", 0):
        return None
    surf = extract_surface(ds, nonlinear_subdivision=max(0, int(level)) if is_curved(ds) else 0).triangulate()
    if not surf.n_cells:
        return None
    # the triangles seen from outside: made consistent along their edges, then
    # each closed part turned outward (VTK: from its leftmost point)
    from vtkmodules.vtkFiltersCore import vtkPolyDataNormals
    f = vtkPolyDataNormals()
    f.SetInputData(surf.clean(tolerance=1e-9, absolute=False))
    f.ConsistencyOn()
    f.AutoOrientNormalsOn()
    f.SplittingOff()
    f.ComputePointNormalsOff()
    f.ComputeCellNormalsOn()                      # (without normals, nothing is reordered)
    f.Update()
    surf = pv.wrap(f.GetOutput())
    Y = np.asarray(surf.points, float)
    from .vector2d import cell_rows
    F = np.array([r for r in cell_rows(surf.GetPolys()) if len(r) == 3], np.int64).reshape(-1, 3)
    # the segments of the wire as pairs of points of the surface (found by their coordinates)
    seg = _segments(_padded_lines(wire))
    X = np.asarray(wire.points, float)
    tol = max(1e-5 * size(ds), 2e-6 * float(np.max(np.abs(Y))) if Y.size else 0.0, 1e-300)  # (float32: 6e-8)
    inv, sid = _same_points(Y, X, tol)
    m = int(inv.max()) + 1
    # the edges of the triangles, coded, with their triangle
    TE = np.sort(np.stack([inv[F[:, [0, 1]]], inv[F[:, [1, 2]]], inv[F[:, [2, 0]]]], axis=1), axis=2)
    code = (TE[..., 0] * m + TE[..., 1]).ravel()
    tri_of = np.repeat(np.arange(len(F)), 3)
    order = np.argsort(code, kind="stable")
    code, tri_of = code[order], tri_of[order]
    a, b = sid[seg[:, 0]], sid[seg[:, 1]]
    ok = (a >= 0) & (b >= 0)
    sc = np.where(ok, np.minimum(a, b) * m + np.maximum(a, b), -1)
    lo, hi = np.searchsorted(code, sc, "left"), np.searchsorted(code, sc, "right")
    count = np.where(ok, hi - lo, 0)
    P0, P1, T0, T1, T2 = [], [], [], [], []
    alone = count == 0                                   # not found on the surface: always drawn
    if np.any(alone):
        q0, q1 = X[seg[alone, 0]], X[seg[alone, 1]]
        P0.append(q0), P1.append(q1), T0.append(q0), T1.append(q0), T2.append(q0)
    for j in range(int(count.max()) if len(count) else 0):
        sel = count > j
        t = F[tri_of[lo[sel] + j]]
        P0.append(X[seg[sel, 0]]), P1.append(X[seg[sel, 1]])
        T0.append(Y[t[:, 0]]), T1.append(Y[t[:, 1]]), T2.append(Y[t[:, 2]])
    P0, P1 = np.concatenate(P0), np.concatenate(P1)
    k = len(P0)
    out = pv.PolyData(np.stack([P0, P1], axis=1).reshape(-1, 3),
                      lines=np.hstack([np.full((k, 1), 2), np.arange(2 * k).reshape(k, 2)]).ravel())
    for name, T in (("tri0", T0), ("tri1", T1), ("tri2", T2)):
        T = np.concatenate(T)
        out.point_data[name] = np.repeat(T, 2, axis=0).astype(np.float32)
    return out


_FACING_VS_DEC = """//VTK::Normal::Dec
in vec3 tri0;
in vec3 tri1;
in vec3 tri2;
out float facingVSOutput;
"""
_FACING_VS_IMPL = """//VTK::Normal::Impl
  {
    vec4 qa = MCDCMatrix * vec4(tri0, 1.0);
    vec4 qb = MCDCMatrix * vec4(tri1, 1.0);
    vec4 qc = MCDCMatrix * vec4(tri2, 1.0);
    if (qa.w > 0.0 && qb.w > 0.0 && qc.w > 0.0) {
      vec2 u = qb.xy / qb.w - qa.xy / qa.w;
      vec2 v = qc.xy / qc.w - qa.xy / qa.w;
      facingVSOutput = u.x * v.y - u.y * v.x;
    } else {
      facingVSOutput = 1.0;
    }
  }
"""
_FACING_FS_DEC = """//VTK::Normal::Dec
in float facingVSOutput;
"""
_FACING_FS_IMPL = """//VTK::Clip::Impl
  if (facingVSOutput < 0.0) { discard; }
"""


def cull_back_edges(actor):
    """The lines of facing_wire drawn only where their triangle faces the
    camera (its corners projected by the vertex shader: the sign of its area
    on the screen; no cost on the processor as the view turns)."""
    mapper = actor.GetMapper() if actor is not None else None
    if mapper is None:
        return actor
    from vtkmodules.vtkCommonDataModel import vtkDataObject
    for name in ("tri0", "tri1", "tri2"):
        mapper.MapDataArrayToVertexAttribute(name, name, vtkDataObject.FIELD_ASSOCIATION_POINTS, -1)
    if hasattr(mapper, "SetVBOShiftScaleMethod"):
        mapper.SetVBOShiftScaleMethod(0)          # the positions as given: the corners are not shifted
    sp = actor.GetShaderProperty()
    sp.AddVertexShaderReplacement("//VTK::Normal::Dec", True, _FACING_VS_DEC, False)
    sp.AddVertexShaderReplacement("//VTK::Normal::Impl", True, _FACING_VS_IMPL, False)
    sp.AddFragmentShaderReplacement("//VTK::Normal::Dec", True, _FACING_FS_DEC, False)
    sp.AddFragmentShaderReplacement("//VTK::Clip::Impl", True, _FACING_FS_IMPL, False)
    return actor


def add_edges(plotter, ds: pv.DataSet, level: int = CURVED, name: str = "edges", color=EDGES,
              opacity: float = 1.0, line_width: float = 1):
    """The edges of the elements of ds (see _wire); for solid elements, those
    of the faces turned to the camera only (facing_wire)."""
    wire = facing_wire(ds, level) if not is_planar(ds) else None
    if wire is None:
        return plotter.add_mesh(_wire(ds, level), color=color, opacity=opacity, line_width=line_width,
                                lighting=False, name=name)
    return add_facing(plotter, wire, name, color, opacity, line_width)


def add_facing(plotter, wire: pv.PolyData, name: str = "edges", color=EDGES, opacity: float = 1.0,
               line_width: float = 1):
    """Lines with their triangles (as facing_wire), drawn where these face the camera."""
    from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper
    mapper = vtkPolyDataMapper()                 # (that of OpenGL: its vertex attributes)
    mapper.SetInputData(wire)
    mapper.ScalarVisibilityOff()
    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(pv.Color(color).float_rgb)
    prop.SetOpacity(opacity)
    prop.SetLineWidth(line_width)
    prop.LightingOff()
    plotter.add_actor(actor, name=name, reset_camera=False)
    return cull_back_edges(actor)


def _outline(ds: pv.DataSet, level: int = CURVED) -> pv.DataSet:
    """Contour of the domain: boundary edges in 2D, feature edges in 3D."""
    surf = extract_surface(ds, nonlinear_subdivision=level if is_curved(ds) else 0)
    if is_planar(ds):
        return surf.extract_feature_edges(boundary_edges=True, feature_edges=False,
                                          manifold_edges=False, non_manifold_edges=False)
    return surf.extract_feature_edges(feature_angle=30)


def clear(plotter) -> None:
    plotter.clear()
    plotter.clear_plane_widgets()
    plotter.remove_scalar_bar() if plotter.scalar_bars else None
    plotter.remove_bounds_axes()


def message(plotter, text: str) -> None:
    clear(plotter)
    plotter.add_text(text, position="upper_left", font_size=10, color="#444444")


def behind_lines(actor):
    """The faces of an actor drawn a little behind the lines at the same
    place (the edges of the elements, the isolines): without it, the depth
    test lets the faces hide parts of the edges, which appear and
    disappear as the view turns. An offset of the depth of the polygons in
    the depth buffer (OpenGL polygon offset): no cost at drawing. Mostly a
    constant offset (units; the lines get their own, -4 units): the part
    proportional to the slope of the face (factor) is kept small, since it
    grows without bound on the faces seen edge on, near the silhouettes,
    where it let the edges of the faces behind show through."""
    mapper = actor.GetMapper() if actor is not None else None
    if mapper is not None:
        mapper.SetResolveCoincidentTopologyToPolygonOffset()
        mapper.SetRelativeCoincidentTopologyPolygonOffsetParameters(0.5, 2.0)
    return actor


def show_mesh(plotter, mesh: pv.DataSet, selection: pv.DataSet | None = None,
              title: str = "", reset: bool = True, edges: bool = True, level: int = CURVED) -> None:
    """The mesh, and optionally a selection (faces or elements) highlighted;
    level: the subdivisions of quadratic elements (see surface)."""
    clear(plotter)
    if is_curve(mesh):
        show_curve(plotter, mesh, selection, edges, level)
        if title:
            plotter.add_text(title, position="upper_left", font_size=10, color="#444444", name="title")
        _camera(plotter, mesh, reset)
        return
    planar = is_planar(mesh)
    faded = selection is not None
    behind_lines(plotter.add_mesh(surface(mesh, level), color=FADED if faded else SURFACE,
                                  opacity=1.0 if planar or not faded else 0.35,
                                  show_edges=False, lighting=not planar, name="mesh"))
    if edges:
        add_edges(plotter, mesh, level, color=EDGES, opacity=0.35 if faded else 1.0, line_width=1, name="edges")
    if selection is not None and selection.n_points:
        dim = selection.get_cell(0).dimension if selection.n_cells else 0
        if dim == 1:   # boundary of a 2D domain
            plotter.add_mesh(selection, color=HIGHLIGHT, line_width=5, lighting=False,
                             render_lines_as_tubes=False, name="selection")
        else:
            behind_lines(plotter.add_mesh(surface(selection, level), color=HIGHLIGHT, show_edges=False,
                                          lighting=not planar, name="selection"))
            if edges:
                add_edges(plotter, selection, level, color="#7a2a14", line_width=1, name="selection_edges")
    if title:
        plotter.add_text(title, position="upper_left", font_size=10, color="#444444", name="title")
    _camera(plotter, mesh, reset)


QUALITY_CMAP = "RdYlGn"          # red: the bad elements, green: the good ones


def mesh_quality(mesh: pv.DataSet) -> np.ndarray:
    """The quality of each cell of a mesh (quality.cell_quality), kept with
    the dataset (the meshes read are cached)."""
    from .. import quality as Q
    from .vector2d import cell_rows
    cached = getattr(mesh, "_getfem_quality", None)
    if cached is not None and len(cached) == mesh.n_cells:
        return cached
    q = Q.cell_quality(mesh.points, mesh.celltypes, cell_rows(mesh.GetCells()))
    try:
        mesh._getfem_quality = q
    except AttributeError:
        pass
    return q


def show_quality(plotter, mesh: pv.DataSet, threshold: float, reset: bool = True, edges: bool = True,
                 level: int = CURVED) -> str:
    """The quality of the elements of a mesh (from 0, red, to 1, green).
    Elements of a plane or a surface: all of them colored, those below the
    threshold outlined; solid elements: the mesh translucent, and only the
    elements below the threshold, opaque and colored. Returns the summary
    (minimum, mean, number below the threshold)."""
    from .. import quality as Q
    clear(plotter)
    q = mesh_quality(mesh)
    shown = mesh.copy()
    shown.cell_data["quality"] = np.nan_to_num(q, nan=1.0)
    bad = np.flatnonzero(np.isfinite(q) & (q < threshold))
    planar = is_planar(mesh)
    bar = {"title": "quality", "vertical": True, "position_x": 0.86, "position_y": 0.1, "height": 0.65,
           "width": 0.05, "fmt": "%.2g", "color": "#333333", "n_labels": 6, "title_font_size": 14,
           "label_font_size": 12}
    solid = bool(np.isin(mesh.celltypes, list(_VOLUME_TYPES)).any())
    if not solid:
        behind_lines(plotter.add_mesh(surface(shown, level), scalars="quality", cmap=QUALITY_CMAP,
                                      clim=(0.0, 1.0), show_edges=False, lighting=not planar,
                                      scalar_bar_args=bar, name="mesh"))
        if edges:
            add_edges(plotter, shown, level, color=EDGES, line_width=1, name="edges")
        if len(bad):
            add_edges(plotter, shown.extract_cells(bad), level, color="#1b1b1b", line_width=3,
                      name="quality_worst")
    else:
        plotter.add_mesh(surface(mesh, level), color=FADED, opacity=0.18, show_edges=False,
                         name="mesh", pickable=False)
        plotter.add_mesh(_outline(mesh, level), color=EDGES, opacity=0.6, line_width=1, lighting=False,
                         name="outline")
        if len(bad):
            worst = shown.extract_cells(bad)
            behind_lines(plotter.add_mesh(surface(worst, level), scalars="quality", cmap=QUALITY_CMAP,
                                          clim=(0.0, 1.0), show_edges=False, scalar_bar_args=bar,
                                          name="quality_worst"))
            add_edges(plotter, worst, level, color="#1b1b1b", line_width=1, name="quality_worst_edges")
    _camera(plotter, mesh, reset)
    return Q.summary(q, threshold)


def deformation_scale(ds: pv.DataSet, name: str) -> float:
    """Factor such that the largest displacement is 10% of the model size."""
    u = np.asarray(ds.point_data[name])
    umax = float(np.max(np.linalg.norm(u.reshape(len(u), -1), axis=1))) if len(u) else 0.0
    return 0.1 * size(ds) / umax if umax > 0 else 1.0


from ..model import COLORMAPS as CMAPS  # noqa: E402
CUT = "#d62728"


def values(ds: pv.DataSet, name: str, component: int | None = None) -> tuple[np.ndarray, str]:
    """The scalar shown for a field (a component or the magnitude of a vector),
    at the points (cell values are averaged to the points), and its label."""
    if name in ds.point_data:
        arr = np.asarray(ds.point_data[name])
    else:
        arr = np.asarray(ds.cell_data_to_point_data().point_data[name])
    if arr.ndim == 1:
        return arr.astype(float), name
    if component is None:
        return np.linalg.norm(arr, axis=1), f"|{name}|"
    return arr[:, component].astype(float), f"{name} ({'xyz'[component] if component < 3 else component})"


def _with_values(ds: pv.DataSet, name: str, component, warp, scale) -> tuple[pv.DataSet, str]:
    """A copy of ds holding the shown scalar "_shown", deformed by `warp`."""
    shown = ds.copy()
    shown.point_data["_shown"], label = values(ds, name, component)
    if warp and warp in ds.point_data:
        vec = np.asarray(ds.point_data[warp])
        if vec.ndim == 2 and vec.shape[1] < 3:
            vec = np.hstack([vec, np.zeros((len(vec), 3 - vec.shape[1]))])
        shown.points = ds.points + scale * vec
    return shown, label


def _side(points, section: dict) -> np.ndarray:
    """The signed distances of the points to the plane of a section."""
    return (np.asarray(points, float) - section["origin"]) @ np.asarray(section["normal"], float)


def _slice_levels(ds: pv.DataSet, section: dict) -> tuple[list[float], float]:
    """The levels of _side of the slices of a section across ds, and their spacing."""
    count = int(section.get("count", 1))
    d = float(np.ptp(_side(ds.points, section))) / count or 1.0
    return [(k - (count - 1) / 2) * d for k in range(count)], d


def section_edges(ds: pv.DataSet, shown: pv.DataSet, section: dict, level: int = CURVED) -> pv.PolyData:
    """The edges of the elements on a section of ds (see sectioned), on
    `shown` (ds deformed, the same points): the lines where the plane cuts
    the faces of the elements and, for a clip, the edges of the boundary on
    the part kept (not those of the subdivisions of the cells). For a clip,
    with their triangles (as facing_wire, see add_facing): the lines of the
    cut face facing as its normal, those of the boundary as their faces."""
    slice_ = section.get("mode") == "slice"
    cut = shown.copy()
    cut.point_data["_side"] = _side(ds.points, section)
    faces = extract_surface(cut.shrink(1.0), nonlinear_subdivision=max(0, int(level)))  # (every element)
    lines = faces.contour(isosurfaces=_slice_levels(ds, section)[0] if slice_ else [0.0], scalars="_side")
    if slice_:
        return lines
    wire, ref = facing_wire(shown, level), facing_wire(ds, level)
    if wire is None or ref is None or wire.n_points != ref.n_points:
        wire, ref = _wire(shown, level), _wire(ds, level)
        wire.point_data["_side"] = _side(ref.points, section)       # (the same points, undeformed)
        return lines.merge(wire.clip_scalar(scalars="_side", value=0.0, invert=True))
    # each segment of the facing wire: its 2 points and its triangle; clipped here, as the filters
    # of VTK merge the points (and so the triangles); not the inner edges (no triangle: cut, they show)
    P = np.asarray(wire.points, float).reshape(-1, 2, 3)
    side = _side(ref.points, section).reshape(-1, 2)
    tri = [np.asarray(wire.point_data[k])[0::2] for k in ("tri0", "tri1", "tri2")]
    keep = (side.min(axis=1) <= 0) & ~np.all(tri[0] == tri[1], axis=1)
    P, side, tri = P[keep], side[keep], [t[keep] for t in tri]
    for j in (0, 1):                        # the end beyond the plane: moved onto it
        out = side[:, j] > 0
        t = side[out, j] / (side[out, j] - side[out, 1 - j])
        P[out, j] += t[:, None] * (P[out, 1 - j] - P[out, j])
    k = len(P)
    kept = pv.PolyData(P.reshape(-1, 3), lines=np.hstack([np.full((k, 1), 2), np.arange(2 * k).reshape(k, 2)]).ravel())
    for name, t in zip(("tri0", "tri1", "tri2"), tri):
        kept.point_data[name] = np.repeat(t, 2, axis=0).astype(np.float32)
    # the lines of the cut face: a triangle turned as the normal
    lines = pv.PolyData(lines.points, lines=lines.lines)
    n = np.asarray(section["normal"], float)
    n /= np.linalg.norm(n)
    e1 = np.eye(3)[np.argmin(np.abs(n))]
    e1 = e1 - (e1 @ n) * n
    e1 /= np.linalg.norm(e1)
    h = 0.01 * size(ds)
    p = np.asarray(lines.points, float)
    for name, q in (("tri0", p), ("tri1", p + h * e1), ("tri2", p + h * np.cross(n, e1))):
        lines.point_data[name] = q.astype(np.float32)
    return lines.merge(kept, merge_points=False)


def sectioned(ds: pv.DataSet, section: dict | None, level: int = CURVED) -> pv.DataSet:
    """The part of ds behind the plane of a section (clip: on the side
    opposite to its normal) or its section by the plane (slice; "count"
    parallel planes, evenly spaced across ds, the middle one through the
    origin, their index in "_slice"), the plane in the undeformed
    configuration and the data interpolated; quadratic cells first
    subdivided `level` times (if all of them can be: not the quadratic
    prisms of VTK, cut then as they are). None: ds."""
    if not section:
        return ds
    src = ds.copy()
    if is_curved(ds):
        src.cell_data["_cell"] = np.arange(src.n_cells)
        fine = src.tessellate(max_n_subdivide=max(1, int(level)))
        if fine.n_cells and np.unique(fine.cell_data["_cell"]).size == src.n_cells:
            src = fine
        src.cell_data.pop("_cell", None)
    src.point_data["_side"] = _side(src.points, section)
    if section.get("mode") == "slice":
        levels, d = _slice_levels(ds, section)
        part = src.contour(isosurfaces=levels, scalars="_side")
        if len(levels) > 1 and part.n_points:
            mid = (len(levels) - 1) / 2
            part.point_data["_slice"] = np.rint(np.asarray(part.point_data["_side"]) / d + mid).astype(int)
    else:
        part = src.clip_scalar(scalars="_side", value=0.0, invert=True)
    for data in (part.point_data, src.point_data):
        data.pop("_side", None)
    return part


def isoline_levels(lo: float, hi: float, n: int) -> np.ndarray:
    """n levels strictly between lo and hi, evenly spaced."""
    if n <= 0 or not hi > lo:
        return np.array([])
    return np.linspace(lo, hi, n + 2)[1:-1]


def _grid_points(p: np.ndarray, step: float) -> np.ndarray:
    """The points of a regular grid of step `step` covering the points p.
    Along the axes, or in the plane of p if they are flat: along the
    projection of the axis the most in the plane, and normal to it."""
    c = p.mean(axis=0)
    _, s, vt = np.linalg.svd(p - c, full_matrices=False)
    if len(s) == 3 and s[2] <= 1e-6 * s[0]:
        n = vt[2]
        e1 = np.eye(3)[np.argmin(np.abs(n))]
        e1 = e1 - (e1 @ n) * n
        e1 /= np.linalg.norm(e1)
        axes = np.array([e1, np.cross(n, e1)])
    else:
        axes = np.eye(3)
    q = (p - c) @ axes.T
    lo, hi = q.min(axis=0), q.max(axis=0)
    dims = np.maximum(np.floor((hi - lo) / step).astype(int) + 1, 1)
    start = lo + 0.5 * ((hi - lo) - (dims - 1) * step)
    ticks = np.meshgrid(*(a + step * np.arange(d) for a, d in zip(start, dims)), indexing="ij")
    return c + np.stack([t.ravel() for t in ticks], axis=1) @ axes


def _arrows(shown: pv.DataSet, ds: pv.DataSet, field: str, count: int = 24,
            length: float = 1.0) -> pv.PolyData | None:
    """Arrows of a vector field at the points of a regular grid (about `count`
    along the longest side) inside the shown domain, in its plane if it is
    flat (a 2D field, a slice; each slice of several); the longest one 0.9
    times the step of the grid times `length`."""
    if field not in ds.point_data and field not in ds.cell_data:
        return None
    src = shown.copy()
    vec = np.asarray(ds.point_data[field] if field in ds.point_data
                     else ds.cell_data_to_point_data().point_data[field], float)
    if vec.ndim != 2:
        return None
    if vec.shape[1] < 3:
        vec = np.hstack([vec, np.zeros((len(vec), 3 - vec.shape[1]))])
    src.point_data["_vec"] = vec
    b = np.asarray(src.bounds, float)
    step = float(np.max(b[1::2] - b[0::2])) / count or 1.0
    parts = [src] if "_slice" not in src.point_data else [
        src.threshold((k - 0.5, k + 0.5), scalars="_slice") for k in np.unique(src.point_data["_slice"])]
    points = np.vstack([_grid_points(np.asarray(part.points, float), step) for part in parts if part.n_points])
    probe = pv.PolyData(points).sample(src)
    mask = np.asarray(probe.point_data["vtkValidPointMask"]).astype(bool)
    pts = pv.PolyData(np.asarray(probe.points)[mask])
    v = np.asarray(probe.point_data["_vec"])[mask]
    vmax = float(np.max(np.linalg.norm(v, axis=1))) if len(v) else 0.0
    if not len(v) or vmax <= 0:
        return None
    pts.point_data["_vec"] = v
    return pts.glyph(orient="_vec", scale="_vec", factor=0.9 * length * step / vmax,
                     geom=pv.Arrow(tip_length=0.3, tip_radius=0.12, shaft_radius=0.04))


def show_field(plotter, ds: pv.DataSet, name: str, component: int | None = None,
               warp: str | None = None, scale: float = 1.0, edges: bool = False,
               title: str = "", reset: bool = True, isolines: int = 0, bands: bool = False,
               cmap: str | None = None, clim=None, arrows: str | None = None, cut=None,
               level: int = CURVED, layers=(), axes: bool = False, section: dict | None = None,
               font_size: int | None = None) -> None:
    """A result field, possibly on the shape deformed by the field `warp`.

    isolines: number of isolines (black, evenly spaced in the range); bands:
    a banded colormap (one band between isolines, 10 without them); cmap: a
    colormap name (CMAPS); clim: (min, max) of the color range (None: the
    range of the values); arrows: a vector field drawn with arrows; cut: a
    segment (two points) drawn on the view (see line_values); level: the
    subdivisions of quadratic elements (see surface); layers: drawn over
    the field (see add_layers); axes: the coordinate axes, graduated;
    section: a 3D field cut by a plane (see sectioned), the outline of the
    part removed by a clip, of the whole shape and its surface, faint,
    around a slice; font_size: of the labels of the color bar (12 by
    default), the other texts in proportion."""
    clear(plotter)
    font = font_size or 12

    def pt(size):                           # a font size, in proportion
        return max(1, round(size * font / 12))
    whole, planar, around = ds, is_planar(ds), None
    if section and not planar and not is_curve(ds):
        part = sectioned(ds, section, level)
        if part.n_cells:
            ds = part
            around, _ = _with_values(whole, name, component, warp, scale)
            if edges:                       # (the elements, not their subdivisions)
                wire = section_edges(whole, around, section, level)
                if "tri0" in wire.point_data:
                    add_facing(plotter, wire, color=EDGES, line_width=1)
                else:
                    plotter.add_mesh(wire, color=EDGES, line_width=1, lighting=False, name="edges")
                edges = False
            outline = _outline(around, level)
            if section.get("mode") != "slice":  # (that of the part removed: on the part kept, behind
                outline.point_data["_side"] = _side(outline.points, section)     # its faces, it shows)
                outline = outline.clip_scalar(scalars="_side", value=0.0, invert=False)
            plotter.add_mesh(outline, color="#7d8690", line_width=1, lighting=False, name="section_outline")
            if section.get("mode") == "slice":
                plotter.add_mesh(surface(around, level), color="#b8c2cc", opacity=0.15, lighting=True,
                                 name="section_around")
        else:
            plotter.add_text("The section plane does not cut the domain", position="lower_left",
                             font_size=pt(9), color=CUT, name="section_note")
    shown, label = _with_values(ds, name, component, warp, scale)
    curved = is_curved(shown)
    line = is_curve(shown)                  # a curve: thick lines, the ends of the elements as dots
    if line:
        drawn = shown.tessellate(max_n_subdivide=max(1, int(level))) if curved else shown
    else:
        drawn = surface(shown, level)       # quadratic elements: subdivided, values interpolated
    if warp and warp in ds.point_data:
        plotter.add_mesh(_outline(whole, level), color="#7d8690", line_width=1, lighting=False,
                         name="undeformed")
    data = np.asarray(shown.point_data["_shown"])
    auto = (float(np.min(data)), float(np.max(data))) if data.size else (0.0, 1.0)
    clim = auto if clim is None else tuple(a if c is None else float(c) for c, a in zip(clim, auto))
    if not clim[1] > clim[0]:
        clim = (clim[0] - 0.5 * (abs(clim[0]) or 1.0), clim[0] + 0.5 * (abs(clim[0]) or 1.0))
    field = plotter.add_mesh(drawn, scalars="_shown", cmap=cmap or CMAP, clim=clim,
                         n_colors=(isolines + 1 if isolines > 0 else 10) if bands else 256,
                         show_edges=edges and not curved and not line, edge_color=EDGES,
                         lighting=not planar and not line, line_width=5 if line else 1,
                         scalar_bar_args={"title": label, "vertical": True, "position_x": 0.86,
                                          "position_y": 0.1, "height": 0.65, "width": 0.05,
                                          "fmt": "%.3g", "color": "#333333",
                                          "n_labels": (isolines + 2 if isolines + 2 <= 12 else 5) if bands and isolines
                                          else 11 if bands else 5,
                                          "title_font_size": pt(14), "label_font_size": font},
                         name="field")
    behind_lines(field)                     # (the edges, the isolines in front of it)
    if edges and line:
        ends = curve_ends(shown)
        if len(ends):
            plotter.add_mesh(pv.PolyData(ends), color=EDGES, point_size=7, render_points_as_spheres=True,
                             lighting=False, name="edges")
    elif edges and curved:                  # the edges of the elements, not of their subdivisions
        add_edges(plotter, shown, level, color=EDGES, line_width=1, name="edges")
    levels = isoline_levels(*clim, isolines) if not line else np.zeros(0)
    if levels.size:
        surf = extract_surface(drawn, nonlinear_subdivision=0)
        lines = surf.contour(isosurfaces=levels, scalars="_shown")
        if lines.n_points:
            plotter.add_mesh(lines, color="#1a1a1a", line_width=1.5, lighting=False, name="isolines")
    if arrows:
        glyphs = _arrows(shown, ds, arrows)
        if glyphs is not None:
            plotter.add_mesh(glyphs, color="#222222", lighting=not planar, name="arrows")
    add_layers(plotter, shown, ds, layers, level, planar)
    if cut is not None:
        a, b = (np.pad(np.asarray(p, float)[:3], (0, 3 - len(p[:3]))) for p in cut)
        plotter.add_mesh(pv.Line(a, b), color=CUT, line_width=3, lighting=False, name="cut")
        plotter.add_point_labels(np.array([a, b]), ["A", "B"], font_size=font, text_color=CUT,
                                 shape=None, show_points=True, point_color=CUT, point_size=8,
                                 always_visible=True, name="cut_ends")
    if axes:                                # (labels: fewer on the shorter sides)
        box = drawn if around is None else surface(around, level)       # (a section: the whole shape)
        size = np.ptp(np.asarray(box.bounds, float).reshape(3, 2), axis=1)
        n = [int(np.clip(round(6 * x / max(size.max(), 1e-300)), 2, 6)) for x in size]
        plotter.show_bounds(mesh=box, xtitle="x", ytitle="y", ztitle="z", show_zaxis=not planar,
                            show_zlabels=not planar, n_xlabels=n[0], n_ylabels=n[1], n_zlabels=n[2],
                            grid=False, location="outer", ticks="outside", color="#333333", font_size=pt(10),
                            bold=False, fmt="%.3g")
    if title:
        plotter.add_text(title, position="upper_left", font_size=pt(10), color="#444444", name="title")
    _camera(plotter, whole, reset)


def add_layers(plotter, shown: pv.DataSet, ds: pv.DataSet, layers, level: int = CURVED,
               planar: bool = True) -> list[str]:
    """The layers of a graphic over its field (M.LAYER_TYPES): arrows of a
    vector field (count along the longest side, their length scaled), the
    isolines of a field (count levels evenly spaced in its range; on the
    boundary surface in 3D), in their color; on the shape shown (deformed
    with it). A field missing from the results: no layer. The names of
    the actors drawn."""
    from .. import model as M
    names = []
    for k, lay in enumerate(layers or ()):
        spec = M.LAYER_TYPES.get(lay.get("type"))
        field = lay.get("field")
        if spec is None or not field or (field not in ds.point_data and field not in ds.cell_data):
            continue
        color = M.LAYER_COLORS.get(lay.get("color", "black"), "#1a1a1a")
        count = int(lay.get("count", spec["count"]))
        name = f"layer{k}"
        if lay["type"] == "arrows":
            glyphs = _arrows(shown, ds, field, count, float(lay.get("scale", 1.0)))
            if glyphs is None:
                continue
            plotter.add_mesh(glyphs, color=color, lighting=not planar, name=name)
        else:
            src = shown.copy()
            src.point_data["_layer"], _ = values(ds, field, lay.get("component"))
            surf = extract_surface(surface(src, level) if is_curved(src) else src, nonlinear_subdivision=0)
            data = np.asarray(surf.point_data["_layer"])
            if not data.size:
                continue
            levels = isoline_levels(float(data.min()), float(data.max()), count)
            if not levels.size:
                continue
            lines = surf.contour(isosurfaces=levels, scalars="_layer")
            if not lines.n_points:
                continue
            plotter.add_mesh(lines, color=color, line_width=2, lighting=False, name=name)
        names.append(name)
    return names


def line_values(ds: pv.DataSet, name: str, component: int | None, a, b,
                n: int = 400) -> tuple[np.ndarray, np.ndarray]:
    """The shown scalar along the segment [a, b] (in the undeformed
    configuration): (distance from a, value), NaN outside the domain."""
    a, b = (np.pad(np.asarray(p, float)[:3], (0, 3 - len(p[:3]))) for p in (a, b))
    src = ds.copy()
    src.point_data["_shown"], _ = values(ds, name, component)
    line = src.sample_over_line(a, b, resolution=n)
    dist = np.linalg.norm(np.asarray(line.points) - a, axis=1)
    v = np.asarray(line.point_data["_shown"], float).copy()
    v[~np.asarray(line.point_data["vtkValidPointMask"]).astype(bool)] = np.nan
    return dist, v


def probe(ds: pv.DataSet, name: str, component: int | None, point) -> float | None:
    """The shown scalar at a point (None outside the domain)."""
    p = np.pad(np.asarray(point, float)[:3], (0, 3 - len(point[:3])))
    src = ds.copy()
    src.point_data["_shown"], _ = values(ds, name, component)
    out = pv.PolyData(p[None, :]).sample(src)
    if not bool(np.asarray(out.point_data["vtkValidPointMask"])[0]):
        return None
    return float(np.asarray(out.point_data["_shown"])[0])


# ------------------------------------------------------------------ 2D geometry preview

HOVER = "#f2a65a"
OUTLINE = "#33414f"
FILL = "#cfe0ea"
INTERFACE = "#7d8a96"


def _polyline(points: np.ndarray) -> pv.PolyData:
    pts = np.column_stack([points, np.zeros(len(points))])
    return pv.lines_from_points(pts)


def _fill(shape: dict, n: int = 240, level=None) -> pv.DataSet:
    """The domain (or where level < 0), as the part of a fine grid where the
    distance is negative (the boundary itself is drawn exactly, on top)."""
    from .. import geometry2d as G
    lo, hi = G.bounds(shape)
    margin = 0.02 * (hi - lo).max()
    lo, hi = lo - margin, hi + margin
    h = (hi - lo).max() / n
    dims = np.maximum(np.ceil((hi - lo) / h).astype(int) + 1, 2)
    grid = pv.ImageData(dimensions=(int(dims[0]), int(dims[1]), 1), spacing=(h, h, 1.0),
                        origin=(lo[0], lo[1], 0.0))
    grid.point_data["d"] = (level or (lambda P: G.sdf(shape, P)))(grid.points[:, :2])
    return grid.clip_scalar(scalars="d", value=0.0, invert=True)


def reference_lines(reference) -> pv.PolyData | None:
    """The zero lines of a section grid (xs, ys, values) (geometry3d.section_grid),
    joined into polylines."""
    xs, ys, values = reference
    if len(xs) < 2 or len(ys) < 2:
        return None
    img = pv.ImageData(dimensions=(len(xs), len(ys), 1), spacing=(xs[1] - xs[0], ys[1] - ys[0], 1.0),
                       origin=(xs[0], ys[0], 0.0))
    img.point_data["d"] = np.asarray(values, float).ravel(order="F")
    lines = img.contour([0.0], scalars="d")
    if lines.n_points == 0:
        return None
    return lines.strip()


def reference_corners(lines: pv.PolyData | None, angle: float = 35.0) -> np.ndarray:
    """The ends and the corners (turn larger than angle) of reference lines."""
    if lines is None or lines.n_cells == 0:
        return np.zeros((0, 2))
    out = []
    P = np.asarray(lines.points)[:, :2]
    cells = np.asarray(lines.lines)
    i, cos = 0, np.cos(np.radians(angle))
    while i < len(cells):
        n = cells[i]
        ids = cells[i + 1:i + 1 + n]
        i += n + 1
        Q = P[ids]
        closed = len(Q) > 2 and np.allclose(Q[0], Q[-1])
        if not closed:
            out += [Q[0], Q[-1]]
        for k in range(1, len(Q) - 1):
            a, b = Q[k] - Q[k - 1], Q[k + 1] - Q[k]
            na, nb = np.linalg.norm(a), np.linalg.norm(b)
            if na > 0 and nb > 0 and a @ b < cos * na * nb:
                out.append(Q[k])
    return np.array(out) if out else np.zeros((0, 2))


def show_geometry_2d(plotter, shape: dict, pieces: list, highlighted=(), domain: bool = False,
                     title: str = "", reset: bool = True, reference=None) -> None:
    """Exact preview of a 2D geometry: the domain, the interfaces between its
    regions, its boundary pieces, some of them highlighted (a boundary
    selection); domain=True highlights the domain, a function the part where
    it is negative (geometry2d.domain_level). reference: lines drawn under
    it (the section of the rest of a 3D geometry, for a profile)."""
    from .. import geometry2d as G
    clear(plotter)
    if reference is not None and reference.n_points:
        plotter.add_mesh(reference, color=REFERENCE, line_width=2, lighting=False, name="reference",
                         pickable=False)
    if G.is_empty(shape):               # nothing yet: a frame to draw in
        if reference is None or not reference.n_points:
            plotter.add_mesh(_polyline(np.array([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]], float)),
                             color="#c8ced4", line_width=1, lighting=False, name="frame")
        plotter.add_text("Empty geometry: draw shapes, or add them in the tree", position="upper_left",
                         font_size=10, color="#444444", name="title")
        if reset:
            plotter.view_xy()
            plotter.enable_parallel_projection()
            set_style(plotter, True)
            plotter.reset_camera()
        return
    whole = domain is True
    if G.is_curve(shape):                    # a 2D curve: its sides only, thicker, and its vertices
        for i, p in enumerate(pieces):
            plotter.add_mesh(_polyline(p.points()), color=CURVE, line_width=3, lighting=False, name=f"piece{i}")
        for i, p in enumerate(highlighted):
            plotter.add_mesh(_polyline(p.points()), color=HIGHLIGHT, line_width=5, lighting=False,
                             name=f"selected{i}")
        if title:
            plotter.add_text(title, position="upper_left", font_size=10, color="#444444", name="title")
        if reset:
            plotter.view_xy()
            plotter.enable_parallel_projection()
            set_style(plotter, True)
            plotter.reset_camera()
        return
    plotter.add_mesh(_fill(shape), color=HIGHLIGHT if whole else FILL, opacity=0.55 if whole else 1.0,
                     lighting=False, name="fill")
    if callable(domain):
        part = _fill(shape, level=domain)
        if part.n_cells:
            plotter.add_mesh(part, color=HIGHLIGHT, opacity=0.55, lighting=False, name="part")
    for i, p in enumerate(G.interfaces(shape)):
        plotter.add_mesh(_polyline(p.points()), color=INTERFACE, line_width=1.5, lighting=False,
                         name=f"interface{i}")
    for i, p in enumerate(pieces):
        plotter.add_mesh(_polyline(p.points()), color=OUTLINE, line_width=2, lighting=False,
                         name=f"piece{i}")
    outline = G.pieces(shape, level=domain) if callable(domain) else []   # when made of sides
    for i, p in enumerate(list(highlighted) + outline):
        plotter.add_mesh(_polyline(p.points()), color=HIGHLIGHT, line_width=5, lighting=False,
                         name=f"selected{i}")
    if title:
        plotter.add_text(title, position="upper_left", font_size=10, color="#444444", name="title")
    if reset:
        plotter.view_xy()
        plotter.enable_parallel_projection()
        set_style(plotter, True)
        plotter.reset_camera()


_surfaces: dict[str, pv.PolyData] = {}


def geometry_surface_3d(shape: dict, n: int = 90) -> pv.PolyData:
    """The boundary of a 3D CSG shape: the zero level set of its distance
    function on a grid of about n points along the longest side, with
    outward normals (cell data "outward"). The last ones are cached."""
    key = repr((shape, n))
    if key not in _surfaces:
        if len(_surfaces) > 8:
            _surfaces.clear()
        _surfaces[key] = _surface_3d(shape, n)
    return _surfaces[key]


def _tagged(surf: pv.PolyData, face: int) -> pv.PolyData:
    surf.cell_data["face"] = np.full(surf.n_cells, face, dtype=np.int32)
    return surf


def _rebuilt(surf: pv.PolyData, tri: np.ndarray, keep=None) -> pv.PolyData:
    """A triangulated surface with new triangles (n x 4), its face tags kept."""
    face = np.asarray(surf.cell_data["face"]) if "face" in surf.cell_data else None
    if keep is not None:
        tri = tri[keep]
        face = face[keep] if face is not None else None
    out = pv.PolyData(np.asarray(surf.points), tri.ravel())
    if face is not None:
        out.cell_data["face"] = face
    return out


def _primitive_surface(prim: dict, h: float) -> pv.PolyData:
    """Triangulated surface of a primitive, outward normals, triangles of
    size about h (fine enough to clip it along the other shapes); the cell
    data "face" is the index of the face in geometry3d.primitive_faces."""
    t = prim["type"]
    if "_frame" in prim and t not in ("extrusion", "revolution"):     # moved (transforms): built, then placed
        b, A = (np.asarray(x, float) for x in prim["_frame"])
        surf = _primitive_surface({k: v for k, v in prim.items() if k != "_frame"}, h)
        surf.points = b + np.asarray(surf.points) @ A.T
        return surf
    if t == "rectangle":
        lo, hi = np.asarray(prim["min"], float), np.asarray(prim["max"], float)
        L = hi - lo
        faces = []
        for axis in range(3):
            i, j = [a for a in range(3) if a != axis]
            u = np.linspace(lo[i], hi[i], max(1, int(np.ceil(L[i] / h))) + 1)
            v = np.linspace(lo[j], hi[j], max(1, int(np.ceil(L[j] / h))) + 1)
            U, V = np.meshgrid(u, v, indexing="ij")
            for value in (lo[axis], hi[axis]):
                X = [None, None, None]
                X[i], X[j], X[axis] = U, V, np.full_like(U, value)
                grid = pv.StructuredGrid(X[0][:, :, None], X[1][:, :, None], X[2][:, :, None])
                faces.append(_tagged(extract_surface(grid), len(faces)))     # xmin, xmax, ymin...
        surf = faces[0].merge(faces[1:])
    elif t == "ball":
        r = float(prim["radius"])
        nt = max(48, int(np.ceil(2 * np.pi * r / h)))
        surf = _tagged(pv.Sphere(radius=r, center=prim["center"], theta_resolution=nt,
                                 phi_resolution=max(24, nt // 2)), 0)
    elif t == "ellipsoid":                    # a sphere stretched along the axes
        r = np.asarray(prim["radii"], float)
        nt = max(48, int(np.ceil(2 * np.pi * float(r.max()) / h)))
        sphere = pv.Sphere(radius=1.0, theta_resolution=nt, phi_resolution=max(24, nt // 2))
        sphere.points = np.asarray(sphere.points) * r + np.asarray(prim["center"], float)
        surf = _tagged(sphere, 0)
    elif t == "cylinder":
        o = np.asarray(prim["origin"], float)
        a = np.asarray(prim["axis"], float)
        a = a / (np.linalg.norm(a) or 1.0)
        L, r = float(prim["length"]), float(prim["radius"])
        nt = max(48, int(np.ceil(2 * np.pi * r / h)))
        side = extract_surface(pv.CylinderStructured(radius=r, height=L, center=o + L / 2 * a, direction=a,
                                                     theta_resolution=nt,
                                                     z_resolution=max(2, int(np.ceil(L / h)))))
        nr = max(2, int(np.ceil(r / h)))
        caps = [_tagged(pv.Disc(center=o, inner=0.0, outer=r, normal=-a, r_res=nr, c_res=nt), 1),
                _tagged(pv.Disc(center=o + L * a, inner=0.0, outer=r, normal=a, r_res=nr, c_res=nt), 2)]
        surf = _tagged(side, 0).merge(caps)
    elif t in ("extrusion", "revolution"):
        surf = _swept_surface(prim, h)
    else:
        raise ValueError(f"no 3D surface for {t!r}")
    surf = surf.triangulate().clean()
    # outward normals, whatever the orientation pyvista gives
    from .. import geometry3d as G3
    surf = surf.compute_normals(cell_normals=True, point_normals=False, auto_orient_normals=False,
                                consistent_normals=True, split_vertices=False)
    C = np.asarray(surf.cell_centers().points)
    N = np.asarray(surf.cell_data["Normals"])
    eps = 1e-3 * h
    wrong = G3.sdf(prim, C + eps * N) < G3.sdf(prim, C - eps * N)
    if wrong.any():
        tri = np.array(surf.faces).reshape(-1, 4)
        tri[wrong] = tri[wrong][:, [0, 1, 3, 2]]
        surf = _rebuilt(surf, tri)
    surf.cell_data.pop("Normals", None)
    return surf


def _profile_face(profile: dict, curves, h: float) -> pv.PolyData:
    """The 2D domain of a profile (holes included) in the plane z = 0,
    triangles of size about h: Delaunay triangulation of the points of its
    boundary (curves) and of a grid of interior points far enough from the
    boundary for the sides to be edges; the triangles outside are removed."""
    from .. import geometry2d as G2
    B = np.unique(np.round(np.concatenate(curves), 12), axis=0)
    lo, hi = B.min(axis=0), B.max(axis=0)
    gx = np.arange(lo[0] + h / 2, hi[0], h)
    gy = np.arange(lo[1] + h / 2, hi[1], h)
    X, Y = np.meshgrid(gx, gy, indexing="ij")
    Q = np.column_stack([X.ravel(), Y.ravel()])
    if len(Q):
        Q = Q[G2.sdf(profile, Q) < -0.6 * h]
    pts = np.concatenate([B, Q])
    cloud = pv.PolyData(np.column_stack([pts, np.zeros(len(pts))]))
    face = cloud.delaunay_2d()
    if face.n_cells == 0:
        return face
    C = np.asarray(face.cell_centers().points)[:, :2]
    inside = np.flatnonzero(G2.sdf(profile, C) < 0)
    return extract_surface(face.extract_cells(inside)).triangulate()


def _swept_surface(prim: dict, h: float) -> pv.PolyData:
    """Surface of an extrusion (along z: sides and two caps) or of a
    revolution (about z: the boundary of the profile turned around)."""
    from .. import geometry3d as G3
    tagged = G3.profile_curves(prim, h, refs=True)
    if not tagged:
        raise ValueError("empty profile")
    curves = [c for c, _ in tagged]
    index = {G3.face_key(dict(f, shape=[])): i for i, f in enumerate(G3.primitive_faces(prim))}
    tags = [index[G3.face_key({"shape": [], "face": "side", "profile": ref})] for _, ref in tagged]
    parts = []
    if prim["type"] == "extrusion":
        z0, z1 = sorted(float(v) for v in prim["z"])
        z = np.linspace(z0, z1, max(1, int(np.ceil((z1 - z0) / h))) + 1)
        for c, tag in zip(curves, tags):
            X = np.repeat(c[:, 0:1], len(z), axis=1)
            Y = np.repeat(c[:, 1:2], len(z), axis=1)
            Z = np.repeat(z[None, :], len(c), axis=0)
            parts.append(_tagged(extract_surface(pv.StructuredGrid(X[:, :, None], Y[:, :, None], Z[:, :, None])),
                                 tag))
        face = _profile_face(G3.effective_profile(prim), curves, h)
        for tag, value in enumerate((z0, z1)):                 # bottom, top
            cap = face.copy()
            cap.points[:, 2] = value
            parts.append(_tagged(cap, tag))
    else:
        R = max(float(np.max(c[:, 0])) for c in curves)
        nt = max(48, int(np.ceil(2 * np.pi * R / h)))
        th = np.linspace(0.0, 2 * np.pi, nt + 1)
        for c, tag in zip(curves, tags):
            r = np.maximum(c[:, 0], 0.0)[:, None]
            X, Y = r * np.cos(th)[None, :], r * np.sin(th)[None, :]
            Z = np.repeat(c[:, 1:2], len(th), axis=1)
            parts.append(_tagged(extract_surface(pv.StructuredGrid(X[:, :, None], Y[:, :, None], Z[:, :, None])),
                                 tag))
    surf = parts[0].merge(parts[1:]) if len(parts) > 1 else parts[0]
    surf = surf.triangulate().clean()
    # degenerate triangles (on the axis of a revolution) removed
    if surf.n_cells:
        tri = np.array(surf.faces).reshape(-1, 4)
        good = (tri[:, 1] != tri[:, 2]) & (tri[:, 2] != tri[:, 3]) & (tri[:, 1] != tri[:, 3])
        surf = _rebuilt(surf, tri, good)
    if G3.frame(prim) is not None:        # built in its work plane, then placed
        surf.points = G3.to_global(prim, np.asarray(surf.points))
    return surf


def _surface_3d(shape: dict, n: int) -> pv.PolyData:
    """The surfaces of the primitives, each clipped to its part on the
    boundary of the shape; outward normals."""
    from .. import geometry3d as G3
    lo, hi = G3.bounds(shape)
    size = float(np.linalg.norm(hi - lo)) or 1.0
    h = size / n
    pieces, refs = [], []
    for path, prim in G3.primitives(shape):
        try:
            surf = _primitive_surface(prim, h)
        except (KeyError, TypeError, ValueError):
            return _surface_3d_grid(shape, n)
        # the faces of all the primitives numbered together (cell data "face_id")
        surf.cell_data["face_id"] = np.asarray(surf.cell_data["face"]) + len(refs)
        refs += [dict(f, shape=list(prim.get("_src", path))) for f in G3.primitive_faces(prim)]
        surf.point_data["c"] = G3.boundary_level(shape, path, np.asarray(surf.points), 10 * size)
        part = surf.clip_scalar(scalars="c", value=0.0, invert=True)
        if part.n_cells == 0:
            continue
        part = extract_surface(part).triangulate()
        if G3.orientation(shape, path) < 0:          # a hole: its normals point inwards
            tri = np.array(part.faces).reshape(-1, 4)[:, [0, 1, 3, 2]]
            ids = np.asarray(part.cell_data["face_id"])
            part = pv.PolyData(np.asarray(part.points), tri.ravel())
            part.cell_data["face_id"] = ids
        part.cell_data.pop("face", None)
        pieces.append(part)
    if not pieces:
        return pv.PolyData()
    surf = pieces[0].merge(pieces[1:]) if len(pieces) > 1 else pieces[0]
    surf = surf.clean(tolerance=1e-9 * size, absolute=False)
    surf = surf.compute_normals(cell_normals=True, point_normals=False, auto_orient_normals=False,
                                consistent_normals=False, split_vertices=False)
    # outward normals kept under another name: a "Normals" array of the cells
    # makes VTK shade every face alike
    surf.cell_data["outward"] = surf.cell_data.pop("Normals")
    # the edges: between faces at an angle, and the seams between the pieces
    # (intersections of the primitives: the boundaries of the clipped parts)
    surf.field_data["edges_kind"] = ["exact"]
    surf.field_data["face_refs"] = [json.dumps(refs)]
    return surf


def face_refs(surf) -> list[dict] | None:
    """The faces (geometry3d references) of the preview surface of a 3D
    shape, indexed by its cell data "face_id" (None for a grid surface)."""
    if "face_refs" not in surf.field_data or "face_id" not in surf.cell_data:
        return None
    return json.loads(str(surf.field_data["face_refs"][0]))


def face_plane(surf, fid: int, shape: dict):
    """The plane of a face of a preview surface (its visible part): (center,
    outward unit normal), or None if the face is not plane."""
    from .. import geometry3d as G3
    ids = np.flatnonzero(np.asarray(surf.cell_data["face_id"]) == fid)
    if not len(ids):
        return None
    tri = np.array(surf.faces).reshape(-1, 4)[ids, 1:]
    X = np.asarray(surf.points)[tri]                       # cells x 3 x 3
    cross = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    area = np.linalg.norm(cross, axis=1) / 2
    if area.sum() <= 0:
        return None
    C = (X.mean(axis=1) * area[:, None]).sum(axis=0) / area.sum()
    n = np.linalg.svd(X.reshape(-1, 3) - C, full_matrices=False)[2][-1]   # (not the k x k U)
    lo, hi = G3.bounds(shape)
    size = float(np.linalg.norm(hi - lo)) or 1.0
    if np.max(np.abs((X.reshape(-1, 3) - C) @ n)) > 1e-6 * size:
        return None
    eps = 1e-3 * size
    if G3.sdf(shape, (C + eps * n)[None])[0] < G3.sdf(shape, (C - eps * n)[None])[0]:
        n = -n
    return C, n


def cell_faces(surf) -> list | None:
    """The face (geometry3d.face_key) of each cell of a preview surface."""
    from .. import geometry3d as G3
    refs = face_refs(surf)
    if refs is None:
        return None
    keys = [G3.face_key(r) for r in refs]
    return [keys[i] for i in np.asarray(surf.cell_data["face_id"])]


def _surface_3d_grid(shape: dict, n: int) -> pv.PolyData:
    """Fallback: the zero level set on a grid (marching cubes)."""
    from .. import geometry3d as G3
    lo, hi = G3.bounds(shape)
    margin = 0.03 * (hi - lo).max()
    lo, hi = lo - margin, hi + margin
    h = (hi - lo).max() / n
    dims = np.maximum(np.ceil((hi - lo) / h).astype(int) + 1, 2)
    grid = pv.ImageData(dimensions=tuple(int(d) for d in dims), spacing=(h, h, h), origin=tuple(lo))
    grid.point_data["d"] = G3.sdf(shape, np.asarray(grid.points))
    surf = grid.contour(isosurfaces=[0.0], scalars="d").triangulate().clean()
    if surf.n_cells == 0:
        return surf
    surf = surf.compute_normals(cell_normals=True, point_normals=True, auto_orient_normals=False,
                                consistent_normals=True, split_vertices=False)
    # outward: along the gradient of the distance function
    C = np.asarray(surf.cell_centers().points)
    N = np.asarray(surf.cell_data["Normals"])
    eps = 0.5 * h
    if np.mean(G3.sdf(shape, C + eps * N) - G3.sdf(shape, C - eps * N)) < 0:
        N = -N
        surf.point_data["Normals"] = -np.asarray(surf.point_data["Normals"])
    surf.cell_data.pop("Normals")
    surf.cell_data["outward"] = N
    return surf


def show_geometry_3d(plotter, shape: dict, highlighted=None, part: dict | None = None,
                     title: str = "", reset: bool = True) -> None:
    """Preview of a 3D geometry: its surface; highlighted: a boolean per face
    (a boundary selection) or True (the whole domain); part: a primitive
    drawn as a translucent overlay (the shape selected in the tree)."""
    clear(plotter)
    try:                                    # lights from several directions: faces shaded apart
        plotter.remove_all_lights()
        plotter.enable_lightkit()
    except (AttributeError, TypeError):
        pass
    surf = geometry_surface_3d(shape)
    if surf.n_cells == 0:
        message(plotter, "empty geometry")
        return
    exact = "edges_kind" in surf.field_data
    behind_lines(plotter.add_mesh(surf, color=HIGHLIGHT if highlighted is True else SURFACE,
                                  smooth_shading=not exact, opacity=0.55 if highlighted is True else 1.0,
                                  ambient=0.3, diffuse=0.7, specular=0.1, name="surface"))
    edges = surf.extract_feature_edges(feature_angle=30, boundary_edges=exact, manifold_edges=False,
                                       non_manifold_edges=False)
    if edges.n_points:
        plotter.add_mesh(edges, color=OUTLINE, line_width=2, lighting=False, name="feature_edges")
    if highlighted is not None and highlighted is not True and np.any(highlighted):
        sel = surf.extract_cells(np.flatnonzero(highlighted))
        plotter.add_mesh(sel, color=HIGHLIGHT, smooth_shading=True, name="selected")
    if part is not None:
        try:
            p = geometry_surface_3d(part, 60)
            if p.n_cells:
                plotter.add_mesh(p, color=HOVER, opacity=0.45, smooth_shading=True, name="part")
        except (KeyError, TypeError, ValueError):
            pass
    if title:
        plotter.add_text(title, position="upper_left", font_size=10, color="#444444", name="title")
    if reset:
        plotter.disable_parallel_projection()
        plotter.view_isometric()
        plotter.camera.azimuth = 20         # not exactly isometric: the faces are shaded differently
        plotter.camera.elevation = 10
        set_style(plotter, False)
        plotter.reset_camera()


def manifold_preview(src: dict, values: dict, n: int = 120) -> pv.PolyData:
    """The preview of a curve (lines) or of a surface in 3D (triangles or
    quadrangles) of a resolved source."""
    from .. import geometry3d as G3, manifold
    t = src["type"]
    if t == "curve":
        X = manifold.chain_polyline(src, values=values)
        X = np.column_stack([X, np.zeros((len(X), 3 - X.shape[1]))]) if X.shape[1] < 3 else X
        return pv.lines_from_points(X)
    if t == "surface":
        prim = {"type": "extrusion", "profile": src["shape"], "z": [0.0, 1.0]}
        from .. import geometry2d as G2
        h = G2.size(src["shape"]) / n
        curves = G3.profile_curves(prim, h)
        face = _profile_face(src["shape"], curves, h)
        P = manifold.map_surface(np.asarray(face.points)[:, :2].T, src, values).T
        surf = pv.PolyData(P, np.asarray(face.faces))
        if manifold.is_param_surface(src):          # its seams closed
            surf = surf.clean(tolerance=1e-9 * (float(np.ptp(P, axis=0).max()) or 1.0), absolute=True)
        return surf
    # a swept surface: the polyline of its curve times the sweep
    X = manifold.chain_polyline(src)
    m = max(24, int(np.ceil(n * manifold.sweep_length(src) / max(float(np.ptp(X, axis=0).max()), 1e-300))))
    m = min(m, 4 * n)
    t_ = np.linspace(0.0, 1.0, m + 1)
    A = np.repeat(X[:, 0:1], len(t_), axis=1)
    B = np.repeat(X[:, 1:2], len(t_), axis=1)
    T = np.repeat(t_[None, :], len(X), axis=0)
    Q = manifold.map_swept(np.vstack([A.ravel(), B.ravel(), T.ravel()]), src)
    grid = pv.StructuredGrid(*(Q[k].reshape(A.shape)[:, :, None] for k in range(3)))
    return extract_surface(grid)


def show_manifold(plotter, src: dict, values: dict, title: str = "", reset: bool = True) -> None:
    """Preview of a curve or of a surface in 3D (its flat domain for the
    selections, as a 2D geometry)."""
    clear(plotter)
    surf = manifold_preview(src, values)
    if src["type"] == "curve":
        plotter.add_mesh(surf, color=OUTLINE, line_width=4, lighting=False, name="surface")
        from .. import manifold
        ends = np.asarray([list(p) + [0.0] * (3 - len(p)) for p in manifold.chain_ends(src, values)])
        if len(ends):
            plotter.add_mesh(pv.PolyData(ends), color=HIGHLIGHT, point_size=12, style="points",
                             render_points_as_spheres=True, lighting=False, name="ends")
    else:
        try:
            plotter.remove_all_lights()
            plotter.enable_lightkit()
        except (AttributeError, TypeError):
            pass
        behind_lines(plotter.add_mesh(surf, color=SURFACE, smooth_shading=True, ambient=0.3, diffuse=0.7,
                                      specular=0.1, name="surface"))
        edges = surf.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False,
                                           non_manifold_edges=False)
        if edges.n_points:
            plotter.add_mesh(edges, color=OUTLINE, line_width=2, lighting=False, name="feature_edges")
    if title:
        plotter.add_text(title, position="upper_left", font_size=10, color="#444444", name="title")
    if reset:
        flat = src["type"] == "curve" and src.get("dim") == 2
        if flat:
            plotter.enable_parallel_projection()
            plotter.view_xy()
        else:
            plotter.disable_parallel_projection()
            plotter.view_isometric()
            plotter.camera.azimuth = 20
            plotter.camera.elevation = 10
        set_style(plotter, flat)
        plotter.reset_camera()


def show_face_hover(plotter, surf, face_id) -> None:
    """Highlight a face of a 3D preview surface (None: remove)."""
    plotter.remove_actor("hover")
    if surf is None or face_id is None:
        return
    cells = np.flatnonzero(np.asarray(surf.cell_data["face_id"]) == face_id)
    if len(cells):
        # opaque, as the selected faces: a translucent face over the surface may be hidden by it
        plotter.add_mesh(surf.extract_cells(cells), color=HOVER, smooth_shading=True,
                         name="hover", pickable=False)


def show_region_hover(plotter, shape: dict, region) -> None:
    """Highlight the region under the mouse (None: remove)."""
    from .. import geometry2d as G
    plotter.remove_actor("hover")
    if region is not None:
        part = _fill(shape, level=G.region_level(shape, [region]))
        if part.n_cells:
            plotter.add_mesh(part, color=HOVER, opacity=0.45, lighting=False, name="hover")


def show_hover(plotter, piece) -> None:
    """Highlight the piece under the mouse (None: remove)."""
    plotter.remove_actor("hover")
    if piece is not None:
        plotter.add_mesh(_polyline(piece.points()), color=HOVER, line_width=6, lighting=False,
                         name="hover")


def _display_point(ren, x: float, y: float, depth: float) -> np.ndarray:
    ren.SetDisplayPoint(float(x), float(y), depth)
    ren.DisplayToWorld()
    w = np.asarray(ren.GetWorldPoint(), float)
    return w[:3] / (w[3] if w[3] else 1.0)


def display_to_world(plotter, x: float, y: float) -> np.ndarray:
    """World point of the z = 0 plane under display pixel (x, y): where the
    ray of the pixel meets that plane (a 2D view, or a work plane seen in 3D;
    the point of the focal plane when the ray is along the plane)."""
    ren = plotter.renderer
    a, b = _display_point(ren, x, y, 0.0), _display_point(ren, x, y, 1.0)
    d = b - a
    if abs(d[2]) <= 1e-9 * (np.linalg.norm(d) or 1.0):
        return a
    t = -a[2] / d[2]
    return a + t * d


def pixel_size(plotter) -> float:
    """World length of one pixel in the z = 0 plane, at the center of the view."""
    w, h = plotter.renderer.GetSize()
    cx, cy = max(w, 2) / 2, max(h, 2) / 2
    a, b = display_to_world(plotter, cx, cy), display_to_world(plotter, cx + 1, cy)
    return float(np.linalg.norm(b - a)) or 1e-9


PROFILE_3D = "#e8a060"


def show_context(plotter, surface) -> None:
    """The 3D geometry around a work plane (in the coordinates of the plane,
    z along its normal), translucent, when the profile is drawn in 3D."""
    plotter.remove_actor("context")
    if surface is not None and surface.n_points:
        plotter.add_mesh(surface, color="#9aa7b2", opacity=0.25, smooth_shading=False, name="context",
                         pickable=False)
        fill = plotter.actors.get("fill")
        if fill is not None:              # the profile stands out of the geometry around it
            fill.prop.color = PROFILE_3D
            fill.prop.opacity = 0.85


def view_plane_3d(plotter) -> None:
    """An oblique view of a work plane (the z = 0 plane), free rotation."""
    plotter.view_isometric()
    plotter.disable_parallel_projection()
    set_style(plotter, False)
    plotter.reset_camera()


def show_rubber(plotter, shape: dict | None) -> None:
    """Outline of the shape being drawn (None: remove)."""
    plotter.remove_actor("rubber")
    if shape is None:
        return
    if shape["type"] == "segment":
        pts = np.array([shape["a"][:2], shape["b"][:2]], float)
    elif shape["type"] == "rectangle":
        (x0, y0), (x1, y1) = shape["min"], shape["max"]
        pts = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]])
    elif shape["type"] == "ellipse":
        from .. import geometry2d as G
        pts = next(s for s in G.sides(shape)).points(np.linspace(0, 1, 129))
    elif shape["type"] == "polygon" and (shape.get("splines") or shape.get("fillets")):
        from .. import geometry2d as G         # with its curved sides and its arcs
        try:
            pts = G.boundary_polyline(shape, per_span=24, per_arc=16)
        except (TypeError, ValueError, KeyError, IndexError, np.linalg.LinAlgError):
            pts = np.array([p[:2] for p in shape["points"]], float)
        pts = np.vstack([pts, pts[:1]])
    elif shape["type"] in ("polygon", "polyline"):
        pts = np.array([p[:2] for p in shape["points"]], float)
        if shape["type"] == "polygon":
            pts = np.vstack([pts, pts[:1]])
        if len(pts) == 1:
            pts = np.vstack([pts, pts])
    else:
        c, r = np.asarray(shape["center"]), shape["radius"]
        th = np.linspace(0, 2 * np.pi, 97)
        pts = c + r * np.column_stack([np.cos(th), np.sin(th)])
    plotter.add_mesh(_polyline(pts), color=HOVER, line_width=3, lighting=False, name="rubber")


def show_grid(plotter, lo, hi, step: float) -> None:
    """Light grid of the snapping step over [lo, hi] (None step: remove)."""
    plotter.remove_actor("grid")
    if step is None:
        return
    xs = np.arange(np.floor(lo[0] / step), np.ceil(hi[0] / step) + 1) * step
    ys = np.arange(np.floor(lo[1] / step), np.ceil(hi[1] / step) + 1) * step
    if len(xs) * len(ys) > 40000:          # too fine to be useful on screen
        return
    lines = []
    for x in xs:
        lines.append([[x, ys[0], 0.0], [x, ys[-1], 0.0]])
    for y in ys:
        lines.append([[xs[0], y, 0.0], [xs[-1], y, 0.0]])
    pts = np.array(lines, float).reshape(-1, 3)
    cells = np.hstack([[2, 2 * i, 2 * i + 1] for i in range(len(lines))])
    grid = pv.PolyData(pts, lines=cells)
    # opaque: a translucent grid is hidden behind the (opaque) domain, in its
    # plane, by some OpenGL drivers
    plotter.add_mesh(grid, color="#aebfcc", line_width=1, lighting=False, name="grid", pickable=False)


def show_axes_2d(plotter, lo, hi, major: float | None) -> None:
    """The x and y axes (through the origin, when in view) and the coordinates
    of the major lines along the lower and left edges of [lo, hi] (None: remove)."""
    for name in ("axes", "axes_labels"):
        plotter.remove_actor(name)
    if major is None:
        return
    lines = []
    if lo[1] <= 0 <= hi[1]:
        lines.append([[lo[0], 0.0, 0.0], [hi[0], 0.0, 0.0]])
    if lo[0] <= 0 <= hi[0]:
        lines.append([[0.0, lo[1], 0.0], [0.0, hi[1], 0.0]])
    if lines:
        pts = np.array(lines, float).reshape(-1, 3)
        cells = np.hstack([[2, 2 * i, 2 * i + 1] for i in range(len(lines))])
        plotter.add_mesh(pv.PolyData(pts, lines=cells), color="#5b6b78", line_width=1.5, lighting=False,
                         name="axes", pickable=False)
    dx, dy = hi[0] - lo[0], hi[1] - lo[1]
    xs = np.arange(np.ceil(lo[0] / major), np.floor(hi[0] / major) + 1) * major
    ys = np.arange(np.ceil(lo[1] / major), np.floor(hi[1] / major) + 1) * major
    pts, labels = [], []
    for x in xs:
        if x > lo[0] + 0.04 * dx:
            pts.append([x, lo[1] + 0.015 * dy, 0.0])
            labels.append(f"{round(x, 12) + 0.0:g}")
    for y in ys:
        if y > lo[1] + 0.05 * dy:
            pts.append([lo[0] + 0.01 * dx, y, 0.0])
            labels.append(f"{round(y, 12) + 0.0:g}")
    if pts:
        plotter.add_point_labels(np.array(pts), labels, font_size=10, text_color="#33414f", shape=None,
                                 show_points=False, always_visible=True, name="axes_labels", pickable=False)


def show_marks(plotter, marks) -> None:
    """The constraints of a polygon: their symbols by its sides and vertices
    [(position, text)] (empty: remove)."""
    plotter.remove_actor("marks")
    if not marks:
        return
    pts = np.array([[p[0], p[1], 0.0] for p, _ in marks], float)
    plotter.add_point_labels(pts, [t for _, t in marks], font_size=12, text_color="#8a3b12", shape="rounded_rect",
                             shape_color="#fff3e8", shape_opacity=0.7, point_size=1, show_points=False,
                             always_visible=True, name="marks")


DIMENSION_COLORS = {False: "#4f5b66", True: "#8a3b12"}    # reference dimensions, imposed ones (constraints)
DIMENSION_NAMES = ("dimension_lines", "dimension_arrows", "dimension_labels")


def dimension_geometry(dims, px: float):
    """Where the dimensions of a polygon (editing.polygon_dimensions) are
    drawn, px the world length of a pixel: ({imposed: segments [[p, q]]},
    {imposed: triangles of the arrows [[p, q, r]]}, [(label position, dim)]).
    A side: a dimension line beside it, out of the polygon, its extension
    lines and two arrows, the label in its middle; a fillet: a leader from
    the middle of its arc, toward its corner."""
    segs, tris, labels = {False: [], True: []}, {False: [], True: []}, []
    head, half = 8 * px, 2.5 * px
    for d in dims:
        imp = bool(d["imposed"])
        a, b = np.asarray(d["a"], float), np.asarray(d["b"], float)
        if d["kind"] == "side":
            nrm = np.asarray(d["normal"], float)
            off = 22 * px
            pa, pb = a + off * nrm, b + off * nrm
            segs[imp] += [[a + 3 * px * nrm, a + (off + 4 * px) * nrm], [b + 3 * px * nrm, b + (off + 4 * px) * nrm],
                          [pa, pb]]
            u = (pb - pa) / (np.linalg.norm(pb - pa) or 1.0)
            for tip, w in ((pa, u), (pb, -u)):        # the arrows point to the extension lines
                tris[imp].append([tip, tip + head * w + half * nrm, tip + head * w - half * nrm])
            labels.append(((pa + pb) / 2, d))
        else:
            u = b - a
            u = u / (np.linalg.norm(u) or 1.0)
            v = np.array([-u[1], u[0]])
            end = a + 30 * px * u
            segs[imp].append([a, end])
            tris[imp].append([a, a + head * u + half * v, a + head * u - half * v])
            labels.append((a + 40 * px * u, d))
    return segs, tris, labels


def show_dimensions(plotter, dims, px: float) -> list:
    """The dimensions of the selected polygon (empty: remove), the imposed
    ones in the color of the constraints; returns where their labels are
    [(position, dim)] (a double click on one edits it)."""
    for name in DIMENSION_NAMES:
        for imp in (False, True):
            plotter.remove_actor(f"{name}{'_imposed' if imp else ''}")
    if not dims:
        return []
    segs, tris, labels = dimension_geometry(dims, px)
    z = lambda q: [q[0], q[1], 0.0]            # noqa: E731
    for imp in (False, True):
        suffix, color = "_imposed" if imp else "", DIMENSION_COLORS[imp]
        if segs[imp]:
            pts = np.array([z(q) for s in segs[imp] for q in s], float)
            cells = np.hstack([[2, 2 * i, 2 * i + 1] for i in range(len(segs[imp]))])
            plotter.add_mesh(pv.PolyData(pts, lines=cells), color=color, line_width=1.2, lighting=False,
                             name="dimension_lines" + suffix, pickable=False)
        if tris[imp]:
            pts = np.array([z(q) for t in tris[imp] for q in t], float)
            faces = np.hstack([[3, 3 * i, 3 * i + 1, 3 * i + 2] for i in range(len(tris[imp]))])
            plotter.add_mesh(pv.PolyData(pts, faces=faces), color=color, lighting=False,
                             name="dimension_arrows" + suffix, pickable=False)
        own = [(p, d) for p, d in labels if bool(d["imposed"]) == imp]
        if own:
            plotter.add_point_labels(np.array([z(p) for p, _ in own], float), [d["text"] for _, d in own],
                                     font_size=12, text_color=color, shape="rounded_rect", shape_color="#ffffff",
                                     shape_opacity=0.85, point_size=1, show_points=False, always_visible=True,
                                     name="dimension_labels" + suffix, pickable=False)
    return labels


def world_to_display(plotter, point) -> tuple[float, float]:
    """Display pixel (origin at the bottom) of a world point of the z = 0 plane."""
    ren = plotter.renderer
    ren.SetWorldPoint(float(point[0]), float(point[1]), 0.0, 1.0)
    ren.WorldToDisplay()
    x, y, _ = ren.GetDisplayPoint()
    return x, y


def move_active_handle(plotter, point) -> None:
    """The grabbed handle drawn where the mouse is (while it is dragged)."""
    plotter.add_mesh(pv.PolyData(np.array([[float(point[0]), float(point[1]), 0.0]])), color=HOVER,
                     point_size=16, style="points", lighting=False, name="handle_active")


def show_handles(plotter, positions, active: int | None = None, minor=None) -> None:
    """Handles of the selected primitive (empty: remove); minor: True for the
    secondary handles (middles of the sides of a polygon), drawn smaller."""
    plotter.remove_actor("handles")
    plotter.remove_actor("handles_minor")
    plotter.remove_actor("handle_active")
    if not len(positions):
        return
    pts = np.column_stack([np.asarray(positions, float), np.zeros(len(positions))])
    small = np.zeros(len(pts), bool) if minor is None else np.asarray(minor, bool)
    if (~small).any():
        plotter.add_mesh(pv.PolyData(pts[~small]), color="#1f6f78", point_size=12, style="points",
                         lighting=False, name="handles")
    if small.any():
        plotter.add_mesh(pv.PolyData(pts[small]), color="#6fa8ad", point_size=8, style="points",
                         lighting=False, name="handles_minor")
    if active is not None:
        plotter.add_mesh(pv.PolyData(pts[active:active + 1]), color=HOVER, point_size=16,
                         style="points", lighting=False, name="handle_active")
