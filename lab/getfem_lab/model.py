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


"""Application data model, independent of any graphical interface.

A model file is a Python dictionary serialized as JSON. This module provides
loading, saving, the scopes of names, selection tables and validation.
Validation returns readable messages rather than raising an exception, so
that a GUI can display them next to the relevant fields. The design is
described in doc/model_format_v3.md.

Format version 3
================

The file follows the logic of GetFEM: shared definitions, then *models*,
each of them becoming one `gf.Model`, then global solvers chaining them.

{
  "format_version": 3,
  "name": "Plate with an inclusion",
  "parameters": [{"name": "L", "value": 0.1}],
  "materials":  [{"name": "copper", "properties": {"k": 400}}],
  "geometries": [{"name": "plate", "source": {...}, "selections": {...}}],
  "meshes":     [{"name": "mesh", "geometry": "plate", "mesher": "getfem", "h": "L/40"}],
  "fields":     [{"name": "porosity", "geometry": "plate",
                  "values": [{"selection": "all", "value": 0.1}]}],
  "models": [{
    "name": "thermal",
    "parameters": [], "geometries": [], "meshes": [], "fields": [],   # local ones
    "imports": [],                                  # results of other models
    "variables": [{"name": "T", "mesh": "mesh", "fem": "lagrange", "degree": 2}],
    "modules": [{"type": "heat_conduction", "variable": "T",
                 "properties": {"k": [{"selection": "matrix", "value": 0.2},
                                      {"selection": "inclusion", "material": "copper"}]},
                 "sources": [{"selection": "all", "value": 0}],
                 "conditions": [{"type": "temperature", "selection": "cold", "value": 20}]}],
    "terms": [{"name": "extra", "expr": "-q0*Test_T", "selection": "inclusion"}],
    "conditions": [{"type": "dirichlet", "variable": "T", "selection": "hot", "value": 80}],
    "solver": {"type": "auto"},
    "outputs": [{"name": "heat_flow", "expr": "-k*Grad_T.Normal", "selection": "cold"}],
    "plots": [{"name": "profile", "type": "line", "title": "",      # 1D graphs (or "type": "time")
               "curves": [{"label": "", "expr": "T", "from": [0, 0], "to": ["L", 0], "points": 101,
                           "times": "last"}]}],
    "vtu": "thermal.vtu"
  }],
  "solvers": [{"name": "main", "type": "sequence", "steps": ["thermal"]}],
  "outputs": [],
  "graphics": []
}

Names and scopes
----------------
Parameters, materials and fields of the top level are visible in every
model; the local parameters, fields, variables, imports, module properties
and macros of a model only in it. A local name may not hide a global one.
Geometry and mesh names are unique in the whole file. A model takes the
result of another one through an import, {"name": "T", "model": "thermal",
"variable": "T"} (for now on the same mesh), and is then solved after it.

Geometry sources
----------------
- box       : {"type": "box", "origin": [...], "size": [...]}         (1D, 2D, 3D)
- csg       : {"type": "csg", "dim": 2, "shape": <shape>}            primitives + booleans
              shape = {"type": "rectangle", "min": [...], "max": [...]}
                    | {"type": "ball", "center": [...], "radius": r}
                    | {"type": "polygon", "points": [[x, y], ...]}   (2D, simple, any orientation;
                       optional "constraints": [...], see sketch.py; optional
                       "fillets": [{"vertex": k, "radius": r}, ...], its vertices rounded;
                       optional "splines": [{"side": k, "points": [[x, y], ...]}, ...], its
                       side k a cubic spline through these points, and "smooth": [k, ...],
                       the boundary tangent at these vertices)
                    | {"type": "ellipse", "center": [x, y], "radii": [r1, r2], "angle": a}
                      (2D; the semi-axis r1 at a degrees from the x axis)
                    | {"type": "ellipsoid", "center": [x, y, z], "radii": [a, b, c]}  (3D; the
                      semi-axes along x, y and z: turned by a transform)
                    | {"type": "cylinder", "origin": [...], "axis": [...], "length": l, "radius": r}  (3D)
                    | {"type": "extrusion", "profile": <2D shape>, "z": [z0, z1]}  (3D, along z)
                    | {"type": "revolution", "profile": <2D shape>}  (3D, about the z axis; the
                      profile is given in the (r, z) half plane, its part with r < 0 is ignored)
                    | {"type": "union" | "intersection" | "difference", "of": [<shape>, ...]}
                    | {"type": "transform", "of": [<shape>], "translate": [...], "angle": a,
                       "center": [...], "axis": [...]}   the shape turned by a degrees about
                      the center (about the axis through it, in 3D), then translated
                    | {"type": "array", "of": [<shape>], "count": n, "kind": "linear", "step": [...]}
                    | {"type": "array", "of": [<shape>], "count": n, "kind": "circular",
                       "center": [...], "angle": a, "axis": [...]}   the union of n copies
- cad       : {"type": "cad", "file": "part.step"}                   STEP, IGES, BREP (through Gmsh)
- mesh_file : {"type": "mesh_file", "file": "part.msh"}              the geometry is the mesh
- surface   : {"type": "surface", "shape": <2D shape>, "origin", "axes", "height"}  a flat domain
              placed in 3D, or {"type": "surface", "shape": <2D shape in (u, v)>, "parametric":
              {"x": ..., "y": ..., "z": ...}} a parametric surface (see manifold.py)
- boundary  : {"type": "boundary", "geometry": "solid"[, "selection": "top"]}   the boundary of a 3D
              geometry of the model (or the faces of one of its boundary selections), a surface:
              the volume meshed with the mesh parameters, its faces extracted; its boundary
              selections are the built-in (domain) selections of the surface

Meshers and compatible sources
------------------------------
- structured : box               {"divisions": [...], "element": "simplex" | "quad"}
- getfem     : box, csg          {"h": size, "order": 1, "element": "simplex" | "quad"}
               (GetFEM experimental mesher; quad: its simplices split)
- gmsh       : box, csg, cad     {"size": size, "order": 1}
- import     : mesh_file         (no parameter)
getfem, gmsh and netgen (box, csg, cad; not in layers): local sizes
               {"sizes": [{"selection": name, "size": s}, ...], "growth": 1.3}
               the elements of size s on the selection (edges, faces or
               elements), growing away from it by the rate growth: the size
               at a point is min(h, s + (growth - 1) d), d its distance to
               the selection (located on a first mesh of size h)
all but in layers (box, csg, cad, mesh_file): refinements
               {"refine": [{"selection": "all", "times": 1}, {"selection": name, "times": n}]}
               "all": the whole mesh split n times by its mesher (Gmsh, Netgen:
               following the geometry; GetFEM mesher: the new boundary nodes
               projected on it; structured: divisions doubled); a selection:
               its elements (those along its faces) split n times by GetFEM
               (Bank, conforming; triangles and tetrahedra), after the
               refinements of "all", in their order

Selections
----------
Always available: "all" (the whole domain) and "boundary" (the whole boundary).
box adds xmin, xmax, ymin, ...; mesh_file adds its named physical groups.
User selections: {"kind": "domain" | "boundary", "criteria": {...}} with
- {"type": "plane", "point": [...], "normal": [...]}   boundary faces lying in a plane
- {"type": "normal", "direction": [...], "angle": 1}   boundary faces with a close normal (degrees);
                                                         beware, this includes inner boundaries (holes)
- {"type": "in_box", "min": [...], "max": [...]}        boundary faces / elements inside the box
- {"type": "in_ball", "center": [...], "radius": r}     boundary faces inside the ball
- {"type": "physical", "tag": n}                         physical group of an imported mesh
- {"type": "union", "of": ["name1", "name2", ...]}       union of selections of the same kind
- {"type": "edges", "edges": [{"shape": [1], "side": "circle"}, ...]}
                                                         2D box or csg: sides of primitives (the
                                                         parts on the boundary); "shape" is the path
                                                         of the primitive in the CSG tree (indices in
                                                         "of"), "side" xmin, xmax, ymin, ymax, circle,
                                                         ellipse, side1, side2... (polygon)
- {"type": "faces", "faces": [{"shape": [0], "face": "xmax"}, ...]}
                                                         3D box or csg: faces of primitives (the parts
                                                         on the boundary): xmin... zmax (box), sphere
                                                         (ball), side, start, end (cylinder), bottom, top
                                                         (extrusion), and the side swept by a side of the
                                                         profile of an extrusion or a revolution:
                                                         {"shape": [1], "face": "side",
                                                          "profile": {"shape": [0], "side": "circle"}}
- {"type": "regions", "regions": [[[0], [1]], [[0]]]}
                                                         2D box or csg: elements in regions of the
                                                         domain; a region is given by the paths of the
                                                         primitives containing it (here "in rectangle 1
                                                         and in ball 2", then "in rectangle 1 only").
                                                         The GetFEM mesher follows the interfaces between
                                                         regions (the sides of primitives inside the
                                                         domain); Gmsh does not yet (staircase)
Criteria are evaluated on the mesh, so they survive remeshing.

Models
------
- variables : {"name", "mesh", "fem": "lagrange" | "lagrange_discontinuous",
               "degree": 1..6, "components": 1 | "dim" | n, "initial": value
               at the start of a transient solver (0 by default),
               "initial_velocity": the same, second order in time}
- modules   : predefined physics, see MODULE_SPECS (properties per domain
              selection, given by a value or a material; sources;
              conditions of the module)
- terms     : GWFL weak forms, {"name", "expr", "selection", "linear": "auto"
              | true | false}; the terms of a model sum to zero (a source
              is written "-f*Test_u")
- conditions: generic ones on a variable, see CONDITIONS
- solver    : {"type": "auto" | "linear" | "newton", "max_iter" (a cap on the linear solves of
               Newton's method), "rtol" (its relative tolerance), "max_res" (absolute),
               "linear_solver": "auto" (GetFEM's choice) | LINEAR_SOLVERS}
- outputs   : integrals {"name", "expr", "selection"}; "vtu": file name of
              the export (variables, module fields, fields), null for none
- graphics  : saved views of the result fields, {"name", "field", and the
              display settings of GRAPHIC_DEFAULTS: component, warp, scale,
              isolines, bands, cmap, range, arrows, cut, section, font_size (of the
              color bar labels; the other texts in proportion); "expr": a GWFL
              expression, the field then computed from the saved states of
              the results, named by it, and shown in place of "field")
Global solvers: {"name", "type": "sequence" | "staggered", "steps":
[steps], "max_iter", "tolerance", "relaxation"}; without any, the models are
solved in an order compatible with their imports. Several global solvers run
one after the other (Compute; a single one: Compute this solver), each one
from the initial values ("start": "initial", the default) or from the state
left by the one before it ("start": "previous": the values of the
variables, the velocities of those in time); each one has its results. A
step is a model name
(all its variables solved) or "model/u,v" (a partial resolution: u and v
solved, the other variables of the model given: disabled, with their
multipliers); each variable of a model of the steps is solved by one of
them at least (parse_step, step_models).

Transient solver: {"name", "type": "transient", "steps": [model names],
"time": {"start": 0, "end", "step"}, "coupling": "sequence" | "staggered"
(then "max_iter", "tolerance", "relaxation": iterations at each time step),
"save": {"every": n[, "series": m]}, "schemes": {"model/variable": scheme}, "substeps": n}.
The models are solved at each time step, in turn. A time step whose
Newton iterations do not converge is solved again in substeps, halved at
each failure up to n times (DEFAULT_SUBSTEPS; 0: none; not with an
explicit scheme), the results still at the time steps. The solver chooses the time scheme of
each variable which may have a time derivative (that of a module with one,
MODULE_SPECS[...]["inertia"]: rho*cp*Dot_T*Test_T for the heat), keyed by
"model name/variable name" (default_scheme if missing): {"type":
"stationary"} (no time derivative: quasi-static, the equation solved at
each time), or a scheme of the order of its time derivative (SCHEMES,
SCHEME_ORDER, their parameters SCHEME_PARAMETERS): first order (the heat:
"theta", "bdf2" with "start": "implicit_euler" | "crank_nicolson"), second
order (the elastodynamics: "newmark", "hht",
"generalized_alpha", with "initial_acceleration": "equation" | "zero").
In time, a module adds its time derivative and its transient properties
(rho, cp; rho and the Rayleigh damping alpha_M, beta_K) are required. Every
equation is written at t_{n+1} and the scheme gives the time derivatives
from u: first order, Dot_u = (c0 u + c1 Previous_u + c2 u_{n-1})/dt + c3
Previous_Dot_u (scheme_coefficients); second order, Dot2_u, Dot_u and the
modified acceleration of the inertia term (second_order_coefficients). A
variable starts from its "initial" value (0 by default) and, second order,
its "initial_velocity" (0 by default). The time is t in the expressions (0
for a stationary model).

Modal solver: {"name", "type": "modal", "steps": [one model name], "modes":
n, "shift": s}. The eigenmodes of the model, K phi = lambda M phi: K its
tangent matrix (at the initial values, or at the state left by the solver
before it: a prestressed structure), M the matrix of its time derivatives
(MODULE_SPECS[...]["inertia"], the transient properties required), on the
dofs of no Dirichlet condition; the n eigenvalues nearest to the shift
(ARPACK through SciPy, shift-invert). Second order (the elastodynamics,
lambda = omega^2), the shift a frequency (Hz); first order (the heat, a
decay rate lambda), the shift a rate (1/s); the variables of a lower order
(a temperature with a displacement) quasi-static, without mass. The
damping is ignored.

Numerical values may be numbers or GWFL expressions, in which the space
coordinates are x, y, z (up to the dimension; X(1), X(2), X(3) also work).
Vector values are a list of such values (one per space dimension) or a GWFL
vector expression such as "[0, -9.81*rho]".
"""

from __future__ import annotations

import copy
import json
import re
from pathlib import Path

import numpy as np

from . import parameters as P

FORMAT_VERSION = 3

ALL = "all"
BOUNDARY = "boundary"
DOMAIN = "domain"

_IDENT = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_AXES = "xyz"

GEOMETRY_SOURCES = ("box", "csg", "cad", "mesh_file", "curve", "surface", "swept_surface", "boundary")
MESHERS = {
    "structured": ("box",),
    "getfem": ("box", "csg", "curve", "surface", "swept_surface"),
    "gmsh": ("box", "csg", "cad", "surface"),
    "netgen": ("box", "csg", "cad", "surface"),
    "import": ("mesh_file",),
}
FREE_MESHERS = ("getfem", "gmsh", "netgen")    # unstructured meshers: element size, order
# (a "boundary" geometry is meshed by the meshers of its volume)
INHERITED_REGION = 1000      # the regions of the boundary selections of a volume, on its boundary mesh
CRITERIA = {
    "plane": (BOUNDARY,),
    "normal": (BOUNDARY,),
    "in_box": (BOUNDARY, DOMAIN),
    "in_ball": (BOUNDARY,),
    "physical": (BOUNDARY, DOMAIN),
    "union": (BOUNDARY, DOMAIN),
    "edges": (BOUNDARY,),
    "faces": (BOUNDARY,),
    "regions": (DOMAIN,),
}
SHAPES_BOOLEAN = ("union", "intersection", "difference")
SHAPES_SWEPT = ("extrusion", "revolution")        # 3D shapes made of a 2D profile
SHAPES_TRANSFORM = ("transform", "array")          # a shape moved, or copied (transforms.py)

# The names shown for the types of shapes, by dimension: the type "rectangle"
# (GetFEM's mesher object, any dimension) is a segment in 1D and a box in 3D,
# the type "ball" a disk in 2D. The model files keep the types.
SHAPE_WORDS = {("rectangle", 1): "segment", ("rectangle", 3): "box", ("ball", 2): "disk"}


def shape_word(t: str, dim: int | None) -> str:
    """The name shown for a type of shape in a space of dimension dim."""
    return SHAPE_WORDS.get((t, dim), t)

SCALAR = "scalar"
VECTOR = "vector"
MATRIX = "matrix"          # dim x dim: a number stands for itself times the identity
FIELD_KINDS = (SCALAR, VECTOR, MATRIX)

# Space coordinates, defined in every expression (GWFL macros x = X(1), ...,
# up to the dimension of the mesh); these names cannot be used for anything else.
COORDINATES = ("x", "y", "z")

FEMS = ("lagrange", "lagrange_discontinuous")
SOLVER_TYPES = ("auto", "linear", "newton")
# the solvers of the linear systems (GetFEM's lsolver); auto: GetFEM chooses (a direct one, MUMPS
# or SuperLU, up to a size; then an iterative one); mumps: if this GetFEM has it, SuperLU otherwise
LINEAR_SOLVERS = {
    "auto": "automatic (GetFEM's choice)",
    "mumps": "MUMPS (direct, parallel; SuperLU if not available)",
    "superlu": "SuperLU (direct)",
    "dense_lu": "dense LU (direct, small systems only)",
    "cg/ildlt": "conjugate gradient, ILDLT preconditioner (iterative; symmetric positive definite)",
    "gmres/ilu": "GMRES, ILU preconditioner (iterative)",
    "gmres/ilut": "GMRES, ILUT preconditioner (iterative)",
    "gmres/ilutp": "GMRES, ILUTP preconditioner (iterative)",
}
GLOBAL_SOLVERS = ("sequence", "staggered", "transient", "modal")
# The plots of a model (1D graphs of curves): along a segment (the distance from its start), or in time
PLOT_TYPES = {"line": "along a line (the distance from its start)", "time": "in time"}
PLOT_AT = {"point": "the value at a point", "integral": "the integral on a selection",
           "average": "the average on a selection"}
PLOT_POINTS = 101
MODAL_MAX_MODES = 500
COUPLINGS = ("sequence", "staggered")         # of the models at each time step
DEFAULT_SUBSTEPS = 6     # a time step whose Newton fails: halved up to this number of times
# The time schemes of a variable with a time derivative: first order (Dot_u,
# the heat), second order (Dot2_u, the elastodynamics); or stationary.
SCHEMES = {
    "stationary": "stationary (no time derivative: quasi-static)",
    "theta": "theta-method (1: implicit Euler, 0.5: Crank-Nicolson)",
    "bdf2": "BDF2 (second order; its first step: implicit Euler, or Crank-Nicolson)",
    "newmark": "Newmark (beta = 1/4, gamma = 1/2: average acceleration)",
    "hht": "HHT-alpha (Hilber-Hughes-Taylor, numerical damping)",
    "generalized_alpha": "generalized-alpha (Chung-Hulbert, numerical damping)",
    # explicit (conditionally stable: the acceleration solved with the mass matrix only, no Newton)
    "explicit_newmark": "explicit Newmark (beta = 0; gamma = 1/2: central difference)",
    "explicit_generalized_alpha": "explicit generalized-alpha (Hulbert-Chung, numerical damping)",
    # explicit Runge-Kutta (the variable and its velocity at second order: a first order system)
    "rk2": "explicit Runge-Kutta 2 (Heun)",
    "rk4": "explicit Runge-Kutta 4 (classical)",
}
# the order of the time derivative of the variables of a scheme (0: both; RK2 at first order only,
# its stability region not containing the imaginary axis: it amplifies the undamped oscillations)
SCHEME_ORDER = {"theta": 1, "bdf2": 1, "newmark": 2, "hht": 2, "generalized_alpha": 2,
                "explicit_newmark": 2, "explicit_generalized_alpha": 2, "rk2": 1, "rk4": 0}
# the Butcher tableaux of the explicit Runge-Kutta schemes: (a, b, c)
RK_TABLEAUX = {
    "rk2": ([[], [1.0]], [0.5, 0.5], [0.0, 1.0]),
    "rk4": ([[], [0.5], [0.0, 0.5], [0.0, 0.0, 1.0]], [1 / 6, 1 / 3, 1 / 3, 1 / 6], [0.0, 0.5, 0.5, 1.0]),
}
# the parameters of the schemes: (default, lower bound, upper bound, lower bound excluded)
SCHEME_PARAMETERS = {
    "theta": {"theta": (1.0, 0.0, 1.0, True)},
    "newmark": {"beta": (0.25, 0.0, 0.5, True), "gamma": (0.5, 0.5, 1.0, False)},
    "hht": {"alpha": (-0.05, -1 / 3, 0.0, False)},
    "generalized_alpha": {"rho_inf": (0.8, 0.0, 1.0, False)},
    "explicit_newmark": {"gamma": (0.5, 0.5, 1.0, False)},
    "explicit_generalized_alpha": {"rho_b": (0.8, 0.3247, 1.0, False)},
}
PARAMETER_LABELS = {"theta": "Theta", "beta": "Beta", "gamma": "Gamma", "alpha": "Alpha",
                    "rho_inf": "Spectral radius at infinity (rho_inf)",
                    "rho_b": "Spectral radius at the bifurcation (rho_b)"}
# the mass matrix of an explicit scheme (Newmark, beta = 0): M a = -G at each time step
MASS_MATRICES = {"consistent": "consistent (factorized once)",
                 "lumped": "lumped (diagonal: the sums of its rows; P1, Q1 elements)"}
INITIAL_ACCELERATIONS = {"equation": "from the equation at the start time",
                         "zero": "zero (at rest)"}
# the first step of BDF2 (both keep the second order: one step of local error O(dt^2))
BDF2_STARTS = {"implicit_euler": "implicit Euler (monotone: initial values not compatible with the "
                                 "conditions)",
               "crank_nicolson": "Crank-Nicolson (a smaller error, may overshoot)"}
DEFAULT_SCHEME = {"type": "theta", "theta": 1.0}           # (first order)


def default_scheme(order: int) -> dict:
    """The time scheme of a variable in time, if not chosen: implicit Euler
    (first order), Newmark average acceleration (second order)."""
    if order == 2:
        return {"type": "newmark", "beta": 0.25, "gamma": 0.5}
    return dict(DEFAULT_SCHEME)


def schemes_for(order: int) -> list[str]:
    """The schemes offered to a variable whose time derivative has this order."""
    return ["stationary"] + [k for k, o in SCHEME_ORDER.items() if o in (order, 0)]


def variable_schemes(md: dict, u: str) -> list[str]:
    """The schemes offered to a variable of a model: those of its order,
    the implicit ones only for a module with a constraint (the pressure of
    an incompressible flow)."""
    offered = schemes_for(variable_order(md, u))
    if any(spec_of(m).get("implicit") and u in dict(inertias(m)) for m in md.get("modules", [])):
        offered = [s for s in offered if not is_explicit({"type": s})]
    return offered


def scheme_with_defaults(sc: dict) -> dict:
    """A scheme with its missing parameters."""
    out = dict(sc)
    for p, (default, *_r) in SCHEME_PARAMETERS.get(sc.get("type"), {}).items():
        out.setdefault(p, default)
    if SCHEME_ORDER.get(sc.get("type")) == 2:
        out.setdefault("initial_acceleration", "equation")
    if is_explicit(sc):
        out.setdefault("mass", "consistent")
    if sc.get("type") == "bdf2":
        out.setdefault("start", "implicit_euler")
    return out
DIRICHLET_METHODS = ("simplification", "multiplier", "penalization")
COLORMAPS = ("viridis", "coolwarm", "jet", "plasma", "gray")     # the first one: default

# Catalogue of the material properties: name -> (label, SI unit). The
# modules and the material libraries use these names.
PROPERTIES = {
    "k": ("thermal conductivity", "W/(m·K)"),
    "E": ("Young's modulus", "Pa"),
    "nu": ("Poisson's ratio", "1"),
    "alpha": ("thermal expansion coefficient", "1/K"),
    "rho": ("density", "kg/m³"),
    "cp": ("specific heat capacity", "J/(kg·K)"),
    "eps_r": ("relative permittivity", "1"),
    "sigma_e": ("electrical conductivity", "S/m"),
    "mu_r": ("relative permeability", "1"),
    "B_r": ("remanent flux density", "T"),
    "mu": ("dynamic viscosity", "Pa·s"),
    "beta": ("volumetric thermal expansion coefficient", "1/K"),
}

# Saved views of a result field (models[k].graphics): their display settings;
# a missing key takes the default value.
GRAPHIC_DEFAULTS = {"component": None, "warp": True, "scale": None, "isolines": 0, "bands": False,
                    "cmap": None, "range": None, "arrows": None, "cut": None, "edges": False, "axes": False,
                    "layers": [], "section": None, "font_size": 12}
# The section of a 3D field by a plane {"mode", "origin": [x, y, z], "normal": [nx, ny, nz]}: clip
# (the part behind the plane, the normal pointing to the part removed) or slice (the section only;
# "count": parallel planes evenly spaced across the domain, the middle one through the origin)
SECTION_MODES = ("clip", "slice")
SECTION_COUNT_MAX = 20
FONT_SIZES = (6, 48)                    # the font sizes of the texts of a graphic: min, max
# The layers of a graphic, drawn over its field: arrows of a vector field, isolines of a field (a
# component or the magnitude of a vector); their settings and defaults
LAYER_TYPES = {"arrows": {"field": None, "count": 24, "scale": 1.0, "color": "black"},
               "isolines": {"field": None, "component": None, "count": 10, "color": "black"}}
LAYER_COLORS = {"black": "#1a1a1a", "white": "#ffffff", "gray": "#7f7f7f", "red": "#d62728",
                "blue": "#1f77b4", "green": "#2ca02c", "magenta": "#e377c2"}

# Generic conditions on a variable: their values ("var": the kind of the
# variable, scalar or vector)
CONDITIONS = {
    "dirichlet": {"value": "var"},
    "normal_dirichlet": {"value": SCALAR},
    "neumann": {"value": "var"},
    "robin": {"h": SCALAR, "value": "var"},
}
ANCHORING_CONDITIONS = ("dirichlet", "normal_dirichlet", "robin")

# Declarative description of the modules (predefined physics). "variables":
# the roles of the variables a module acts on (key of the module holding the
# name), with the defaults of a variable it creates; value kinds are SCALAR
# or VECTOR.
MODULE_SPECS = {
    "heat_conduction": {
        "label": "Heat conduction",
        "variables": {"variable": {"name": "T", "kind": SCALAR, "degree": 2, "label": "temperature"}},
        "properties": {"k": "thermal conductivity", "rho": "density", "cp": "specific heat capacity"},
        "property_defaults": {"k": 1.0, "rho": 1.0, "cp": 1.0},
        # the time derivative (written at t_{n+1}; Dot_u given by the scheme) and the
        # properties only needed then
        "inertia": {"order": 1, "variable": "variable", "expr": "rho*cp*Dot_{u}*Test_{u}"},
        "transient_properties": ("rho", "cp"),
        "options": {"conductivity": ("isotropic", "anisotropic")},
        # properties that are dim x dim matrices for a value of an option
        "tensor_properties": {"k": ("conductivity", "anisotropic")},
        "values": {},
        "source": SCALAR,
        "conditions": {
            "temperature": {"value": SCALAR},
            "heat_flux": {"value": SCALAR},
            "convection": {"h": SCALAR, "T_ext": SCALAR},
        },
        "anchoring": ("temperature", "convection"),
        "anchoring_message": "without imposed temperature or convection, "
                             "the temperature is only defined up to a constant",
        "macros": ("q",),
        "exports": {"heat_flux": ("q", VECTOR)},
    },
    # The electrostatics: -div(eps0 eps_r grad V) = rho_v (the free charge density), E = -grad V,
    # D = eps0 eps_r E; conductors at a given potential (or the ground), surface charges, floating
    # conductors (an unknown constant potential, a given total charge).
    "electrostatics": {
        "label": "Electrostatics",
        "variables": {"variable": {"name": "V", "kind": SCALAR, "degree": 2, "label": "electric potential"}},
        "properties": {"eps_r": "relative permittivity"},
        "property_defaults": {"eps_r": 1.0},
        "options": {"permittivity": ("isotropic", "anisotropic")},
        "tensor_properties": {"eps_r": ("permittivity", "anisotropic")},
        "values": {},
        "source": SCALAR,
        "source_label": "rho_v (volume charge density, C/m³)",
        "conditions": {
            "potential": {"value": SCALAR},
            "ground": {},
            "surface_charge": {"value": SCALAR},
            "floating": {"charge": SCALAR},
        },
        "anchoring": ("potential", "ground"),
        "anchoring_message": "without an imposed potential or a ground, the potential is only defined up "
                             "to a constant",
        "macros": ("E_field", "D_field", "eps0"),        # (eps0: the permittivity of vacuum, data)
        "exports": {"electric_field": ("E_field", VECTOR), "electric_displacement": ("D_field", VECTOR)},
    },
    # The electric currents (steady, in a conductor): -div(sigma_e grad V) = Q_j (a current source),
    # E = -grad V, J = sigma_e E; electrodes at a given potential (or the ground), a normal current
    # density, a terminal (an unknown constant potential, a given total current); the Joule heat
    # J.E, optionally a source of the heat conduction of the model (sigma_e may depend on T).
    "electric_currents": {
        "label": "Electric currents",
        "variables": {"variable": {"name": "V", "kind": SCALAR, "degree": 2, "label": "electric potential"}},
        "properties": {"sigma_e": "electrical conductivity"},
        "property_defaults": {"sigma_e": 1.0},
        "options": {"conductivity": ("isotropic", "anisotropic"), "joule_heating": ("none", "heat_conduction")},
        "option_labels": {"joule_heating": {"none": "none",
                                            "heat_conduction": "a source of the heat conduction of the model"}},
        "tensor_properties": {"sigma_e": ("conductivity", "anisotropic")},
        "values": {},
        "source": SCALAR,
        "source_label": "Q_j (current source, A/m³)",
        "conditions": {
            "potential": {"value": SCALAR},
            "ground": {},
            "current_density": {"value": SCALAR},
            "terminal": {"current": SCALAR},
        },
        "anchoring": ("potential", "ground"),
        "anchoring_message": "without an imposed potential or a ground, the potential is only defined up "
                             "to a constant",
        "macros": ("E_field", "J_field", "Q_joule"),
        "exports": {"electric_field": ("E_field", VECTOR), "current_density": ("J_field", VECTOR)},
    },
    # The magnetostatics in 2D (plane): the potential A (the component A_z of the vector potential),
    # B = curl(A e_z) = (dA/dy, -dA/dx), H = (B - B_r)/(mu_0 mu_r), curl H = J: -div((grad A - B_r^perp)/
    # (mu_0 mu_r)) = J_z; mu_r may depend on |B| (B_norm: a saturation), B_r a permanent magnet.
    "magnetostatics": {
        "label": "Magnetostatics",
        "dims": (2,),              # (only in 2D)
        "variables": {"variable": {"name": "A", "kind": SCALAR, "degree": 2,
                                   "label": "magnetic vector potential"}},
        "properties": {"mu_r": "relative permeability", "B_r": "remanent flux density"},
        "property_defaults": {"mu_r": 1.0, "B_r": 0.0},
        "property_kinds": {"mu_r": SCALAR, "B_r": VECTOR},
        "options": {},
        "values": {},
        "source": SCALAR,
        "source_label": "J_z (current density, A/m²)",
        "conditions": {
            "flux_line": {},
            "potential": {"value": SCALAR},
            "surface_current": {"value": SCALAR},
        },
        "anchoring": ("flux_line", "potential"),
        "anchoring_message": "without a flux line or an imposed potential, the potential is only defined up "
                             "to a constant",
        "macros": ("B_field", "H_field", "B_norm", "T_maxwell", "mu_0"),
        "exports": {"magnetic_flux_density": ("B_field", VECTOR), "magnetic_field": ("H_field", VECTOR)},
    },
    # The eddy currents in 2D, time harmonic (phasors, e^(i omega t)): the potential A = Ar + i Ai (A_z),
    # -div(grad A/(mu_0 mu_r)) = J_s + sigma_e E, E = -i omega A + U, U the voltage per unit length of a
    # conductor (an unknown, fixing its net current; 0 elsewhere). Split in real and imaginary parts.
    "eddy_currents": {
        "label": "Eddy currents (time harmonic)",
        "dims": (2,),
        "variables": {"variable": {"name": "Ar", "kind": SCALAR, "degree": 2,
                                   "label": "magnetic vector potential, real part"},
                      "imaginary": {"name": "Ai", "kind": SCALAR, "degree": 2,
                                    "label": "magnetic vector potential, imaginary part"}},
        "properties": {"mu_r": "relative permeability", "sigma_e": "electrical conductivity"},
        "property_defaults": {"mu_r": 1.0, "sigma_e": 0.0},
        "options": {"joule_heating": ("none", "heat_conduction")},
        "option_labels": {"joule_heating": {"none": "none",
                                            "heat_conduction": "a source of the heat conduction of the model"}},
        "values": {"frequency": SCALAR},
        "value_defaults": {"frequency": 50.0},
        "source": SCALAR,
        "source_label": "J_z (current density amplitude, A/m²)",
        "source_phase": True,           # (the sources have a phase, in degrees)
        "conditions": {
            "flux_line": {},
            "potential": {"value": SCALAR},
            "surface_current": {"value": SCALAR},
            "conductor": {"current": SCALAR, "phase": SCALAR},
        },
        "domain_conditions": ("conductor",),
        "anchoring": (),                # (see _validate_eddy)
        "modes": False,
        "macros": ("B_re", "B_im", "B_norm", "omega", "E_re", "E_im", "Q_joule", "T_maxwell", "mu_0"),
        "exports": {"magnetic_flux_density_re": ("B_re", VECTOR), "magnetic_flux_density_im": ("B_im", VECTOR),
                    "flux_density_amplitude": ("B_norm", SCALAR), "eddy_current_re": ("sigma_e*E_re", SCALAR),
                    "eddy_current_im": ("sigma_e*E_im", SCALAR),
                    "eddy_current_amplitude": ("sigma_e*sqrt(sqr(E_re) + sqr(E_im))", SCALAR),
                    "joule_heat": ("Q_joule", SCALAR)},
    },
    "linear_elasticity": {
        "label": "Linear elasticity",
        "variables": {"variable": {"name": "u", "kind": VECTOR, "degree": 2, "label": "displacement"}},
        "properties": {"E": "Young's modulus", "nu": "Poisson's ratio", "rho": "density",
                       "alpha_M": "mass damping (Rayleigh, 1/s)", "beta_K": "stiffness damping (Rayleigh, s)"},
        "property_defaults": {"E": 1.0, "nu": 0.3, "rho": 1.0, "alpha_M": 0.0, "beta_K": 0.0},
        # the inertia, written with the acceleration of the scheme (u__inertia: Dot2_u for
        # Newmark, modified for HHT and generalized-alpha), and the Rayleigh damping
        # alpha_M M + beta_K K (each term only if its coefficient is not zero)
        "inertia": {"order": 2, "variable": "variable", "expr": "rho*{u}__inertia.Test_{u}",
                    "damping": {"alpha_M": "alpha_M*rho*Dot_{u}.Test_{u}",
                                "beta_K": "beta_K*(lambda_L*Trace(Sym(Grad(Dot_{u})))*Id(meshdim) "
                                          "+ 2*mu_L*Sym(Grad(Dot_{u}))):Grad_Test_{u}"}},
        "transient_properties": ("rho", "alpha_M", "beta_K"),
        "options": {"plane": ("strain", "stress")},
        "values": {},
        "source": VECTOR,
        "conditions": {
            "fixed": {},
            "displacement": {"value": VECTOR},
            "roller": {},
            "traction": {"value": VECTOR},
            "pressure": {"value": SCALAR},
        },
        "anchoring": ("fixed", "displacement", "roller"),
        "anchoring_message": "without any displacement constraint, "
                             "rigid body motions are not prevented",
        "macros": ("eps", "sigma", "sigma_zz", "von_mises", "mu_L", "lambda_L", "beta_L", "theta_L",
                   "nitsche_gamma0"),
        "exports": {"von_mises": ("von_mises", SCALAR)},
    },
    "thermal_expansion": {
        "label": "Thermal expansion",
        "variables": {"temperature": {"name": "T", "kind": SCALAR, "degree": 2, "label": "temperature",
                                      "import": True},
                      "displacement": {"name": "u", "kind": VECTOR, "degree": 2, "label": "displacement"}},
        "properties": {"alpha": "thermal expansion coefficient"},
        "property_defaults": {"alpha": 1e-5},
        "options": {},
        "values": {"T_ref": SCALAR},
        "value_defaults": {"T_ref": 0.0},
        "source": None,
        "conditions": {},
        "requires": ("linear_elasticity", "displacement"),
        "anchoring": (),
        "macros": (),
        "exports": {},
    },
    # The incompressible flow of a Newtonian fluid (Navier-Stokes, or Stokes without the convection):
    # rho (du/dt + (grad u) u) - div sigma_f = f, div u = 0, sigma_f = -p I + 2 mu D(u); Taylor-Hood
    # elements (the velocity one degree above the pressure). Walls (no-slip), imposed velocity (an
    # inlet), slip (u.n = 0: a symmetry), pressure (mu grad u n - p n = -p0 n: an outlet), traction.
    # Its option heat: the heat conduction of the model convected, and the buoyancy (Boussinesq); its
    # option turbulence: the k-epsilon or k-omega SST model (flow_spec).
    "incompressible_flow": {
        "label": "Incompressible flow",
        "doc": "See :ref:`lab-models-flow`. Conditions: ``wall``, no-slip; ``velocity``, imposed (an inlet); "
               "``slip``, u.n = 0 without tangential stress (a symmetry); ``pressure``, mu grad u n - p n = "
               "-p0 n (an outlet); ``traction``, sigma_f n = g. The vorticity is a scalar in 2D, a vector "
               "in 3D. ``tau_flow`` and ``res_flow``: the stabilization parameter and the residual of the "
               "momentum equation, with ``supg_pspg`` (``tau_heat``: that of the heat convected). With "
               "``\"heat\": \"boussinesq\"``, the property ``beta`` (1/K) and the values ``gravity`` (a "
               "vector, ``[0, -9.81]`` by default) and ``T_ref`` (0 by default). With ``\"turbulence\": "
               "\"k_epsilon\"``: two more variables ``log_k`` and ``log_epsilon`` (``lnk``, ``lneps``), the option "
               "``production`` (``kato_launder``: the limiter of Kato and Launder); with ``\"k_omega_sst\"``: "
               "``log_k`` and ``log_omega`` (``lnk``, ``lnomega``); both: the values ``intensity``, "
               "``length_scale``, ``U_ref``; walls by wall functions.",
        "variables": {"variable": {"name": "u", "kind": VECTOR, "degree": 2, "label": "velocity"},
                      "pressure": {"name": "p", "kind": SCALAR, "degree": 1, "label": "pressure",
                                   "own": True}},
        "properties": {"rho": "density", "mu": "dynamic viscosity"},
        "property_defaults": {"rho": 1.0, "mu": 1.0},
        "inertia": {"order": 1, "variable": "variable", "expr": "rho*Dot_{u}.Test_{u}"},
        "implicit": True,          # (the pressure has no time derivative: no explicit scheme)
        "modes": False,            # (no eigenmodes)
        "options": {"convection": ("navier_stokes", "stokes"), "stabilization": ("none", "supg_pspg"),
                    "heat": ("none", "convection", "boussinesq"),
                    "turbulence": ("none", "k_epsilon", "k_omega_sst")},
        "option_labels": {"convection": {"navier_stokes": "Navier-Stokes: rho (grad u) u",
                                         "stokes": "none: Stokes (creeping) flow"},
                          "stabilization": {"none": "none (Taylor-Hood elements)",
                                            "supg_pspg": "SUPG, PSPG, grad-div (equal degrees allowed)"},
                          "heat": {"none": "none",
                                   "convection": "the heat conduction of the model convected (forced convection)",
                                   "boussinesq": "convected, and the buoyancy (natural convection, Boussinesq)"},
                          "turbulence": {"none": "none (laminar)",
                                         "k_epsilon": "k-epsilon (standard, wall functions)",
                                         "k_omega_sst": "k-omega SST (Menter, wall functions)"}},
        "values": {},
        "source": VECTOR,
        "source_label": "f (volume force, N/m³)",
        "conditions": {
            "wall": {},
            "velocity": {"value": VECTOR},
            "slip": {},
            "pressure": {"value": SCALAR},
            "traction": {"value": VECTOR},
        },
        "anchoring": ("wall", "velocity", "slip"),
        "anchoring_message": "without a wall, an imposed velocity or a slip condition, rigid body motions "
                             "of the fluid are not prevented",
        "macros": ("strain_rate", "sigma_f", "vorticity", "nitsche_gamma0_f", "tau_flow", "res_flow",
                   "tau_heat", "mu_eff"),
        "exports": {"vorticity": ("vorticity", SCALAR)},
    },
    # A partial differential equation of a scalar unknown or of a vector one (dim components),
    # of order 0, 1 or 2 in time, in coefficient form,
    #   m d2u/dt2 + d du/dt - div(K grad u + b u - j) + v.grad u + r u = f,
    # or in general form, m d2u/dt2 + d du/dt - div F = f (F: the flux, any expression of u
    # and its gradient). Its spec depends on its options: pde_spec.
    "pde": {
        "label": "PDE (coefficient or general form)",
        "several": True,             # several per model, on different unknowns
        "doc": "Its properties and their kinds depend on its options (see :ref:`lab-models-pde`): "
               "K, b, j, v, r in coefficient form, F in general form; d at order 1 in time, "
               "m and d at order 2; the unknown, the source and the conditions scalar, or vectors with "
               "\"unknown\": \"vector\". In the expressions, a coefficient takes the name of the "
               "unknown: K_u for the K of an unknown u.",
        "variables": {"variable": {"name": "u", "kind": SCALAR, "degree": 2, "label": "unknown"}},
        "properties": {"K": "diffusion", "b": "conservative convection", "j": "given flux",
                       "v": "convection velocity", "r": "reaction", "F": "the flux",
                       "d": "mass at order 1, damping at order 2", "m": "mass"},
        "property_defaults": {"K": 1.0, "b": 0.0, "j": 0.0, "v": 0.0, "r": 0.0, "F": "Grad_u",
                              "d": 1.0, "m": 1.0},
        "options": {"form": ("coefficients", "general"), "unknown": ("scalar", "vector"),
                    "time_order": ("0", "1", "2"), "diffusion": ("isotropic", "anisotropic"),
                    "stabilization": ("none", "supg")},
        "option_labels": {"time_order": {"0": "0 (no time derivative)", "1": "1 (du/dt: diffusion type)",
                                         "2": "2 (d2u/dt2: wave type)"},
                          "stabilization": {"none": "none", "supg": "SUPG (streamline upwind)"}},
        "values": {},
        "source": SCALAR,
        "conditions": {
            "imposed_value": {"value": SCALAR},
            "flux": {"value": SCALAR},
            "robin": {"q": SCALAR, "value": SCALAR},
        },
        "anchoring": (),
        "macros": (),
        "exports": {},
    },
}


def pde_spec(mod: dict) -> dict:
    """The spec of a PDE module with its options: its properties (those of
    its form, the time ones of its order), their kinds (scalar unknown: K a
    number or, anisotropic, a matrix, b, j, v vectors; vector unknown: K,
    the same for each component, r, d, m matrices (a number standing for
    itself times the identity), j and F matrices (a row per component), no
    b), its time derivative, its options shown."""
    base = MODULE_SPECS["pde"]
    opt = {k: mod.get(k, v[0]) for k, v in base["options"].items()}
    vector = opt["unknown"] == "vector"
    general = opt["form"] == "general"
    order = int(opt["time_order"]) if opt["time_order"] in ("0", "1", "2") else 0
    names = ["F"] if general else ["K"] + ([] if vector else ["b"]) + ["j", "v", "r"]
    timed = {1: ["d"], 2: ["m", "d"]}.get(order, [])
    kinds = {"K": MATRIX if opt["diffusion"] == "anisotropic" else SCALAR,
             "r": MATRIX if vector else SCALAR, "d": MATRIX if vector else SCALAR,
             "m": MATRIX if vector else SCALAR, "b": VECTOR, "v": VECTOR,
             "j": MATRIX if vector else VECTOR, "F": MATRIX if vector else VECTOR}
    kind = VECTOR if vector else SCALAR
    dot = "." if vector else "*"
    mass = "(m_{u}*{u}__inertia).Test_{u}" if vector else "m_{u}*{u}__inertia*Test_{u}"
    damp = "(d_{u}*Dot_{u}).Test_{u}" if vector else "d_{u}*Dot_{u}*Test_{u}"
    u = mod.get("variable", "u")
    spec = dict(base)
    spec["variables"] = {"variable": dict(base["variables"]["variable"], kind=kind)}
    spec["properties"] = {p: base["properties"][p] for p in names + timed}
    if "d" in spec["properties"]:
        spec["properties"]["d"] = "damping" if order == 2 else "mass"
    spec["transient_properties"] = tuple(timed)
    spec["property_kinds"] = {p: kinds[p] for p in spec["properties"]}
    spec["options"] = {k: v for k, v in base["options"].items()
                       if (k != "diffusion" or not general) and (k != "stabilization" or not (general or vector))}
    if order == 1:
        spec["inertia"] = {"order": 1, "variable": "variable", "expr": damp}
    elif order == 2:
        spec["inertia"] = {"order": 2, "variable": "variable", "expr": mass, "damping": {"d": damp}}
    spec["source"] = kind
    q = MATRIX if vector else SCALAR
    spec["conditions"] = {"imposed_value": {"value": kind}, "flux": {"value": kind}, "robin": {"q": q, "value": kind}}
    spec["macros"] = (() if general else (f"F_{u}",)) + \
        ((f"tau_{u}",) if "stabilization" in spec["options"] and opt["stabilization"] == "supg" else ())
    spec["exports"] = {} if vector else {f"flux_{u}": (f"F_{u}", VECTOR)}
    spec["dot"] = dot
    return spec


def data_name(mod: dict, prop: str) -> str:
    """The name of a property of a module in the expressions (a data of its
    model, shared by the modules which have it: rho of a heat conduction and
    of an elasticity); the coefficients of a PDE take the name of its
    unknown (K_u, r_u: those of each PDE, apart from the parameters)."""
    if mod.get("type") == "pde":
        return f"{prop}_{mod.get('variable', 'u')}"
    return prop


def spec_of(mod: dict) -> dict:
    """The spec of a module (MODULE_SPECS; a PDE: with its options)."""
    if mod.get("type") == "pde":
        return pde_spec(mod)
    if mod.get("type") == "incompressible_flow":
        return flow_spec(mod)
    return MODULE_SPECS.get(mod.get("type"), {})


def flow_spec(mod: dict) -> dict:
    """The spec of an incompressible flow with its options: the density only
    in time for a Stokes flow; with the buoyancy (Boussinesq), the thermal
    expansion coefficient beta, the gravity and the reference temperature."""
    spec = dict(MODULE_SPECS["incompressible_flow"])
    if mod.get("convection") == "stokes":
        spec["transient_properties"] = ("rho",)
    values, defaults = {}, {}
    if mod.get("heat") == "boussinesq":
        spec["properties"] = dict(spec["properties"], beta="volumetric thermal expansion coefficient")
        values.update(gravity=VECTOR, T_ref=SCALAR)
        defaults["T_ref"] = 0.0
    turbulence = mod.get("turbulence", "none")
    if turbulence != "none":
        roles = ("log_k", "log_epsilon") if turbulence == "k_epsilon" else ("log_k", "log_omega")
        spec["variables"] = dict(spec["variables"], **{r: TURBULENCE_VARIABLES[r] for r in roles})
        spec["more_inertia"] = [{"order": 1, "variable": role, "expr": "rho*Dot_{u}*Test_{u}"} for role in roles]
        spec["macros"] = spec["macros"] + TURBULENCE_MACROS
        spec["exports"] = dict(spec["exports"], k_turb=("turbulent kinetic energy k", SCALAR),
                               eps_turb=("its dissipation rate epsilon", SCALAR),
                               mu_t=("turbulent viscosity", SCALAR))
        if turbulence == "k_epsilon":
            spec["macros"] += tuple(K_EPSILON)
            spec["options"] = dict(spec["options"], production=("strain", "kato_launder"))
            spec["option_labels"] = dict(spec["option_labels"], production={
                "strain": "standard: 2 mu_t D:D", "kato_launder": "Kato-Launder: mu_t S Omega (stagnation points)"})
        else:
            spec["macros"] += tuple(K_OMEGA_SST) + SST_MACROS
            spec["exports"]["omega_turb"] = ("specific dissipation rate omega", SCALAR)
            spec["exports"]["wall_dist"] = ("distance to the walls", SCALAR)
        values.update(intensity=SCALAR, length_scale=SCALAR, U_ref=SCALAR)
        defaults.update(intensity=0.05, length_scale=0.01, U_ref=1.0)
    spec["values"], spec["value_defaults"] = values, defaults
    return spec


# The constants of the standard k-epsilon model (Launder and Spalding), of its wall functions (the log
# law u+ = ln(y+)/kappa + B; the computational wall at y+ >= 11.06, where it meets u+ = y+), the
# turbulent Prandtl number of the heat
WALL_FUNCTIONS = {"kappa_vk": 0.41, "B_w": 5.2, "yplus_w": 11.06, "Pr_t": 0.85}
K_EPSILON = {"C_mu": 0.09, "C1_eps": 1.44, "C2_eps": 1.92, "sigma_k": 1.0, "sigma_eps": 1.3}
# The constants of the k-omega SST model (Menter, Kuntz and Langtry, 2003): its inner (1, k-omega) and outer
# (2, k-epsilon) sets, blended by F1
K_OMEGA_SST = {"beta_star": 0.09, "a1": 0.31, "sigma_k1": 0.85, "sigma_k2": 1.0, "sigma_w1": 0.5,
               "sigma_w2": 0.856, "beta_1": 0.075, "beta_2": 0.0828, "gamma_1": 5 / 9, "gamma_2": 0.44}
TURBULENCE_MACROS = tuple(WALL_FUNCTIONS) + ("k_turb", "eps_turb", "mu_t", "u_tau", "h_wall", "delta_w",
                                             "uplus_w")
SST_MACROS = ("omega_turb", "phi_wall", "wall_dist", "S_rate", "CD_kw", "F1_sst", "F2_sst", "sigma_k",
              "sigma_w", "beta_sst", "gamma_sst")

# The unknowns of the turbulence models: the logarithms of k and epsilon or omega (positive by
# construction)
TURBULENCE_VARIABLES = {
    "log_k": {"name": "lnk", "kind": SCALAR, "degree": 1, "own": True,
              "label": "ln k (k: the turbulent kinetic energy, m²/s²)"},
    "log_epsilon": {"name": "lneps", "kind": SCALAR, "degree": 1, "own": True,
                    "label": "ln epsilon (epsilon: its dissipation rate, m²/s³)"},
    "log_omega": {"name": "lnomega", "kind": SCALAR, "degree": 1, "own": True,
                  "label": "ln omega (omega: the specific dissipation rate, 1/s)"},
}


def default_value(mod: dict, key: str, dim: int = 2):
    """The default value of a value of a module: the gravity, 9.81 m/s²
    along -y in 2D, -z in 3D."""
    if key == "gravity":
        return [0.0] * (dim - 1) + [-9.81]
    return spec_of(mod).get("value_defaults", {}).get(key, 0.0)


# ------------------------------------------------------------------ utilities

def box_boundary_names(dim: int) -> list[str]:
    """Names of the faces of a box: xmin, xmax, ymin, ..."""
    return [f"{_AXES[i]}{side}" for i in range(dim) for side in ("min", "max")]


def swept_root(shape) -> dict | None:
    """The extrusion or revolution that a 3D CSG tree is (through booleans
    of a single shape and transforms), or None."""
    while isinstance(shape, dict) and len(shape.get("of", [])) == 1 and (
            shape.get("type") in SHAPES_BOOLEAN or shape.get("type") == "transform"):
        shape = shape["of"][0]
    return shape if isinstance(shape, dict) and shape.get("type") in SHAPES_SWEPT else None


def property_kind(mod: dict, prop: str) -> str:
    """SCALAR, or MATRIX for a property that is a tensor with the options of
    its module (the conductivity of an anisotropic heat conduction)."""
    spec = spec_of(mod)
    if prop in spec.get("property_kinds", {}):
        return spec["property_kinds"][prop]
    opt = spec.get("tensor_properties", {}).get(prop)
    if opt and mod.get(opt[0], spec["options"][opt[0]][0]) == opt[1]:
        return MATRIX
    return SCALAR


def field_kind(f: dict) -> str:
    return f.get("kind", SCALAR)


def new_module(mtype: str, dim: int = 2, names: dict | None = None) -> dict:
    """A module of type mtype with default properties, acting on the variables
    of the given names (roles -> names; the defaults of the spec otherwise)."""
    spec = MODULE_SPECS[mtype]
    mod = {"type": mtype}
    for role, v in spec["variables"].items():
        mod[role] = (names or {}).get(role, v["name"])
    for opt, choices in spec["options"].items():
        if opt != "plane" or dim == 2:
            mod[opt] = choices[0]
    for key in spec_of(mod).get("values", {}):
        mod[key] = default_value(mod, key, dim)
    mod["properties"] = {p: [{"selection": ALL, "value": default_property(mod, p, dim)}]
                         for p in spec_of(mod)["properties"]}
    if spec["source"] is not None:
        mod["sources"] = []
    if spec["conditions"]:
        mod["conditions"] = []
    return mod


def default_property(mod: dict, prop: str, dim: int = 2):
    """The default value of a property of a module: a vector of its default
    (a number) for a vector property; for the PDE flux, of its unknown."""
    v = MODULE_SPECS[mod["type"]]["property_defaults"].get(prop, 1.0)
    if prop == "F" and mod.get("type") == "pde":
        return f"Grad_{mod.get('variable', 'u')}"
    if prop == "d" and mod.get("type") == "pde" and mod.get("time_order") == "2":
        v = 0.0                                     # (second order: a damping, none by default)
    if property_kind(mod, prop) == VECTOR and isinstance(v, (int, float)):
        return [v] * dim
    return v


def new_variable(name: str, mesh: str, kind: str = SCALAR, degree: int = 2) -> dict:
    var = {"name": name, "mesh": mesh, "fem": "lagrange", "degree": degree}
    if kind == VECTOR:
        var["components"] = "dim"
    return var


def new_model(name: str, mesh: str, mtype: str | None = None, dim: int = 2) -> dict:
    """An empty model, or one with a module of type mtype and its variables."""
    md = {"name": name, "variables": [], "modules": [], "terms": [], "conditions": [],
          "solver": {"type": "auto"}, "outputs": [], "vtu": f"{name}.vtu"}
    if mtype is not None:
        spec = MODULE_SPECS[mtype]
        for role, v in spec["variables"].items():
            md["variables"].append(new_variable(v["name"], mesh, v["kind"], v["degree"]))
        md["modules"].append(new_module(mtype, dim))
    return md


def empty_model() -> dict:
    """An empty project: no geometry, no mesh, no model (the window without
    a file, File > New); valid, but nothing to compute (solve_errors)."""
    return {"format_version": FORMAT_VERSION, "name": "New project", "parameters": [], "materials": [],
            "geometries": [], "meshes": [], "fields": [], "models": [], "solvers": [], "outputs": [],
            "graphics": []}


def solve_errors(model: dict) -> list[str]:
    """The errors which prevent a solve: those of validate, and a project
    without model (valid while it is built: nothing to compute)."""
    errors = validate(model)
    if not model.get("models"):
        errors.append("models: nothing to compute, the project has no model (add a geometry, a mesh, "
                      "then a model)")
    return errors


def default_model() -> dict:
    """Starting model: unit square, heat conduction, left and right edges fixed."""
    md = new_model("heat", "mesh", "heat_conduction")
    md["modules"][0]["conditions"] = [
        {"type": "temperature", "selection": "xmin", "value": 0.0},
        {"type": "temperature", "selection": "xmax", "value": 1.0},
    ]
    return {
        "format_version": FORMAT_VERSION,
        "name": "New model",
        "parameters": [],
        "materials": [],
        "geometries": [{
            "name": "geometry",
            "source": {"type": "box", "origin": [0.0, 0.0], "size": [1.0, 1.0]},
            "selections": {},
        }],
        "meshes": [{
            "name": "mesh", "geometry": "geometry", "mesher": "structured",
            "divisions": [10, 10], "element": "simplex",
        }],
        "fields": [],
        "models": [md],
        "solvers": [],
        "outputs": [],
        "graphics": [],
    }


MODEL_SUFFIX = ".gflab"                     # the model files (JSON)
MODEL_SUFFIXES = (MODEL_SUFFIX, ".json")    # .json: the former suffix, still read


def load(path: str | Path) -> dict:
    path = Path(path)
    with path.open(encoding="utf-8") as f:
        model = json.load(f)
    if model.get("format_version") != FORMAT_VERSION:
        raise ValueError(f"format_version {FORMAT_VERSION} expected, got "
                         f"{model.get('format_version')!r} (older formats are not supported)")
    model["_source_dir"] = str(path.resolve().parent)
    upgrade_schemes(model)
    return model


def upgrade_schemes(model: dict) -> bool:
    """The time schemes of an earlier form of the format: one per model in
    the transient solver, the modules "transient" (in time) or not, made one
    per variable ("model/variable", "stationary" for a module not in time);
    Newmark with beta = 0, now "explicit_newmark". Returns whether something
    changed."""
    changed = False
    for s in model.get("solvers", []):
        for sc in (s.get("schemes") or {}).values():
            if isinstance(sc, dict) and sc.get("type") == "newmark" and sc.get("beta") in (0, 0.0):
                sc["type"] = "explicit_newmark"
                del sc["beta"]
                changed = True
    for s in model.get("solvers", []):
        old = s.get("schemes")
        if s.get("type") != "transient" or not isinstance(old, dict) or all("/" in k for k in old):
            continue
        new = {k: v for k, v in old.items() if "/" in k}
        for name in step_models(s):
            md = model_by_name(model, name)
            for mod in (md or {}).get("modules", []):
                u = inertia_variable(mod)
                if u is not None:
                    new[scheme_key(name, u)] = (dict(old.get(name) or DEFAULT_SCHEME) if mod.get("transient")
                                                else {"type": "stationary"})
        s["schemes"] = new
        changed = True
    for md in model.get("models", []):
        for mod in md.get("modules", []):
            if "transient" in mod:
                del mod["transient"]
                changed = True
    return changed


_TOP_ORDER = ("format_version", "name", "parameters", "materials", "geometries", "meshes", "fields",
              "models", "solvers", "outputs", "graphics")
_MODEL_ORDER = ("name", "description", "parameters", "geometries", "meshes", "fields", "imports",
                "variables", "modules", "terms", "conditions", "solver", "outputs", "plots", "vtu", "graphics")


def _ordered(d: dict, order) -> dict:
    keys = [k for k in order if k in d] + [k for k in d if k not in order]
    return {k: d[k] for k in keys if not k.startswith("_")}


def save(model: dict, path: str | Path) -> None:
    data = _ordered(model, _TOP_ORDER)
    data["models"] = [_ordered(md, _MODEL_ORDER) for md in data.get("models", [])]
    with Path(path).open("w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
        f.write("\n")


def resolve_file(model: dict, file: str) -> Path:
    p = Path(file)
    if not p.is_absolute():
        p = Path(model.get("_source_dir", ".")) / p
    return p.resolve()


def read_gmsh_physical_names(path: str | Path) -> dict[str, tuple[int, int]]:
    """$PhysicalNames section of an ASCII .msh file (formats 2 and 4): {name: (dim, tag)}."""
    names: dict[str, tuple[int, int]] = {}
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as f:
            lines = iter(f)
            for line in lines:
                if line.strip() == "$PhysicalNames":
                    for _ in range(int(next(lines))):
                        parts = next(lines).split(maxsplit=2)
                        names[parts[2].strip().strip('"')] = (int(parts[0]), int(parts[1]))
                    break
    except (OSError, ValueError, StopIteration, IndexError):
        return {}
    return names



# ------------------------------------------------------------------ access and scopes

def by_name(items: list[dict], name: str) -> dict | None:
    return next((it for it in items if isinstance(it, dict) and it.get("name") == name), None)


def all_geometries(model: dict) -> list[tuple[dict, dict | None]]:
    """(geometry, model owning it or None for the top level), in file order."""
    out = [(g, None) for g in model.get("geometries", [])]
    for md in model.get("models", []):
        out += [(g, md) for g in md.get("geometries", [])]
    return out


def all_meshes(model: dict) -> list[tuple[dict, dict | None]]:
    out = [(m, None) for m in model.get("meshes", [])]
    for md in model.get("models", []):
        out += [(m, md) for m in md.get("meshes", [])]
    return out


def find_geometry(model: dict, name: str) -> dict | None:
    return next((g for g, _ in all_geometries(model) if g.get("name") == name), None)


def find_mesh(model: dict, name: str) -> dict | None:
    return next((m for m, _ in all_meshes(model) if m.get("name") == name), None)


def geometry_of(model: dict, mesh: dict) -> dict | None:
    return find_geometry(model, mesh.get("geometry"))


def model_by_name(model: dict, name: str) -> dict | None:
    return by_name(model.get("models", []), name)


def model_mesh(model: dict, md: dict) -> dict | None:
    """The mesh of a model: the one of its variables (all on the same mesh for now)."""
    for v in md.get("variables", []):
        mesh = find_mesh(model, v.get("mesh"))
        if mesh is not None:
            return mesh
    return None


def model_geometry(model: dict, md: dict) -> dict | None:
    mesh = model_mesh(model, md)
    return geometry_of(model, mesh) if mesh else None


def model_dim(model: dict, md: dict) -> int | None:
    geom = model_geometry(model, md)
    return geometry_dim(model, geom) if geom else None


def variable_kind(var: dict) -> str:
    c = var.get("components", 1)
    return SCALAR if c == 1 else VECTOR


def module_variables(md: dict) -> list[tuple[dict, str, str]]:
    """(module, role, variable name) for the variables the modules act on."""
    out = []
    for mod in md.get("modules", []):
        spec = spec_of(mod)
        for role, v in spec.get("variables", {}).items():
            out.append((mod, role, mod.get(role, v["name"])))
    return out


def model_fields(model: dict, md: dict) -> list[dict]:
    """The fields usable in a model: the top level ones of its geometry, then
    its own ones."""
    geom = model_geometry(model, md)
    gname = geom.get("name") if geom else None
    glob = [f for f in model.get("fields", []) if f.get("geometry", gname) == gname]
    return glob + list(md.get("fields", []))


def model_properties(md: dict) -> list[str]:
    """The properties of the modules of a model (those only needed in time
    if given)."""
    out = []
    for mod in md.get("modules", []):
        spec = spec_of(mod)
        for p in spec.get("properties", {}):
            if p in spec.get("transient_properties", ()) and not mod.get("properties", {}).get(p):
                continue
            if data_name(mod, p) not in out:
                out.append(data_name(mod, p))
    return out


def model_macros(md: dict) -> list[str]:
    out = []
    for mod in md.get("modules", []):
        for m in spec_of(mod).get("macros", ()):
            if m not in out:
                out.append(m)
    return out


def global_names(model: dict) -> dict[str, str]:
    """GWFL names of the top level: {name: what}."""
    out = {}
    for p in model.get("parameters", []):
        out.setdefault(p.get("name"), "parameter")
    for f in model.get("fields", []):
        out.setdefault(f.get("name"), "field")
    return out


def local_names(md: dict) -> dict[str, str]:
    """GWFL names defined by a model: {name: what}, in definition order."""
    out = {}
    for p in md.get("parameters", []):
        out.setdefault(p.get("name"), "parameter")
    for f in md.get("fields", []):
        out.setdefault(f.get("name"), "field")
    for im in md.get("imports", []):
        out.setdefault(im.get("name"), "import")
    for v in md.get("variables", []):
        out.setdefault(v.get("name"), "variable")
    for p in model_properties(md):
        out.setdefault(p, "property")
    for m in model_macros(md):
        out.setdefault(m, "macro")
    return out


def scope_parameters(model: dict, md: dict | None) -> list[dict]:
    """The parameters visible in a model (top level, then local), in order."""
    return list(model.get("parameters", [])) + (list(md.get("parameters", [])) if md else [])


def parameter_values(model: dict, md: dict | None = None) -> tuple[dict[str, float], list[str]]:
    return P.values({"parameters": scope_parameters(model, md)})


def material(model: dict, name: str) -> dict | None:
    return by_name(model.get("materials", []), name)


def solve_order(model: dict) -> list[str]:
    """Model names in an order compatible with the imports (file order otherwise);
    a cycle leaves the remaining models in file order."""
    names = [md.get("name") for md in model.get("models", [])]
    deps = {md.get("name"): {im.get("model") for im in md.get("imports", [])} & set(names)
            for md in model.get("models", [])}
    order: list[str] = []
    while len(order) < len(names):
        ready = [n for n in names if n not in order and deps[n] <= set(order)]
        if not ready:
            order += [n for n in names if n not in order]
            break
        order.append(ready[0])
    return order


def is_transient(model: dict, md: dict) -> bool:
    """Whether a model is solved in time (by a transient main solver)."""
    s = main_solver(model)
    return s.get("type") == "transient" and md.get("name") in step_models(s)


def is_modal(model: dict, md: dict) -> bool:
    """Whether the eigenmodes of a model are computed (by a modal main solver)."""
    s = main_solver(model)
    return s.get("type") == "modal" and md.get("name") in step_models(s)


def uses_mass(model: dict, md: dict, mod: dict) -> bool:
    """Whether the time derivative of a module is needed: in time, or for
    the eigenmodes (its transient properties then required)."""
    u = inertia_variable(mod)
    return in_time(model, md, mod) or (is_modal(model, md) and u is not None
                                       and variable_order(md, u) == modal_order(md))


def mass_needed(model: dict, md: dict, mod: dict) -> bool:
    """Whether the time derivative of a module is needed by one of the
    global solvers (uses_mass for each of them)."""
    views = [solver_first(model, s["name"]) for s in model.get("solvers", [])
             if isinstance(s, dict) and isinstance(s.get("name"), str)]
    return any(uses_mass(v, md, mod) for v in views or [model])


def modal_order(md: dict) -> int:
    """The order in time of the eigenproblem of a model: the highest of its
    variables with a time derivative (0: none); those of a lower order are
    quasi-static for the eigenmodes (no mass)."""
    return max((variable_order(md, u) for u in timeable_variables(md)), default=0)


def modal_variables(md: dict) -> list[str]:
    """The variables of a model with a mass in its eigenproblem (those of
    the order of modal_order)."""
    order = modal_order(md)
    return [u for u in timeable_variables(md) if variable_order(md, u) == order] if order else []


def parse_step(step) -> tuple[str, list[str] | None]:
    """A step of a global solver: "model" (all its variables: None) or
    "model/u,v" (the variables solved, the others of the model given)."""
    name, sep, rest = str(step).partition("/")
    return name, ([v.strip() for v in rest.split(",") if v.strip()] if sep else None)


def make_step(name: str, variables=None) -> str:
    return name if variables is None else f"{name}/{','.join(variables)}"


def step_models(solver: dict) -> list[str]:
    """The models of the steps of a global solver, in the order of their
    first step."""
    out = []
    for st in solver.get("steps", []) if isinstance(solver.get("steps"), list) else []:
        name = parse_step(st)[0]
        if name not in out:
            out.append(name)
    return out


def partial_models(solver: dict) -> list[str]:
    """The models of a global solver solved by partial steps."""
    steps = [parse_step(st) for st in solver.get("steps", [])]
    return [n for n in step_models(solver) if any(name == n and v is not None for name, v in steps)]


def scheme_key(md_name: str, u: str) -> str:
    """The key of the time scheme of a variable in a transient solver."""
    return f"{md_name}/{u}"


def inertia_variable(mod: dict) -> str | None:
    """The variable of a module which may have a time derivative (None:
    the module has none); its main one, if several (inertias)."""
    spec = spec_of(mod)
    inertia = spec.get("inertia")
    if not inertia:
        return None
    return mod.get(inertia["variable"], spec["variables"][inertia["variable"]]["name"])


def inertias(mod: dict) -> list[tuple[str, dict]]:
    """The variables of a module which may have a time derivative, with
    their inertia: its main one, and the others (more_inertia: k and epsilon
    of the k-epsilon model)."""
    spec = spec_of(mod)
    out = [(inertia_variable(mod), spec["inertia"])] if spec.get("inertia") else []
    for inertia in spec.get("more_inertia", []):
        out.append((mod.get(inertia["variable"], spec["variables"][inertia["variable"]]["name"]), inertia))
    return out


def variable_order(md: dict, u: str) -> int:
    """The order of the time derivative of a variable (0: none)."""
    for mod in md.get("modules", []):
        for v, inertia in inertias(mod):
            if v == u:
                return int(inertia.get("order", 1))
    return 0


def timeable_variables(md: dict) -> list[str]:
    """The variables of a model which may have a time derivative (those of
    the modules with one), whatever their scheme."""
    out = []
    for mod in md.get("modules", []):
        for u, _ in inertias(mod):
            if u not in out:
                out.append(u)
    return out


def scheme_of(model: dict, md: dict, u: str) -> dict | None:
    """The time scheme of a variable (None: not in time, its model not in a
    transient solver or the variable stationary)."""
    if not is_transient(model, md) or u not in timeable_variables(md):
        return None
    sc = main_solver(model).get("schemes", {}).get(scheme_key(md["name"], u)) \
        or default_scheme(variable_order(md, u))
    return None if sc.get("type") == "stationary" else scheme_with_defaults(sc)


def scheme_anywhere(model: dict, md: dict, u: str) -> dict | None:
    """The time scheme of a variable in the first global solver that solves
    it in time (None: stationary for all of them)."""
    for s in model.get("solvers", []):
        if isinstance(s, dict) and isinstance(s.get("name"), str):
            sc = scheme_of(solver_first(model, s["name"]), md, u)
            if sc is not None:
                return sc
    return None


def time_variables(model: dict, md: dict) -> list[str]:
    """The variables of a model in time (with a time derivative)."""
    return [u for u in timeable_variables(md) if scheme_of(model, md, u) is not None]


def in_time(model: dict, md: dict, mod: dict) -> bool:
    """Whether a module is solved in time (its variable has a time scheme
    in the transient solver of its model), or stationary (quasi-static)."""
    u = inertia_variable(mod)
    return u is not None and scheme_of(model, md, u) is not None


def scheme_coefficients(sc: dict, first: bool = False) -> tuple[float, float, float, float]:
    """(c0, c1, c2, c3) of Dot_u = (c0 u + c1 u_n + c2 u_{n-1})/dt + c3 Dot_u_n
    for a time scheme, at the first time step or after."""
    if sc.get("type") == "bdf2":
        if not first:
            return (1.5, -2.0, 0.5, 0.0)
        return (2.0, -2.0, 0.0, -1.0) if sc.get("start") == "crank_nicolson" else (1.0, -1.0, 0.0, 0.0)
    th = float(sc.get("theta", 1.0))
    return (1.0 / th, -1.0 / th, 0.0, -(1.0 - th) / th)


def second_order_parameters(sc: dict) -> tuple[float, float, float, float]:
    """(beta, gamma, alpha_m, alpha_f) of a second order scheme: Newmark
    (alpha_m = alpha_f = 0), HHT-alpha (alpha_m = 0, alpha_f = -alpha, beta =
    (1 - alpha)^2/4, gamma = 1/2 - alpha), generalized-alpha from rho_inf
    (Chung and Hulbert: alpha_m = (2 rho_inf - 1)/(rho_inf + 1), alpha_f =
    rho_inf/(rho_inf + 1), gamma = 1/2 - alpha_m + alpha_f, beta = (1 -
    alpha_m + alpha_f)^2/4)."""
    sc = scheme_with_defaults(sc)
    if sc["type"] == "hht":
        a = float(sc["alpha"])
        return (1 - a) ** 2 / 4, 0.5 - a, 0.0, -a
    if sc["type"] == "generalized_alpha":
        r = float(sc["rho_inf"])
        am, af = (2 * r - 1) / (r + 1), r / (r + 1)
        return (1 - am + af) ** 2 / 4, 0.5 - am + af, am, af
    if is_explicit(sc):
        am, b, g = explicit_parameters(sc)
        return b, g, am, 0.0
    return float(sc["beta"]), float(sc["gamma"]), 0.0, 0.0


def second_order_coefficients(sc: dict) -> dict[str, list[float]]:
    """The coefficients of a second order scheme (the equation written at
    t_{n+1}; u_n, v_n, a_n: the previous displacement, velocity and
    acceleration, m_n the memory of the previous step):
    - "acc": a_{n+1} = A0 (u - u_n)/dt^2 + A1 v_n/dt + A2 a_n (Newmark);
    - "vel": v_{n+1} = V0 (u - u_n)/dt + V1 v_n + V2 dt a_n;
    - "inertia": the acceleration of the inertia term, I0 (u - u_n)/dt^2 +
      I1 v_n/dt + I2 a_n + I3 m_n, that is ((1 - alpha_m) a_{n+1} + alpha_m
      a_n - alpha_f m_n)/(1 - alpha_f), and m_{n+1} is it: the
      generalized-alpha scheme M a_{n+1-alpha_m} + G_{n+1-alpha_f} = 0 (G:
      all the other terms) written M Atilde_{n+1} + G_{n+1} = 0, G_n =
      -M m_n."""
    b, g, am, af = second_order_parameters(sc)
    if b == 0.0:
        raise ValueError("an explicit scheme (beta = 0): no coefficients (its own time step)")
    A = [1 / b, -1 / b, 1 - 1 / (2 * b)]
    V = [g * A[0], 1 + g * A[1], (1 - g) + g * A[2]]
    k = (1 - am) / (1 - af)
    inertia = [k * A[0], k * A[1], k * A[2] + am / (1 - af), -af / (1 - af)]
    return {"acc": A, "vel": V, "inertia": inertia}


def is_explicit(sc: dict | None) -> bool:
    """Whether a scheme is explicit: Newmark with beta = 0 (u_n+1 known
    before the step, from u_n, v_n, a_n; the unknown of the step: the
    acceleration, M a_n+1 = -G(u_n+1, ...)), or the explicit
    generalized-alpha."""
    return bool(sc) and sc.get("type") in ("explicit_newmark", "explicit_generalized_alpha", "rk2", "rk4")


def is_runge_kutta(sc: dict | None) -> bool:
    """Whether a scheme is an explicit Runge-Kutta scheme (RK2, RK4): at
    second order, on the first order system of the variable and its
    velocity; its stages evaluate M a = -G (M u' = -G at first order)."""
    return bool(sc) and sc.get("type") in RK_TABLEAUX


def rk_limit(sc: dict, order: int) -> float:
    """The stability limit of an explicit Runge-Kutta scheme: dt lambda_max
    (first order: lambda the eigenvalues of M^-1 K, the real negative axis
    of its stability region, |R(-x)| <= 1) or dt omega_max (second order:
    the imaginary axis, |R(i x)| <= 1; RK4: 2 sqrt(2)), R(z) = 1 + z + ...
    + z^s/s! (s = 2, 4), by bisection."""
    import math
    s = len(RK_TABLEAUX[sc["type"]][1])

    def radius(x):
        z = complex(0.0, x) if order == 2 else complex(-x, 0.0)
        return abs(sum(z ** k / math.factorial(k) for k in range(s + 1)))
    lo, hi = 0.01, 10.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if radius(mid) <= 1 + 1e-12 else (lo, mid)
    return lo


def explicit_parameters(sc: dict) -> tuple[float, float, float]:
    """(alpha_m, beta, gamma) of an explicit scheme: the explicit Newmark
    (alpha_m = beta = 0); the explicit generalized-alpha of Hulbert and Chung
    (1996) from rho_b, the spectral radius at the bifurcation of the
    eigenvalues of its amplification matrix (1: no numerical damping; down
    to 0.3247, more damping of the high frequencies): alpha_m =
    (2 rho_b - 1)/(1 + rho_b), beta = (5 - 3 rho_b)/((1 + rho_b)^2 (2 -
    rho_b)), gamma = 3/2 - alpha_m; its step M ((1 - alpha_m) a_n+1 +
    alpha_m a_n) = -G(u_n, v_n, t_n), u_n+1 = u_n + dt v_n + dt^2 ((1/2 -
    beta) a_n + beta a_n+1), v_n+1 = v_n + dt ((1 - gamma) a_n + gamma
    a_n+1)."""
    sc = scheme_with_defaults(sc)
    if sc["type"] == "explicit_generalized_alpha":
        r = float(sc["rho_b"])
        am = (2 * r - 1) / (1 + r)
        return am, (5 - 3 * r) / ((1 + r) ** 2 * (2 - r)), 1.5 - am
    if is_runge_kutta(sc):
        return 0.0, 0.0, 0.0                       # (not a Newmark scheme)
    return 0.0, 0.0, float(sc["gamma"])


def explicit_radius(sc: dict, om: float) -> float:
    """The spectral radius of the amplification matrix of an explicit
    scheme, for a free oscillation of pulsation omega, om = dt omega."""
    import numpy as np
    am, b, g = explicit_parameters(sc)
    a = np.zeros((3, 3))
    for j, (d, v, acc) in enumerate(np.eye(3)):
        if sc.get("type") == "explicit_newmark":       # (a_n+1 from u_n+1)
            d1 = d + v + 0.5 * acc
            a1 = -om * om * d1
        else:
            a1 = (-om * om * d - am * acc) / (1 - am)
            d1 = d + v + (0.5 - b) * acc + b * a1
        a[:, j] = (d1, v + (1 - g) * acc + g * a1, a1)
    return float(max(abs(np.linalg.eigvals(a))))


def explicit_limit(sc: dict) -> float:
    """The stability limit of an explicit scheme, Omega = dt omega_max: the
    largest one where the spectral radius of its amplification matrix is
    at most 1 (by bisection); 1/sqrt(gamma/2) for Newmark beta = 0."""
    if sc.get("type") == "explicit_newmark":
        return 1.0 / (explicit_parameters(sc)[2] / 2) ** 0.5
    lo, hi = 0.1, 4.0
    for _ in range(60):                                 # (the radius grows past the limit)
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if explicit_radius(sc, mid) <= 1 + 1e-9 else (lo, mid)
    return lo


def scheme_needs_rate(sc: dict) -> bool:
    """Whether a scheme needs the initial time derivative (c3 != 0 at the
    first step)."""
    return scheme_coefficients(sc, first=True)[3] != 0.0


def scheme_label(sc: dict | None) -> str:
    """A short name of a time scheme."""
    if sc is None or sc.get("type") == "stationary":
        return "stationary"
    if is_runge_kutta(sc):
        return {"rk2": "RK2 (Heun)", "rk4": "RK4"}[sc["type"]] + \
            (", lumped mass" if sc.get("mass") == "lumped" else "")
    if sc.get("type") == "bdf2":
        return "BDF2" + (" (first step: Crank-Nicolson)" if sc.get("start") == "crank_nicolson" else "")
    if SCHEME_ORDER.get(sc.get("type")) == 2:
        sc = scheme_with_defaults(sc)
        if sc["type"] == "hht":
            return f"HHT-α α = {float(sc['alpha']):g}"
        if sc["type"] == "generalized_alpha":
            return f"generalized-α ρ∞ = {float(sc['rho_inf']):g}"
        if sc["type"] == "explicit_newmark":
            return "explicit Newmark" + (" (central difference)" if float(sc["gamma"]) == 0.5
                                         else f" γ = {float(sc['gamma']):g}") + \
                (", lumped mass" if sc.get("mass") == "lumped" else "")
        if sc["type"] == "explicit_generalized_alpha":
            return f"explicit generalized-α ρb = {float(sc['rho_b']):g}" + \
                (", lumped mass" if sc.get("mass") == "lumped" else "")
        if (float(sc["beta"]), float(sc["gamma"])) == (0.25, 0.5):
            return "Newmark (average acceleration)"

        return f"Newmark β = {float(sc['beta']):g}, γ = {float(sc['gamma']):g}"
    th = float(sc.get("theta", 1.0))
    return {1.0: "implicit Euler", 0.5: "Crank-Nicolson"}.get(th, f"θ-method θ = {th:g}")


# where a global solver starts from: the initial values of the variables, or
# the state left by the solver before it (its values; the velocities of
# those in time)
SOLVER_STARTS = {"initial": "the initial values", "previous": "the state left by the previous solver"}


def main_solver(model: dict) -> dict:
    """The solver run by Compute: the first global one, or a sequence of all
    the models in the order of their imports."""
    if model.get("solvers"):
        return model["solvers"][0]
    return {"name": "default", "type": "sequence", "steps": solve_order(model)}


def volume_of(model: dict, geom: dict) -> dict | None:
    """The 3D geometry whose boundary a "boundary" geometry is (None if
    not found, or not a volume: validation reports it)."""
    src = geom.get("source", {})
    if src.get("type") != "boundary":
        return None
    vol = find_geometry(model, src.get("geometry"))
    if vol is None or vol is geom or vol.get("source", {}).get("type") in ("boundary", "curve", "surface",
                                                                             "swept_surface"):
        return None
    try:
        return vol if geometry_dim(model, vol) == 3 else None
    except (OSError, ValueError):
        return None


def geometry_extent(model: dict, geom: dict) -> float | None:
    """The largest side of the bounding box of a geometry (its parameters
    resolved; that of the volume of a boundary), None when not known (a CAD
    or mesh file, a curve)."""
    import numpy as np
    from . import geometry2d as G, geometry3d as G3, manifold
    geom = meshed_geometry(model, geom)
    try:
        sub = {"parameters": model.get("parameters", []), "geometries": [geom]}
        src = P.resolved(sub)["geometries"][0]["source"]
        t = src.get("type")
        if t == "box":
            return float(max(src["size"]))
        if t == "csg" and src.get("dim") == 3:
            lo, hi = G3.bounds(G3.shape_of(src))
        elif t == "surface" and "parametric" in src:
            vals, _ = P.values(model)
            Q, _ = manifold.surface_samples(src, 21)
            X = manifold.param_surface_points(src, vals, Q[0], Q[1])
            lo, hi = X.min(axis=1), X.max(axis=1)
        elif t in ("csg", "surface"):
            lo, hi = G.bounds(G.shape_of(src))
        else:
            return None
        ext = float(np.max(np.asarray(hi, float) - np.asarray(lo, float)))
        return ext if np.isfinite(ext) and ext > 0 else None
    except Exception:          # noqa: BLE001 (an incomplete geometry: no extent)
        return None


def default_element_size(model: dict, geom: dict) -> float:
    """A first element size for a geometry: about a twentieth of its extent
    (a tenth in 3D, a volume), a round number (0.1 when its extent is not
    known)."""
    import math
    ext = geometry_extent(model, geom)
    if not ext:
        return 0.1
    solid = geometry_dim(model, geom) == 3 and topological_dim(model, meshed_geometry(model, geom)) == 3
    h = ext / (10 if solid else 20)
    e = 10 ** math.floor(math.log10(h))
    return float(f"{max(m for m in (1, 2, 5) if m * e <= h * (1 + 1e-9)) * e:.3g}")


def meshed_geometry(model: dict, geom: dict) -> dict:
    """The geometry that the mesher meshes for a geometry: the volume of a
    boundary (its faces then extracted), the geometry itself otherwise."""
    if geom.get("source", {}).get("type") == "boundary":
        return volume_of(model, geom) or geom
    return geom


def geometry_dim(model: dict, geom: dict) -> int | None:
    """Dimension of the space of a geometry (3 for a surface in 3D)."""
    src = geom.get("source", {})
    if src.get("type") == "boundary":
        return 3
    if src.get("type") in ("curve", "surface", "swept_surface"):
        from . import manifold
        return manifold.space_dim(src)
    if src.get("type") == "box":
        return len(src.get("size", []))
    if src.get("type") in ("csg", "cad"):
        return src.get("dim", 3 if src.get("type") == "cad" else None)
    if src.get("type") == "mesh_file" and "file" in src:
        dims = [d for d, _ in read_gmsh_physical_names(resolve_file(model, src["file"])).values()]
        return max(dims) if dims else None
    return None


def topological_dim(model: dict, geom: dict) -> int | None:
    """Dimension of the elements of a geometry (1 for a curve, 2 for a surface)."""
    src = geom.get("source", {})
    from . import manifold
    return manifold.TOPOLOGICAL_DIM.get(src.get("type"), geometry_dim(model, geom))


def selection_dim(model: dict, geom: dict) -> int | None:
    """Dimension of the points of the selection criteria: that of the space,
    but 2 for a surface (its selections are defined on its flat domain)."""
    if geom.get("source", {}).get("type") == "surface":
        return 2
    return geometry_dim(model, geom)


def selection_table(model: dict, geom: dict) -> dict[str, dict]:
    """All selections of a geometry: {name: {"kind": ..., "builtin": bool, ...}}.

    The order matters: it fixes the numbering of the GetFEM regions.
    """
    table: dict[str, dict] = {
        ALL: {"kind": DOMAIN, "builtin": True},
        BOUNDARY: {"kind": BOUNDARY, "builtin": True},
    }
    src = geom.get("source", {})
    if src.get("type") == "box":
        dim = len(src.get("size", []))
        origin, size = _numbers(model, src.get("origin", [])), _numbers(model, src.get("size", []))
        for i, name in enumerate(box_boundary_names(dim)):
            axis, sign = divmod(i, 2)
            normal = [0.0] * dim
            normal[axis] = 1.0
            point = list(origin)
            if sign and axis < len(point) and axis < len(size):
                point[axis] = origin[axis] + size[axis]
            table[name] = {"kind": BOUNDARY, "builtin": True,
                           "criteria": {"type": "plane", "point": point, "normal": normal}}
    elif src.get("type") == "curve":
        from . import manifold
        try:
            sub = {"parameters": model.get("parameters", []), "geometries": [geom]}
            rsrc = P.resolved(sub)["geometries"][0]["source"]
            vals, _ = P.values(sub)
            ends = manifold.chain_ends(rsrc, vals)
            pts = manifold.chain_polyline(rsrc, values=vals) if ends else np.zeros((1, 2))
            radius = 1e-6 * (float(np.ptp(pts, axis=0).max()) or 1.0)
        except (KeyError, TypeError, ValueError, IndexError, SyntaxError, ZeroDivisionError, P.ParameterError,
                np.linalg.LinAlgError):
            ends = []
        for name, point in zip(("start", "end"), ends):
            table[name] = {"kind": BOUNDARY, "builtin": True,
                           "criteria": {"type": "in_ball", "center": point, "radius": radius}}
    elif src.get("type") == "boundary" and volume_of(model, geom) is not None:
        # the boundary selections of the volume: parts of the surface (regions set by the extraction)
        for k, name in enumerate(inherited_selections(model, geom)):
            table[name] = {"kind": DOMAIN, "builtin": True, "inherited": True,
                           "criteria": {"type": "physical", "tag": INHERITED_REGION + k}}
    elif src.get("type") == "mesh_file" and "file" in src:
        names = read_gmsh_physical_names(resolve_file(model, src["file"]))
        top = max((d for d, _ in names.values()), default=0)
        for name, (d, tag) in names.items():
            table[name] = {"kind": DOMAIN if d == top else BOUNDARY, "builtin": True,
                           "criteria": {"type": "physical", "tag": tag}}
    for name, sel in geom.get("selections", {}).items():
        table[name] = {"kind": sel.get("kind"), "builtin": False, "criteria": sel.get("criteria", {})}
    return table


def inherited_selections(model: dict, geom: dict) -> list[str]:
    """The boundary selections of the volume of a "boundary" geometry (its
    whole boundary excepted), which are parts of the surface."""
    vol = volume_of(model, geom)
    if vol is None:
        return []
    return [n for n, s in selection_table(model, vol).items() if s["kind"] == BOUNDARY and n != BOUNDARY]


def _numbers(model: dict, values: list) -> list:
    """Numbers of a list that may hold expressions of parameters (0 if invalid:
    validation reports it)."""
    if all(isinstance(v, (int, float)) for v in values):
        return list(values)
    vals, _ = P.values(model)
    out = []
    for v in values:
        try:
            out.append(P.scalar(v, vals))
        except P.ParameterError:
            out.append(0.0)
    return out


# ------------------------------------------------------------------ validation

def _check_value(v, where: str, errors: list[str], kind: str = SCALAR,
                 dim: int | None = None) -> None:
    """Check a scalar value (number or GWFL expression) or a vector value
    (list of scalar values, one per dimension, or GWFL vector expression)."""
    if kind == VECTOR and isinstance(v, list):
        if dim is not None and len(v) != dim:
            errors.append(f"{where}: {dim} components expected, got {len(v)}")
        for i, c in enumerate(v):
            _check_value(c, f"{where}[{i}]", errors)
        return
    if kind == MATRIX and isinstance(v, list):          # by rows
        if not all(isinstance(r, list) for r in v) or (dim is not None and (
                len(v) != dim or any(len(r) != dim for r in v))):
            errors.append(f"{where}: a {dim or 'square'}{'x' + str(dim) if dim else ''} matrix expected "
                          "(a list of rows)")
            return
        for i, r in enumerate(v):
            for j, c in enumerate(r):
                _check_value(c, f"{where}[{i}][{j}]", errors)
        return
    if kind != MATRIX and isinstance(v, list) and v and all(isinstance(r, list) for r in v):
        errors.append(f"{where}: a matrix is not expected here"
                      + (" (an anisotropic property needs the anisotropic option of its module)"
                         if ".properties." in where else ""))
        return
    if isinstance(v, bool) or not isinstance(v, (int, float, str)):
        what = "list of components or GWFL expression" if kind == VECTOR \
            else "number or GWFL expression"
        errors.append(f"{where}: value expected ({what}), got {v!r}")
    elif isinstance(v, str) and not v.strip():
        errors.append(f"{where}: empty expression")
    elif kind == VECTOR and not isinstance(v, str):
        errors.append(f"{where}: vector expected, got the number {v!r}")


def _check_vec(v, n, where, errors, positive=False):
    if not isinstance(v, list) or (n is not None and len(v) != n) \
            or any(isinstance(x, bool) or not isinstance(x, (int, float)) for x in v):
        errors.append(f"{where}: {n or ''} numbers expected".replace("  ", " "))
        return False
    if positive and any(x <= 0 for x in v):
        errors.append(f"{where}: strictly positive values expected")
    return True


def _check_positive(v, where, errors):
    if isinstance(v, bool) or not isinstance(v, (int, float)) or v <= 0:
        errors.append(f"{where}: strictly positive number expected")


def _check_shape(shape, dim, where, errors):
    t = shape.get("type") if isinstance(shape, dict) else None
    if t == "rectangle":
        _check_vec(shape.get("min"), dim, f"{where}.min", errors)
        _check_vec(shape.get("max"), dim, f"{where}.max", errors)
    elif t == "ball":
        _check_vec(shape.get("center"), dim, f"{where}.center", errors)
        _check_positive(shape.get("radius"), f"{where}.radius", errors)
    elif t == "ellipse":
        if dim != 2:
            errors.append(f"{where}: ellipse only exists in 2D (extrude or turn it in 3D)")
        _check_vec(shape.get("center"), 2, f"{where}.center", errors)
        _check_vec(shape.get("radii"), 2, f"{where}.radii", errors, positive=True)
        a = shape.get("angle", 0.0)
        if isinstance(a, bool) or not isinstance(a, (int, float)):
            errors.append(f"{where}.angle: number expected (degrees)")
    elif t == "polygon":
        if dim != 2:
            errors.append(f"{where}: polygon only exists in 2D (extrude or turn it in 3D)")
        if shape.get("open"):
            errors.append(f"{where}.open: an open polygon is a curve (a geometry of type curve), "
                          "not a part of a domain")
        _check_polygon(shape, where, errors)
    elif t == "ellipsoid":
        if dim != 3:
            errors.append(f"{where}: ellipsoid only exists in 3D (an ellipse in 2D)")
        _check_vec(shape.get("center"), 3, f"{where}.center", errors)
        if _check_vec(shape.get("radii"), 3, f"{where}.radii", errors):
            for k, r in enumerate(shape["radii"]):
                _check_positive(r, f"{where}.radii[{k}]", errors)
    elif t == "cylinder":
        if dim != 3:
            errors.append(f"{where}: cylinder only exists in 3D")
        _check_vec(shape.get("origin"), dim, f"{where}.origin", errors)
        _check_vec(shape.get("axis"), dim, f"{where}.axis", errors)
        _check_positive(shape.get("length"), f"{where}.length", errors)
        _check_positive(shape.get("radius"), f"{where}.radius", errors)
    elif t in SHAPES_SWEPT:
        if dim != 3:
            errors.append(f"{where}: {t} only exists in 3D")
        if t == "extrusion" and _check_vec(shape.get("z"), 2, f"{where}.z", errors):
            if shape["z"][0] >= shape["z"][1]:
                errors.append(f"{where}.z: z0 < z1 expected")
        if "origin" in shape:                     # its work plane
            _check_vec(shape.get("origin"), 3, f"{where}.origin", errors)
        if "axes" in shape:
            axes = shape["axes"]
            if not isinstance(axes, list) or len(axes) != 2:
                errors.append(f"{where}.axes: two axes (vectors of 3 numbers) expected")
            elif all(_check_vec(a, 3, f"{where}.axes[{j}]", errors) for j, a in enumerate(axes)):
                a, b = (np.asarray(x, float) for x in axes)
                if np.linalg.norm(np.cross(a, b)) <= 1e-9 * max(np.linalg.norm(a) * np.linalg.norm(b), 1e-300):
                    errors.append(f"{where}.axes: the two axes of the work plane must not be parallel")
        profile = shape.get("profile")
        if not isinstance(profile, dict):
            errors.append(f"{where}.profile: 2D shape expected")
        else:
            _check_shape(profile, 2, f"{where}.profile", errors)
            if t == "revolution" and not any(e.startswith(f"{where}.profile") for e in errors):
                _check_axis_fillets(profile, f"{where}.profile", errors)
    elif t in SHAPES_BOOLEAN:
        parts = shape.get("of", [])
        if not parts:
            errors.append(f"{where}.of: empty {t}: add shapes to it")
        for i, s in enumerate(parts):
            _check_shape(s, dim, f"{where}.of[{i}]", errors)
    elif t in SHAPES_TRANSFORM:
        _check_transform(shape, dim, where, errors)
        parts = shape.get("of", [])
        if not isinstance(parts, list) or len(parts) != 1:
            errors.append(f"{where}.of: one shape expected (the shape {'moved' if t == 'transform' else 'copied'})")
        else:
            _check_shape(parts[0], dim, f"{where}.of[0]", errors)
    else:
        errors.append(f"{where}.type: unknown shape {t!r} "
                      "(rectangle, ball, ellipse, polygon, ellipsoid, cylinder, extrusion, revolution, union, "
                      "intersection, "
                      "difference, transform, array)")


def _check_polygon(shape, where, errors):
    """A polygon: its vertices (a simple polygon; an open one, the polygon of
    a 2D curve: a chain of at least two vertices), constraints, fillets and
    splines (an open polygon: none at its ends, nor on a closing side)."""
    from . import geometry2d as G
    is_open = shape.get("open", False)
    if not isinstance(is_open, bool):
        errors.append(f"{where}.open: true or false expected")
        is_open = False
    pts = shape.get("points")
    least = 2 if is_open else 3
    if not isinstance(pts, list) or len(pts) < least:
        errors.append(f"{where}.points: at least {'two' if is_open else 'three'} vertices expected")
    elif all(_check_vec(v, 2, f"{where}.points[{i}]", errors) for i, v in enumerate(pts)):
        if is_open:
            problem = G.open_chain_problem(pts)
            if problem:
                errors.append(f"{where}.points: {problem}")
        else:
            problem = G.polygon_problem(pts)
            if problem and not (shape.get("splines") and "cross" in problem):   # (the curved sides: below)
                errors.append(f"{where}.points: not a simple polygon ({problem})")
    cons = shape.get("constraints", [])
    if not isinstance(cons, list) or any(not isinstance(c, dict) for c in cons):
        errors.append(f"{where}.constraints: a list of constraints expected")
    if is_open and isinstance(pts, list):
        n = len(pts)
        for f in shape.get("fillets") or []:
            if isinstance(f, dict) and f.get("vertex") in (1, n):
                errors.append(f"{where}.fillets: no fillet at an end (vertex {f['vertex']}) of an open polygon")
        for sp in shape.get("splines") or []:
            if isinstance(sp, dict) and sp.get("side") == n:
                errors.append(f"{where}.splines: side {n} does not exist (the polygon is open: {n - 1} sides)")
        for k in shape.get("smooth") or []:
            if k in (1, n):
                errors.append(f"{where}.smooth: no smooth vertex at an end (vertex {k}) of an open polygon")
        if any(e.startswith(f"{where}.") for e in errors):
            return
    _check_fillets(shape, where, errors)
    _check_splines(shape, where, errors)


def _check_axis_fillets(profile, where, errors):
    """No fillet at a vertex of a profile of revolution on the axis: its arc
    would be tangent to the axis, a point of the solid where its surface
    comes to the axis tangentially (a cusp, which the meshers do not
    handle)."""
    from . import geometry2d as G
    try:
        prims = list(G.primitives(profile))
    except (TypeError, ValueError, KeyError, IndexError):
        return
    for path, prim in prims:
        pts = prim.get("points") or [] if prim.get("type") == "polygon" else []
        if not pts:
            continue
        scale = max(abs(float(x)) for q in pts for x in q) or 1.0
        for f in prim.get("fillets", []):
            k = f.get("vertex")
            if isinstance(k, int) and 1 <= k <= len(pts) and abs(float(pts[k - 1][0])) <= 1e-9 * scale:
                at = where + "".join(f".of[{i}]" for i in path)
                errors.append(f"{at}.fillets: vertex {k} is on the axis of the revolution: its fillet would "
                              "be tangent to the axis (a cusp of the solid on the axis); remove it")


def _check_splines(shape, where, errors):
    """The curved sides of a polygon: "splines": [{"side": k, "points":
    [[x, y], ...]}, ...] and the smooth vertices, "smooth": [k, ...]."""
    sp, sm = shape.get("splines", []), shape.get("smooth", [])
    if not sp and not sm:
        return
    n = len(shape.get("points") or [])
    before = len(errors)
    if not isinstance(sp, list):
        errors.append(f"{where}.splines: a list of splines expected")
        sp = []
    seen = set()
    for j, s in enumerate(sp):
        w = f"{where}.splines[{j}]"
        if not isinstance(s, dict):
            errors.append(f"{w}: {{\"side\": k, \"points\": [[x, y], ...]}} expected")
            continue
        k, pts = s.get("side"), s.get("points", [])
        if isinstance(k, bool) or not isinstance(k, int) or not 1 <= k <= max(n, 1):
            errors.append(f"{w}.side: a side number from 1 to {n} expected")
        elif k in seen:
            errors.append(f"{w}.side: side {k} is already a spline")
        seen.add(k)
        if not isinstance(pts, list):
            errors.append(f"{w}.points: a list of points expected")
        else:
            for i, v in enumerate(pts):
                _check_vec(v, 2, f"{w}.points[{i}]", errors)
    if not isinstance(sm, list) or any(isinstance(k, bool) or not isinstance(k, int) or not 1 <= k <= max(n, 1)
                                       for k in sm):
        errors.append(f"{where}.smooth: a list of vertex numbers from 1 to {n} expected")
    if n >= (2 if shape.get("open") else 3) and len(errors) == before \
            and not any(e.startswith(f"{where}.points") for e in errors):
        from . import geometry2d as G
        try:
            problem = G.spline_problem(shape)
        except (TypeError, ValueError, np.linalg.LinAlgError):
            problem = "the splines cannot be made"
        if problem:
            errors.append(f"{where}.splines: {problem}")


def _check_fillets(shape, where, errors):
    """The fillets of a polygon: [{"vertex": k, "radius": r}, ...]."""
    fl = shape.get("fillets", [])
    if not fl:
        return
    if not isinstance(fl, list):
        errors.append(f"{where}.fillets: a list of fillets expected")
        return
    n = len(shape.get("points") or [])
    seen = set()
    for j, f in enumerate(fl):
        w = f"{where}.fillets[{j}]"
        if not isinstance(f, dict):
            errors.append(f"{w}: {{\"vertex\": k, \"radius\": r}} expected")
            continue
        k, r = f.get("vertex"), f.get("radius")
        if isinstance(k, bool) or not isinstance(k, int) or not 1 <= k <= max(n, 1):
            errors.append(f"{w}.vertex: a vertex number from 1 to {n} expected")
        elif k in seen:
            errors.append(f"{w}.vertex: vertex {k} is already rounded")
        seen.add(k)
        if isinstance(r, bool) or not isinstance(r, (int, float)) or r <= 0:
            errors.append(f"{w}.radius: a positive number expected")
    if n >= (2 if shape.get("open") else 3) and not any(e.startswith(f"{where}.fillets") for e in errors):
        from . import geometry2d as G
        try:
            problem = G.fillet_problem(shape)
        except (TypeError, ValueError):
            problem = None
        if problem:
            errors.append(f"{where}.fillets: {problem}")


def _check_transform(shape, dim, where, errors):
    """The parameters of a transform or an array (transforms.py)."""
    def number(k, required=False):
        v = shape.get(k)
        if v is None and not required:
            return
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            errors.append(f"{where}.{k}: number expected" + (" (degrees)" if k == "angle" else ""))
    for k in ("center",) + (("translate",) if shape["type"] == "transform" else ()):
        if k in shape:
            _check_vec(shape[k], dim, f"{where}.{k}", errors)
    if "axis" in shape:
        if dim != 3:
            errors.append(f"{where}.axis: only in 3D (in 2D, the rotations are about the center)")
        elif _check_vec(shape["axis"], 3, f"{where}.axis", errors) and not any(shape["axis"]):
            errors.append(f"{where}.axis: a nonzero vector expected")
    if shape["type"] == "transform":
        number("angle")
        return
    n = shape.get("count")
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        errors.append(f"{where}.count: a positive integer expected (the number of copies)")
    kind = shape.get("kind", "linear")
    if kind == "linear":
        _check_vec(shape.get("step"), dim, f"{where}.step", errors)
    elif kind == "circular":
        number("angle", required=True)
    else:
        errors.append(f"{where}.kind: 'linear' or 'circular' expected")


def _validate_geometry(model, geom, where, errors):
    src = geom.get("source", {})
    t = src.get("type")
    if t == "box":
        dim = len(src.get("size", []))
        if dim not in (1, 2, 3):
            errors.append(f"{where}.source.size: 1, 2 or 3 values expected")
        else:
            _check_vec(src.get("size"), dim, f"{where}.source.size", errors, positive=True)
            _check_vec(src.get("origin"), dim, f"{where}.source.origin", errors)
    elif t == "csg":
        dim = src.get("dim")
        if dim not in (2, 3):
            errors.append(f"{where}.source.dim: 2 or 3 expected")
        else:
            _check_shape(src.get("shape"), dim, f"{where}.source.shape", errors)
    elif t == "curve" and "parametric" in src:   # a parametric curve
        from . import manifold
        dim, par = src.get("dim"), src.get("parametric")
        if dim not in (2, 3):
            errors.append(f"{where}.source.dim: 2 or 3 expected")
        elif not isinstance(par, dict):
            errors.append(f"{where}.source.parametric: {{\"x\": ..., \"y\": ..., \"z\": ...}} expected")
        else:
            vals, _ = P.values(model)
            for k in manifold.AXES[:dim]:
                e = par.get(k, 0.0)
                if isinstance(e, bool) or not isinstance(e, (int, float, str)):
                    errors.append(f"{where}.source.parametric.{k}: a number or an expression of t expected")
                    continue
                try:
                    manifold.param_code(e, vals)
                except (ValueError, SyntaxError) as exc:
                    errors.append(f"{where}.source.parametric.{k}: {exc}")
            if _check_vec(src.get("t", [0.0, 1.0]), 2, f"{where}.source.t", errors):
                t0, t1 = src.get("t", [0.0, 1.0])
                if not t0 < t1:
                    errors.append(f"{where}.source.t: t0 < t1 expected")
                elif not any(e.startswith(f"{where}.source") for e in errors):
                    try:
                        X = manifold.chain_polyline(src, values=vals)
                        if not np.all(np.isfinite(X)):
                            errors.append(f"{where}.source.parametric: not finite for some t")
                        elif float(np.ptp(X, axis=0).max()) == 0:
                            errors.append(f"{where}.source.parametric: a single point (no length)")
                    except (ValueError, TypeError, ZeroDivisionError, FloatingPointError) as exc:
                        errors.append(f"{where}.source.parametric: {exc}")
    elif t in ("curve", "swept_surface") and "shape" in src:   # drawn as a polygon (in a plane in 3D)
        from . import manifold
        poly = src.get("shape")
        if t == "curve" and src.get("dim") not in (2, 3):
            errors.append(f"{where}.source.dim: 2 or 3 expected")
        elif t == "curve" and src.get("dim") == 3:
            _check_placement(model, src, where, errors)
        if not isinstance(poly, dict) or poly.get("type") != "polygon":
            errors.append(f"{where}.source.shape: a polygon expected (open or closed)")
            return
        _check_polygon(poly, f"{where}.source.shape", errors)
        if not any(e.startswith(f"{where}.source") for e in errors):
            try:
                problem = manifold.chain_problem(src)
            except (TypeError, ValueError, np.linalg.LinAlgError):
                problem = "the curve cannot be made"
            if problem:
                errors.append(f"{where}.source.shape: {problem}")
            elif t == "swept_surface":
                _check_sweep(src, where, errors)
    elif t in ("curve", "swept_surface"):
        from . import manifold
        dim = manifold.chain_dim(src)
        if t == "curve" and dim not in (2, 3):
            errors.append(f"{where}.source.dim: 2 or 3 expected")
        pts = src.get("points")
        if not isinstance(pts, list) or len(pts) < 2:
            errors.append(f"{where}.source.points: at least two points expected")
        elif all(_check_vec(p, dim, f"{where}.source.points[{i}]", errors) for i, p in enumerate(pts)):
            through = src.get("through") or []
            n = len(pts) if src.get("closed") else len(pts) - 1
            ok = isinstance(through, list) and len(through) <= n
            if not ok:
                errors.append(f"{where}.source.through: at most one point per piece ({n})")
            else:
                ok = all(tp is None or _check_vec(tp, dim, f"{where}.source.through[{i}]", errors)
                         for i, tp in enumerate(through))
            problem = manifold.chain_problem(src) if ok else None
            if problem:
                errors.append(f"{where}.source: {problem}")
            if ok and not problem and t == "swept_surface":
                _check_sweep(src, where, errors)
        if not isinstance(src.get("closed", False), bool):
            errors.append(f"{where}.source.closed: true or false expected")
    elif t == "surface":
        _check_shape(src.get("shape"), 2, f"{where}.source.shape", errors)
        if "parametric" in src:
            _check_param_surface(model, geom, where, errors)
        else:
            _check_placement(model, src, where, errors)
    elif t == "boundary":
        name = src.get("geometry")
        vol = find_geometry(model, name)
        if not isinstance(name, str) or vol is None or vol is geom:
            errors.append(f"{where}.source.geometry: another geometry of the model expected, got {name!r}")
        elif volume_of(model, geom) is None:
            errors.append(f"{where}.source.geometry: {name!r} is not a 3D solid (a box, a constructive "
                          "geometry, a CAD or mesh file in 3D)")
        elif src.get("selection") is not None:
            vt = selection_table(model, vol)
            sel = src["selection"]
            if not isinstance(sel, str) or sel not in vt or vt[sel]["kind"] != BOUNDARY:
                errors.append(f"{where}.source.selection: a boundary selection of {name!r} expected, "
                              f"got {sel!r}")
    elif t in ("cad", "mesh_file"):
        if "file" not in src:
            errors.append(f"{where}.source.file: missing file path")
        elif not resolve_file(model, src["file"]).exists():
            errors.append(f"{where}.source.file: file not found ({resolve_file(model, src['file'])})")
        elif t == "mesh_file":
            by_tag: dict[int, list[str]] = {}
            for name, (_, tag) in read_gmsh_physical_names(resolve_file(model, src["file"])).items():
                by_tag.setdefault(tag, []).append(name)
            for tag, group in by_tag.items():
                if len(group) > 1:
                    errors.append(f"{where}.source.file: physical groups {', '.join(group)} "
                                  f"share the number {tag}; GetFEM needs distinct numbers")
        if t == "cad" and Path(src.get("file", "")).suffix.lower() not in (".step", ".stp", ".iges", ".igs", ".brep"):
            errors.append(f"{where}.source.file: accepted CAD formats are STEP, IGES, BREP")
    else:
        errors.append(f"{where}.source.type: {', '.join(GEOMETRY_SOURCES)} expected, got {t!r}")
        return

    table = selection_table(model, geom)
    dim = selection_dim(model, geom)
    for name, sel in geom.get("selections", {}).items():
        w = f"{where}.selections.{name}"
        if not _IDENT.match(name):
            errors.append(f"{w}: invalid name (letters, digits, _)")
        if name in table and table[name]["builtin"]:
            errors.append(f"{w}: {name!r} is already a predefined selection")
        kind = sel.get("kind")
        if kind not in (DOMAIN, BOUNDARY):
            errors.append(f"{w}.kind: 'domain' or 'boundary' expected")
            continue
        crit = sel.get("criteria", {})
        ct = crit.get("type")
        if ct not in CRITERIA:
            errors.append(f"{w}.criteria.type: {', '.join(CRITERIA)} expected, got {ct!r}")
            continue
        if kind not in CRITERIA[ct]:
            errors.append(f"{w}: criterion {ct!r} only applies to {', '.join(CRITERIA[ct])}")
        if ct == "normal":
            _check_vec(crit.get("direction"), dim, f"{w}.criteria.direction", errors)
        elif ct == "plane":
            _check_vec(crit.get("point"), dim, f"{w}.criteria.point", errors)
            _check_vec(crit.get("normal"), dim, f"{w}.criteria.normal", errors)
        elif ct == "in_box":
            _check_vec(crit.get("min"), dim, f"{w}.criteria.min", errors)
            _check_vec(crit.get("max"), dim, f"{w}.criteria.max", errors)
        elif ct == "in_ball":
            _check_vec(crit.get("center"), dim, f"{w}.criteria.center", errors)
            _check_positive(crit.get("radius"), f"{w}.criteria.radius", errors)
        elif ct == "physical":
            if t != "mesh_file":
                errors.append(f"{w}: criterion 'physical' requires a mesh_file geometry")
            if not isinstance(crit.get("tag"), int):
                errors.append(f"{w}.criteria.tag: integer expected")
        elif ct == "edges":
            _check_edges(src, crit, w, errors)
        elif ct == "faces":
            _check_faces(src, crit, w, errors)
        elif ct == "regions":
            _check_regions(src, crit, w, errors)
        elif ct == "union":
            for other in crit.get("of", []):
                if other not in table or other == name:
                    errors.append(f"{w}.criteria.of: unknown selection {other!r}")
                elif table[other]["kind"] != kind:
                    errors.append(f"{w}.criteria.of: {other!r} is not of kind {kind!r}")
                elif table[other].get("criteria", {}).get("type") == "union":
                    errors.append(f"{w}.criteria.of: union of unions not supported ({other!r})")
            if not crit.get("of"):
                errors.append(f"{w}.criteria.of: list of selections expected")


def _check_sweep(src, where, errors):
    """The sweep of a swept surface: along z (z0 < z1), or about the z axis
    (an angle up to a whole turn; the curve off the axis)."""
    from . import manifold
    if src.get("sweep") not in ("extrusion", "revolution"):
        errors.append(f"{where}.source.sweep: 'extrusion' or 'revolution' expected")
    elif src["sweep"] == "extrusion":
        if _check_vec(src.get("z", [0.0, 1.0]), 2, f"{where}.source.z", errors) \
                and src.get("z", [0.0, 1.0])[0] >= src.get("z", [0.0, 1.0])[1]:
            errors.append(f"{where}.source.z: z0 < z1 expected")
    else:
        ang = src.get("angle", [0.0, 360.0])
        if _check_vec(ang, 2, f"{where}.source.angle", errors) and \
                not 0 < abs(ang[1] - ang[0]) <= 360:
            errors.append(f"{where}.source.angle: an angle between 0 and 360 degrees expected")
        if np.min(manifold.chain_polyline(src)[:, 0]) <= 0:
            errors.append(f"{where}.source.{'shape' if 'shape' in src else 'points'}: the curve of a "
                          "revolution must not touch the axis (r > 0)")


def _check_placement(model, src, where, errors):
    """The plane of a surface or of a curve drawn as a polygon in 3D: origin,
    axes and height (along the normal)."""
    _check_vec(src.get("origin", [0.0, 0.0, 0.0]), 3, f"{where}.source.origin", errors)
    axes = src.get("axes", [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    if not (isinstance(axes, list) and len(axes) == 2
            and all(_check_vec(a, 3, f"{where}.source.axes", errors) for a in axes)):
        errors.append(f"{where}.source.axes: two 3D vectors expected")
    elif np.linalg.norm(np.cross(np.asarray(axes[0], float), np.asarray(axes[1], float))) <= \
            1e-12 * np.linalg.norm(axes[0]) * np.linalg.norm(axes[1]):
        errors.append(f"{where}.source.axes: two independent vectors expected")
    hgt = src.get("height", 0.0)
    if isinstance(hgt, bool) or not isinstance(hgt, (int, float, str)):
        errors.append(f"{where}.source.height: number or expression of x, y expected")
    elif isinstance(hgt, str):
        from . import manifold
        try:
            vals, _ = P.values(model)
            manifold.height_code(hgt, vals)
            P.scalar(hgt, dict(vals, x=0.1, y=0.2))
        except (ValueError, SyntaxError) as exc:
            errors.append(f"{where}.source.height: {exc}")


def _check_param_surface(model, geom, where, errors):
    """A parametric surface: x, y and z expressions of u, v and the
    parameters; finite on its flat domain, its tangents independent."""
    from . import manifold
    par = geom["source"]["parametric"]
    if not isinstance(par, dict):
        errors.append(f"{where}.source.parametric: {{'x', 'y', 'z'}} expected")
        return
    vals, _ = P.values(model)
    n = len(errors)
    for k in manifold.AXES:
        e = par.get(k, 0.0)
        if isinstance(e, bool) or not isinstance(e, (int, float, str)):
            errors.append(f"{where}.source.parametric.{k}: number or expression of u, v expected")
            continue
        try:
            manifold.surface_code(e, vals)
        except (ValueError, SyntaxError) as exc:
            errors.append(f"{where}.source.parametric.{k}: {exc}")
    if len(errors) > n or any(e.startswith(f"{where}.source") for e in errors):
        return
    try:
        sub = {"parameters": model.get("parameters", []), "geometries": [geom]}
        problem = manifold.param_surface_problem(P.resolved(sub)["geometries"][0]["source"], vals)
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError, P.ParameterError) as exc:
        problem = f"cannot be evaluated ({exc})"
    if problem:
        errors.append(f"{where}.source.parametric: {problem}")


def _check_edges(src, crit, where, errors):
    from . import geometry2d as G
    shape = G.shape_of(src)
    if shape is None or G.is_curve(shape):
        errors.append(f"{where}: criterion 'edges' requires a 2D box or csg geometry")
        return
    edges = crit.get("edges")
    if not isinstance(edges, list) or not edges:
        errors.append(f"{where}.criteria.edges: no edge: click edges of the geometry in the view")
        return
    try:
        all_pieces = G.pieces(shape)
    except (KeyError, TypeError, ValueError):
        return                       # invalid shape: reported elsewhere
    for j, ref in enumerate(edges):
        w = f"{where}.criteria.edges[{j}]"
        prim = G.primitive_at(shape, ref.get("shape", []) if isinstance(ref, dict) else None)
        if not isinstance(ref, dict) or prim is None or prim.get("type") in G.BOOLEANS:
            errors.append(f"{w}: no such primitive shape {ref.get('shape') if isinstance(ref, dict) else ref!r}")
        elif ref.get("side") not in G.side_names(prim):
            errors.append(f"{w}: a {prim['type']} has no side {ref.get('side')!r}")
        elif not G.pieces_of(shape, ref, all_pieces):
            errors.append(f"{w}: the {G.side_label(shape, ref)} is not on the boundary")


def _check_faces(src, crit, where, errors):
    from . import geometry3d as G3
    shape = G3.shape_of(src)
    if shape is None:
        errors.append(f"{where}: criterion 'faces' requires a 3D box or csg geometry")
        return
    faces = crit.get("faces")
    if not isinstance(faces, list) or not faces:
        errors.append(f"{where}.criteria.faces: no face: click faces of the geometry in the view")
        return
    for j, ref in enumerate(faces):
        w = f"{where}.criteria.faces[{j}]"
        try:
            ok = isinstance(ref, dict) and G3.face_exists(shape, ref)
        except (KeyError, TypeError, ValueError):
            return                       # invalid shape: reported elsewhere
        if not ok:
            errors.append(f"{w}: no such face {ref!r}")


def _check_regions(src, crit, where, errors):
    from . import geometry2d as G
    shape = G.shape_of(src)
    if shape is None or G.is_curve(shape):
        errors.append(f"{where}: criterion 'regions' requires a 2D box or csg geometry")
        return
    regions = crit.get("regions")
    if not isinstance(regions, list) or not regions:
        errors.append(f"{where}.criteria.regions: no region: click in the geometry in the view")
        return
    for j, reg in enumerate(regions):
        w = f"{where}.criteria.regions[{j}]"
        if not isinstance(reg, list) or not reg:
            errors.append(f"{w}: list of primitive paths expected")
            continue
        for path in reg:
            prim = G.primitive_at(shape, path) if isinstance(path, list) else None
            if prim is None or prim.get("type") in G.BOOLEANS:
                errors.append(f"{w}: no such primitive shape {path!r}")


def _validate_mesh(model, mesh, where, errors):
    geom = geometry_of(model, mesh)
    if geom is None:
        errors.append(f"{where}.geometry: unknown geometry {mesh.get('geometry')!r}")
        return
    mesher = mesh.get("mesher")
    if mesher not in MESHERS:
        errors.append(f"{where}.mesher: {', '.join(MESHERS)} expected, got {mesher!r}")
        return
    if geom.get("source", {}).get("type") == "boundary":
        # its volume meshed with the parameters of the mesh: checked as a mesh of the volume
        vol = volume_of(model, geom)
        if vol is None:
            errors.append(f"{where}.geometry: the volume of {geom.get('name')!r} is missing")
            return
        if mesh.get("sizes") or mesh.get("refine"):
            errors.append(f"{where}: no local sizes or refinements for the boundary of a geometry (yet)")
        _validate_mesh(model, dict({k: v for k, v in mesh.items() if k not in ("sizes", "growth", "refine")},
                                   geometry=vol.get("name")), where, errors)
        return
    stype = geom.get("source", {}).get("type")
    if stype not in MESHERS[mesher]:
        errors.append(f"{where}.mesher: {mesher!r} cannot mesh a {stype!r} geometry "
                      f"(compatible: {', '.join(MESHERS[mesher])})")
    if mesher == "structured" and stype == "box":
        dim = len(geom["source"].get("size", []))
        div = mesh.get("divisions")
        if not isinstance(div, list) or len(div) != dim or any(
                not isinstance(n, int) or isinstance(n, bool) or n < 1 for n in div):
            errors.append(f"{where}.divisions: {dim} integers >= 1 expected")
        if mesh.get("element", "simplex") not in ("simplex", "quad"):
            errors.append(f"{where}.element: 'simplex' or 'quad' expected")
    elif mesher == "getfem":
        _check_positive(mesh.get("h"), f"{where}.h", errors)
    elif mesher in ("gmsh", "netgen"):
        _check_positive(mesh.get("size"), f"{where}.size", errors)
    if mesher in FREE_MESHERS:                  # an element size of the scale of the geometry
        key = "h" if mesher == "getfem" else "size"
        h = mesh.get(key)
        ext = geometry_extent(model, geom) if isinstance(h, (int, float)) and h > 0 else None
        if ext and h > ext / 2:
            errors.append(f"{where}.{key}: {h:g} is too large for the geometry (of size {ext:.3g}): "
                          f"about {default_element_size(model, geom):g} expected")
    if mesher in ("getfem", "gmsh") and mesh.get("order", 1) not in (1, 2, 3):
        errors.append(f"{where}.order: 1, 2 or 3 expected")
    if mesher == "netgen" and mesh.get("order", 1) not in (1, 2):
        errors.append(f"{where}.order: 1 or 2 expected (Netgen)")
    _validate_refine(model, geom, mesh, where, errors)
    if mesher not in FREE_MESHERS:
        return
    src = geom.get("source", {})
    dim = src.get("dim") if stype == "csg" else len(src.get("size", [])) if stype == "box" \
        else 2 if stype == "surface" else None
    layers = mesh.get("layers", 0)
    swept = stype == "csg" and dim == 3 and swept_root(src.get("shape")) is not None
    if layers:
        if isinstance(layers, bool) or not isinstance(layers, int) or layers < 1:
            errors.append(f"{where}.layers: integer >= 1 expected (0: no layers)")
        elif not swept:
            errors.append(f"{where}.layers: only for a 3D geometry that is an extrusion or a revolution")
        elif swept_root(src["shape"])["type"] == "revolution":
            if layers < 3:
                errors.append(f"{where}.layers: at least 3 layers around the axis")
            try:
                from . import geometry2d as G
                lo, _ = G.bounds(swept_root(src["shape"])["profile"])
                if lo[0] <= 0:
                    errors.append(f"{where}.layers: the profile of a revolution meshed in layers must not "
                                  "touch the axis (r > 0)")
            except (KeyError, TypeError, ValueError):
                pass
    element = mesh.get("element", "simplex")
    if element not in ("simplex", "quad"):
        errors.append(f"{where}.element: 'simplex' or 'quad' expected")
    elif element == "quad":
        if mesher == "getfem":
            if stype not in ("box", "csg"):
                errors.append(f"{where}.element: quadrangles with the GetFEM mesher for a box or a "
                              "constructive geometry only")
        elif dim != 2 and not layers:
            errors.append(f"{where}.element: quadrangles in 2D; in 3D, hexahedra by layers only "
                          "(an extrusion or a revolution)")
    _validate_sizes(model, geom, mesh, where, errors, layers)
    if mesher == "netgen" and stype == "surface" and "parametric" in src \
            and not any(e.startswith("geometries") for e in errors):
        from . import manifold
        try:
            sub = {"parameters": model.get("parameters", []), "geometries": [geom]}
            seams = manifold.seams(P.resolved(sub)["geometries"][0]["source"], P.values(model)[0])
        except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError, P.ParameterError):
            seams = []
        if seams:
            errors.append(f"{where}.mesher: the seams of a parametric surface (sides that meet) are not "
                          "meshed by Netgen (use GetFEM or Gmsh)")
    if mesher == "netgen" and stype == "csg" and _has_type(src.get("shape", {}), "ellipse"):
        errors.append(f"{where}.mesher: ellipses are not meshed by Netgen yet (use Gmsh)")
    if mesher == "netgen" and stype == "csg" and _has_type(src.get("shape", {}), "ellipsoid"):
        errors.append(f"{where}.mesher: ellipsoids are not meshed by Netgen yet (use Gmsh)")



SIZED_SOURCES = ("box", "csg", "cad")      # geometries whose meshes may have local sizes


def _validate_sizes(model, geom, mesh, where, errors, layers) -> None:
    """The local sizes of a mesh: on selections of its geometry (not "all"),
    each one smaller than the global size; the rate of growth above 1."""
    sizes = mesh.get("sizes")
    if sizes is None and "growth" not in mesh:
        return
    if not isinstance(sizes, list):
        errors.append(f"{where}.sizes: a list of {{'selection', 'size'}} expected")
        return
    if sizes and (geom.get("source", {}).get("type") not in SIZED_SOURCES or layers):
        errors.append(f"{where}.sizes: local sizes only for a mesh of a box, a constructive geometry or "
                      "a CAD file (not in layers)")
        return
    h = mesh.get("h") if mesh.get("mesher") == "getfem" else mesh.get("size")
    table = selection_table(model, geom)
    for j, rule in enumerate(sizes):
        w = f"{where}.sizes[{j}]"
        if not isinstance(rule, dict):
            errors.append(f"{w}: {{'selection', 'size'}} expected")
            continue
        name = rule.get("selection")
        if name == ALL:
            errors.append(f"{w}.selection: a part of the domain expected (the size of 'all' is that of the "
                          "mesh)")
        elif name not in table:
            errors.append(f"{w}.selection: unknown selection {name!r}")
        _check_positive(rule.get("size"), f"{w}.size", errors)
        if isinstance(rule.get("size"), (int, float)) and isinstance(h, (int, float)) and h > 0 \
                and rule["size"] >= h:
            errors.append(f"{w}.size: smaller than the size of the mesh ({h:g}) expected")
    g = mesh.get("growth", 1.3)
    if isinstance(g, bool) or not isinstance(g, (int, float)) or not g > 1:
        errors.append(f"{where}.growth: a rate above 1 expected (1.3: each element 30% larger than its "
                      "neighbor)")


REFINED_SOURCES = ("box", "csg", "cad", "mesh_file")    # geometries whose meshes may be refined
MAX_REFINE = 4


def _validate_refine(model, geom, mesh, where, errors) -> None:
    """The refinements of a mesh: on "all" (by its mesher) or on selections
    of its geometry (by GetFEM: triangles and tetrahedra), 1 to MAX_REFINE
    times; not for a mesh in layers."""
    rules = mesh.get("refine")
    if rules is None:
        return
    if not isinstance(rules, list):
        errors.append(f"{where}.refine: a list of {{'selection', 'times'}} expected")
        return
    if rules and (geom.get("source", {}).get("type") not in REFINED_SOURCES or mesh.get("layers")):
        errors.append(f"{where}.refine: refinements only for a mesh of a box, a constructive geometry, a CAD "
                      "file or a mesh file (not in layers)")
        return
    table = selection_table(model, geom)
    for j, rule in enumerate(rules):
        w = f"{where}.refine[{j}]"
        if not isinstance(rule, dict):
            errors.append(f"{w}: {{'selection', 'times'}} expected")
            continue
        name, times = rule.get("selection", ALL), rule.get("times", 1)
        if name not in table:
            errors.append(f"{w}.selection: unknown selection {name!r}")
        if isinstance(times, bool) or not isinstance(times, int) or not 1 <= times <= MAX_REFINE:
            errors.append(f"{w}.times: an integer from 1 to {MAX_REFINE} expected")
        if name != ALL and mesh.get("element") == "quad" and mesh.get("mesher") != "getfem":
            errors.append(f"{w}.selection: a local refinement splits triangles and tetrahedra only "
                          "(quadrangles: refine 'all')")


def _has_type(shape, t) -> bool:
    if not isinstance(shape, dict):
        return False
    return shape.get("type") == t or any(_has_type(s, t) for s in shape.get("of", [])) \
        or _has_type(shape.get("profile"), t)


def _check_name(name, where, errors, taken: dict[str, str] | None = None, what="name") -> bool:
    """An identifier, not reserved, not in `taken` ({name: what it is})."""
    if not isinstance(name, str) or not _IDENT.match(name):
        errors.append(f"{where}: identifier expected, got {name!r}")
    elif name in COORDINATES:
        errors.append(f"{where}: {name!r} is reserved for the coordinates")
    elif name in P.GWFL_NAMES:
        errors.append(f"{where}: {name!r} is a reserved GWFL name")
    elif taken is not None and name in taken:
        errors.append(f"{where}: {name!r} is already a {taken[name]}")
    else:
        return True
    return False


def _validate_parameter_list(params, prefix, errors, taken: dict[str, str]) -> None:
    for i, p in enumerate(params):
        name = p.get("name") if isinstance(p, dict) else None
        if _check_name(name, f"{prefix}[{i}].name", errors, taken):
            taken[name] = "parameter"


def _validate_fields(fields, prefix, table_of, errors, taken: dict[str, str], dim=None) -> None:
    """Fields defined per domain selection; table_of(field) gives the
    selection table, or None (an error was reported)."""
    for i, f in enumerate(fields):
        where = f"{prefix}[{i}]"
        if _check_name(f.get("name"), f"{where}.name", errors, taken):
            taken[f["name"]] = "field"
        table = table_of(f, where)
        values = f.get("values", [])
        kind = field_kind(f)
        if kind not in FIELD_KINDS:
            errors.append(f"{where}.kind: {', '.join(FIELD_KINDS)} expected, got {kind!r}")
            kind = SCALAR
        if not values:
            errors.append(f"{where}.values: at least one value (on a domain selection) is required")
        for j, v in enumerate(values):
            if table is not None:
                _check_selection(table, v.get("selection", ALL), DOMAIN, f"{where}.values[{j}].selection",
                                 errors)
            _check_value(v.get("value"), f"{where}.values[{j}].value", errors, kind, dim)


def _check_selection(table, name, kind, where, errors) -> None:
    if name not in table:
        errors.append(f"{where}: unknown selection {name!r} (available: {', '.join(table)})")
    elif kind is not None and table[name]["kind"] != kind:
        what = "a domain" if kind == DOMAIN else "a boundary"
        errors.append(f"{where}: {name!r} is not {what}")


def _check_int(v, lo, hi, where, errors) -> bool:
    if isinstance(v, bool) or not isinstance(v, int) or not lo <= v <= hi:
        errors.append(f"{where}: integer between {lo} and {hi} expected, got {v!r}")
        return False
    return True


def validate(model: dict) -> list[str]:
    """Return the list of errors (empty if the model is valid). With several
    global solvers, the models are checked for each one too (a variable in
    time for one of them: its transient properties needed)."""
    errors = _validate(model)
    if not errors:
        for s in model.get("solvers", [])[1:]:
            if isinstance(s, dict) and isinstance(s.get("name"), str):
                for e in _validate(solver_first(model, s["name"])):
                    if e.startswith("models[") and e + f" (solver {s['name']})" not in errors:
                        errors.append(e + f" (solver {s['name']})")
    return errors


def solver_first(model: dict, name: str) -> dict:
    """The model as seen by one of its global solvers: that solver first (the
    one the code of a resolution is generated for, see main_solver)."""
    solvers = model.get("solvers", [])
    first = [s for s in solvers if s.get("name") == name]
    return dict(model, solvers=first + [s for s in solvers if s.get("name") != name])


def solver_chain(model: dict, name: str | None = None) -> list[str]:
    """The global solvers to run: all of them in order (name None), or the
    one named and those it starts from ("start": "previous", back to one
    starting from the initial values)."""
    names = [s["name"] for s in model.get("solvers", [])]
    if name is None:
        return names
    i = names.index(name)
    j = i
    while j > 0 and model["solvers"][j].get("start", "initial") == "previous":
        j -= 1
    return names[j:i + 1]


def _validate(model: dict) -> list[str]:
    errors: list[str] = []
    if model.get("format_version") != FORMAT_VERSION:
        errors.append(f"format_version: {FORMAT_VERSION} expected, got {model.get('format_version')!r}")

    # --- Parameters; the numerical fields of geometries and meshes may be
    # expressions of them: the rest of the validation works on their values.
    taken: dict[str, str] = {}
    _validate_parameter_list(model.get("parameters", []), "parameters", errors, taken)
    for k, md in enumerate(model.get("models", [])):
        _validate_parameter_list(md.get("parameters", []), f"models[{k}].parameters", errors, dict(taken))
    resolved, perrors = P.resolve(model)
    if perrors:
        return errors + perrors
    model = resolved

    # --- Materials
    seen: set[str] = set()
    for i, mat in enumerate(model.get("materials", [])):
        where = f"materials[{i}]"
        name = mat.get("name")
        if not isinstance(name, str) or not _IDENT.match(name):
            errors.append(f"{where}.name: identifier expected, got {name!r}")
        elif name in seen:
            errors.append(f"{where}.name: name {name!r} used more than once")
        seen.add(name)
        for prop, v in (mat.get("properties") or {}).items():
            if not _IDENT.match(str(prop)):
                errors.append(f"{where}.properties: invalid name {prop!r}")
            _check_value(v, f"{where}.properties.{prop}", errors, MATRIX if isinstance(v, list) else SCALAR)

    # --- Geometries and meshes (names unique in the whole file)
    for key, items in (("geometries", all_geometries(model)), ("meshes", all_meshes(model))):
        names = [it.get("name") for it, _ in items]
        for (it, owner), name in zip(items, names):
            where = _where(model, key, it, owner)
            if not isinstance(name, str) or not _IDENT.match(name):
                errors.append(f"{where}.name: identifier expected, got {name!r}")
            elif names.count(name) > 1:
                errors.append(f"{where}.name: name {name!r} used more than once in the file")
    for geom, owner in all_geometries(model):
        _validate_geometry(model, geom, _where(model, "geometries", geom, owner), errors)
    for mesh, owner in all_meshes(model):
        where = _where(model, "meshes", mesh, owner)
        visible = [g.get("name") for g in model.get("geometries", [])] + \
            ([g.get("name") for g in owner.get("geometries", [])] if owner else [])
        if mesh.get("geometry") not in visible and find_geometry(model, mesh.get("geometry")) is not None:
            errors.append(f"{where}.geometry: {mesh.get('geometry')!r} belongs to another model")
            continue
        _validate_mesh(model, mesh, where, errors)

    # --- Fields of the top level
    def global_table(f, where):
        geoms = model.get("geometries", [])
        gname = f.get("geometry", geoms[0].get("name") if len(geoms) == 1 else None)
        geom = by_name(geoms, gname)
        if geom is None:
            errors.append(f"{where}.geometry: unknown geometry {f.get('geometry')!r}")
            return None
        return selection_table(model, geom)
    _validate_fields(model.get("fields", []), "fields", global_table, errors, taken)

    # --- Models
    models = model.get("models", [])
    mnames = [md.get("name") for md in models]
    for k, md in enumerate(models):
        name = md.get("name")
        if not isinstance(name, str) or not _IDENT.match(name):
            errors.append(f"models[{k}].name: identifier expected, got {name!r}")
        elif mnames.count(name) > 1:
            errors.append(f"models[{k}].name: name {name!r} used more than once")
        _validate_model(model, md, k, errors, taken)

    # --- Global solvers, and the order of the imports
    snames = [s.get("name") for s in model.get("solvers", [])]
    for i, s in enumerate(model.get("solvers", [])):
        where = f"solvers[{i}]"
        if not isinstance(s.get("name"), str) or not _IDENT.match(s.get("name", "")):
            errors.append(f"{where}.name: identifier expected, got {s.get('name')!r}")
        elif snames.count(s["name"]) > 1:
            errors.append(f"{where}.name: name {s['name']!r} used more than once")
        if s.get("type") not in GLOBAL_SOLVERS:
            errors.append(f"{where}.type: {', '.join(GLOBAL_SOLVERS)} expected, got {s.get('type')!r}")
        if s.get("start", "initial") not in SOLVER_STARTS:
            errors.append(f"{where}.start: {', '.join(SOLVER_STARTS)} expected")
        elif i == 0 and s.get("start") == "previous":
            errors.append(f"{where}.start: the first solver starts from the initial values")
        steps = s.get("steps", [])
        if not isinstance(steps, list) or not steps:
            errors.append(f"{where}.steps: list of steps expected (model names, or model/variables)")
            steps = []
        solved = {}
        for j, st in enumerate(steps):
            name, variables = parse_step(st)
            md = model_by_name(model, name) if name in mnames else None
            if md is None:
                errors.append(f"{where}.steps[{j}]: unknown model {name!r}")
                continue
            own = [v.get("name") for v in md.get("variables", [])]
            if variables is not None:
                if not variables or len(set(variables)) != len(variables):
                    errors.append(f"{where}.steps[{j}]: model/variables expected (each variable once)")
                for v in variables:
                    if v not in own:
                        errors.append(f"{where}.steps[{j}]: model {name!r} has no variable {v!r}")
            solved.setdefault(name, set()).update(own if variables is None else variables)
        for name, done in solved.items():
            missing = [v.get("name") for v in model_by_name(model, name).get("variables", [])
                       if v.get("name") not in done]
            if missing:
                errors.append(f"{where}.steps: the variable{'s' if len(missing) > 1 else ''} "
                              f"{', '.join(map(repr, missing))} of {name!r} solved by no step")
        steps = step_models(s)
        if s.get("type") == "transient":
            _validate_transient(model, s, where, steps, errors)
        if s.get("type") == "modal":
            _validate_modal(model, s, where, steps, errors)
        if s.get("type") == "staggered" or (s.get("type") == "transient" and s.get("coupling") == "staggered"):
            _check_int(s.get("max_iter", 20), 1, 10000, f"{where}.max_iter", errors)
            tol = s.get("tolerance", 1e-6)
            if isinstance(tol, bool) or not isinstance(tol, (int, float)) or tol <= 0:
                errors.append(f"{where}.tolerance: strictly positive number expected")
            rel = s.get("relaxation", 1.0)
            if isinstance(rel, bool) or not isinstance(rel, (int, float)) or not 0 < rel <= 1:
                errors.append(f"{where}.relaxation: number in ]0, 1] expected")
    if not errors and models:
        _check_import_order(model, errors)

    for key in ("outputs", "graphics"):
        if not isinstance(model.get(key, []), list):
            errors.append(f"{key}: list expected")
    return errors


def time_values(model: dict, s: dict) -> tuple[float, float, float]:
    """Start, end and step of a transient solver (numbers or expressions of
    the parameters; ValueError)."""
    vals, _ = P.values(model)
    t = s.get("time") or {}
    return tuple(P.scalar(t.get(k, d), vals) for k, d in (("start", 0.0), ("end", None), ("step", None)))


def _validate_modal(model, s, where, steps, errors) -> None:
    if len(steps) != 1 or partial_models(s):
        errors.append(f"{where}.steps: one model expected (all its variables), its eigenmodes computed")
    _check_int(s.get("modes", 6), 1, MODAL_MAX_MODES, f"{where}.modes", errors)
    try:
        shift = P.scalar(s.get("shift", 0.0), P.values(model)[0])
    except (ValueError, TypeError, P.ParameterError) as exc:
        errors.append(f"{where}.shift: {exc}")
    else:
        if not shift >= 0:
            errors.append(f"{where}.shift: positive or zero expected (a frequency, or a decay rate)")
    for name in steps[:1]:
        md = model_by_name(model, name)
        order = modal_order(md) if md else 0
        if md and order == 0:
            errors.append(f"{where}.steps: the model {name!r} has no time derivative (no module with an "
                          "inertia: heat conduction, elasticity, PDE in time): no eigenmodes")


def _validate_transient(model, s, where, steps, errors) -> None:
    t = s.get("time")
    if not isinstance(t, dict) or "end" not in t or "step" not in t:
        errors.append(f"{where}.time: {{'start', 'end', 'step'}} expected")
    else:
        try:
            t0, t1, dt = time_values(model, s)
        except (ValueError, TypeError, P.ParameterError) as exc:
            errors.append(f"{where}.time: {exc}")
        else:
            if not t1 > t0:
                errors.append(f"{where}.time.end: after the start expected")
            elif not dt > 0:
                errors.append(f"{where}.time.step: strictly positive expected")
            elif (t1 - t0) / dt > 1e6:
                errors.append(f"{where}.time.step: more than a million steps")
    if s.get("coupling", "sequence") not in COUPLINGS:
        errors.append(f"{where}.coupling: {', '.join(COUPLINGS)} expected, got {s.get('coupling')!r}")
    if "substeps" in s:
        _check_int(s["substeps"], 0, 30, f"{where}.substeps", errors)
    save = s.get("save", {})
    if not isinstance(save, dict):
        errors.append(f"{where}.save: {{'every': n}} expected")
    else:
        _check_int(save.get("every", 1), 1, 10 ** 9, f"{where}.save.every", errors)
        if "series" in save:
            _check_int(save["series"], 1, 10 ** 9, f"{where}.save.series", errors)
    schemes = s.get("schemes", {})
    if not isinstance(schemes, dict):
        errors.append(f"{where}.schemes: {{'model/variable': scheme}} expected")
        return
    for key, sc in schemes.items():
        w = f"{where}.schemes[{key!r}]"
        name, _, u = str(key).partition("/")
        md = model_by_name(model, name) if name in steps else None
        if md is None or u not in timeable_variables(md):
            continue                    # (a model no longer solved, a variable no longer in time: ignored)
        offered = variable_schemes(md, u)
        if not isinstance(sc, dict) or sc.get("type", offered[1]) not in offered:
            errors.append(f"{w}.type: {', '.join(offered)} expected")
            continue
        sc = dict(sc, type=sc.get("type", offered[1]))
        for prm, (_d, lo, hi, open_lo) in SCHEME_PARAMETERS.get(sc["type"], {}).items():
            x = sc.get(prm, _d)
            if isinstance(x, bool) or not isinstance(x, (int, float)) or x > hi or x < lo or (open_lo and x == lo):
                errors.append(f"{w}.{prm}: number in {']' if open_lo else '['}{lo:.4g}, {hi:.4g}] expected")
        if SCHEME_ORDER.get(sc["type"]) == 2 and sc.get("initial_acceleration", "equation") \
                not in INITIAL_ACCELERATIONS:
            errors.append(f"{w}.initial_acceleration: {', '.join(INITIAL_ACCELERATIONS)} expected")
        if sc["type"] == "bdf2" and sc.get("start", "implicit_euler") not in BDF2_STARTS:
            errors.append(f"{w}.start: {', '.join(BDF2_STARTS)} expected")
        if is_runge_kutta(sc):
            if name in partial_models(s):
                errors.append(f"{w}: Runge-Kutta, the model {name!r} solved as a whole (not by partial "
                              "steps: its stages solve its other variables)")
            others = {v: schemes.get(scheme_key(name, v), {}).get("type") for v in timeable_variables(md)
                      if v != u and isinstance(schemes.get(scheme_key(name, v)), dict)}
            bad = [v for v, t in others.items() if t not in (sc["type"], "stationary")]
            if bad:
                errors.append(f"{w}: Runge-Kutta, the other variables in time of {name!r} ({', '.join(bad)}) "
                              f"with the same scheme ({sc['type']}) or stationary (they are solved at each "
                              "stage)")
        if is_explicit(sc):
            if sc.get("mass", "consistent") not in MASS_MATRICES:
                errors.append(f"{w}.mass: {', '.join(MASS_MATRICES)} expected")
            for i, cd in enumerate(md.get("conditions", [])):
                if cd.get("variable") == u and (cd.get("type") == "normal_dirichlet"
                                                or cd.get("method") == "multiplier"):
                    errors.append(f"{w}: explicit, {u} cannot have the condition {i + 1} of its model "
                                  "(a normal component, or a multiplier): a Dirichlet condition by "
                                  "simplification or penalization")


def _where(model, key, item, owner) -> str:
    """Path of a geometry or a mesh, for the messages."""
    if owner is None:
        return f"{key}[{next(i for i, it in enumerate(model[key]) if it is item)}]"
    k = next(i for i, md in enumerate(model["models"]) if md is owner)
    return f"models[{k}].{key}[{next(i for i, it in enumerate(owner[key]) if it is item)}]"


def _check_import_order(model, errors) -> None:
    """Each import must be computed before: by the order of the main solver,
    or inside a staggered loop."""
    solver = main_solver(model)
    steps = step_models(solver)
    for k, md in enumerate(model.get("models", [])):
        for j, im in enumerate(md.get("imports", [])):
            src = im.get("model")
            where = f"models[{k}].imports[{j}].model"
            if md.get("name") not in steps:
                continue
            if src not in steps:
                errors.append(f"{where}: model {src!r} is not solved by the solver "
                              f"{solver.get('name')!r}")
            elif (solver.get("type") == "sequence" or (solver.get("type") == "transient" and solver.get(
                    "coupling", "sequence") == "sequence")) and steps.index(src) > steps.index(md["name"]):
                errors.append(f"{where}: model {src!r} is solved after {md['name']!r}: "
                              "change the order of the steps, or use a staggered solver")


def _validate_model(model: dict, md: dict, k: int, errors: list[str], gtaken: dict[str, str]) -> None:
    w = f"models[{k}]"
    taken = dict(gtaken)
    for p in md.get("parameters", []):
        if isinstance(p, dict) and isinstance(p.get("name"), str):
            taken.setdefault(p["name"], "parameter")

    # --- Variables (all on the same mesh for now)
    variables = md.get("variables", [])
    if not variables:
        errors.append(f"{w}.variables: at least one variable is required")
    visible = {m.get("name") for m in model.get("meshes", [])} | {m.get("name") for m in md.get("meshes", [])}
    mesh = None
    for i, v in enumerate(variables):
        where = f"{w}.variables[{i}]"
        if _check_name(v.get("name"), f"{where}.name", errors, taken):
            taken[v["name"]] = "variable"
        if v.get("mesh") not in visible:
            errors.append(f"{where}.mesh: unknown mesh {v.get('mesh')!r}")
        elif mesh is None:
            mesh = find_mesh(model, v["mesh"])
        elif v["mesh"] != mesh.get("name"):
            errors.append(f"{where}.mesh: all the variables of a model are on the same mesh "
                          f"for now ({mesh.get('name')!r})")
        fem = v.get("fem", "lagrange")
        if fem not in FEMS:
            errors.append(f"{where}.fem: {', '.join(FEMS)} expected, got {fem!r}")
        _check_int(v.get("degree", 1), 0 if fem == "lagrange_discontinuous" else 1, 6,
                   f"{where}.degree", errors)
        c = v.get("components", 1)
        if c != "dim" and (isinstance(c, bool) or not isinstance(c, int) or c < 1):
            errors.append(f"{where}.components: 1, \"dim\" or a positive integer expected, got {c!r}")
    if mesh is None:
        return
    geom = geometry_of(model, mesh)
    if geom is None:
        return
    table = selection_table(model, geom)
    dim = geometry_dim(model, geom)
    var_kinds = {v.get("name"): variable_kind(v) for v in variables}
    for i, v in enumerate(variables):                  # the initial values (of a transient model)
        for key in ("initial", "initial_velocity"):
            if key in v:
                _check_value(v[key], f"{w}.variables[{i}].{key}", errors, var_kinds[v.get("name")], dim)

    # --- Imports
    known_kinds = dict(var_kinds)
    for i, im in enumerate(md.get("imports", [])):
        where = f"{w}.imports[{i}]"
        if _check_name(im.get("name"), f"{where}.name", errors, taken):
            taken[im["name"]] = "import"
        src = model_by_name(model, im.get("model"))
        if src is None or src is md:
            errors.append(f"{where}.model: unknown model {im.get('model')!r}")
            continue
        var = by_name(src.get("variables", []), im.get("variable"))
        if var is None:
            errors.append(f"{where}.variable: model {src.get('name')!r} has no variable {im.get('variable')!r}")
            continue
        if var.get("mesh") != mesh.get("name"):
            errors.append(f"{where}: {im.get('variable')!r} is on the mesh {var.get('mesh')!r}, "
                          f"not on {mesh.get('name')!r} (imports on the same mesh only, for now)")
        known_kinds[im.get("name")] = variable_kind(var)

    # --- Local fields
    _validate_fields(md.get("fields", []), f"{w}.fields", lambda f, where: table, errors, taken, dim)

    # --- Modules: their properties and macros join the names of the model
    macro_owner: dict[str, int] = {}
    unknowns = {}                           # the unknown of each PDE: its own
    for i, mod in enumerate(md.get("modules", [])):
        if mod.get("type") == "pde":
            u = mod.get("variable", "u")
            if u in unknowns:
                errors.append(f"{w}.modules[{i}].variable: {u!r} is already the unknown of the PDE module "
                              f"{unknowns[u] + 1} (a PDE per unknown)")
                continue
            unknowns[u] = i
        spec = spec_of(mod) if mod.get("type") in MODULE_SPECS else None
        if spec is None:
            continue
        for p in spec["properties"]:
            if p in spec.get("transient_properties", ()) and not mod.get("properties", {}).get(p):
                continue
            d = data_name(mod, p)
            if d not in taken:
                taken[d] = "property"
            elif taken[d] != "property":
                errors.append(f"{w}.modules[{i}]: its property {d!r} is already a {taken[d]}")
        for m in spec["macros"]:
            if m in macro_owner:
                same = md["modules"][macro_owner[m]].get("type") == mod.get("type")
                errors.append(f"{w}.modules[{i}]: macro {m!r} is already defined by module "
                              f"{macro_owner[m] + 1} " + ("(one module of this type per model)" if same
                                                          else "(these modules exclude each other)"))
            elif m in taken:
                errors.append(f"{w}.modules[{i}]: its macro {m!r} is already a {taken[m]}")
            else:
                macro_owner[m] = i
                taken[m] = "macro"
    anchored: set[str] = {c.get("variable") for c in md.get("conditions", [])
                          if c.get("type") in ANCHORING_CONDITIONS}
    for i, mod in enumerate(md.get("modules", [])):
        _validate_module(model, md, mod, f"{w}.modules[{i}]", table, dim, var_kinds, known_kinds,
                         errors, anchored)
    # a property is a data of the model, shared by its modules: one definition (of those used)
    first: dict[str, tuple[int, list]] = {}
    for i, mod in enumerate(md.get("modules", [])):
        for prop in used_properties(model, md, mod):
            pieces = mod.get("properties", {}).get(prop)
            d = data_name(mod, prop)
            if d in first and first[d][1] != pieces:
                errors.append(f"{w}.modules[{i}].properties.{prop}: defined otherwise by module "
                              f"{first[d][0] + 1} ({d} is a data of the model, shared by its modules)")
            first.setdefault(d, (i, pieces))

    # --- Terms
    tnames = [t.get("name") for t in md.get("terms", [])]
    for i, t in enumerate(md.get("terms", [])):
        where = f"{w}.terms[{i}]"
        name = t.get("name")
        if not isinstance(name, str) or not _IDENT.match(name):
            errors.append(f"{where}.name: identifier expected, got {name!r}")
        elif tnames.count(name) > 1:
            errors.append(f"{where}.name: name {name!r} used more than once")
        expr = t.get("expr")
        if not isinstance(expr, str) or not expr.strip():
            errors.append(f"{where}.expr: GWFL expression expected")
        _check_selection(table, t.get("selection", ALL), None, f"{where}.selection", errors)
        if t.get("linear", "auto") not in ("auto", True, False):
            errors.append(f"{where}.linear: \"auto\", true or false expected")

    # --- Generic conditions
    for i, c in enumerate(md.get("conditions", [])):
        where = f"{w}.conditions[{i}]"
        ctype = c.get("type")
        if ctype not in CONDITIONS:
            errors.append(f"{where}.type: {', '.join(CONDITIONS)} expected, got {ctype!r}")
            continue
        var = c.get("variable")
        if var not in var_kinds:
            errors.append(f"{where}.variable: unknown variable {var!r}")
            continue
        _check_selection(table, c.get("selection"), BOUNDARY, f"{where}.selection", errors)
        for key, kind in CONDITIONS[ctype].items():
            _check_value(c.get(key), f"{where}.{key}", errors, var_kinds[var] if kind == "var" else kind, dim)
        if ctype == "normal_dirichlet" and var_kinds[var] != VECTOR:
            errors.append(f"{where}.variable: a normal condition needs a vector variable")
        if ctype in ("dirichlet", "normal_dirichlet"):
            method = c.get("method", "simplification" if ctype == "dirichlet" else "multiplier")
            allowed = DIRICHLET_METHODS if ctype == "dirichlet" else DIRICHLET_METHODS[1:]
            if method not in allowed:
                errors.append(f"{where}.method: {', '.join(allowed)} expected, got {method!r}")
            elif method == "penalization":
                _check_positive(c.get("penalty", 1e10), f"{where}.penalty", errors)
        for key in c:
            if key not in ("type", "variable", "selection", "method", "penalty") and key not in CONDITIONS[ctype]:
                errors.append(f"{where}.{key}: unknown field for a {ctype!r} condition")

    # --- Solver
    s = md.get("solver", {"type": "auto"})
    if s.get("type", "auto") not in SOLVER_TYPES:
        errors.append(f"{w}.solver.type: {', '.join(SOLVER_TYPES)} expected, got {s.get('type')!r}")
    if "max_iter" in s:
        _check_int(s["max_iter"], 1, 10000, f"{w}.solver.max_iter", errors)
    if "max_res" in s:
        _check_positive(s["max_res"], f"{w}.solver.max_res", errors)
    if "rtol" in s:
        _check_positive(s["rtol"], f"{w}.solver.rtol", errors)
    if s.get("linear_solver", "auto") not in LINEAR_SOLVERS:
        errors.append(f"{w}.solver.linear_solver: {', '.join(LINEAR_SOLVERS)} expected, "
                      f"got {s.get('linear_solver')!r}")

    # --- Outputs
    onames = [q.get("name") for q in md.get("outputs", [])]
    for i, q in enumerate(md.get("outputs", [])):
        where = f"{w}.outputs[{i}]"
        if not _IDENT.match(str(q.get("name", ""))):
            errors.append(f"{where}.name: identifier expected")
        elif onames.count(q["name"]) > 1:
            errors.append(f"{where}.name: name {q['name']!r} used more than once")
        _check_value(q.get("expr"), f"{where}.expr", errors)
        _check_selection(table, q.get("selection", ALL), None, f"{where}.selection", errors)
    vtu = md.get("vtu", f"{md.get('name')}.vtu")
    if vtu is not None and (not isinstance(vtu, str) or not vtu.endswith(".vtu") or "/" in vtu):
        errors.append(f"{w}.vtu: file name ending with .vtu expected (or null)")
    _validate_graphics(md.get("graphics", []), f"{w}.graphics", errors)
    _validate_plots(model, md, table, f"{w}.plots", errors)


def _validate_layers(layers, where, errors) -> None:
    """The layers of a graphic (LAYER_TYPES)."""
    if not isinstance(layers, list):
        errors.append(f"{where}: list expected")
        return
    for i, lay in enumerate(layers):
        w = f"{where}[{i}]"
        if not isinstance(lay, dict) or lay.get("type") not in LAYER_TYPES:
            errors.append(f"{w}: a layer of type {', '.join(LAYER_TYPES)} expected")
            continue
        spec = LAYER_TYPES[lay["type"]]
        for key in lay:
            if key != "type" and key not in spec:
                errors.append(f"{w}.{key}: unknown setting of {lay['type']}")
        if not isinstance(lay.get("field"), str) or not lay["field"]:
            errors.append(f"{w}.field: name of a result field expected")
        _check_int(lay.get("count", spec["count"]), 1, 200, f"{w}.count", errors)
        if lay.get("color", "black") not in LAYER_COLORS:
            errors.append(f"{w}.color: {', '.join(LAYER_COLORS)} expected")
        sc = lay.get("scale", 1.0)
        if "scale" in spec and (isinstance(sc, bool) or not isinstance(sc, (int, float)) or not sc > 0):
            errors.append(f"{w}.scale: positive number expected")
        c = lay.get("component")
        if c is not None and (isinstance(c, bool) or not isinstance(c, int) or c < 0):
            errors.append(f"{w}.component: component number or null expected")


def _validate_plots(model, md, table, where, errors) -> None:
    plots = md.get("plots", [])
    if not isinstance(plots, list):
        errors.append(f"{where}: list expected")
        return
    dim = model_dim(model, md) or 2
    vals, _ = P.values(model)
    names = [p.get("name") for p in plots if isinstance(p, dict)]
    for i, p in enumerate(plots):
        w = f"{where}[{i}]"
        if not isinstance(p, dict):
            errors.append(f"{w}: object expected")
            continue
        if not _IDENT.match(str(p.get("name", ""))):
            errors.append(f"{w}.name: identifier expected")
        elif names.count(p["name"]) > 1:
            errors.append(f"{w}.name: name {p['name']!r} used more than once")
        kind = p.get("type", "line")
        if kind not in PLOT_TYPES:
            errors.append(f"{w}.type: {', '.join(PLOT_TYPES)} expected")
            continue
        curves = p.get("curves", [])
        if not isinstance(curves, list):
            errors.append(f"{w}.curves: list expected")
            continue
        for j, c in enumerate(curves):
            cw = f"{w}.curves[{j}]"
            if not isinstance(c, dict):
                errors.append(f"{cw}: object expected")
                continue
            _check_value(c.get("expr"), f"{cw}.expr", errors)
            if not isinstance(c.get("label", ""), str):
                errors.append(f"{cw}.label: text expected")
            if kind == "line":
                ends = []
                for key in ("from", "to"):
                    pt = _plot_point(c.get(key), dim, vals)
                    if pt is None:
                        errors.append(f"{cw}.{key}: a point of {dim} coordinates expected")
                    ends.append(pt)
                if None not in ends and ends[0] == ends[1]:
                    errors.append(f"{cw}.to: a point other than its start expected")
                _check_int(c.get("points", PLOT_POINTS), 2, 100000, f"{cw}.points", errors)
                times = c.get("times", "last")
                if times not in ("last", "all") and not (
                        isinstance(times, list) and times and all(
                            isinstance(t, (int, float)) and not isinstance(t, bool) for t in times)):
                    errors.append(f"{cw}.times: 'last', 'all' or a list of times expected")
            else:
                at = c.get("at", "point")
                if at not in PLOT_AT:
                    errors.append(f"{cw}.at: {', '.join(PLOT_AT)} expected")
                elif at == "point":
                    if _plot_point(c.get("point"), dim, vals) is None:
                        errors.append(f"{cw}.point: a point of {dim} coordinates expected")
                else:
                    _check_selection(table, c.get("selection", ALL), None, f"{cw}.selection", errors)


def _plot_point(v, dim, vals) -> list[float] | None:
    """A point of a plot (numbers or expressions of the parameters), or None."""
    if not isinstance(v, list) or len(v) != dim:
        return None
    try:
        return [P.scalar(x, vals) for x in v]
    except (ValueError, TypeError, P.ParameterError):
        return None


def _validate_graphics(graphics, where, errors) -> None:
    if not isinstance(graphics, list):
        errors.append(f"{where}: list expected")
        return
    names = [g.get("name") for g in graphics if isinstance(g, dict)]
    for i, g in enumerate(graphics):
        w = f"{where}[{i}]"
        if not isinstance(g, dict):
            errors.append(f"{w}: object expected")
            continue
        if not isinstance(g.get("name"), str) or not g["name"].strip():
            errors.append(f"{w}.name: name expected")
        elif names.count(g["name"]) > 1:
            errors.append(f"{w}.name: name {g['name']!r} used more than once")
        if not isinstance(g.get("field"), str) or not g["field"]:
            errors.append(f"{w}.field: name of a result field expected")
        c = g.get("component")
        if c is not None and (isinstance(c, bool) or not isinstance(c, int) or c < 0):
            errors.append(f"{w}.component: component number or null expected")
        for key in ("warp", "bands", "edges", "axes"):
            if key in g and not isinstance(g[key], bool):
                errors.append(f"{w}.{key}: true or false expected")
        if "isolines" in g:
            _check_int(g["isolines"], 0, 100, f"{w}.isolines", errors)
        if "font_size" in g:
            _check_int(g["font_size"], FONT_SIZES[0], FONT_SIZES[1], f"{w}.font_size", errors)
        sc = g.get("scale")
        if sc is not None and (isinstance(sc, bool) or not isinstance(sc, (int, float)) or sc < 0):
            errors.append(f"{w}.scale: positive number or null expected")
        if g.get("cmap") is not None and g["cmap"] not in COLORMAPS:
            errors.append(f"{w}.cmap: {', '.join(COLORMAPS)} expected, got {g['cmap']!r}")
        r = g.get("range")
        if r is not None and (not isinstance(r, list) or len(r) != 2 or any(
                x is not None and (isinstance(x, bool) or not isinstance(x, (int, float))) for x in r)):
            errors.append(f"{w}.range: [min, max] expected (null for a bound taken from the values)")
        if g.get("arrows") is not None and not isinstance(g["arrows"], str):
            errors.append(f"{w}.arrows: name of a vector field or null expected")
        _validate_layers(g.get("layers", []), f"{w}.layers", errors)
        cut = g.get("cut")
        if cut is not None and (not isinstance(cut, list) or len(cut) != 2 or any(
                not isinstance(p, list) or not 2 <= len(p) <= 3 or any(
                    isinstance(x, bool) or not isinstance(x, (int, float)) for x in p) for p in cut)):
            errors.append(f"{w}.cut: two points [[xA, yA], [xB, yB]] expected")
        _validate_section(g.get("section"), f"{w}.section", errors)
        if "expr" in g and (not isinstance(g["expr"], str) or not g["expr"].strip()):
            errors.append(f"{w}.expr: GWFL expression expected")
        for key in g:
            if key not in ("name", "field", "expr") and key not in GRAPHIC_DEFAULTS:
                errors.append(f"{w}.{key}: unknown setting")


def _validate_section(sec, where: str, errors: list) -> None:
    if sec is None:
        return
    def point(v):
        return isinstance(v, list) and len(v) == 3 and all(
            not isinstance(x, bool) and isinstance(x, (int, float)) for x in v)
    count = sec.get("count", 1) if isinstance(sec, dict) else 1
    if not isinstance(sec, dict) or sec.get("mode") not in SECTION_MODES or not point(sec.get("origin")) \
            or not point(sec.get("normal")) or not any(sec["normal"]) \
            or set(sec) - {"mode", "origin", "normal", "count"} \
            or isinstance(count, bool) or not isinstance(count, int) or not 1 <= count <= SECTION_COUNT_MAX:
        errors.append(f"{where}: {{\"mode\": {' or '.join(SECTION_MODES)}, \"origin\": [x, y, z], "
                      f"\"normal\": [nx, ny, nz] (not zero), \"count\": 1 to {SECTION_COUNT_MAX} "
                      f"(slices)}} or null expected")


def convected(md: dict, mod: dict) -> bool:
    """Whether a heat conduction module is convected by the flow of its
    model (its density and heat capacity then needed)."""
    return mod.get("type") == "heat_conduction" and any(
        m.get("type") == "incompressible_flow" and m.get("heat", "none") != "none" for m in md.get("modules", []))


def used_properties(model: dict, md: dict, mod: dict) -> list[str]:
    """The properties a module uses (given): its transient properties only in
    time, or convected."""
    spec = spec_of(mod)
    timed = uses_mass(model, md, mod) or convected(md, mod)
    return [p for p in spec.get("properties", {}) if mod.get("properties", {}).get(p)
            and (p not in spec.get("transient_properties", ()) or timed)]


def _validate_flow(md, mod, w, dim, errors) -> None:
    """An incompressible flow: in 2D or 3D, stable elements (the velocity
    continuous; Taylor-Hood: of a degree above that of the pressure; with
    a stabilization, equal degrees allowed)."""
    if dim is not None and dim not in (2, 3):
        errors.append(f"{w}: an incompressible flow is in 2D or 3D")
    u = by_name(md.get("variables", []), mod.get("variable", "u"))
    p = by_name(md.get("variables", []), mod.get("pressure", "p"))
    if u is not None and p is not None:
        if u.get("fem", "lagrange") != "lagrange":
            errors.append(f"{w}.variable: the velocity {u['name']!r} should be continuous (fem \"lagrange\")")
        elif mod.get("stabilization", "none") == "none" and int(u.get("degree", 1)) <= int(p.get("degree", 1)):
            errors.append(f"{w}.pressure: the degree of the velocity {u['name']!r} should be above that of the "
                          f"pressure {p['name']!r} (Taylor-Hood elements, 2 and 1: equal degrees are unstable "
                          "without stabilization)")
        elif int(u.get("degree", 1)) < int(p.get("degree", 1)):
            errors.append(f"{w}.pressure: the degree of the velocity {u['name']!r} should not be below that of "
                          f"the pressure {p['name']!r}")
    if mod.get("turbulence", "none") != "none":
        if mod.get("convection") == "stokes":
            errors.append(f"{w}.turbulence: a turbulent flow with the convection (Navier-Stokes)")
        if mod.get("stabilization", "none") == "none":
            errors.append(f"{w}.turbulence: the turbulence models need the stabilization (supg_pspg)")
        for key in ("intensity", "length_scale", "U_ref"):
            v = mod.get(key)
            if isinstance(v, (int, float)) and v <= 0:
                errors.append(f"{w}.{key}: positive expected")


def _validate_eddy(mod, w, errors) -> None:
    """A flux line, an imposed potential or a conductivity fix the potential."""
    if not any(bc.get("type") in ("flux_line", "potential") for bc in mod.get("conditions", [])) and \
            all(pc.get("value") in (0, 0.0) for pc in mod.get("properties", {}).get("sigma_e", [])):
        errors.append(f"{w}.conditions: without a flux line, an imposed potential or a conductivity, the "
                      "potential is only defined up to a constant")


def _validate_module(model, md, mod, w, table, dim, var_kinds, known_kinds, errors, anchored) -> None:
    mtype = mod.get("type")
    if mtype not in MODULE_SPECS:
        errors.append(f"{w}.type: {', '.join(MODULE_SPECS)} expected, got {mtype!r}")
        return
    spec, base = spec_of(mod), MODULE_SPECS[mtype]
    # variables of the module
    for role, v in spec["variables"].items():
        name = mod.get(role, v["name"])
        kinds = known_kinds if v.get("import") else var_kinds
        if name not in kinds:
            what = "variable or import" if v.get("import") else "variable"
            errors.append(f"{w}.{role}: unknown {what} {name!r} (the {v['label']})")
        elif kinds[name] != v["kind"]:
            errors.append(f"{w}.{role}: the {v['label']} {name!r} should be a {v['kind']} variable")
    if mtype == "pde":
        var = by_name(md.get("variables", []), mod.get("variable", "u"))
        c = var.get("components", 1) if var else 1
        if c not in (1, "dim") and c != dim:
            errors.append(f"{w}.variable: a vector unknown of a PDE has the dimension of the space as "
                          f"number of components (\"dim\"), {c!r} given")
    if dim is not None and dim not in base.get("dims", (dim,)):
        errors.append(f"{w}: the {base['label'].lower()} module is only in "
                      + " or ".join(f"{d}D" for d in base["dims"]))
    if mtype == "incompressible_flow":
        _validate_flow(md, mod, w, dim, errors)
        if mod.get("heat", "none") != "none":
            heat = next((m for m in md.get("modules", []) if m.get("type") == "heat_conduction"), None)
            if heat is None:
                errors.append(f"{w}.heat: the heat conduction module of the model is convected: add one "
                              "(or no heat)")
    if base.get("modes") is False and is_modal(model, md):
        errors.append(f"{w}: no eigenmodes for the {base['label'].lower()} module (a transient solver instead)")
    if mod.get("joule_heating") == "heat_conduction" and not any(m.get("type") == "heat_conduction"
                                                                for m in md.get("modules", [])):
        errors.append(f"{w}.joule_heating: the Joule heat is a source of a heat conduction module of the model: "
                      "add one (or no Joule heating)")
    if "requires" in spec:
        other, role = spec["requires"]
        name = mod.get(role, spec["variables"][role]["name"])
        if not any(m.get("type") == other and m.get("variable", MODULE_SPECS[other]["variables"]["variable"]["name"])
                   == name for m in md.get("modules", [])):
            errors.append(f"{w}: requires a {MODULE_SPECS[other]['label'].lower()} module on {name!r}")
    # options and values
    known = {"type", "properties", "sources", "conditions"} | set(spec["variables"])
    options = {**base["options"], **spec.get("options", {})}     # (those of the spec: of its options too)
    for opt, value in mod.items():
        if opt in known:
            continue
        if opt in options:
            if value not in options[opt]:
                errors.append(f"{w}.{opt}: {', '.join(options[opt])} expected, got {value!r}")
            elif opt == "plane" and dim is not None and dim != 2:
                errors.append(f"{w}.plane: only meaningful in 2D")
        elif opt in spec["values"]:
            _check_value(value, f"{w}.{opt}", errors, spec["values"][opt], dim)
        else:
            errors.append(f"{w}.{opt}: unknown option for {mtype!r}")
    # properties, per domain selection
    props = mod.get("properties", {})
    transient = uses_mass(model, md, mod) or convected(md, mod)
    for prop, label in spec["properties"].items():
        pieces = props.get(prop)
        where = f"{w}.properties.{prop}"
        if prop in spec.get("transient_properties", ()) and not transient and not pieces:
            continue                                    # (only needed in time)
        if not isinstance(pieces, list) or not pieces:
            why = ", needed by the convection" if convected(md, mod) else ", needed in time"
            errors.append(f"{where}: missing {label} (a value per domain selection)"
                          + (why if prop in spec.get("transient_properties", ()) else ""))
            continue
        for j, pc in enumerate(pieces):
            _check_selection(table, pc.get("selection", ALL), DOMAIN, f"{where}[{j}].selection", errors)
            if "material" in pc:
                mat = material(model, pc["material"])
                if mat is None:
                    errors.append(f"{where}[{j}].material: unknown material {pc['material']!r}")
                elif prop not in (mat.get("properties") or {}):
                    errors.append(f"{where}[{j}].material: {pc['material']!r} has no {prop!r}")
                elif isinstance(mat["properties"][prop], list) and property_kind(mod, prop) != MATRIX:
                    errors.append(f"{where}[{j}].material: {prop!r} of {pc['material']!r} is a matrix: "
                                  "the module needs its anisotropic option")
                elif isinstance(mat["properties"][prop], list) and dim is not None:
                    _check_value(mat["properties"][prop], f"{where}[{j}].material", errors, MATRIX, dim)
            else:
                _check_value(pc.get("value"), f"{where}[{j}].value", errors, property_kind(mod, prop), dim)
    for prop in props:
        if prop not in spec["properties"]:
            errors.append(f"{w}.properties.{prop}: not a property of {mtype!r}")
    # sources and conditions
    for i, src in enumerate(mod.get("sources", [])):
        _check_selection(table, src.get("selection", ALL), DOMAIN, f"{w}.sources[{i}].selection", errors)
        _check_value(src.get("value"), f"{w}.sources[{i}].value", errors, spec["source"], dim)
        if "phase" in src:
            if spec.get("source_phase"):
                _check_value(src["phase"], f"{w}.sources[{i}].phase", errors, SCALAR, dim)
            else:
                errors.append(f"{w}.sources[{i}].phase: the sources of {mtype!r} have no phase")
    bc_specs = spec["conditions"]
    is_anchored = False
    for i, bc in enumerate(mod.get("conditions", [])):
        where = f"{w}.conditions[{i}]"
        btype = bc.get("type")
        if btype not in bc_specs:
            errors.append(f"{where}.type: {', '.join(bc_specs)} expected, got {btype!r}")
            continue
        kind = DOMAIN if btype in spec.get("domain_conditions", ()) else BOUNDARY
        _check_selection(table, bc.get("selection"), kind, f"{where}.selection", errors)
        for key, kind in bc_specs[btype].items():
            _check_value(bc.get(key), f"{where}.{key}", errors, kind, dim)
        for key in bc:
            if key not in ("type", "selection") and key not in bc_specs[btype]:
                errors.append(f"{where}.{key}: unknown field for a {btype!r} condition")
        is_anchored |= btype in spec["anchoring"]
    if mtype == "eddy_currents" and not is_anchored and not errors:
        _validate_eddy(mod, w, errors)
    var = mod.get("variable", spec["variables"].get("variable", {}).get("name"))
    # (in time, the time derivative anchors its variable: rho*cp*Dot_T)
    if spec["anchoring"] and not is_anchored and var not in anchored and not errors and not transient:
        errors.append(f"{w}.conditions: {spec['anchoring_message']}")


def with_defaults(model: dict) -> dict:
    """Copy of the model completed with the optional default values."""
    m = copy.deepcopy(model)
    for key in ("parameters", "materials", "fields", "models", "solvers", "outputs", "graphics"):
        m.setdefault(key, [])
    for geom, _ in all_geometries(m):
        geom.setdefault("selections", {})
    for mesh, _ in all_meshes(m):
        if mesh.get("mesher") == "structured":
            mesh.setdefault("element", "simplex")
        if mesh.get("mesher") in FREE_MESHERS:
            mesh.setdefault("order", 1)
    geoms = m.get("geometries", [])
    for f in m["fields"]:
        if len(geoms) == 1:
            f.setdefault("geometry", geoms[0].get("name"))
        for v in f.get("values", []):
            v.setdefault("selection", ALL)
    for md in m["models"]:
        for key in ("parameters", "geometries", "meshes", "fields", "imports", "variables",
                    "modules", "terms", "conditions", "outputs", "plots", "graphics"):
            md.setdefault(key, [])
        for p in md["plots"]:
            if isinstance(p, dict):
                p.setdefault("type", "line")
                for c in p.setdefault("curves", []):
                    if not isinstance(c, dict):
                        continue
                    if p["type"] == "line":
                        c.setdefault("points", PLOT_POINTS)
                        c.setdefault("times", "last")
                    else:
                        c.setdefault("at", "point")
                        if c["at"] != "point":
                            c.setdefault("selection", ALL)
        md.setdefault("solver", {"type": "auto"})
        md["solver"].setdefault("type", "auto")
        md.setdefault("vtu", f"{md.get('name')}.vtu")
        for f in md["fields"]:
            for v in f.get("values", []):
                v.setdefault("selection", ALL)
        for v in md["variables"]:
            v.setdefault("fem", "lagrange")
            v.setdefault("degree", 1)
            v.setdefault("components", 1)
        for mod in md["modules"]:
            spec = spec_of(mod)
            for role, v in spec.get("variables", {}).items():
                mod.setdefault(role, v["name"])
            for key, value in spec.get("value_defaults", {}).items():
                mod.setdefault(key, value)
            mod.setdefault("properties", {})
            for pieces in mod["properties"].values():
                for pc in pieces:
                    pc.setdefault("selection", ALL)
            mod.setdefault("sources", [])
            mod.setdefault("conditions", [])
            for src in mod["sources"]:
                src.setdefault("selection", ALL)
        for t in md["terms"]:
            t.setdefault("selection", ALL)
            t.setdefault("linear", "auto")
        for c in md["conditions"]:
            if c.get("type") == "dirichlet":
                c.setdefault("method", "simplification")
            elif c.get("type") == "normal_dirichlet":
                c.setdefault("method", "multiplier")
        for q in md["outputs"]:
            q.setdefault("selection", ALL)
    for s in m["solvers"]:
        if s.get("type") == "transient":
            s.setdefault("coupling", "sequence")
            s.setdefault("save", {}).setdefault("every", 1)
            s.setdefault("time", {}).setdefault("start", 0.0)
            schemes = s.setdefault("schemes", {})
            for name in step_models(s):
                md = model_by_name(m, name)
                for u in timeable_variables(md) if md else []:
                    sc = schemes.setdefault(scheme_key(name, u), default_scheme(variable_order(md, u)))
                    if sc.get("type") in SCHEME_PARAMETERS or SCHEME_ORDER.get(sc.get("type")) == 2:
                        sc.update(scheme_with_defaults(sc))
        if s.get("type") == "modal":
            s.setdefault("modes", 6)
            s.setdefault("shift", 0.0)
        if s.get("type") == "staggered" or (s.get("type") == "transient" and s["coupling"] == "staggered"):
            s.setdefault("max_iter", 20)
            s.setdefault("tolerance", 1e-6)
            s.setdefault("relaxation", 1.0)
    return m
