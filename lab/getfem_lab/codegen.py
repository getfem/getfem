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

"""Translation of a model file into a readable, standalone GetFEM Python script.

The meshes (with their regions) are prepared separately by `mesher`; the
solve script only loads them. Each model of the file becomes one gf.Model:

    meshes -> finite element methods (shared) -> models (variables, data,
    macros, modules, terms, conditions) -> global solver -> post-processing

The script does not depend on getfem_lab: it can be read, modified and run
again by hand. Each module is a set of functions registered in MODULES,
which write its macros and terms in GWFL; its declarative description is
model.MODULE_SPECS (properties, options, conditions) used for validation.
"""

from __future__ import annotations

import datetime as _dt
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import model as M, parameters as P


class ScriptWriter:
    def __init__(self) -> None:
        self.lines: list[str] = []
        self.indent = ""

    def __call__(self, line: str = "") -> None:
        self.lines.append(self.indent + line if line else "")

    def section(self, title: str) -> None:
        self("")
        self(f"# --- {title} " + "-" * max(0, 70 - len(title)))

    def text(self) -> str:
        return "\n".join(self.lines) + "\n"


def gwfl(value) -> str:
    """Model value -> piece of GWFL expression."""
    if isinstance(value, (int, float)):
        return repr(float(value))
    return f"({value.strip()})"


def gwfl_vec(value, dim: int) -> str:
    """Vector model value (list of components or GWFL expression) -> GWFL vector."""
    if isinstance(value, list):
        return "[" + ", ".join(gwfl(c) for c in value) + "]"
    return gwfl(value)


def gwfl_mat(value) -> str:
    """Matrix model value -> GWFL matrix: a list of rows gives [a, b; c, d]
    (rows, as in GWFL), a number its multiple of the identity."""
    if isinstance(value, list):
        return "[" + "; ".join(", ".join(gwfl(c) for c in row) for row in value) + "]"
    if isinstance(value, (int, float)):
        return f"({float(value)!r}*Id(meshdim))"
    return gwfl(value)


def gwfl_kind(value, kind: str) -> str:
    return gwfl_mat(value) if kind == M.MATRIX else gwfl_vec(value, 0) if kind == M.VECTOR else gwfl(value)


def ident(name: str) -> str:
    return re.sub(r"\W", "_", name)


# ---------------------------------------------------------------- context

@dataclass
class Ctx:
    """What the writing functions of a model need."""
    model: dict                   # the whole file (resolved, with defaults)
    md: dict                      # the model
    dim: int
    mesh: str                     # mesh name
    py: str                       # Python name of the gf.Model ("md_thermal")
    mfs: dict = field(default_factory=dict)      # variable/import name -> Python name of its MeshFem
    transient: bool = False       # solved in time (by the main solver)
    schemes: dict = field(default_factory=dict)  # variable in time -> its time scheme
    zero_time: list = field(default_factory=list)  # stationary here, in time in another global solver
    partial: bool = False         # solved by partial steps (some of its variables at a time)
    t0: float = 0.0               # the time at the start
    timed: list = field(default_factory=list)    # data depending on t: (name, mf, GWFL expression)
    dirichlet: dict = field(default_factory=dict)  # variable -> its Dirichlet conditions by simplification:
                                                   # [(region, data name or None: zero)]
    guesses: dict = field(default_factory=dict)    # variable -> its initial value if not given (k-epsilon)

    @property
    def explicit(self) -> dict:
        """The variables of an explicit scheme (Newmark, beta = 0): their schemes."""
        return {u: sc for u, sc in self.schemes.items() if M.is_explicit(sc)}

    @property
    def runge_kutta(self) -> dict:
        """The variables of an explicit Runge-Kutta scheme: their schemes."""
        return {u: sc for u, sc in self.schemes.items() if M.is_runge_kutta(sc)}

    @property
    def m(self) -> str:
        return f"m_{ident(self.mesh)}"

    @property
    def mim(self) -> str:
        return f"mim_{ident(self.mesh)}"

    @property
    def mf_data(self) -> str:
        return f"mf_data_{ident(self.md['name'])}"

    def rg(self, selection: str) -> str:
        return f"RG_{ident(self.mesh)}[{selection!r}]"

    def var(self, name: str) -> dict | None:
        return M.by_name(self.md["variables"], name)

    def kind(self, name: str) -> str:
        v = self.var(name)
        if v is not None:
            return M.variable_kind(v)
        im = M.by_name(self.md["imports"], name)
        src = M.model_by_name(self.model, im["model"])
        return M.variable_kind(M.by_name(src["variables"], im["variable"]))

    def value(self, value, kind: str) -> str:
        return gwfl_vec(value, self.dim) if kind == M.VECTOR else gwfl(value)

    def fem_data(self, w, name: str, mf: str, expr: str) -> None:
        """Data `name` on mf, interpolation of a GWFL expression; updated at
        each time step if it depends on the time t."""
        w(f"{self.py}.add_initialized_fem_data({name!r}, {mf}, {self.py}.interpolation({expr!r}, {mf}))")
        if uses_time(expr):
            self.timed.append((name, mf, expr))


def uses_time(expr: str) -> bool:
    """Whether a GWFL expression depends on the time t."""
    return re.search(r"(?<![\w.])t(?![\w(])", str(expr)) is not None


def fem_key(model: dict, var: dict, dim: int) -> tuple:
    c = var.get("components", 1)
    qdim = dim if c == "dim" else int(c)
    return (var["mesh"], var.get("fem", "lagrange"), int(var.get("degree", 1)), qdim)


def fem_name(key: tuple) -> str:
    mesh, fem, degree, qdim = key
    kind = "P" if fem == "lagrange" else "DP"
    return f"mf_{ident(mesh)}_{kind}{degree}" + ("" if qdim == 1 else f"_q{qdim}")


def used_meshes(model: dict) -> list[str]:
    """Names of the meshes the models use (each built or loaded once)."""
    out = []
    for md in model.get("models", []):
        for v in md.get("variables", []):
            if v.get("mesh") not in out:
                out.append(v.get("mesh"))
    return out


# ---------------------------------------------------------------- data

def coordinates(w: ScriptWriter, md_py: str, dim: int) -> None:
    """Macros x, y, z for the coordinates (see model.COORDINATES)."""
    for i, c in enumerate(M.COORDINATES[:dim], start=1):
        w(f"{md_py}.add_macro({c!r}, 'X({i})')")


def parameters(model: dict, md: dict, w: ScriptWriter, md_py: str) -> None:
    """Global then local parameters, as GetFEM data usable in every expression."""
    params = M.scope_parameters(model, md)
    if not params:
        return
    values, errors = M.parameter_values(model, md)
    if errors:
        raise ValueError("invalid parameters:\n  - " + "\n  - ".join(errors))
    w("# Parameters")
    for p in params:
        name, expr = p["name"], p["value"]
        notes = ([f"= {expr}"] if isinstance(expr, str) else []) + \
            ([p["description"]] if p.get("description") else [])
        comment = f"  # {', '.join(notes)}" if notes else ""
        v = values[name]
        sh = P.shape_of(v)
        if not sh:
            w(f"{md_py}.add_initialized_data({name!r}, [{float(v)!r}]){comment}")
        elif len(sh) == 1:
            w(f"{md_py}.add_initialized_data({name!r}, {[float(x) for x in v]!r}){comment}")
        else:                       # a matrix: its components by columns, and its sizes
            cols = [float(x) for x in v.flatten(order="F")]
            w(f"{md_py}.add_initialized_data({name!r}, {cols!r}, {list(sh)!r})"
              f"  # {P.format_value(v)}{comment.replace('  # ', ', ')}")


def _piecewise(c: Ctx, name: str, pieces: list[tuple[str, object, str]], what: str, w: ScriptWriter,
               kind: str = M.SCALAR) -> None:
    """`name` defined by (selection, value, comment) pieces; the last one wins.

    Numbers give finite element data (discontinuous, per element). With an
    expression, `name` is a macro instead, sum of the expressions times the
    indicators of where each one applies: it may then depend on the
    coordinates and on the variables (a conductivity depending on T).
    Vectors and matrices (kind) are always macros."""
    w("")
    py = f"{c.py}_{ident(name)}"
    numeric = kind == M.SCALAR and all(isinstance(v, (int, float)) for _, v, _ in pieces)
    w(f"covered = np.zeros({c.mf_data}.nbdof(), bool)")
    if numeric:
        w(f"{py} = np.zeros({c.mf_data}.nbdof())")
    parts = []
    for j, (selection, value, comment) in enumerate(reversed(pieces)):
        k = len(pieces) - j
        w(f"dofs = np.setdiff1d(on_region({c.mf_data}, {c.rg(selection)}), np.flatnonzero(covered))"
          f"  # {comment}")
        if numeric:
            w(f"{py}[dofs] = {float(value)!r}")
        else:
            chi = f"chi_{ident(name)}_{k}"
            w(f"{chi} = np.zeros({c.mf_data}.nbdof())")
            w(f"{chi}[dofs] = 1.0")
            w(f"{c.py}.add_initialized_fem_data({chi!r}, {c.mf_data}, {chi})")
            text = gwfl_kind(value, kind)
            parts.insert(0, text if len(pieces) == 1 and selection == M.ALL else f"{chi}*{text}")
        w("covered[dofs] = True")
    w("if not covered.all():")
    w(f"    raise RuntimeError(\"{what} '{name}' of model {c.md['name']} is undefined on part of the domain\")")
    if numeric:
        w(f"{c.py}.add_initialized_fem_data({name!r}, {c.mf_data}, {py})")
    else:
        w(f"{c.py}.add_macro({name!r}, {' + '.join(parts)!r})")


def _fields(c: Ctx, w: ScriptWriter) -> None:
    for f in M.model_fields(c.model, c.md):
        pieces = [(v["selection"], v["value"], v["selection"]) for v in f.get("values", [])]
        _piecewise(c, f["name"], pieces, "field", w, M.field_kind(f))


def _properties(c: Ctx, w: ScriptWriter) -> None:
    """Each property of the modules becomes discontinuous finite element data,
    defined per selection: plain 'k' can then be used in any expression. A
    property is a data of the model, shared by its modules (rho for the heat
    and the elasticity): declared once, by a module that uses it if any."""
    done = set()
    used = [(mod, prop) for mod in c.md["modules"] for prop in M.used_properties(c.model, c.md, mod)]
    given = [(mod, prop) for mod in c.md["modules"] for prop in M.spec_of(mod)["properties"]
             if mod["properties"].get(prop)]
    for mod, prop in used + given:
        name = M.data_name(mod, prop)
        if name not in done:
            done.add(name)
            pieces = []
            for pc in mod["properties"].get(prop, []):
                if "material" in pc:
                    mat = M.material(c.model, pc["material"])
                    pieces.append((pc["selection"], mat["properties"][prop],
                                   f"{pc['selection']}: {pc['material']}"))
                else:
                    pieces.append((pc["selection"], pc["value"], pc["selection"]))
            _piecewise(c, name, pieces, "property", w, M.property_kind(mod, prop))


# ---------------------------------------------------------------- modules
#
# Each module provides functions writing script lines (c: Ctx, mod: dict,
# i: index of the module, w):
#   declare : macros (also used by gwfl.py to check the expressions)
#   setup   : terms and conditions
#   post    : results entries and fields exported to VTU (list of
#             (mf, values, name) Python expressions)

def _heat_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u = mod["variable"]
    w(f"{c.py}.add_macro('q', '-k*Grad_{u}')  # heat flux vector")


def _term(c: Ctx, w: ScriptWriter, expr: str, rg: str | None = None) -> None:
    """A term of the weak formulation (linear if GetFEM accepts it as such)."""
    w(f"LINEAR[{c.md['name']!r}] &= add_term({c.py}, {c.mim}, {expr!r}" + (f", {rg})" if rg else ")"))


def _source(c: Ctx, w: ScriptWriter, expr: str, rg: str | None = None) -> None:
    """A source (a right-hand side): a term, not a source term of GetFEM, so
    that it may depend on the unknowns (f(T), a coupling: its tangent; still
    linear when it is affine)."""
    _term(c, w, "-(" + expr + ")", rg)


def _heat_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md = mod["variable"], c.py
    w(f"# -div(k grad {u}) = f")
    w(f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, 'k*Grad_{u}.Grad_Test_{u}')")
    for src in mod["sources"]:
        _source(c, w, gwfl(src["value"]) + "*Test_" + u, c.rg(src["selection"]))
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] == "temperature":
            data = f"{u}_D{i}_{j}"
            mf = c.mfs[u]
            w(f"# Imposed temperature on {bc['selection']}")
            c.fem_data(w, data, mf, gwfl(bc["value"]))
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
        elif bc["type"] == "heat_flux":
            w(f"# Imposed incoming flux on {bc['selection']}: k grad {u}.n = q")
            _source(c, w, gwfl(bc["value"]) + "*Test_" + u, rg)
        elif bc["type"] == "convection":
            h, text = gwfl(bc["h"]), gwfl(bc["T_ext"])
            w(f"# Convection on {bc['selection']}: -k grad {u}.n = h ({u} - T_ext)")
            _term(c, w, h + "*" + u + "*Test_" + u, rg)
            _source(c, w, h + "*" + text + "*Test_" + u, rg)


def _heat_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    u, md = mod["variable"], c.py
    w(f"R['min_{u}'] = float({md}.variable({u!r}).min())")
    w(f"R['max_{u}'] = float({md}.variable({u!r}).max())")
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_flux = gf.MeshFem({c.m}, {c.m}.dim())")
    w(f"mf_flux.set_classical_discontinuous_fem({deg})")
    w(f"flux = {md}.interpolation('q', mf_flux)")
    return ["mf_flux", "flux", "'heat_flux'"]


EPS0 = 8.8541878128e-12     # the permittivity of vacuum (F/m, CODATA 2018)


def _electrostatics_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md = mod["variable"], c.py
    w(f"{md}.add_initialized_data('eps0', [{EPS0!r}])  # the permittivity of vacuum (F/m)")
    w(f"{md}.add_macro('E_field', '-Grad_{u}')  # the electric field")
    w(f"{md}.add_macro('D_field', 'eps0*eps_r*E_field')  # the electric displacement")


def _electrostatics_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md = mod["variable"], c.py
    w(f"# -div(eps_r grad {u}) = rho_v/eps0 (the equation divided by eps0: a matrix of order 1)")
    _term(c, w, f"(eps_r*Grad_{u}).Grad_Test_{u}")
    for src in mod["sources"]:
        _source(c, w, "(" + gwfl(src["value"]) + ")/eps0*Test_" + u, c.rg(src["selection"]))
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] == "potential":
            data = f"{u}_D{i}_{j}"
            w(f"# Imposed potential on {bc['selection']}")
            c.fem_data(w, data, c.mfs[u], gwfl(bc["value"]))
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
        elif bc["type"] == "ground":
            w(f"# Ground on {bc['selection']}: {u} = 0")
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg})")
            c.dirichlet.setdefault(u, []).append((rg, None))
        elif bc["type"] == "surface_charge":
            w(f"# Surface charge on {bc['selection']}: -D.n = sigma_s")
            _source(c, w, "(" + gwfl(bc["value"]) + ")/eps0*Test_" + u, rg)
        elif bc["type"] == "floating":
            vf, lam = f"{u}_float{i}_{j}", f"{u}_lambda{i}_{j}"
            w(f"# Floating conductor on {bc['selection']}: {u} = {vf} (one unknown constant, by a multiplier "
              f"{lam} = D.n/eps0), its total charge -int D.n = Q")
            w(f"{md}.add_variable({vf!r}, 1)")
            w(f"{md}.add_filtered_fem_variable({lam!r}, {c.mfs[u]}, {rg})")
            w(f"area = gf.asm_generic({c.mim}, 0, '1', {rg}, {md})")
            _term(c, w, f"{lam}*Test_{u} + ({u} - {vf})*Test_{lam} - {lam}*Test_{vf}", rg)
            q = gwfl(bc["charge"])
            w(f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, '-(({q})/eps0/' + repr(area) + '*Test_{vf})', "
              f"{rg})   # (the charge Q spread on the boundary)")


def _electrostatics_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    u, md = mod["variable"], c.py
    w(f"R['min_{u}'] = float({md}.variable({u!r}).min())")
    w(f"R['max_{u}'] = float({md}.variable({u!r}).max())")
    w(f"R['electric_energy'] = float(gf.asm_generic({c.mim}, 0, '0.5*D_field.E_field', -1, {md}))")
    conductors = [(j, bc) for j, bc in enumerate(mod["conditions"], start=1)
                  if bc["type"] in ("potential", "ground", "floating")]
    if conductors:
        w("# The charge of each conductor, Q = -int_Gamma D.n (n: the outward normal of the domain)")
        sources = [(gwfl(src["value"]), c.rg(src["selection"])) for src in mod["sources"]]
        sources += [(gwfl(bc["value"]), c.rg(bc["selection"])) for bc in mod["conditions"]
                    if bc["type"] == "surface_charge"]
        _conductor_charges(c, mod, i, w, conductors, f"eps0*eps_r*Grad_{u}", sources, "charges", "floating")
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_E = gf.MeshFem({c.m}, {c.m}.dim())")
    w(f"mf_E.set_classical_discontinuous_fem({deg})")
    w(f"E_field = {md}.interpolation('E_field', mf_E)")
    w(f"D_field = {md}.interpolation('D_field', mf_E)")
    return ["mf_E", "E_field", "'electric_field'", "mf_E", "D_field", "'electric_displacement'"]


def _conductor_charges(c: Ctx, mod: dict, i: int, w: ScriptWriter, conductors, flux: str, sources,
                       key: str, unknown: str) -> None:
    """The charge (current) of each conductor, from the equation tested by
    phi, 1 on its nodes and 0 elsewhere: int flux.grad phi - int sources phi
    (as accurate as the energy; the flux on the boundary less)."""
    u, md, mf = mod["variable"], c.py, c.mfs[mod["variable"]]
    w(f"R[{key!r}], R['potentials'] = {{}}, {{}}")
    w(f"{md}.add_initialized_fem_data('{u}__phi', {mf}, np.zeros({mf}.nbdof()))")
    for j, bc in conductors:
        sel = bc["selection"]
        w(f"phi = np.zeros({mf}.nbdof())")
        w(f"phi[{mf}.basic_dof_on_region({c.rg(sel)})] = 1.0")
        w(f"{md}.set_variable('{u}__phi', phi)")
        w(f"Q = gf.asm_generic({c.mim}, 0, '({flux}).Grad_{u}__phi', -1, {md})")
        for expr, rg in sources:
            w(f"Q -= gf.asm_generic({c.mim}, 0, '({expr})*{u}__phi', {rg}, {md})")
        w(f"R[{key!r}][{sel!r}] = float(Q)")
        if bc["type"] == unknown:
            w(f"R['potentials'][{sel!r}] = float({md}.variable('{u}_float{i}_{j}')[0])")


def _currents_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md = mod["variable"], c.py
    w(f"{md}.add_macro('E_field', '-Grad_{u}')  # the electric field")
    w(f"{md}.add_macro('J_field', 'sigma_e*E_field')  # the current density")
    w(f"{md}.add_macro('Q_joule', 'J_field.E_field')  # the Joule heat (W/m3)")


def _heat_of(c: Ctx) -> dict | None:
    return next((m for m in c.md["modules"] if m["type"] == "heat_conduction"), None)


def _currents_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md = mod["variable"], c.py
    w(f"# -div(sigma_e grad {u}) = Q_j, divided by a mean conductivity sigma_ref (a matrix of order 1: the")
    w("# conductivities of metals, 1e7 S/m, would bring the residual to the round-off)")
    w(f"sigma_ref = gf.asm_generic({c.mim}, 0, 'Trace(sigma_e*Id(meshdim))/meshdim', -1, {md}) / "
      f"gf.asm_generic({c.mim}, 0, '1', -1, {md})")
    w("sigma_ref = sigma_ref if np.isfinite(sigma_ref) and sigma_ref > 0 else 1.0")
    w(f"{md}.add_initialized_data('sigma_ref', [sigma_ref])")
    _term(c, w, f"(sigma_e/sigma_ref*Grad_{u}).Grad_Test_{u}")
    for src in mod["sources"]:
        _source(c, w, "(" + gwfl(src["value"]) + ")/sigma_ref*Test_" + u, c.rg(src["selection"]))
    if mod.get("joule_heating") == "heat_conduction" and _heat_of(c) is not None:
        T = _heat_of(c)["variable"]
        w(f"# the Joule heat, a source of the heat conduction: J.E")
        _source(c, w, f"Q_joule*Test_{T}")
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] == "potential":
            data = f"{u}_D{i}_{j}"
            w(f"# Imposed potential on {bc['selection']}")
            c.fem_data(w, data, c.mfs[u], gwfl(bc["value"]))
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
        elif bc["type"] == "ground":
            w(f"# Ground on {bc['selection']}: {u} = 0")
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg})")
            c.dirichlet.setdefault(u, []).append((rg, None))
        elif bc["type"] == "current_density":
            w(f"# Normal current density entering on {bc['selection']}: -J.n = j_n")
            _source(c, w, "(" + gwfl(bc["value"]) + ")/sigma_ref*Test_" + u, rg)
        elif bc["type"] == "terminal":
            vt, lam = f"{u}_float{i}_{j}", f"{u}_lambda{i}_{j}"
            w(f"# Terminal on {bc['selection']}: {u} = {vt} (one unknown constant, by a multiplier "
              f"{lam}), its total current entering -int J.n = I")
            w(f"{md}.add_variable({vt!r}, 1)")
            w(f"{md}.add_filtered_fem_variable({lam!r}, {c.mfs[u]}, {rg})")
            w(f"area = gf.asm_generic({c.mim}, 0, '1', {rg}, {md})")
            _term(c, w, f"{lam}*Test_{u} + ({u} - {vt})*Test_{lam} - {lam}*Test_{vt}", rg)
            q = gwfl(bc["current"])
            w(f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, '-(({q})/sigma_ref/' + repr(area) + "
              f"'*Test_{vt})', "
              f"{rg})   # (the current I spread on the boundary)")


def _currents_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    u, md = mod["variable"], c.py
    w(f"R['min_{u}'] = float({md}.variable({u!r}).min())")
    w(f"R['max_{u}'] = float({md}.variable({u!r}).max())")
    w(f"R['joule_power'] = float(gf.asm_generic({c.mim}, 0, 'Q_joule', -1, {md}))")
    conductors = [(j, bc) for j, bc in enumerate(mod["conditions"], start=1)
                  if bc["type"] in ("potential", "ground", "terminal")]
    if conductors:
        w("# The current entering by each electrode, I = -int_Gamma J.n (n: the outward normal of the domain)")
        sources = [(gwfl(src["value"]), c.rg(src["selection"])) for src in mod["sources"]]
        sources += [(gwfl(bc["value"]), c.rg(bc["selection"])) for bc in mod["conditions"]
                    if bc["type"] == "current_density"]
        _conductor_charges(c, mod, i, w, conductors, f"sigma_e*Grad_{u}", sources, "currents", "terminal")
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_E = gf.MeshFem({c.m}, {c.m}.dim())")
    w(f"mf_E.set_classical_discontinuous_fem({deg})")
    w(f"mf_Q = gf.MeshFem({c.m}, 1)")
    w(f"mf_Q.set_classical_discontinuous_fem({deg})")
    w(f"E_field = {md}.interpolation('E_field', mf_E)")
    w(f"J_field = {md}.interpolation('J_field', mf_E)")
    w(f"Q_joule = {md}.interpolation('Q_joule', mf_Q)")
    return ["mf_E", "E_field", "'electric_field'", "mf_E", "J_field", "'current_density'",
            "mf_Q", "Q_joule", "'joule_heat'"]


MU0 = 1.25663706212e-6     # the permeability of vacuum (H/m, CODATA 2018)
ROT = "[0, 1; -1, 0]"      # curl(a e_z) = ROT grad a


def _magneto_first(c: Ctx, mod: dict, w: ScriptWriter) -> None:
    """Before the properties: mu_r may depend on |B|."""
    u, md = mod["variable"], c.py
    w(f"{md}.add_initialized_data('mu_0', [{MU0!r}])  # the permeability of vacuum (H/m)")
    w(f"{md}.add_macro('B_field', '{ROT}*Grad_{u}')  # B = curl({u} e_z) = (d{u}/dy, -d{u}/dx)")
    w(f"{md}.add_macro('B_norm', 'sqrt(Norm_sqr(B_field) + 1e-24)')  # |B| (derivable at 0)")


def _magneto_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    md = c.py
    w(f"{md}.add_macro('H_field', '(B_field - B_r)/(mu_0*mu_r)')  # the magnetic field")
    w(f"{md}.add_macro('T_maxwell', '((B_field@B_field) - 0.5*Norm_sqr(B_field)*Id(meshdim))/mu_0')"
      "  # the Maxwell stress (in the air)")


def _magneto_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md = mod["variable"], c.py
    w(f"# curl H = J_z: -div((grad {u} - B_r^perp)/mu_r) = mu_0 J_z (divided by 1/mu_0: a matrix of order 1)")
    _term(c, w, f"(Grad_{u}/mu_r).Grad_Test_{u}")
    if not _is_zero(mod["properties"].get("B_r", [])):
        w("# the permanent magnets, H = (B - B_r)/(mu_0 mu_r)")
        _source(c, w, f"(B_r/mu_r).({ROT}*Grad_Test_{u})")
    for src in mod["sources"]:
        _source(c, w, f"mu_0*{gwfl(src['value'])}*Test_{u}", c.rg(src["selection"]))
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] == "potential":
            data = f"{u}_D{i}_{j}"
            w(f"# Imposed potential on {bc['selection']}")
            c.fem_data(w, data, c.mfs[u], gwfl(bc["value"]))
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
        elif bc["type"] == "flux_line":
            w(f"# Flux line on {bc['selection']}: {u} = 0 (B tangent)")
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg})")
            c.dirichlet.setdefault(u, []).append((rg, None))
        elif bc["type"] == "surface_current":
            w(f"# Surface current on {bc['selection']}: -n x H = K_z (no field outside)")
            _source(c, w, f"mu_0*{gwfl(bc['value'])}*Test_{u}", rg)


def _magneto_parts(mod: dict) -> list[str]:
    """The domain selections of the properties, the sources and the conditions
    on domains of a module (but all)."""
    on_domains = M.spec_of(mod).get("domain_conditions", ())
    sels = [pc["selection"] for pcs in mod["properties"].values() for pc in pcs]
    sels += [src["selection"] for src in mod["sources"]]
    sels += [bc["selection"] for bc in mod["conditions"] if bc["type"] in on_domains]
    return [s for k, s in enumerate(sels) if s != M.ALL and s not in sels[:k]]


def _maxwell_forces(c: Ctx, mod: dict, w: ScriptWriter) -> None:
    """The force and the torque on each part (_magneto_parts), from the
    macro T_maxwell."""
    u, md, mf = mod["variable"], c.py, c.mfs[mod["variable"]]
    parts = _magneto_parts(mod)
    if not parts:
        return
    phi, rg = f"{u}__phi", f"RG_{ident(c.mesh)}[sel]"
    w("# The force and the torque (about the origin) on each part, by the Maxwell stress of the air on")
    w("# the layer of elements around it: F = -int T_maxwell grad phi, phi 1 on the nodes of the part")
    w("# and 0 elsewhere (the part surrounded by air)")
    w("try:      # (in time: added at the first saved time)")
    w(f"    {md}.variable({phi!r})")
    w("except RuntimeError:")
    w(f"    {md}.add_initialized_fem_data({phi!r}, {mf}, np.zeros({mf}.nbdof()))")
    w("R['forces'], R['torques'] = {}, {}")
    w(f"for sel in {parts!r}:")
    w(f"    phi = np.zeros({mf}.nbdof())")
    w(f"    phi[{mf}.basic_dof_on_region({rg})] = 1.0")
    w(f"    {md}.set_variable({phi!r}, phi)")
    w(f"    R['forces'][sel] = [-float(gf.asm_generic({c.mim}, 0, f'(T_maxwell*Grad_{phi})({{k}})', -1, "
      f"{md})) for k in (1, 2)]")
    w(f"    R['torques'][sel] = -float(gf.asm_generic({c.mim}, 0, 'X(1)*(T_maxwell*Grad_{phi})(2) "
      f"- X(2)*(T_maxwell*Grad_{phi})(1)', -1, {md}))")


def _magneto_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    u, md = mod["variable"], c.py
    w(f"R['min_{u}'] = float({md}.variable({u!r}).min())")
    w(f"R['max_{u}'] = float({md}.variable({u!r}).max())")
    w(f"R['magnetic_energy'] = float(gf.asm_generic({c.mim}, 0, '0.5*H_field.B_field', -1, {md}))")
    rg = f"RG_{ident(c.mesh)}[sel]"
    coils = list(dict.fromkeys(src["selection"] for src in mod["sources"]))
    if coils:
        w(f"R['mean_{u}'] = {{}}  # the mean of {u} on each source domain (the flux between two of them)")
        w(f"for sel in {coils!r}:")
        w(f"    R['mean_{u}'][sel] = float(gf.asm_generic({c.mim}, 0, '{u}', {rg}, {md}) / "
          f"gf.asm_generic({c.mim}, 0, '1', {rg}, {md}))")
    _maxwell_forces(c, mod, w)
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_B = gf.MeshFem({c.m}, {c.m}.dim())")
    w(f"mf_B.set_classical_discontinuous_fem({deg})")
    w(f"B_field = {md}.interpolation('B_field', mf_B)")
    w(f"H_field = {md}.interpolation('H_field', mf_B)")
    return ["mf_B", "B_field", "'magnetic_flux_density'", "mf_B", "H_field", "'magnetic_field'"]


def _eddy_first(c: Ctx, mod: dict, w: ScriptWriter) -> None:
    """Before the properties: mu_r may depend on |B|."""
    ur, ui, md = mod["variable"], mod["imaginary"], c.py
    w(f"{md}.add_initialized_data('mu_0', [{MU0!r}])  # the permeability of vacuum (H/m)")
    w(f"{md}.add_macro('B_re', '{ROT}*Grad_{ur}')  # B = curl(A e_z): its real and imaginary parts")
    w(f"{md}.add_macro('B_im', '{ROT}*Grad_{ui}')")
    w(f"{md}.add_macro('B_norm', 'sqrt(Norm_sqr(B_re) + Norm_sqr(B_im) + 1e-24)')  # |B| (its amplitude)")


def _eddy_conductors(mod: dict) -> list[tuple[int, dict]]:
    return [(j, bc) for j, bc in enumerate(mod["conditions"], start=1) if bc["type"] == "conductor"]


def _eddy_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    ur, ui, md = mod["variable"], mod["imaginary"], c.py
    w(f"{md}.add_macro('omega', '2*pi*({gwfl(mod['frequency'])})')  # the angular frequency (rad/s)")
    e_re, e_im = [f"omega*{ui}"], [f"-omega*{ur}"]
    conductors = _eddy_conductors(mod)
    if conductors:
        mf = f"mf_chi_{ident(c.md['name'])}"
        w("# The conductors: U, their voltage per unit length (real and imaginary parts), chi, their indicator")
        w(f"{mf} = gf.MeshFem({c.m}, 1)")
        w(f"{mf}.set_classical_discontinuous_fem(0)")
        for j, bc in conductors:
            U, chi = f"{ur}_U{j}", f"{ur}_chi{j}"
            w(f"chi = np.zeros({mf}.nbdof())")
            w(f"chi[{mf}.basic_dof_on_region({c.rg(bc['selection'])})] = 1.0")
            w(f"{md}.add_initialized_fem_data({chi!r}, {mf}, chi)")
            w(f"{md}.add_variable({U!r}, 2)")
            e_re.append(f"{U}(1)*{chi}")
            e_im.append(f"{U}(2)*{chi}")
    w(f"{md}.add_macro('E_re', '{' + '.join(e_re)}')  # E = -i omega A + U (V/m)")
    w(f"{md}.add_macro('E_im', '{' + '.join(e_im)}')")
    w(f"{md}.add_macro('Q_joule', '0.5*sigma_e*(sqr(E_re) + sqr(E_im))')  # the mean Joule heat (W/m3)")
    w(f"{md}.add_macro('T_maxwell', '((B_re@B_re) + (B_im@B_im) - 0.5*(Norm_sqr(B_re) + Norm_sqr(B_im))"
      "*Id(meshdim))/(2*mu_0)')  # the mean Maxwell stress (in the air)")


def _eddy_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    ur, ui, md = mod["variable"], mod["imaginary"], c.py
    w("# -div(grad A/mu_r) = mu_0 (J_s + sigma_e E), E = -i omega A + U, A = Ar + i Ai: its real and")
    w("# imaginary parts (multiplied by mu_0: a matrix of order 1)")
    _term(c, w, f"(Grad_{ur}/mu_r).Grad_Test_{ur} - mu_0*sigma_e*E_re*Test_{ur}")
    _term(c, w, f"(Grad_{ui}/mu_r).Grad_Test_{ui} - mu_0*sigma_e*E_im*Test_{ui}")
    for src in mod["sources"]:
        rg = c.rg(src["selection"])
        if _is_zero([{"value": src.get("phase", 0.0)}]):
            _source(c, w, f"mu_0*{gwfl(src['value'])}*Test_{ur}", rg)
        else:                            # J_z e^(i phase)
            phase = f"({gwfl(src['phase'])})*pi/180"
            _source(c, w, f"mu_0*{gwfl(src['value'])}*(cos({phase})*Test_{ur} + sin({phase})*Test_{ui})", rg)
    if mod.get("joule_heating") == "heat_conduction" and _heat_of(c) is not None:
        w("# the mean Joule heat, a source of the heat conduction")
        _source(c, w, f"Q_joule*Test_{_heat_of(c)['variable']}")
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] in ("potential", "flux_line"):
            w(f"# {'Imposed potential' if bc['type'] == 'potential' else 'Flux line'} on {bc['selection']}: "
              f"{ur} = {gwfl(bc.get('value', 0))}, {ui} = 0")
            data = None
            if bc["type"] == "potential":
                data = f"{ur}_D{i}_{j}"
                c.fem_data(w, data, c.mfs[ur], gwfl(bc["value"]))
            w(f"{md}.add_Dirichlet_condition_with_simplification({ur!r}, {rg}{', ' + repr(data) if data else ''})")
            w(f"{md}.add_Dirichlet_condition_with_simplification({ui!r}, {rg})")
            c.dirichlet.setdefault(ur, []).append((rg, data))
            c.dirichlet.setdefault(ui, []).append((rg, None))
        elif bc["type"] == "surface_current":
            w(f"# Surface current on {bc['selection']}: -n x H = K_z (no field outside)")
            _source(c, w, f"mu_0*{gwfl(bc['value'])}*Test_{ur}", rg)
        elif bc["type"] == "conductor":
            U, S = f"{ur}_U{j}", f"{ur}_S{j}"
            w(f"# Conductor {bc['selection']}: its net current int sigma_e E = I e^(i phase)")
            w(f"{md}.add_initialized_data({S!r}, [gf.asm_generic({c.mim}, 0, '1', {rg}, {md})])")
            _term(c, w, f"mu_0*sigma_e*(E_re*Test_{U}(1) + E_im*Test_{U}(2))", rg)
            phase = f"({gwfl(bc['phase'])})*pi/180"
            _source(c, w, f"mu_0*({gwfl(bc['current'])})/{S}*(cos({phase})*Test_{U}(1) + sin({phase})*Test_{U}(2))",
                    rg)


def _eddy_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    ur, md = mod["variable"], c.py
    for u in (ur, mod["imaginary"]):
        w(f"R['min_{u}'] = float({md}.variable({u!r}).min())")
        w(f"R['max_{u}'] = float({md}.variable({u!r}).max())")
    w(f"R['joule_power'] = float(gf.asm_generic({c.mim}, 0, 'Q_joule', -1, {md}))  # (W/m)")
    conductors = _eddy_conductors(mod)
    if conductors:
        w("# Each conductor: its voltage per unit length U, its losses; with a current, its impedance U/I")
        w("R['conductors'] = {}")
        for j, bc in conductors:
            rg = c.rg(bc["selection"])
            w(f"U = {md}.variable('{ur}_U{j}')")
            w(f"I = complex(*(gf.asm_generic({c.mim}, 0, f'sigma_e*E_{{p}}', {rg}, {md}) for p in ('re', 'im')))")
            w(f"cond = {{'U': [float(U[0]), float(U[1])], "
              f"'losses': float(gf.asm_generic({c.mim}, 0, 'Q_joule', {rg}, {md}))}}")
            w("if abs(I) > 0:")
            w(f"    Z = complex(U[0], U[1]) / I")
            w(f"    omega = gf.asm_generic({c.mim}, 0, 'omega', {rg}, {md}) / {md}.variable('{ur}_S{j}')[0]")
            w("    cond.update(resistance=Z.real, inductance=Z.imag / omega)")
            w(f"R['conductors'][{bc['selection']!r}] = cond")
    _maxwell_forces(c, mod, w)
    deg = max(int(c.var(ur).get("degree", 1)) - 1, 0)
    w(f"mf_B = gf.MeshFem({c.m}, {c.m}.dim())")
    w(f"mf_B.set_classical_discontinuous_fem({deg})")
    w(f"mf_Q = gf.MeshFem({c.m}, 1)")
    w(f"mf_Q.set_classical_discontinuous_fem({deg})")
    out = []
    for name, (expr, kind) in M.MODULE_SPECS["eddy_currents"]["exports"].items():
        mf = "mf_B" if kind == M.VECTOR else "mf_Q"
        w(f"{name} = {md}.interpolation({expr!r}, {mf})")
        out += [mf, name, repr(name)]
    return out


def _expansion_of(c: Ctx, u: str) -> dict | None:
    return next((m for m in c.md["modules"] if m["type"] == "thermal_expansion"
                 and m["displacement"] == u), None)


def _elasticity_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md, dim = mod["variable"], c.py, c.dim
    plane = mod.get("plane", "strain")
    w("# Lame coefficients from E and nu")
    w(f"{md}.add_macro('mu_L', 'E/(2*(1+nu))')")
    if dim == 2 and plane == "stress":
        w(f"{md}.add_macro('lambda_L', 'E*nu/(1-sqr(nu))')  # plane stress")
    else:
        w(f"{md}.add_macro('lambda_L', 'E*nu/((1+nu)*(1-2*nu))')"
          f"{'  # plane strain' if dim == 2 else ''}")
    w(f"{md}.add_macro('eps', 'Sym(Grad_{u})')")
    exp = _expansion_of(c, u)
    if exp is not None:
        beta = "2*lambda_L+2*mu_L" if dim == 2 and plane == "stress" else \
            "lambda_L+2*mu_L" if dim == 1 else "3*lambda_L+2*mu_L"
        w("# Thermal expansion: sigma = lambda tr(eps) I + 2 mu eps - beta alpha (T - T_ref) I")
        w(f"{md}.add_macro('beta_L', {beta!r})")
        w(f"{md}.add_macro('theta_L', {'alpha*(' + exp['temperature'] + ' - ' + gwfl(exp['T_ref']) + ')'!r})")
        w(f"{md}.add_macro('sigma', 'lambda_L*Trace(eps)*Id(meshdim) + 2*mu_L*eps "
          f"- beta_L*theta_L*Id(meshdim)')")
    else:
        w(f"{md}.add_macro('sigma', 'lambda_L*Trace(eps)*Id(meshdim) + 2*mu_L*eps')")
    if dim == 3:
        w(f"{md}.add_macro('von_mises', 'sqrt(3/2)*Norm(Deviator(sigma))')")
    elif dim == 2:
        szz = "0" if plane == "stress" else \
            ("lambda_L*Trace(eps) - beta_L*theta_L" if exp is not None else "lambda_L*Trace(eps)")
        w(f"{md}.add_macro('sigma_zz', {szz!r})  # out-of-plane stress")
        w(f"{md}.add_macro('von_mises', 'sqrt(0.5*(sqr(sigma(1,1)-sigma(2,2)) + sqr(sigma(2,2)-sigma_zz)"
          " + sqr(sigma_zz-sigma(1,1))) + 3*sqr(sigma(1,2)))')")
    else:
        w(f"{md}.add_macro('von_mises', 'abs(sigma(1,1))')")
    if any(bc["type"] == "roller" for bc in mod["conditions"]):
        w("# Roller conditions use Nitsche's method: no extra unknown, so they can share")
        w("# nodes with other displacement conditions. GetFEM's penalty is 1/(gamma0*h).")
        w(f"{md}.add_initialized_data('nitsche_gamma0', "
          f"[1e-2 / np.max(np.abs({md}.interpolation('E', {c.mf_data})))])")


def _elasticity_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, md, dim = mod["variable"], c.py, c.dim
    w(f"# -div sigma({u}) = f")
    w(f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, 'sigma:Grad_Test_{u}')")
    for src in mod["sources"]:
        _source(c, w, gwfl_vec(src["value"], dim) + ".Test_" + u, c.rg(src["selection"]))
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] == "fixed":
            w(f"# Fixed on {bc['selection']}: {u} = 0")
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg})")
            c.dirichlet.setdefault(u, []).append((rg, None))
        elif bc["type"] == "displacement":
            data = f"{u}_D{i}_{j}"
            mf = c.mfs[u]
            w(f"# Imposed displacement on {bc['selection']}")
            c.fem_data(w, data, mf, gwfl_vec(bc["value"], dim))
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
        elif bc["type"] == "roller":
            w(f"# Roller on {bc['selection']}: {u}.n = 0, free tangential displacement")
            w(f"{md}.add_normal_Dirichlet_condition_with_Nitsche_method({c.mim}, {u!r}, 'sigma*Normal', "
              f"'nitsche_gamma0', {rg}, 1.0)")
        elif bc["type"] == "traction":
            w(f"# Surface traction on {bc['selection']}: sigma.n = g")
            _source(c, w, gwfl_vec(bc["value"], dim) + ".Test_" + u, rg)
        elif bc["type"] == "pressure":
            w(f"# Pressure on {bc['selection']}: sigma.n = -p n")
            _source(c, w, "-" + gwfl(bc["value"]) + "*(Normal.Test_" + u + ")", rg)


def _elasticity_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    u, md = mod["variable"], c.py
    w(f"R['max_displacement'] = float(np.max(np.linalg.norm({md}.variable({u!r}).reshape(-1, {c.m}.dim()), axis=1)))")
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_vm = gf.MeshFem({c.m}, 1)")
    w(f"mf_vm.set_classical_discontinuous_fem({deg})")
    w(f"von_mises = {md}.interpolation('von_mises', mf_vm)")
    w("R['max_von_mises'] = float(von_mises.max())")
    w(f"R['warp'] = {u!r}")
    return ["mf_vm", "von_mises", "'von_mises'"]


def _flow_stab(c: Ctx, mod: dict) -> dict | None:
    """The pieces of the SUPG/PSPG/grad-div stabilization (None: without):
    h the size of the elements (over the degree of the velocity), the
    weights of the residual for the tests of the velocity (SUPG) and of the
    pressure (PSPG), the grad-div coefficient."""
    if mod.get("stabilization", "none") == "none":
        return None
    u, p = mod["variable"], mod["pressure"]
    k = int(c.var(u).get("degree", 1))
    h = "element_size" if k == 1 else f"(element_size/{k})"
    stokes = mod.get("convection") == "stokes"
    return {"h": h, "k": k, "stokes": stokes, "timed": c.transient and M.in_time(c.model, c.md, mod),
            "supg": None if stokes else (lambda v: f"rho*(Grad_{v}*{u})"),
            "pspg": f"Grad_Test_{p}", "graddiv": f"sqr({h})/(4*meshdim*tau_flow)"}


def _flow_heat(c: Ctx, mod: dict) -> dict | None:
    """The heat conduction module convected by the flow (None: none)."""
    if mod.get("heat", "none") == "none":
        return None
    return _heat_of(c)


def _flow_forces_of(c: Ctx, mod: dict) -> list[tuple[str, str | None]]:
    """The volume forces of a flow: (vector expression, region or None: the
    whole domain), its sources and the buoyancy -rho beta (T - T_ref) g."""
    out = [(gwfl_vec(src["value"], c.dim), c.rg(src["selection"])) for src in mod["sources"]]
    heat = _flow_heat(c, mod)
    if mod.get("heat") == "boussinesq" and heat is not None:
        out.append((f"(-rho*beta*({heat['variable']} - ({gwfl(mod['T_ref'])})))*{gwfl_vec(mod['gravity'], c.dim)}",
                    None))
    return out


def _turbulent(mod: dict) -> bool:
    return mod.get("turbulence", "none") != "none"


def _flow_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, p, md = mod["variable"], mod["pressure"], c.py
    w(f"{md}.add_macro('strain_rate', 'Sym(Grad_{u})')")
    if _turbulent(mod):
        _turbulence_declare(c, mod, w)
    else:
        w(f"{md}.add_macro('mu_eff', 'mu')")
    w(f"{md}.add_macro('sigma_f', '-{p}*Id(meshdim) + 2*mu_eff*strain_rate')  # the stress of the fluid")
    if c.dim == 3:
        w(f"{md}.add_macro('vorticity', '[Grad_{u}(3,2)-Grad_{u}(2,3), Grad_{u}(1,3)-Grad_{u}(3,1), "
          f"Grad_{u}(2,1)-Grad_{u}(1,2)]')  # curl {u}")
    else:
        w(f"{md}.add_macro('vorticity', 'Grad_{u}(2,1)-Grad_{u}(1,2)')  # curl {u} (along z)")
    if any(bc["type"] == "slip" for bc in mod["conditions"]) and not _turbulent(mod):
        w("# Slip conditions use Nitsche's method (GetFEM's penalty: 1/(gamma0*h))")
        w(f"{md}.add_initialized_data('nitsche_gamma0_f', "
          f"[1e-2 / np.max(np.abs({md}.interpolation('mu', {c.mf_data})))])")
    st = _flow_stab(c, mod)
    if st is None:
        return
    h, rates = st["h"], []
    if st["timed"]:
        rates.append("4/sqr(timestep)")
    if not st["stokes"]:
        rates.append(f"4*Norm_sqr({u})/sqr({h})")
    w("# Stabilization: tau_flow = tau_M/rho, tau_M = ((2/dt)^2 + (2|u|/h)^2 + 9 (4 nu/h^2)^2)^(-1/2),")
    w(f"# h the size of the element{'' if st['k'] == 1 else ' over the degree'}; res_flow the residual of the "
      "momentum equation (f apart)")
    if rates:
        tau = f"1/sqrt(sqr(rho)*({' + '.join(rates)}) + 9*sqr(4*mu_eff/sqr({h})))"
    else:
        tau = f"sqr({h})/(12*mu_eff)"
    w(f"{md}.add_macro('tau_flow', {tau!r})")
    res = (["rho*Dot_" + u] if st["timed"] else []) + ([] if st["stokes"] else [f"rho*(Grad_{u}*{u})"]) \
        + [f"Grad_{p}"]
    if st["k"] >= 2:                         # (div 2 mu D(u), mu constant on the element)
        res.append(f"-mu_eff*(Contract(Hess_{u}, 2, 3) + Contract(Hess_{u}, 1, 2))")
    w(f"{md}.add_macro('res_flow', {' + '.join(res).replace('+ -', '- ')!r})")


def _flow_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    u, p, md, dim = mod["variable"], mod["pressure"], c.py, c.dim
    stokes = mod.get("convection") == "stokes"
    w(f"# -div sigma_f{'' if stokes else f' + rho (grad {u}) {u}'} = f, div {u} = 0")
    _term(c, w, f"2*mu_eff*strain_rate:Grad_Test_{u} - {p}*Div_Test_{u} - Div_{u}*Test_{p}")
    if not stokes:
        _term(c, w, f"rho*(Grad_{u}*{u}).Test_{u}")
    forces = _flow_forces_of(c, mod)
    if mod.get("heat") == "boussinesq":
        w("# The buoyancy (Boussinesq): -rho beta (T - T_ref) g, a volume force (the pressure without the "
          "hydrostatic part)")
    for f, rg in forces:
        _source(c, w, f"{f}.Test_{u}", rg)
    st = _flow_stab(c, mod)
    if st is not None:
        # (- grad q: the continuity equation written -div u q, so that the system is symmetric)
        weight = f"tau_flow*({st['supg'](f'Test_{u}') + ' ' if st['supg'] else ''}- {st['pspg']})"
        w(f"# Stabilization: {'SUPG, ' if st['supg'] else ''}PSPG (the residual tested by tau (rho (grad v) u "
          "- grad q)), grad-div")
        _term(c, w, f"{weight}.res_flow")
        for f, rg in forces:
            _source(c, w, f"{weight}.{f}", rg)
        _term(c, w, f"{st['graddiv']}*Div_{u}*Div_Test_{u}")
    heat = _flow_heat(c, mod)
    if heat is not None:
        _flow_heat_setup(c, mod, heat, st, w)
    if _turbulent(mod):
        _turbulence_setup(c, mod, w)
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        w("")
        if bc["type"] == "wall" and _turbulent(mod):
            _wall_function(c, mod, bc, w)
        elif bc["type"] == "wall":
            w(f"# Wall on {bc['selection']}: {u} = 0 (no-slip)")
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg})")
            c.dirichlet.setdefault(u, []).append((rg, None))
        elif bc["type"] == "velocity":
            data = f"{u}_D{i}_{j}"
            w(f"# Imposed velocity on {bc['selection']}")
            c.fem_data(w, data, c.mfs[u], gwfl_vec(bc["value"], dim))
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
            if _turbulent(mod):
                _turbulent_inlet(c, mod, i, j, bc, w)
        elif bc["type"] == "slip":
            w(f"# Slip on {bc['selection']}: {u}.n = 0, no tangential stress")
            if _turbulent(mod):
                _normal_nitsche(c, mod, rg, w)
            else:
                w(f"{md}.add_normal_Dirichlet_condition_with_Nitsche_method({c.mim}, {u!r}, 'sigma_f*Normal', "
                  f"'nitsche_gamma0_f', {rg}, 1.0)")
        elif bc["type"] == "pressure":
            w(f"# Pressure on {bc['selection']}: mu grad {u} n - {p} n = -p0 n (an outlet, the developed flow "
              "leaving freely)")
            _term(c, w, f"-mu_eff*(Grad_{u}'*Normal).Test_{u}", rg)
            _source(c, w, "-" + gwfl(bc["value"]) + "*(Normal.Test_" + u + ")", rg)
        elif bc["type"] == "traction":
            w(f"# Traction on {bc['selection']}: sigma_f.n = g")
            _source(c, w, gwfl_vec(bc["value"], dim) + ".Test_" + u, rg)
    if _closed(mod):
        lam, mf = f"{p}__level", c.mfs[p]
        w("")
        w(f"# The velocity imposed on the whole boundary: {p} only defined up to a constant, set to zero at its")
        w(f"# first node (a multiplier {lam}; a sparse constraint), its mean zero after the solve")
        w(f"{md}.add_variable({lam!r}, 1)")
        w(f"B = gf.Spmat('empty', 1, {mf}.nbdof())")
        w("B[0, 0] = 1.0")
        w(f"{md}.add_constraint_with_multipliers({p!r}, {lam!r}, B, [0.0])")


def _flow_heat_setup(c: Ctx, mod: dict, heat: dict, st: dict | None, w: ScriptWriter) -> None:
    """The heat conduction of the model convected: rho cp u.grad T; with
    the stabilization, its SUPG term tau_heat (u.grad w) (its residual),
    tau_heat = ((2/dt)^2 + (2|u|/h)^2 + 9 (4 kappa/h^2)^2)^(-1/2), kappa
    = k/(rho cp), h the size of the element over the degree of T."""
    u, T, md = mod["variable"], heat["variable"], c.py
    w("")
    w(f"# The heat convected by the flow: rho cp {u}.grad {T}")
    _term(c, w, f"rho*cp*({u}.Grad_{T})*Test_{T}")
    if _turbulent(mod):
        w("# The turbulent conductivity cp mu_t/Pr_t")
        _term(c, w, f"cp*mu_t/Pr_t*Grad_{T}.Grad_Test_{T}")
    if st is None:
        return
    k = int(c.var(T).get("degree", 1))
    h = "element_size" if k == 1 else f"(element_size/{k})"
    aniso = heat.get("conductivity") == "anisotropic"
    kappa = f"({'Trace(k)/meshdim' if aniso else 'k'}{' + cp*mu_t/Pr_t' if _turbulent(mod) else ''})/(rho*cp)"
    timed = c.transient and M.in_time(c.model, c.md, heat)
    rates = (["4/sqr(timestep)"] if timed else []) + [f"4*Norm_sqr({u})/sqr({h})"]
    w(f"# SUPG of the heat: tau_heat ({u}.grad w) (residual), tau_heat = ((2/dt)^2 + (2|u|/h)^2 "
      "+ 9 (4 kappa/h^2)^2)^(-1/2), kappa = k/(rho cp)")
    tau = f"1/sqrt({' + '.join(rates)} + 9*sqr(4*{kappa}/sqr({h})))"
    w(f"{md}.add_macro('tau_heat', {tau!r})")
    res = [f"rho*cp*({('Dot_' + T + ' + ') if timed else ''}{u}.Grad_{T})"]
    if k >= 2:
        res.append(f"- Trace(k*Hess_{T})" if aniso else f"- k*Trace(Hess_{T})")
    weight = f"tau_heat*({u}.Grad_Test_{T})"
    _term(c, w, f"{weight}*({' '.join(res)})")
    for src in heat["sources"]:
        _source(c, w, f"{weight}*({gwfl(src['value'])})", c.rg(src["selection"]))


def _sst(mod: dict) -> bool:
    return mod.get("turbulence") == "k_omega_sst"


def _turbulence_declare(c: Ctx, mod: dict, w: ScriptWriter) -> None:
    """The turbulence model: its constants, k = exp(ln k), the turbulent
    viscosity mu_t and the friction velocity of the wall functions u_tau =
    C_mu^(1/4) k^(1/2) (C_mu = beta* for k-omega); the first values of ln k
    and ln epsilon or ln omega (if not given): k = 3/2 (I U_ref)^2, epsilon
    = C_mu^(3/4) k^(3/2)/l, omega = epsilon/(C_mu k) (the turbulence
    intensity I, the reference velocity U_ref, the length scale l).
    k-epsilon: mu_t = rho C_mu k^2/epsilon. k-omega SST: mu_t = rho a1 k/
    max(a1 omega, S F2), the blending functions F1, F2 of the distance to
    the walls (computed by a Poisson problem), the constants blended by F1."""
    md, K, u = c.py, mod["log_k"], mod["variable"]
    sst = _sst(mod)
    w(f"# {'k-omega SST (Menter 2003)' if sst else 'k-epsilon (standard)'}: its constants; the wall functions "
      "at y+ = yplus_w; Pr_t for the heat")
    for name, value in {**M.WALL_FUNCTIONS, **(M.K_OMEGA_SST if sst else M.K_EPSILON)}.items():
        w(f"{md}.add_initialized_data({name!r}, [{value!r}])")
    c_mu = "beta_star" if sst else "C_mu"
    w(f"{md}.add_macro('k_turb', 'exp({K})')")
    if sst:
        W = mod["log_omega"]
        _wall_distance(c, mod, w)
        w(f"{md}.add_macro('omega_turb', 'exp({W})')")
        w(f"{md}.add_macro('eps_turb', 'beta_star*exp({K} + {W})')")
        w(f"{md}.add_macro('S_rate', 'sqrt(2*Norm_sqr(strain_rate) + 1e-30)')  # S (regularized: derivable at rest)")
        w("# The blending functions (CD_kw: the cross diffusion; F1 = 1 near the walls, 0 away)")
        w(f"{md}.add_macro('CD_kw', 'max(2*rho*sigma_w2*exp({K})*(Grad_{K}.Grad_{W}), 1e-20)')")
        arg = f"max(exp({K}/2)/(beta_star*exp({W})*wall_dist), 500*mu/(rho*sqr(wall_dist)*exp({W})))"
        w(f"{md}.add_macro('F1_sst', 'tanh(pow(min({arg}, 4*rho*sigma_w2*exp({K})/(CD_kw*sqr(wall_dist))), 4))')")
        w(f"{md}.add_macro('F2_sst', 'tanh(sqr(max(2*exp({K}/2)/(beta_star*exp({W})*wall_dist), "
          f"500*mu/(rho*sqr(wall_dist)*exp({W})))))')")
        for name, inner, outer in (("sigma_k", "sigma_k1", "sigma_k2"), ("sigma_w", "sigma_w1", "sigma_w2"),
                                   ("beta_sst", "beta_1", "beta_2"), ("gamma_sst", "gamma_1", "gamma_2")):
            w(f"{md}.add_macro({name!r}, 'F1_sst*{inner} + (1 - F1_sst)*{outer}')")
        w(f"{md}.add_macro('mu_t', 'rho*a1*exp({K})/max(a1*exp({W}), S_rate*F2_sst)')  # rho a1 k/max(a1 omega, S F2)")
    else:
        E = mod["log_epsilon"]
        w(f"{md}.add_macro('eps_turb', 'exp({E})')")
        w(f"{md}.add_macro('mu_t', 'rho*C_mu*exp(2*{K} - {E})')  # the turbulent viscosity rho C_mu k^2/epsilon")
    w(f"{md}.add_macro('u_tau', 'pow({c_mu}, 0.25)*exp({K}/2)')  # the friction velocity C_mu^(1/4) k^(1/2)")
    walls = list(dict.fromkeys(bc["selection"] for bc in mod["conditions"] if bc["type"] == "wall"))
    w("# The wall functions: the computational wall at delta_w from the wall, half the height h_wall of its")
    w("# elements (d vol/face for a simplex, vol/face otherwise) and at least yplus_w viscous lengths; u+ there")
    w("# by the log law")
    w(f"mf_hwall = gf.MeshFem({c.m}, 1)")
    w("mf_hwall.set_classical_discontinuous_fem(0)")
    w("zero = np.zeros(mf_hwall.nbdof())")
    w(f"hw_vol = gf.asm_generic({c.mim}, 1, 'Test_v', -1, 'v', 1, mf_hwall, zero)")
    w(f"hw_face = sum((gf.asm_generic({c.mim}, 1, 'Test_v', RG_{ident(c.mesh)}[sel], 'v', 1, mf_hwall, zero) "
      f"for sel in {walls!r}), zero)")
    w(f"gts = {c.m}.geotrans()[0]")
    w("simplex = all(gt.char().startswith('GT_PK(') for gt in (gts if isinstance(gts, (list, tuple)) else [gts]))")
    w(f"h_wall = np.where(hw_face > 0, ({c.dim} if simplex else 1) * hw_vol / np.maximum(hw_face, 1e-300), 0.0)")
    w(f"{md}.add_initialized_fem_data('h_wall', mf_hwall, h_wall)")
    w(f"{md}.add_macro('delta_w', 'max(h_wall/2, yplus_w*mu/(rho*u_tau))')")
    w(f"{md}.add_macro('uplus_w', 'log(rho*u_tau*delta_w/mu)/kappa_vk + B_w')")
    w(f"{md}.add_macro('mu_eff', 'mu + mu_t')")
    k0, second = _turbulence_values(c, mod, mod["U_ref"])
    for v, x in ((K, k0), (mod["log_omega" if sst else "log_epsilon"], second)):
        c.guesses[v] = repr(math.log(x))
        w(f"{md}.set_variable({v!r}, np.full({c.mfs[v]}.nbdof(), {math.log(x)!r}))  # (a first guess)")


def _turbulence_values(c: Ctx, mod: dict, velocity) -> tuple[float, float]:
    """k and epsilon (or omega) for a velocity U (a value of the module, or a
    float): k = 3/2 (I U)^2, epsilon = C_mu^(3/4) k^(3/2)/l, omega =
    epsilon/(C_mu k)."""
    vals = M.parameter_values(c.model, c.md)[0]
    i, l = (P.scalar(mod[key], vals) for key in ("intensity", "length_scale"))
    ref = velocity if isinstance(velocity, float) else P.scalar(velocity, vals)
    c_mu = M.K_OMEGA_SST["beta_star"] if _sst(mod) else M.K_EPSILON["C_mu"]
    k = 1.5 * (i * ref) ** 2
    eps = c_mu ** 0.75 * k ** 1.5 / l
    return k, (eps / (c_mu * k) if _sst(mod) else eps)


def _wall_distance(c: Ctx, mod: dict, w: ScriptWriter) -> None:
    """The distance to the walls, of the k-omega SST model: phi solution of
    -Laplacian phi = 1, phi = 0 on the walls, its normal derivative zero
    elsewhere; y = (|grad phi|^2 + 2 phi)^(1/2) - |grad phi| (exact for a
    plane wall); no wall: far."""
    md = c.py
    walls = list(dict.fromkeys(bc["selection"] for bc in mod["conditions"] if bc["type"] == "wall"))
    w("# The distance to the walls: -Laplacian phi = 1, phi = 0 on them; y = sqrt(|grad phi|^2 + 2 phi) - |grad phi|")
    w(f"mf_wall = gf.MeshFem({c.m}, 1)")
    w("mf_wall.set_classical_fem(2)")
    w("md_wall = gf.Model('real')")
    w("md_wall.add_fem_variable('phi', mf_wall)")
    w(f"md_wall.add_linear_term({c.mim}, 'Grad_phi.Grad_Test_phi - Test_phi')")
    for sel in walls:
        w(f"md_wall.add_Dirichlet_condition_with_simplification('phi', RG_{ident(c.mesh)}[{sel!r}])")
    if walls:
        w("md_wall.solve()")
        w(f"{md}.add_initialized_fem_data('phi_wall', mf_wall, md_wall.variable('phi'))")
        w(f"{md}.add_macro('wall_dist', 'max(sqrt(Norm_sqr(Grad_phi_wall) + 2*phi_wall) - Norm(Grad_phi_wall), "
          "1e-12)')")
    else:
        w(f"{md}.add_initialized_fem_data('phi_wall', mf_wall, np.zeros(mf_wall.nbdof()))")
        w(f"{md}.add_macro('wall_dist', '1e10')")


def _turbulence_setup(c: Ctx, mod: dict, w: ScriptWriter) -> None:
    """The equations of the turbulence model for the logarithms K = ln k and
    E = ln epsilon or W = ln omega (k = e^K: div(a grad k)/k = div(a grad K)
    + a |grad K|^2), with their SUPG terms (tau (u.grad w) times the
    residual).
    k-epsilon:
    rho (dK/dt + u.grad K) - div(a_k grad K) - a_k |grad K|^2 = P/k - rho epsilon/k,
    rho (dE/dt + u.grad E) - div(a_e grad E) - a_e |grad E|^2 = C1 P/k - C2 rho epsilon/k,
    a_k = mu + mu_t/sigma_k, a_e = mu + mu_t/sigma_eps, P = mu_t 2 D(u):D(u) the
    production (P/k = rho C_mu e^(K-E) 2 D:D, epsilon/k = e^(E-K); Kato-Launder:
    mu_t S Omega, S^2 = 2 D:D, Omega^2 = 2 W:W, W the rotation rate).
    k-omega SST (Menter 2003):
    rho (dK/dt + u.grad K) - div(a_k grad K) - a_k |grad K|^2 = min(P/k, 10 beta* rho omega) - beta* rho omega,
    rho (dW/dt + u.grad W) - div(a_w grad W) - a_w |grad W|^2 = gamma rho S^2/omega - beta rho omega
      + 2 (1 - F1) rho sigma_w2 (k/omega) grad K.grad W,
    a_k = mu + sigma_k mu_t, a_w = mu + sigma_w mu_t, P = mu_t S^2."""
    u, K, md = mod["variable"], mod["log_k"], c.py
    w("")
    if _sst(mod):
        W = mod["log_omega"]
        w(f"# k-omega SST, for {K} = ln k and {W} = ln omega: rho (d/dt + {u}.grad) - div(a grad) - a |grad|^2 "
          "= sources")
        omega = f"exp({W})"
        equations = ((K, "(mu + sigma_k*mu_t)",
                      f"min(mu_t*sqr(S_rate)*exp(-{K}), 10*beta_star*rho*{omega}) - beta_star*rho*{omega}"),
                     (W, "(mu + sigma_w*mu_t)",
                      f"gamma_sst*rho*sqr(S_rate)/{omega} - beta_sst*rho*{omega} "
                      f"+ 2*(1 - F1_sst)*rho*sigma_w2*exp({K}-{W})*(Grad_{K}.Grad_{W})"))
    else:
        E = mod["log_epsilon"]
        w(f"# k-epsilon, for {K} = ln k and {E} = ln epsilon: rho (d/dt + {u}.grad) - div(a grad) - a |grad|^2 "
          "= sources")
        if mod.get("production") == "kato_launder":          # (S Omega; regularized: derivable at rest)
            rate = f"sqrt(4*Norm_sqr(strain_rate)*Norm_sqr(Skew(Grad_{u})) + 1e-30)"
        else:
            rate = "2*Norm_sqr(strain_rate)"
        prod = f"rho*C_mu*exp({K}-{E})*{rate}"
        sink = f"rho*exp({E}-{K})"
        equations = ((K, "(mu + mu_t/sigma_k)", f"{prod} - {sink}"),
                     (E, "(mu + mu_t/sigma_eps)", f"C1_eps*{prod} - C2_eps*{sink}"))
    for v, a, src in equations:
        _term(c, w, f"rho*({u}.Grad_{v})*Test_{v} + {a}*(Grad_{v}.Grad_Test_{v} - Norm_sqr(Grad_{v})*Test_{v}) "
                    f"- ({src})*Test_{v}")
        deg = int(c.var(v).get("degree", 1))
        h = "element_size" if deg == 1 else f"(element_size/{deg})"
        timed = c.transient and M.scheme_of(c.model, c.md, v) is not None
        rates = (["4/sqr(timestep)"] if timed else []) + [f"4*Norm_sqr({u})/sqr({h})"]
        tau = f"1/sqrt({' + '.join(rates)} + 9*sqr(4*{a}/(rho*sqr({h}))))"
        res = f"rho*({('Dot_' + v + ' + ') if timed else ''}{u}.Grad_{v}) - {a}*Norm_sqr(Grad_{v}) - ({src})"
        if deg >= 2:
            res += f" - {a}*Trace(Hess_{v})"
        w(f"# SUPG of {v}: tau ({u}.grad w) (residual), tau = ((2/dt)^2 + (2|u|/h)^2 + 9 (4 a/(rho h^2))^2)^(-1/2)")
        _term(c, w, f"{tau}*({u}.Grad_Test_{v})*({res})")


def _wall_function(c: Ctx, mod: dict, bc: dict, w: ScriptWriter) -> None:
    """A wall with a turbulence model: the wall functions, the boundary of
    the domain taken at delta_w from the wall (half the size of the elements
    there, at least yplus_w = 11.06 viscous lengths, where the log law
    meets u+ = y+): u.n = 0 (Nitsche), the friction rho u_tau u/u+, u+ =
    ln(rho u_tau delta_w/mu)/kappa + B, grad k.n = 0 (natural), epsilon =
    C_mu^(3/4) k^(3/2)/(kappa delta_w) or omega = u_tau/(beta*^(1/2) kappa
    delta_w) (a penalty, on its logarithm)."""
    u, K, md = mod["variable"], mod["log_k"], c.py
    rg = c.rg(bc["selection"])
    _normal_nitsche(c, mod, rg, w)
    _term(c, w, f"rho*u_tau/uplus_w*({u} - ({u}.Normal)*Normal).Test_{u}", rg)
    if _sst(mod):
        W = mod["log_omega"]
        w(f"# Wall functions on {bc['selection']}: {u}.n = 0 (Nitsche), the friction rho u_tau {u}/u+ (above), "
          "omega = u_tau/(beta*^(1/2) kappa delta_w)")
        _term(c, w, f"1e3*((mu + sigma_w*mu_t)/element_size + rho*u_tau)*"
                    f"({W} - log(u_tau/(sqrt(beta_star)*kappa_vk*delta_w)))*Test_{W}", rg)
    else:
        E = mod["log_epsilon"]
        w(f"# Wall functions on {bc['selection']}: {u}.n = 0 (Nitsche), the friction rho u_tau {u}/u+ (above), "
          "epsilon = C_mu^(3/4) k^(3/2)/(kappa delta_w)")
        _term(c, w, f"1e3*((mu + mu_t/sigma_eps)/element_size + rho*u_tau)*"
                    f"({E} - 1.5*{K} - log(pow(C_mu, 0.75)/(kappa_vk*delta_w)))*Test_{E}", rg)


def _normal_nitsche(c: Ctx, mod: dict, rg: str, w: ScriptWriter) -> None:
    """u.n = 0 with a turbulence model, by Nitsche's method written here
    (GetFEM's brick needs a flux linear in u: mu_t is not), its
    nonsymmetric variant without the adjoint term (theta = 0): the normal
    stress -(sigma_f n.n)(v.n), consistent (no leak under the pressure),
    and the penalty gamma (u.n)(v.n), gamma = 100 (mu_eff/h + rho u_tau)."""
    u = mod["variable"]
    _term(c, w, f"-((sigma_f*Normal).Normal)*(Test_{u}.Normal) + "
                f"100*(mu_eff/element_size + rho*u_tau)*({u}.Normal)*(Test_{u}.Normal)", rg)


def _turbulent_inlet(c: Ctx, mod: dict, i: int, j: int, bc: dict, w: ScriptWriter) -> None:
    """An imposed velocity with a turbulence model: k = 3/2 (I U)^2, epsilon
    = C_mu^(3/4) k^(3/2)/l (omega = epsilon/(C_mu k)), U the mean of |u| on
    the inlet (U_ref if zero), I the turbulence intensity, l its length
    scale."""
    u, K, md = mod["variable"], mod["log_k"], c.py
    second = mod["log_omega"] if _sst(mod) else mod["log_epsilon"]
    rg, data = c.rg(bc["selection"]), f"{u}_D{i}_{j}"
    vals = M.parameter_values(c.model, c.md)[0]
    i_t, l, ref = (P.scalar(mod[key], vals) for key in ("intensity", "length_scale", "U_ref"))
    c_mu = M.K_OMEGA_SST["beta_star"] if _sst(mod) else M.K_EPSILON["C_mu"]
    w(f"# k and {'omega' if _sst(mod) else 'epsilon'} on {bc['selection']}: k = 3/2 (I U)^2, epsilon = "
      f"C_mu^(3/4) k^(3/2)/l{', omega = epsilon/(C_mu k)' if _sst(mod) else ''}, U the mean of |{u}| there")
    w(f"U = gf.asm_generic({c.mim}, 0, 'Norm({data})', {rg}, {md}) / gf.asm_generic({c.mim}, 0, '1', {rg}, {md})")
    w(f"k_in = 1.5 * ({i_t!r} * (U if U > 0 else {ref!r}))**2")
    w(f"eps_in = {c_mu!r}**0.75 * k_in**1.5 / {l!r}")
    if _sst(mod):
        w(f"omega_in = eps_in / ({c_mu!r} * k_in)")
    for v, x in ((K, "k_in"), (second, "omega_in" if _sst(mod) else "eps_in")):
        w(f"{md}.add_initialized_data('{v}_D{i}_{j}', [np.log({x})])")
        w(f"{md}.add_Dirichlet_condition_with_simplification({v!r}, {rg}, '{v}_D{i}_{j}')")


def _closed(mod: dict) -> bool:
    """Whether the velocity of a flow is imposed on the whole boundary (no
    pressure nor traction condition: its pressure up to a constant)."""
    return bool(mod["conditions"]) and not any(bc["type"] in ("pressure", "traction") for bc in mod["conditions"])


def _flow_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    u, p, md, dim = mod["variable"], mod["pressure"], c.py, c.dim
    mf = c.mfs[u]
    if _closed(mod):
        w(f"# {p}: its mean zero")
        w(f"{md}.set_variable({p!r}, {md}.variable({p!r}) - gf.asm_generic({c.mim}, 0, {p!r}, -1, {md}) "
          f"/ gf.asm_generic({c.mim}, 0, '1', -1, {md}))")
    w(f"R['max_velocity'] = float(np.max(np.linalg.norm({md}.variable({u!r}).reshape(-1, {dim}), axis=1)))")
    w(f"R['min_{p}'] = float({md}.variable({p!r}).min())")
    w(f"R['max_{p}'] = float({md}.variable({p!r}).max())")
    rates = [bc["selection"] for bc in mod["conditions"] if bc["type"] in ("velocity", "pressure", "traction")]
    if rates:
        w("# The flow rate through the inlets and outlets, int u.n (n: the outward normal)")
        w("R['flow_rates'] = {}")
        for sel in dict.fromkeys(rates):
            w(f"R['flow_rates'][{sel!r}] = float(gf.asm_generic({c.mim}, 0, '{u}.Normal', {c.rg(sel)}, {md}))")
    walls = [bc["selection"] for bc in mod["conditions"] if bc["type"] in ("wall", "velocity")]
    if walls:
        _flow_forces(c, mod, w, list(dict.fromkeys(walls)))
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_vort = gf.MeshFem({c.m}, {1 if dim == 2 else dim})")
    w(f"mf_vort.set_classical_discontinuous_fem({deg})")
    w(f"vorticity = {md}.interpolation('vorticity', mf_vort)")
    out = ["mf_vort", "vorticity", "'vorticity'"]
    if _turbulent(mod):
        mfk = c.mfs[mod["log_k"]]
        w(f"k_turb = {md}.interpolation('k_turb', {mfk})")
        w(f"eps_turb = {md}.interpolation('eps_turb', {mfk})")
        w(f"mu_t = {md}.interpolation('mu_t', {mfk})")
        w("R['max_k'] = float(k_turb.max())")
        w("R['max_mu_t'] = float(mu_t.max())")
        out += [mfk, "k_turb", "'k_turb'", mfk, "eps_turb", "'eps_turb'", mfk, "mu_t", "'mu_t'"]
        if _sst(mod):
            w(f"omega_turb = {md}.interpolation('omega_turb', {mfk})")
            w(f"wall_dist = {md}.interpolation('wall_dist', {mfk})")
            out += [mfk, "omega_turb", "'omega_turb'", mfk, "wall_dist", "'wall_dist'"]
    return out


def _flow_forces(c: Ctx, mod: dict, w: ScriptWriter, walls: list[str]) -> None:
    """The force of the fluid on each boundary of imposed velocity, from the
    momentum equation tested by phi, e_k on its nodes and 0 elsewhere:
    F_k = -(int sigma_f:grad phi + rho ((grad u) u + du/dt).phi - f.phi
    - the natural conditions); the slip conditions at the nodes shared
    with the wall ignored."""
    u, md, mf = mod["variable"], c.py, c.mfs[mod["variable"]]
    parts = ["sigma_f:Grad_phi__f"]
    if mod.get("convection") != "stokes":
        parts.append(f"rho*(Grad_{u}*{u}).phi__f")
    if c.transient and M.in_time(c.model, c.md, mod):
        parts.append(f"rho*Dot_{u}.phi__f")
    forces = _flow_forces_of(c, mod)
    loads = [(f"{f}.phi__f", rg or "-1") for f, rg in forces]
    st = _flow_stab(c, mod)
    if st is not None:                       # (the stabilization terms of the momentum equation)
        if st["supg"]:
            parts.append(f"tau_flow*{st['supg']('phi__f')}.res_flow")
            loads += [(f"tau_flow*{st['supg']('phi__f')}.{f}", rg or "-1") for f, rg in forces]
        parts.append(f"{st['graddiv']}*Div_{u}*Div_phi__f")
    expr = " + ".join(parts)
    for bc in mod["conditions"]:              # (the natural conditions, at the nodes shared with them)
        if bc["type"] == "pressure":
            loads.append((f"mu_eff*(Grad_{u}'*Normal).phi__f - ({gwfl(bc['value'])})*Normal.phi__f",
                          c.rg(bc["selection"])))
        elif bc["type"] == "traction":
            loads.append((gwfl_vec(bc["value"], c.dim) + ".phi__f", c.rg(bc["selection"])))
    w("# The force of the fluid on each wall, F = -int_Gamma sigma_f n (n: the outward normal of the domain)")
    w("R['forces'] = {}")
    w("try:      # (in time: added at the first saved time)")
    w(f"    {md}.variable('phi__f')")
    w("except RuntimeError:")
    w(f"    {md}.add_initialized_fem_data('phi__f', {mf}, np.zeros({mf}.nbdof()))")
    w(f"for sel in {walls!r}:")
    w(f"    dofs = {mf}.basic_dof_on_region(RG_{ident(c.mesh)}[sel])")
    w("    F = []")
    w(f"    for k in range({c.dim}):")
    w(f"        phi = np.zeros({mf}.nbdof())")
    w(f"        phi[dofs[dofs % {c.dim} == k]] = 1.0")
    w(f"        {md}.set_variable('phi__f', phi)")
    w(f"        Fk = gf.asm_generic({c.mim}, 0, {expr!r}, -1, {md})")
    for load, rg in loads:
        w(f"        Fk -= gf.asm_generic({c.mim}, 0, {load!r}, {rg}, {md})")
    w("        F.append(-float(Fk))")
    w("    R['forces'][sel] = F")


def _pde_parts(c: Ctx, mod: dict) -> dict:
    """The pieces of a PDE module: its unknown, whether it is a vector, the
    nonzero coefficients among its properties."""
    spec = M.spec_of(mod)
    props = mod.get("properties", {})
    nonzero = {p for p in spec["properties"] if not _is_zero(props.get(p))}
    u = mod["variable"]
    n = {q: f"{q}_{u}" for q in ("K", "b", "j", "v", "r", "d", "m", "F", "tau")}
    return {"u": u, "n": n, "vector": mod.get("unknown") == "vector", "spec": spec, "nz": nonzero,
            "general": mod.get("form") == "general",
            "aniso": mod.get("diffusion") == "anisotropic"}


def _pde_declare(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    p = _pde_parts(c, mod)
    u, md, n, nz = p["u"], c.py, p["n"], p["nz"]
    if p["general"]:
        return                                      # (F_u: a property)
    diff = (f"Grad_{u}*{n['K']}" if p["vector"] else f"{n['K']}*Grad_{u}") if "K" in nz else "0"
    flux = diff + (f" + {u}*{n['b']}" if "b" in nz else "") + (f" - {n['j']}" if "j" in nz else "")
    w(f"{md}.add_macro({n['F']!r}, {flux!r})  # the flux: K grad {u} + b {u} - j")
    if mod.get("stabilization") == "supg" and "stabilization" in p["spec"]["options"]:
        cc = f"Trace({n['K']})/meshdim" if p["aniso"] else n["K"]
        k = int(c.var(u).get("degree", 1))
        h = "element_size" if k == 1 else f"(element_size/{k})"
        w(f"# SUPG: tau = (|2 v/h|^2 + 9 |4 K/h^2|^2)^(-1/2), h the size of the element"
          f"{'' if k == 1 else ' over the degree'}")
        w(f"{md}.add_macro({n['tau']!r}, '1/sqrt(sqr(2*Norm({n['v']})/{h}) "
          f"+ 9*sqr(4*({cc})/sqr({h})) + 1e-300)')")


def _pde_setup(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> None:
    p = _pde_parts(c, mod)
    u, md, nz, vec, n = p["u"], c.py, p["nz"], p["vector"], p["n"]
    lin = f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, "
    dot, colon = (".", ":") if vec else ("*", ".")
    test = f"Test_{u}"

    def source(expr: str, rg: str | None = None) -> None:
        _source(c, w, expr, rg)
    if p["general"]:
        w("# -div F = f")
        w(f"{lin}{n['F'] + colon + 'Grad_' + test!r})")
    else:
        w(f"# -div(K grad {u} + b {u} - j) + v.grad {u} + r {u} = f")
        K, b, v, r = n["K"], n["b"], n["v"], n["r"]
        if "K" in nz:
            w(f"{lin}{(f'(Grad_{u}*{K}):Grad_{test}' if vec else f'({K}*Grad_{u}).Grad_{test}')!r})")
        if "b" in nz:
            w(f"{lin}{f'{u}*{b}.Grad_{test}'!r})")
        if "v" in nz:
            w(f"{lin}{(f'(Grad_{u}*{v}).{test}' if vec else f'({v}.Grad_{u})*{test}')!r})")
        if "r" in nz:
            w(f"{lin}{(f'({r}*{u}).{test}' if vec else f'{r}*{u}*{test}')!r})")
        if "j" in nz:
            source(n["j"] + colon + "Grad_" + test)
    for src in mod["sources"]:
        f = gwfl_vec(src["value"], c.dim) if vec else gwfl(src["value"])
        source(f + dot + test, c.rg(src["selection"]))
    if mod.get("stabilization") == "supg" and "stabilization" in p["spec"]["options"] and "v" in nz:
        _supg(c, mod, p, w)
    for j, bc in enumerate(mod["conditions"], start=1):
        rg = c.rg(bc["selection"])
        value = (gwfl_vec(bc["value"], c.dim) if vec else gwfl(bc["value"])) if "value" in bc else None
        w("")
        if bc["type"] == "imposed_value":
            data = f"{u}_D{i}_{j}"
            w(f"# Imposed value on {bc['selection']}")
            c.fem_data(w, data, c.mfs[u], value)
            w(f"{md}.add_Dirichlet_condition_with_simplification({u!r}, {rg}, {data!r})")
            c.dirichlet.setdefault(u, []).append((rg, data))
        elif bc["type"] == "flux":
            w(f"# Imposed flux on {bc['selection']}: F.n = g")
            source(value + dot + test, rg)
        elif bc["type"] == "robin":
            q = gwfl_mat(bc["q"]) if vec else gwfl(bc["q"])
            w(f"# Robin condition on {bc['selection']}: F.n = g - q {u}")
            w(f"{lin}{(f'({q}*{u}).{test}' if vec else f'{q}*{u}*{test}')!r}, {rg})")
            source(value + dot + test, rg)


def _supg(c: Ctx, mod: dict, p: dict, w: ScriptWriter) -> None:
    """SUPG: tau (v.grad w) times the residual of the equation (w the test
    function), added on each element (the second derivatives of u from
    degree 2: K Laplacian u, the gradient of K neglected; the time
    derivatives in time)."""
    u, nz, md, n = p["u"], p["nz"], c.py, p["n"]
    res = [f"{n['v']}.Grad_{u}"]
    if "b" in nz:
        res.append(f"{n['b']}.Grad_{u}")
    if "r" in nz:
        res.append(f"{n['r']}*{u}")
    if "K" in nz and int(c.var(u).get("degree", 1)) >= 2:
        res.append(f"-Trace({n['K']}*Hess_{u})" if p["aniso"] else f"-{n['K']}*Trace(Hess_{u})")
    inertia = p["spec"].get("inertia")
    if inertia and c.transient and M.in_time(c.model, c.md, mod):
        if inertia["order"] == 1:
            res.append(f"{n['d']}*Dot_{u}")
        else:
            res.append(f"{n['m']}*{u}__inertia")
            if "d" in nz:
                res.append(f"{n['d']}*Dot_{u}")
    weight = f"{n['tau']}*({n['v']}.Grad_Test_{u})"
    w("# SUPG stabilization: tau (v.grad w) (residual of the equation)")
    w(f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, {weight + '*(' + ' + '.join(res) + ')'!r})")
    for src in mod["sources"]:
        w(f"LINEAR[{c.md['name']!r}] &= add_term({md}, {c.mim}, {'-' + weight + '*(' + gwfl(src['value']) + ')'!r}, "
          f"{c.rg(src['selection'])})")


def _pde_post(c: Ctx, mod: dict, i: int, w: ScriptWriter) -> list[str]:
    p = _pde_parts(c, mod)
    u, md = p["u"], c.py
    if p["vector"]:
        w(f"R['max_{u}'] = float(np.max(np.linalg.norm({md}.variable({u!r}).reshape(-1, {c.m}.dim()), axis=1)))")
        return []
    w(f"R['min_{u}'] = float({md}.variable({u!r}).min())")
    w(f"R['max_{u}'] = float({md}.variable({u!r}).max())")
    deg = max(int(c.var(u).get("degree", 1)) - 1, 0)
    w(f"mf_flux_{u} = gf.MeshFem({c.m}, {c.m}.dim())")
    w(f"mf_flux_{u}.set_classical_discontinuous_fem({deg})")
    w(f"flux_{u} = {md}.interpolation({p['n']['F']!r}, mf_flux_{u})")
    return [f"mf_flux_{u}", f"flux_{u}", repr(f"flux_{u}")]


def _nothing(c: Ctx, mod: dict, i: int, w: ScriptWriter):
    return []


MODULES = {
    "heat_conduction": (_heat_declare, _heat_setup, _heat_post),
    "electrostatics": (_electrostatics_declare, _electrostatics_setup, _electrostatics_post),
    "electric_currents": (_currents_declare, _currents_setup, _currents_post),
    "magnetostatics": (_magneto_declare, _magneto_setup, _magneto_post),
    "eddy_currents": (_eddy_declare, _eddy_setup, _eddy_post),
    "linear_elasticity": (_elasticity_declare, _elasticity_setup, _elasticity_post),
    "thermal_expansion": (_nothing, _nothing, _nothing),   # written by the elasticity module
    "incompressible_flow": (_flow_declare, _flow_setup, _flow_post),
    "pde":(_pde_declare, _pde_setup, _pde_post),
}

# Macros written before the fields and the properties, which may use them
FIRST = {"magnetostatics": _magneto_first, "eddy_currents": _eddy_first}


# ---------------------------------------------------------------- terms and generic conditions

def _terms(c: Ctx, w: ScriptWriter) -> None:
    for t in c.md["terms"]:
        w(f"# Term {t['name']}")
        w(f"LINEAR[{c.md['name']!r}] &= add_term({c.py}, {c.mim}, {str(t['expr'])!r}, "
          f"{c.rg(t['selection'])}, {t['linear']!r})")


def _conditions(c: Ctx, w: ScriptWriter) -> None:
    md = c.py
    for i, cd in enumerate(c.md["conditions"], start=1):
        u, rg, kind = cd["variable"], c.rg(cd["selection"]), c.kind(cd["variable"])
        test = ".Test_" if kind == M.VECTOR else "*Test_"
        w("")
        t = cd["type"]
        if t in ("dirichlet", "normal_dirichlet"):
            data = f"{u}_C{i}"
            normal = t == "normal_dirichlet"
            w(f"# {'Normal component' if normal else 'Dirichlet condition'} on {cd['selection']} "
              f"({cd['method']})")
            if normal:
                c.fem_data(w, data, f"mf_data_scalar_{ident(c.md['name'])}", gwfl(cd["value"]))
            else:
                c.fem_data(w, data, c.mfs[u], c.value(cd["value"], kind))
            deg = int(c.var(u).get("degree", 1))
            name = "add_normal_Dirichlet_condition" if normal else "add_Dirichlet_condition"
            if cd["method"] == "simplification":
                w(f"{md}.{name}_with_simplification({u!r}, {rg}, {data!r})")
                if not normal:
                    c.dirichlet.setdefault(u, []).append((rg, data))
            elif cd["method"] == "multiplier" and c.partial:     # (its multiplier disabled with u)
                w(f"ib = {md}.{name}_with_multipliers({c.mim}, {u!r}, {deg}, {rg}, {data!r})")
                w(f"MULTIPLIERS[{c.md['name']!r}].setdefault({u!r}, []).append({md}.mult_varname_Dirichlet(ib))")
            elif cd["method"] == "multiplier":
                w(f"{md}.{name}_with_multipliers({c.mim}, {u!r}, {deg}, {rg}, {data!r})")
            else:
                w(f"{md}.{name}_with_penalization({c.mim}, {u!r}, {float(cd.get('penalty', 1e10))!r}, "
                  f"{rg}, {data!r})")
        elif t == "neumann":
            w(f"# Neumann condition on {cd['selection']}: incoming flux")
            _source(c, w, c.value(cd["value"], kind) + test + u, rg)
        elif t == "robin":
            h, g = gwfl(cd["h"]), c.value(cd["value"], kind)
            w(f"# Robin condition on {cd['selection']}: flux = h ({u} - g)")
            _term(c, w, h + "*" + u + test + u, rg)
            _source(c, w, h + "*" + g + test + u, rg)


# ---------------------------------------------------------------- models

def contexts(model: dict) -> list[Ctx]:
    out = []
    for md in model["models"]:
        mesh = M.model_mesh(model, md)
        dim = M.geometry_dim(model, M.geometry_of(model, mesh))
        c = Ctx(model, md, int(dim), mesh["name"], f"md_{ident(md['name'])}")
        c.partial = md["name"] in M.partial_models(M.main_solver(model))
        if M.is_transient(model, md):
            solver = M.main_solver(model)
            c.transient = True
            c.schemes = {u: M.scheme_of(model, md, u) for u in M.time_variables(model, md)}
            c.t0 = M.time_values(model, solver)[0]
        if len(model.get("solvers", [])) > 1:      # (its time derivatives zero here)
            c.zero_time = [u for u in M.timeable_variables(md)
                           if u not in c.schemes and M.scheme_anywhere(model, md, u) is not None]
        for v in md["variables"]:
            c.mfs[v["name"]] = fem_name(fem_key(model, v, c.dim))
        for im in md["imports"]:
            src = M.model_by_name(model, im["model"])
            c.mfs[im["name"]] = fem_name(fem_key(model, M.by_name(src["variables"], im["variable"]), c.dim))
        out.append(c)
    return out


def time_declarations(c: Ctx, w: ScriptWriter) -> None:
    """In time: the time t of the GWFL expressions (its start value; 0 for
    a stationary model), the time step and the scheme of each variable in
    time: Dot_u from u and the previous values (Previous_u, Previous_Dot_u,
    u__prev2 for BDF2), Dot_u = (c0 u + c1 u_n + c2 u_{n-1})/dt + c3 Dot_u_n,
    the coefficients in the data u__scheme (those of the first step, set
    again after it by shift())."""
    md = c.py
    w(f"{md}.set_time({c.t0!r})  # the time t of the expressions")
    for u in c.zero_time:
        w(f"# {u}: stationary for this solver (in time for another one): its time derivatives are zero")
        w(f"{md}.add_macro('Previous_{u}', '{u}')")
        for d in ("Dot", "Previous_Dot") + (("Dot2", "Previous_Dot2") if M.variable_order(c.md, u) == 2 else ()):
            w(f"{md}.add_macro('{d}_{u}', '0*{u}')")
    if not c.transient:
        return
    w(f"{md}.set_time_step(1.0)  # the time step timestep (set by the solver)")
    w("try:      # (timestep: a data of the model, assembled again when it changes)")
    w(f"    {md}.variable('timestep')")
    w("except RuntimeError:")
    w("    raise RuntimeError('this GetFEM is too old for the transient solver (its time step must be a "
      "data of the model)') from None")
    for u, sc in c.schemes.items():
        mf = c.mfs[u]
        if M.is_explicit(sc):
            _explicit_declarations(c, u, sc, w)
            continue
        if M.SCHEME_ORDER[sc["type"]] == 2:
            _second_order_declarations(c, u, sc, w)
            continue
        first = list(M.scheme_coefficients(sc, first=True))
        w(f"# Time scheme of {u}: {M.scheme_label(sc)} (the equation written at t_n+1),")
        w(f"#   Dot_{u} = (c0*{u} + c1*Previous_{u} + c2*{u}__prev2)/timestep + c3*Previous_Dot_{u}")
        w(f"{md}.add_initialized_data('{u}__scheme', {first!r})  # c0, c1, c2, c3 (first step)")
        w(f"{md}.add_initialized_fem_data('{u}__prev', {mf}, np.zeros({mf}.nbdof()))")
        w(f"{md}.add_initialized_fem_data('{u}__rate', {mf}, np.zeros({mf}.nbdof()))")
        two = sc.get("type") == "bdf2"
        if two:
            w(f"{md}.add_initialized_fem_data('{u}__prev2', {mf}, np.zeros({mf}.nbdof()))")
        w(f"{md}.add_macro('Previous_{u}', '{u}__prev')")
        w(f"{md}.add_macro('Previous_Dot_{u}', '{u}__rate')")
        prev2 = f" + {u}__scheme(3)*{u}__prev2" if two else ""
        w(f"{md}.add_macro('Dot_{u}', '({u}__scheme(1)*{u} + {u}__scheme(2)*{u}__prev{prev2})/timestep "
          f"+ {u}__scheme(4)*{u}__rate')")


def _second_order_declarations(c: Ctx, u: str, sc: dict, w: ScriptWriter) -> None:
    """A second order scheme: the previous displacement, velocity,
    acceleration (and memory) of u, the macros Dot2_u, Dot_u and
    u__inertia (the acceleration of the inertia term), their coefficients
    in the data u__acc, u__vel, u__inertia_c (second_order_coefficients)."""
    md, mf = c.py, c.mfs[u]
    k = M.second_order_coefficients(sc)
    b, g, am, af = M.second_order_parameters(sc)
    mem = k["inertia"][3] != 0.0
    w(f"# Time scheme of {u}: {M.scheme_label(sc)} (beta = {b:.6g}, gamma = {g:.6g}, alpha_m = {am:.6g}, "
      f"alpha_f = {af:.6g});")
    w("#   the equation written at t_n+1, the inertia with the acceleration")
    w(f"#   ((1 - alpha_m) Dot2_{u} + alpha_m Previous_Dot2_{u} - alpha_f {u}__mem)/(1 - alpha_f), {u}__mem its "
      "value at the previous step")
    w(f"{md}.add_initialized_data('{u}__acc', {k['acc']!r})  # Dot2_{u}: A0, A1, A2")
    w(f"{md}.add_initialized_data('{u}__vel', {k['vel']!r})  # Dot_{u}: V0, V1, V2")
    w(f"{md}.add_initialized_data('{u}__inertia_c', {k['inertia']!r})  # {u}__inertia: I0, I1, I2, I3")
    for name in ("prev", "rate", "rate2") + (("mem",) if mem else ()):
        w(f"{md}.add_initialized_fem_data('{u}__{name}', {mf}, np.zeros({mf}.nbdof()))")
    w(f"{md}.add_macro('Previous_{u}', '{u}__prev')")
    w(f"{md}.add_macro('Previous_Dot_{u}', '{u}__rate')")
    w(f"{md}.add_macro('Previous_Dot2_{u}', '{u}__rate2')")
    d = f"({u} - {u}__prev)"
    w(f"{md}.add_macro('Dot2_{u}', '{u}__acc(1)*{d}/sqr(timestep) + {u}__acc(2)*{u}__rate/timestep "
      f"+ {u}__acc(3)*{u}__rate2')")
    w(f"{md}.add_macro('Dot_{u}', '{u}__vel(1)*{d}/timestep + {u}__vel(2)*{u}__rate "
      f"+ {u}__vel(3)*timestep*{u}__rate2')")
    m = f" + {u}__inertia_c(4)*{u}__mem" if mem else ""
    w(f"{md}.add_macro('{u}__inertia', '{u}__inertia_c(1)*{d}/sqr(timestep) + {u}__inertia_c(2)*{u}__rate/timestep "
      f"+ {u}__inertia_c(3)*{u}__rate2{m}')")


def _explicit_declarations(c: Ctx, u: str, sc: dict, w: ScriptWriter) -> None:
    """An explicit scheme: Newmark beta = 0 (u_n+1 = u_n + dt v_n + dt^2/2
    a_n known before the step, M a_n+1 = -G(u_n+1, v*, t_n+1), v* = v_n +
    (1 - gamma) dt a_n, v_n+1 = v* + gamma dt a_n+1), or the explicit
    generalized-alpha (M atilde_n = -G(u_n, v_n, t_n), atilde_n the memory
    u__mem: a_n+1 = (atilde_n - alpha_m a_n)/(1 - alpha_m), then u_n+1,
    v_n+1, all known before the step). explicit_predict_<model>() sets them
    at the new time, the implicit variables of the model are solved with
    them given, explicit_solve_<model>() solves the mass system with all the
    variables at the new time. Dot2_u, Dot_u: the data u__a, u__v; the
    inertia term of the model: zero (the mass solved apart)."""
    md, mf = c.py, c.mfs[u]
    am, b, g = M.explicit_parameters(sc)
    w(f"# Time scheme of {u}: {M.scheme_label(sc)} (alpha_m = {am:.6g}, beta = {b:.6g}, gamma = {g:.6g}):")
    w(f"#   {u} known before the step (explicit_predict_{ident(c.md['name'])}), the mass system solved "
      f"after it (explicit_solve_{ident(c.md['name'])})")
    names = ("prev", "rate", "rate2", "a", "v") + (("mem",) if sc["type"] != "explicit_newmark" else ())
    for name in names:
        w(f"{md}.add_initialized_fem_data('{u}__{name}', {mf}, np.zeros({mf}.nbdof()))")
    w(f"{md}.add_macro('Previous_{u}', '{u}__prev')")
    w(f"{md}.add_macro('Previous_Dot_{u}', '{u}__rate')")
    w(f"{md}.add_macro('Previous_Dot2_{u}', '{u}__rate2')")
    w(f"{md}.add_macro('Dot2_{u}', '{u}__a')")
    w(f"{md}.add_macro('Dot_{u}', '{u}__v')")
    w(f"{md}.add_macro('{u}__inertia', '0*{u}__a')   # (the inertia: the mass system, apart)")


def _explicit_code(c: Ctx, w: ScriptWriter) -> None:
    """explicit_setup_<model>(): the mass matrix of each explicit variable
    (its free dofs: those of no Dirichlet condition), factorized once or
    lumped, the stability limit of the time step (the largest eigenvalue of
    M^-1 K by power iterations, dt omega_max below the limit of the scheme);
    explicit_predict_<model>(predict) and explicit_solve_<model>(predict):
    a time step (predict False: the initial acceleration, at the current
    values). On the Dirichlet dofs, the imposed values and their time
    derivatives (central differences in time of their expression)."""
    md, name = c.py, ident(c.md["name"])
    info = {}
    for u, sc in c.explicit.items():
        mass = None
        for mod in c.md["modules"]:
            inertia = M.spec_of(mod).get("inertia")
            if inertia and mod.get(inertia["variable"]) == u:
                mass = inertia["expr"].replace("{u}", u).replace(f"{u}__inertia", u)
                mass = re.sub(rf"\bDot_{re.escape(u)}\b", u, mass)       # (first order: Runge-Kutta)
        timed = {n: e for n, _mf, e in c.timed}
        bcs = [(rg, d, timed.get(d)) for rg, d in c.dirichlet.get(u, [])]
        info[u] = (sc, M.explicit_parameters(sc), sc.get("mass", "consistent") == "lumped", mass, bcs)
    w("")
    w(f"EXPLICIT_{name} = {{}}   # variable: (i0, n, free dofs, Dirichlet dofs, M solve, M_ID)")
    for u, (sc, (am, b, g), lumped, mass, bcs) in info.items():
        mf = c.mfs[u]
        w("")
        w(f"def bc_{name}_{ident(u)}(t, dt):")
        w(f'    """{u} imposed at t on its Dirichlet dofs, its velocity, its acceleration (zero elsewhere)."""')
        w.indent = "    "
        w(f"n = {md}.interval_of_variable({u!r})[1]")
        w("out = [np.zeros(n), np.zeros(n), np.zeros(n)]")
        for rg, d, expr in bcs:
            if d is None:
                continue
            w(f"dofs = np.asarray({mf}.basic_dof_on_region({rg}), dtype=int)")
            if expr is None:
                w(f"out[0][dofs] = {md}.variable({d!r})[dofs]")
            else:
                w(f"g = time_derivatives({md}, {expr!r}, {mf}, t, dt)")
                w("for k in range(3):")
                w("    out[k][dofs] = g[k][dofs]")
        w("return out")
        w.indent = ""
    w("")
    w(f"def explicit_setup_{name}():")
    w(f'    """The mass matrices of the explicit variables of {c.md["name"]!r}, the stability limit."""')
    w.indent = "    "
    w(f"{md}.assembly('build_matrix')")
    w(f"K = {md}.tangent_matrix()")
    w("dt = (T_END - T_START) / N_STEPS")
    for u, (sc, (am, b, g), lumped, mass, bcs) in info.items():
        mf = c.mfs[u]
        order = M.variable_order(c.md, u)
        limit = M.rk_limit(sc, order) if M.is_runge_kutta(sc) else M.explicit_limit(sc)
        w(f"i0, n = {md}.interval_of_variable({u!r})")
        w(f"Mfull = gf.asm_generic({c.mim}, 2, {mass!r}, -1, {md})   # (the inertia term: its mass)")
        w("D = np.unique(np.concatenate([np.zeros(0, dtype=int)] + ["
          + ", ".join(f"np.asarray({mf}.basic_dof_on_region({rg}), dtype=int)" for rg, _d, _e in bcs) + "]))")
        w("I = np.setdiff1d(np.arange(n), D)")
        w("Muu = gf.Spmat('copy', Mfull, range(i0, i0 + n), range(i0, i0 + n))")
        w(f"solve_M, M_ID = mass_solver(Muu, I, D, {lumped!r}, {u!r})")
        w(f"EXPLICIT_{name}[{u!r}] = (i0, n, I, D, solve_M, M_ID)")
        w("KII = gf.Spmat('copy', gf.Spmat('copy', K, range(i0, i0 + n), range(i0, i0 + n)), list(I), list(I))")
        if order == 1:        # (dt lambda_max of M^-1 K)
            w("omega = max(power_iteration(lambda x: solve_M(np.asarray(KII.mult(x))), len(I)), 0.0)")
            w(f"limit = {limit!r} / omega if omega > 0 else np.inf   # (dt lambda_max <= {limit:.4g})")
        else:
            w("omega = np.sqrt(max(power_iteration(lambda x: solve_M(np.asarray(KII.mult(x))), len(I)), 0.0))")
            w(f"limit = {limit!r} / omega if omega > 0 else np.inf   # (dt omega_max <= {limit:.4g})")
        w(f"results['models'][{c.md['name']!r}].setdefault('stable_time_step', {{}})[{u!r}] = float(limit)")
        w("if dt > limit:")
        w(f"    raise RuntimeError(f'explicit scheme of {u}: the time step {{dt:.4g}} exceeds its stability "
          f"limit {{limit:.4g}} (dt {'lambda' if order == 1 else 'omega'}_max <= {limit:.4g}): at least "
          "{int(np.ceil((T_END - T_START) / limit))} time steps')")
        w("if dt > 0.9 * limit:")
        w(f"    results.setdefault('warnings', []).append(f'explicit scheme of {u}: the time step {{dt:.4g}} "
          "close to its stability limit {limit:.4g}')")
    w.indent = ""
    if c.runge_kutta:
        return                      # (its stages: _runge_kutta_code)
    w("")
    w(f"def explicit_predict_{name}(predict=True):")
    w('    """The explicit variables at the new time (known before the step: from the previous values;')
    w('    predict False: the current ones, for the initial acceleration), their velocity and')
    w('    acceleration (Newmark beta = 0: v_n + dt a_n and a_n meanwhile, for the implicit variables),')
    w('    on the Dirichlet dofs the imposed values and their derivatives."""')
    w.indent = "    "
    w(f"dt = float({md}.variable('timestep')[0])")
    w("t = T_NOW[0]")
    for u, (sc, (am, b, g), lumped, mass, bcs) in info.items():
        w(f"i0, n, I, D, solve_M, M_ID = EXPLICIT_{name}[{u!r}]")
        w(f"un, vn, an = ({md}.variable('{u}__prev'), {md}.variable('{u}__rate'), {md}.variable('{u}__rate2'))")
        w("if predict:")
        if sc["type"] == "explicit_newmark":
            w("    u1, v1, a1 = un + dt * vn + 0.5 * dt * dt * an, vn + dt * an, an")
        else:
            w(f"    a1 = ({md}.variable('{u}__mem') - {am!r} * an) / {1 - am!r}")
            w(f"    u1 = un + dt * vn + dt * dt * ({0.5 - b!r} * an + {b!r} * a1)")
            w(f"    v1 = vn + dt * ({1 - g!r} * an + {g!r} * a1)")
        w("else:")
        w(f"    u1, v1, a1 = {md}.variable({u!r}), vn, 0 * an")
        w("u1, v1, a1 = np.array(u1), np.array(v1), np.array(a1)")
        if bcs:
            w(f"g = bc_{name}_{ident(u)}(t, dt)")
            if sc["type"] == "explicit_newmark":
                w("u1[D], v1[D], a1[D] = g[0][D], g[1][D], g[2][D]")
            else:           # (a1: the acceleration of the scheme, from the memory, also there)
                w("u1[D], v1[D] = g[0][D], g[1][D]")
                w("if not predict:")
                w("    a1[D] = g[2][D]")
        w(f"{md}.set_variable({u!r}, u1)")
        w(f"{md}.set_variable('{u}__v', v1)")
        w(f"{md}.set_variable('{u}__a', a1)")
    w.indent = ""
    w("")
    w(f"def explicit_solve_{name}(predict=True):")
    w('    """The mass system, the other variables at the new time: M a = -G (G: the residual without')
    w('    the inertia). Newmark beta = 0: a_n+1 (the velocity v* + gamma dt a_n+1; v*, the damping, at the')
    w('    predicted velocity); generalized-alpha: the memory atilde_n+1, the acceleration at t_n+1 (on the')
    w('    dofs of a Dirichlet condition, that of the imposed value). predict False: the initial')
    w('    acceleration (and memory)."""')
    w.indent = "    "
    w(f"dt = float({md}.variable('timestep')[0])")
    w("t = T_NOW[0]")
    for u, (sc, (am, b, g), lumped, mass, bcs) in info.items():
        if sc["type"] == "explicit_newmark":
            w(f"vn, an = {md}.variable('{u}__rate'), {md}.variable('{u}__rate2')")
            w(f"v = np.array(vn + {1 - g!r} * dt * an if predict else vn)   # (v*: the damping)")
            if bcs:
                w(f"D = EXPLICIT_{name}[{u!r}][3]")
                w(f"v[D] = np.asarray({md}.variable('{u}__v'))[D]")
            w(f"{md}.set_variable('{u}__v', v)")
    w(f"{md}.assembly('build_all')")
    w(f"r = np.array({md}.rhs())")
    w(f"if LINEAR[{c.md['name']!r}]:      # (a linear model: its right-hand side F, not its residual)")
    w(f"    r = r - {md}.tangent_matrix().mult({md}.from_variables())")
    w("")
    w("def mass_system(i0, n, I, D, solve_M, M_ID, aD):")
    w("    a = np.array(aD)")
    w("    rI = r[i0:i0 + n][I]")
    w("    if M_ID is not None and len(D):")
    w("        rI = rI - np.asarray(M_ID.mult(a[D]))")
    w("    a[I] = solve_M(rI)")
    w("    return a")
    w("")
    for u, (sc, (am, b, g), lumped, mass, bcs) in info.items():
        w(f"i0, n, I, D, solve_M, M_ID = EXPLICIT_{name}[{u!r}]")
        acc_now = f"bc_{name}_{ident(u)}(t, dt)[2]" if bcs else "np.zeros(n)"
        if sc["type"] == "explicit_newmark":
            w(f"a = mass_system(i0, n, I, D, solve_M, M_ID, {acc_now})")
            w(f"{md}.set_variable('{u}__a', a)")
            w("if predict:              # (on the Dirichlet dofs: the derivative of the imposed value)")
            w(f"    v = np.array({md}.variable('{u}__v'))")
            w(f"    v[I] += {g!r} * dt * a[I]")
            w(f"    {md}.set_variable('{u}__v', v)")
        else:
            w(f"{md}.set_variable('{u}__mem', mass_system(i0, n, I, D, solve_M, M_ID, {acc_now}))")
            w("if not predict:          # (the initial acceleration: M a_0 = -G_0)")
            w(f"    {md}.set_variable('{u}__a', mass_system(i0, n, I, D, solve_M, M_ID, {acc_now}))")
    w.indent = ""


def _runge_kutta_code(c: Ctx, w: ScriptWriter, args: str, linear: str) -> None:
    """The explicit Runge-Kutta schemes of a model (its variables in time,
    all of the same scheme): runge_kutta_rates_<model>(t), the derivatives
    at the time t of the current values (the other variables, stationary,
    solved; the mass systems M a = -G, M u' = -G at first order, G all the
    terms but the inertia; on the Dirichlet dofs, the derivatives of the
    imposed values); runge_kutta_step_<model>(), a time step, its stages
    from the Butcher tableau (at second order, on the system u' = v, v' =
    a), the first one the derivatives at the start of the step (kept from
    the end of the previous one), the last evaluation that of the end of
    the step (its derivatives, and the other variables, at the new time);
    runge_kutta_start_<model>(), the derivatives at the start."""
    md, name = c.py, ident(c.md["name"])
    rk = c.runge_kutta
    kind = next(iter(rk.values()))["type"]
    a, b, cc = M.RK_TABLEAUX[kind]
    order = {u: M.variable_order(c.md, u) for u in rk}
    bcs = {u: bool(c.dirichlet.get(u)) for u in rk}
    rest = [v["name"] for v in c.md["variables"] if v["name"] not in rk]
    w("")
    w(f"def runge_kutta_rates_{name}(t):")
    w(f'    """The derivatives at t of the current values of {", ".join(rk)} ({M.scheme_label(next(iter(rk.values())))}):')
    w('    the other variables solved, M a = -G (first order: M u\' = -G) on the free dofs."""')
    w.indent = "    "
    w(f"dt = float({md}.variable('timestep')[0])")
    w("set_time(t, dt)")
    if rest:
        w(f"for v in {list(rk)!r}:")
        w(f"    {md}.disable_variable(v)")
        w("try:")
        w(f"    solve({md}, results['models'][{c.md['name']!r}]{args}, check_linear={linear})")
        w("finally:")
        w(f"    for v in {list(rk)!r}:")
        w(f"        {md}.enable_variable(v)")
    w(f"{md}.assembly('build_all')")
    w(f"r = np.array({md}.rhs())")
    w(f"if LINEAR[{c.md['name']!r}]:      # (a linear model: its right-hand side F, not its residual)")
    w(f"    r = r - {md}.tangent_matrix().mult({md}.from_variables())")
    w("out = {}")
    for u in rk:
        w(f"i0, n, I, D, solve_M, M_ID = EXPLICIT_{name}[{u!r}]")
        if bcs[u]:
            w(f"x = np.array(bc_{name}_{ident(u)}(t, dt)[{order[u]}])   # (on D: the derivative imposed)")
        else:
            w("x = np.zeros(n)")
        w("rI = r[i0:i0 + n][I]")
        w("if M_ID is not None and len(D):")
        w("    rI = rI - np.asarray(M_ID.mult(x[D]))")
        w("x[I] = solve_M(rI)")
        w(f"out[{u!r}] = x")
    w("return out")
    w.indent = ""
    w("")
    w(f"def runge_kutta_set_{name}(t, values):")
    w('    """The variables (and velocities) of the stage at t, the imposed values on the Dirichlet dofs."""')
    w.indent = "    "
    w(f"dt = float({md}.variable('timestep')[0])")
    for u in rk:
        w(f"x = np.array(values[{u!r}][0])")
        if order[u] == 2:
            w(f"v = np.array(values[{u!r}][1])")
        if bcs[u]:
            w(f"D = EXPLICIT_{name}[{u!r}][3]")
            w(f"g = bc_{name}_{ident(u)}(t, dt)")
            w("x[D] = g[0][D]")
            if order[u] == 2:
                w("v[D] = g[1][D]")
        w(f"{md}.set_variable({u!r}, x)")
        if order[u] == 2:
            w(f"{md}.set_variable('{u}__v', v)")
    w.indent = ""
    w("")
    w(f"def runge_kutta_step_{name}():")
    w(f'    """A time step of {M.scheme_label(next(iter(rk.values())))}: the stages (a, b, c) = {a!r},')
    w(f'    {b!r}, {cc!r}; at the end, the derivatives and the other variables at the new time."""')
    w.indent = "    "
    w(f"dt = float({md}.variable('timestep')[0])")
    w("t1 = T_NOW[0]")
    w("t0 = t1 - dt")
    w(f"A, B, C = {a!r}, {b!r}, {cc!r}")
    w("Y0, K = {}, [{}]          # the values at t0; the derivatives of the stages (the first: at t0)")
    for u in rk:
        if order[u] == 2:
            w(f"Y0[{u!r}] = (np.array({md}.variable('{u}__prev')), np.array({md}.variable('{u}__rate')))")
            w(f"K[0][{u!r}] = (Y0[{u!r}][1], np.array({md}.variable('{u}__rate2')))")
        else:
            w(f"Y0[{u!r}] = (np.array({md}.variable('{u}__prev')),)")
            w(f"K[0][{u!r}] = (np.array({md}.variable('{u}__rate')),)")
    w("")
    w("def combine(coefs):")
    w("    return {u: tuple(y + dt * sum(cf * k[u][j] for cf, k in zip(coefs, K) if cf)")
    w("                      for j, y in enumerate(Y0[u])) for u in Y0}")
    w("")
    w("for i in range(1, len(B)):")
    w("    Y = combine(A[i])")
    w(f"    runge_kutta_set_{name}(t0 + C[i] * dt, Y)")
    for u in rk:
        if order[u] == 1:       # (Dot_u in the other terms: the last derivative)
            w(f"    {md}.set_variable('{u}__v', K[-1][{u!r}][0])")
    w(f"    rates = runge_kutta_rates_{name}(t0 + C[i] * dt)")
    w("    K.append({u: ((Y[u][1], rates[u]) if len(Y[u]) == 2 else (rates[u],)) for u in Y0})")
    w("Y = combine(B)")
    w(f"runge_kutta_set_{name}(t1, Y)")
    for u in rk:
        if order[u] == 1:
            w(f"{md}.set_variable('{u}__v', K[-1][{u!r}][0])")
    w(f"rates = runge_kutta_rates_{name}(t1)      # (the derivatives at t1: the first stage of the next step)")
    for u in rk:
        w(f"{md}.set_variable('{u}__{'a' if order[u] == 2 else 'v'}', rates[{u!r}])")
    w.indent = ""
    w("")
    w(f"def runge_kutta_start_{name}():")
    w('    """The derivatives at the start (and the other variables there): the first stage."""')
    w.indent = "    "
    for u in rk:
        if order[u] == 2:
            w(f"{md}.set_variable('{u}__v', {md}.variable('{u}__rate'))")
    w("values = {}")
    for u in rk:
        vel = f", {md}.variable('{u}__v')" if order[u] == 2 else ","
        w(f"values[{u!r}] = ({md}.variable({u!r}){vel})")
    w(f"runge_kutta_set_{name}(T_NOW[0], values)")
    w(f"rates = runge_kutta_rates_{name}(T_NOW[0])")
    for u in rk:
        if order[u] == 2:
            w(f"{md}.set_variable('{u}__a', rates[{u!r}])")
            w(f"{md}.set_variable('{u}__rate2', rates[{u!r}])")
            w(f"{md}.set_variable('{u}__prev', {md}.variable({u!r}))")
            w(f"{md}.set_variable('{u}__rate', {md}.variable('{u}__v'))")
        else:
            w(f"{md}.set_variable('{u}__v', rates[{u!r}])")
            w(f"{md}.set_variable('{u}__rate', rates[{u!r}])")
            w(f"{md}.set_variable('{u}__prev', {md}.variable({u!r}))")
    w.indent = ""


def _is_zero(pieces) -> bool:
    """A property zero everywhere (its values all the number 0)."""
    def zero(v):
        if isinstance(v, list):
            return all(zero(x) for x in v)
        try:
            return not isinstance(v, bool) and float(v) == 0.0
        except (TypeError, ValueError):
            return False
    return bool(pieces) and all("material" not in pc and zero(pc.get("value")) for pc in pieces)


def declare_model(c: Ctx, w: ScriptWriter) -> None:
    """The gf.Model of a model, its variables, data and macros (no term): also
    the context in which gwfl.py checks the expressions."""
    md = c.py
    w(f"{md} = gf.Model('real')")
    for v in c.md["variables"]:
        if v.get("selection"):
            w(f"{md}.add_filtered_fem_variable({v['name']!r}, {c.mfs[v['name']]}, {c.rg(v['selection'])})")
        else:
            w(f"{md}.add_fem_variable({v['name']!r}, {c.mfs[v['name']]})")
    for im in c.md["imports"]:
        w(f"# Imported: {im['variable']} of model {im['model']} (updated before each solve)")
        w(f"{md}.add_initialized_fem_data({im['name']!r}, {c.mfs[im['name']]}, "
          f"np.zeros({c.mfs[im['name']]}.nbdof()))")
    coordinates(w, md, c.dim)
    time_declarations(c, w)
    parameters(c.model, c.md, w, md)
    deg = max([int(v.get("degree", 1)) for v in c.md["variables"]] + [1])
    w("")
    w("# Data defined per selection (fields, then module properties): discontinuous")
    w(f"{c.mf_data} = gf.MeshFem({c.m}, 1)")
    w(f"{c.mf_data}.set_classical_discontinuous_fem({deg})")
    if any(cd["type"] == "normal_dirichlet" for cd in c.md["conditions"]):
        w(f"mf_data_scalar_{ident(c.md['name'])} = gf.MeshFem({c.m}, 1)")
        w(f"mf_data_scalar_{ident(c.md['name'])}.set_classical_fem({deg})")
    for mod in c.md["modules"]:
        if mod["type"] in FIRST:
            w("")
            FIRST[mod["type"]](c, mod, w)
    _fields(c, w)
    _properties(c, w)
    for i, mod in enumerate(c.md["modules"], start=1):
        w("")
        w(f"# Module {i}: {M.MODULE_SPECS[mod['type']]['label']}")
        MODULES[mod["type"]][0](c, mod, i, w)


def setup_model(c: Ctx, w: ScriptWriter) -> None:
    for i, mod in enumerate(c.md["modules"], start=1):
        w("")
        MODULES[mod["type"]][1](c, mod, i, w)
        for u, inertia in M.inertias(mod):
            if not (c.transient and M.scheme_of(c.model, c.md, u) is not None):
                continue
            expr = inertia["expr"].replace("{u}", u)
            if u in c.runge_kutta and inertia["order"] == 1:
                w(f"# Time derivative: {expr}, its mass system solved apart (Runge-Kutta)")
            else:
                w(f"# Time derivative: {expr}")
                w(f"LINEAR[{c.md['name']!r}] &= add_term({c.py}, {c.mim}, {expr!r})")
            for prop, dexpr in inertia.get("damping", {}).items():
                if not _is_zero(mod.get("properties", {}).get(prop)):
                    dexpr = dexpr.replace("{u}", u)
                    w(f"# Damping ({prop}): {dexpr}")
                    w(f"LINEAR[{c.md['name']!r}] &= add_term({c.py}, {c.mim}, {dexpr!r})")
    if c.md["terms"]:
        w("")
        _terms(c, w)
    _conditions(c, w)


HELPERS = '''
def progress(kind, **data):
    """A line for the window of the Lab (GETFEM_LAB_PROGRESS set): a time
    step done, the fields saved."""
    if os.environ.get('GETFEM_LAB_PROGRESS'):
        print(f'@{kind} ' + json.dumps(data), flush=True)


def on_region(mf, rg):
    """Degrees of freedom of mf on a region (-1: all)."""
    return np.arange(mf.nbdof()) if rg < 0 else mf.basic_dof_on_region(rg)


def add_term(md, mim, expr, region=-1, linear='auto'):
    """A term of the weak formulation (the terms sum to zero); 'auto': linear
    if GetFEM accepts it as such. Returns whether it is linear."""
    if linear == 'auto':
        try:
            md.add_linear_term(mim, expr, region)
            return True
        except RuntimeError:
            linear = False
    if linear:
        md.add_linear_term(mim, expr, region)
    else:
        md.add_nonlinear_term(mim, expr, region)
    return bool(linear)


SOLVED = set()


def mass_solver(Muu, I, D, lumped, name):
    """M a = r on the free dofs I of an explicit variable (D: its Dirichlet
    dofs): lumped (the sums of the rows of M), or factorized once (SciPy's
    SuperLU if available, GetFEM's otherwise); and M_ID (None if lumped)."""
    if lumped:
        d = np.asarray(Muu.mult(np.ones(Muu.size()[1])))[I]
        if np.any(d <= 0):
            raise RuntimeError(f'the lumped mass of {name} is not positive (P2 elements on simplices?): '
                               'take the consistent mass')
        return (lambda r: r / d), None
    MII = gf.Spmat('copy', Muu, list(I), list(I))
    MID = gf.Spmat('copy', Muu, list(I), list(D)) if len(D) else None
    try:
        import scipy.sparse
        import scipy.sparse.linalg
        jc, ir = MII.csc_ind()
        lu = scipy.sparse.linalg.splu(scipy.sparse.csc_matrix((MII.csc_val(), ir, jc), shape=MII.size()))
        return lu.solve, MID
    except ImportError:
        return (lambda r: np.asarray(gf.linsolve_superlu(MII, r)[0]).ravel()), MID


def power_iteration(op, n, iterations=100):
    """The largest eigenvalue of op (M^-1 K: real, positive), by power iterations."""
    if n == 0:
        return 0.0
    x, lam = np.random.default_rng(0).standard_normal(n), 0.0
    for _ in range(iterations):
        y = op(x)
        lam = np.linalg.norm(y) / np.linalg.norm(x)
        if lam == 0.0:
            break
        x = y / np.linalg.norm(y)
    return float(lam)


def scipy_csc(A):
    """A GetFEM sparse matrix as a SciPy one (CSC)."""
    import scipy.sparse
    jc, ir = A.csc_ind()
    return scipy.sparse.csc_matrix((A.csc_val(), ir, jc), shape=A.size())


def eigen_modes(K, Mm, free, k, sigma, native=None):
    """The k eigenvalues of K x = lambda M x nearest to sigma, on the free
    dofs (K, M: SciPy matrices), sorted, their vectors (M-normalized when M
    is positive on them), the eigensolver used: ARPACK in shift-invert mode,
    a factorization of K - sigma M; GetFEM's gf.eigsh if it is built with
    ARPACK-ng (as getfem-rs; native: K and M as GetFEM matrices) for a
    symmetric problem, SciPy's otherwise (eigsh; eigs if nonsymmetric, the
    real parts); a small system: dense (SciPy's LAPACK)."""
    import scipy.linalg
    import scipy.sparse.linalg as sla
    K, Mm = K[free][:, free].tocsc(), Mm[free][:, free].tocsc()
    n = len(free)
    symmetric = abs(K - K.T).max() <= 1e-10 * max(abs(K).max(), 1e-300)
    linked = getattr(gf, 'util_arpack_linked', lambda: True)
    if symmetric and native is not None and hasattr(gf, 'eigsh') and n > max(4 * k, 200) and linked():
        f = [int(i) for i in free]
        vals, modes = gf.eigsh(gf.Spmat('copy', native[0], f, f), gf.Spmat('copy', native[1], f, f),
                               nev=k, sigma=sigma)
        used = 'GetFEM eigsh (ARPACK)'
        vals, vecs = np.asarray(vals), np.asarray(modes).T
    elif n <= max(4 * k, 200):
        used = 'dense (LAPACK)'
        A, B = K.toarray(), Mm.toarray()
        vals, vecs = scipy.linalg.eig(A, B)
        ok = np.isfinite(vals) & (np.abs(vals) < 1e15 * max(np.abs(np.diag(A)).max(), 1e-300)
                                  / max(np.abs(np.diag(B)).max(), 1e-300))
        vals, vecs = vals[ok], vecs[:, ok]
        keep = np.argsort(np.abs(vals - sigma))[:k]
        vals, vecs = vals[keep], vecs[:, keep]
    else:
        used = 'SciPy ' + ('eigsh' if symmetric else 'eigs') + ' (ARPACK)'
        lu = sla.splu((K - sigma * Mm).tocsc())
        op = sla.LinearOperator((n, n), matvec=lu.solve, dtype=float)
        if symmetric:
            vals, vecs = sla.eigsh(K, k, Mm, sigma=sigma, OPinv=op, which='LM')
        else:
            vals, vecs = sla.eigs(K, k, Mm, sigma=sigma, OPinv=op, which='LM')
    if np.abs(np.imag(vals)).max(initial=0.0) > 1e-8 * max(np.abs(vals).max(initial=0.0), 1e-300):
        raise RuntimeError('complex eigenvalues (a nonsymmetric problem, a convection?): its modes are '
                           'not computed here')
    vals, vecs = np.real(vals), np.real(vecs)
    order = np.argsort(vals)
    vals, vecs = vals[order], vecs[:, order]
    for j in range(vecs.shape[1]):
        m = float(vecs[:, j] @ (Mm @ vecs[:, j]))
        if m > 0:
            vecs[:, j] /= np.sqrt(m)
    return vals, vecs, used


def time_derivatives(md, expr, mf, t, dt):
    """An expression of the time t interpolated on mf, its first and second
    derivatives in time (central differences, h = dt/10)."""
    h, g = 0.1 * dt, []
    for s in (t - h, t, t + h):
        md.set_time(s)
        g.append(np.asarray(md.interpolation(expr, mf)))
    md.set_time(t)
    return g[1], (g[2] - g[0]) / (2 * h), (g[2] - 2 * g[1] + g[0]) / h**2


def line_curve(md, mesh, expr, a, b, n, label):
    """A curve of a plot: expr at n points of the segment a b (None outside
    the domain), against the distance from a."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    s = np.linspace(0.0, 1.0, n)
    pts = a[:, None] + np.outer(b - a, s)
    inside = np.asarray(md.interpolation('1', pts, mesh)) > 0.5
    y = np.asarray(md.interpolation(expr, pts, mesh), float)
    if y.size != n:
        raise RuntimeError(f'plot: the expression {expr!r} is not scalar (its norm: Norm(...), a '
                           'component: (...)(1))')
    return {'label': label, 'x': [float(x) for x in s * np.linalg.norm(b - a)],
            'y': [float(v) if ok else None for v, ok in zip(y, inside)]}


def point_value(md, mesh, expr, p):
    """expr at the point p (None outside the domain)."""
    pts = np.asarray(p, float)[:, None]
    if np.asarray(md.interpolation('1', pts, mesh))[0] < 0.5:
        return None
    y = np.asarray(md.interpolation(expr, pts, mesh), float)
    if y.size != 1:
        raise RuntimeError(f'plot: the expression {expr!r} is not scalar')
    return float(y[0])


def first_solve(name):
    """Whether a model is solved for the first time."""
    first = name not in SOLVED
    SOLVED.add(name)
    return first


def save_state(md, names, file):
    """The state of a model at a saved time (its time, its variables and the
    data its expressions depend on, those it has), for a post-processing
    without solving again (post_getfem.py)."""
    values = {}
    for n in names:
        try:
            values[n] = md.variable(n)
        except RuntimeError:
            pass
    np.savez(file, __t=md.get_time(), __dt=md.get_time_step(), **values)
    if os.path.exists(file[:-4] + '.post.vtu'):          # (computed from the state before)
        os.remove(file[:-4] + '.post.vtu')


def write_pvd(name, series):
    """A ParaView collection of the VTU files of a series (their times)."""
    with open(name, 'w', encoding='utf-8') as f:
        f.write('<?xml version="1.0"?>\\n<VTKFile type="Collection" version="0.1">\\n<Collection>\\n')
        for t, vtu in zip(series.get('t_vtu', series['t']), series['vtu']):
            f.write(f'  <DataSet timestep="{t!r}" part="0" file="{vtu}"/>\\n')
        f.write('</Collection>\\n</VTKFile>\\n')


NEWTON_COLUMNS = ('method', 'residual', 'scaled_residual', 'increment', 'step', 'load',
                  'evaluations', 'linear_solves')


def has_variable(md, name):
    """Whether the model has this variable or data."""
    try:
        md.variable(name)
        return True
    except RuntimeError:
        return False


class NewtonFailure(RuntimeError):
    """Newton's method did not converge (a time step can be cut into substeps)."""


def solve(md, R, max_iter=100, rtol=1e-8, max_res=0., check_linear=True, lsolver='auto'):
    """Solve a model and check the result (check_linear: the linear system);
    R: its results entries. Newton's method with a scaled residual norm:
    rtol, its relative tolerance, max_res an absolute one (0: none),
    max_iter a cap on its linear solves; lsolver: the solver of the linear
    systems. The history of a nonlinear solve (one row a step) in
    R['newton'], by columns (a GetFEM with the option 'history')."""
    t = time.perf_counter()
    options = ['rtol', rtol, 'atol', max_res, 'max_iter', max_iter]
    if lsolver != 'auto':
        if lsolver == 'mumps' and not gf.util_mumps_linked():
            R.setdefault('warnings', []).append('MUMPS is not available in this GetFEM: SuperLU used')
            lsolver = 'superlu'
        options += ['lsolver', lsolver]
        R['linear_solver'] = lsolver
    try:
        nbit, converged, message, history = md.solve(*options, 'history')
        history = np.reshape(history, (-1, len(NEWTON_COLUMNS)))
        if len(history):
            R['newton'] = {c: history[:, j].tolist() for j, c in enumerate(NEWTON_COLUMNS)}
    except RuntimeError as e:          # (a GetFEM without the history: options parsed first)
        if "bad option: history" not in str(e):
            raise
        nbit, converged, message = md.solve(*options)
    R['nb_dofs'] = int(md.nbdof())
    R['iterations'] = int(nbit)
    converged = bool(converged)
    if converged and message and message not in R.setdefault('notes', []):
        R['notes'].append(message)      # (a remark: a convergence at the rounding level...)
    if check_linear:
        # Check that the system was actually solved: on a singular system some
        # GetFEM versions only emit a warning and leave a zero solution.
        md.assembly('build_all')
        K, F, U = md.tangent_matrix(), md.rhs(), md.from_variables()
        residual = np.linalg.norm(K.mult(U) - F) / max(np.linalg.norm(F), 1e-300)
        R['relative_residual'] = float(residual)
        if not residual < 1e-6:
            if lsolver.startswith(('cg/', 'gmres/')):
                raise RuntimeError(f'the iterative linear solver {lsolver} did not converge (relative '
                                   f'residual {residual:.1e}): choose a direct one or another '
                                   'preconditioner (CG: a symmetric positive definite system only)')
            raise RuntimeError(f'solve failed (relative residual {residual:.1e}): the system is '
                               'probably singular, check the boundary conditions')
    elif not converged:
        raise NewtonFailure(f'Newton iterations did not converge: {message}')
    if check_linear and not converged:
        R.setdefault('warnings', []).append(
            'the linear system is singular: the solution is not unique '
            '(for instance a rigid body motion is not prevented)')
    R['time_s'] = time.perf_counter() - t
'''


def _solver_code(model: dict, ctxs: list[Ctx], w: ScriptWriter, previous: bool = False) -> None:
    """solve_<model>() for each model, and the main solver."""
    by = {c.md["name"]: c for c in ctxs}
    for c in ctxs:
        s = c.md["solver"]
        exp = list(c.explicit) if c.transient else []
        if exp:
            _explicit_code(c, w)
        w("")
        if c.partial:
            names = [v["name"] for v in c.md["variables"]]
            w(f"def solve_{ident(c.md['name'])}(only=None):")
            w(f'    """only: the variables solved (a partial step), the others of the model given."""')
        else:
            w(f"def solve_{ident(c.md['name'])}():")
        w.indent = "    "
        for im in c.md["imports"]:
            src = by[im["model"]]
            w(f"{c.py}.set_variable({im['name']!r}, {src.py}.variable({im['variable']!r}))")
        if c.partial:
            w(f"given = [v for v in {names!r} if only is not None and v not in only]")
            w(f"given += [mult for v in given for mult in MULTIPLIERS[{c.md['name']!r}].get(v, [])]")
            w("for v in given:")
            w(f"    {c.py}.disable_variable(v)")
        args = ""
        if s.get("max_iter"):
            args += f", max_iter={int(s['max_iter'])}"
        if s.get("rtol") is not None:
            args += f", rtol={float(s['rtol'])!r}"
        if s.get("max_res"):
            args += f", max_res={float(s['max_res'])!r}"
        if s.get("linear_solver", "auto") != "auto":
            args += f", lsolver={s['linear_solver']!r}"
        linear = "True" if s["type"] == "linear" else "False" if s["type"] == "newton" else f"LINEAR[{c.md['name']!r}]"
        if c.transient:                  # (the linear system checked at the first time step only)
            linear = f"{linear} and first_solve({c.md['name']!r})"
        if c.transient and c.runge_kutta:      # the stages of Runge-Kutta (the others solved at each one)
            w(f"runge_kutta_step_{ident(c.md['name'])}()")
            w.indent = ""
            _runge_kutta_code(c, w, args, linear)
            continue
        if exp:                          # the explicit variables: their step, then given to the others
            if not c.partial:
                w("given = []")
            n = ident(c.md["name"])
            if c.partial:
                w(f"step = only is None or any(v in only for v in {exp!r})")
                w("if step:")
                w(f"    explicit_predict_{n}()   # (known before the step: given to the implicit variables)")
            else:
                w(f"explicit_predict_{n}()   # (known before the step: given to the implicit variables)")
            w(f"given += [v for v in {exp!r} if v not in given]")
            w("for v in given:")
            w(f"    {c.py}.disable_variable(v)")
            rest = [v["name"] for v in c.md["variables"] if v["name"] not in exp]
            w("try:")
            w(f"    if [v for v in {rest!r} if v not in given]:      # (the other variables, implicit)")
            w(f"        solve({c.py}, results['models'][{c.md['name']!r}]{args}, check_linear={linear})")
            w("finally:")
            w("    for v in given:")
            w(f"        {c.py}.enable_variable(v)")
            if c.partial:
                w("if step:")
                w(f"    explicit_solve_{n}()     # (their acceleration, the others at the new time)")
            else:
                w(f"explicit_solve_{n}()     # (their acceleration, the others at the new time)")
        elif c.partial:
            w("try:")
            w(f"    solve({c.py}, results['models'][{c.md['name']!r}]{args}, check_linear={linear})")
            w("finally:")
            w("    for v in given:")
            w(f"        {c.py}.enable_variable(v)")
        else:
            w(f"solve({c.py}, results['models'][{c.md['name']!r}]{args}, check_linear={linear})")
        w.indent = ""
    solver = M.main_solver(model)
    w("")
    w(f"# Solver {solver['name']!r}: {solver['type']} of {', '.join(map(str, solver['steps']))}")
    if solver["type"] == "transient":
        _transient_code(model, solver, ctxs, w, previous)
        return
    if solver["type"] == "modal":
        _modal_code(model, solver, by[M.step_models(solver)[0]], w)
        return
    _coupled_code(solver, solver["type"], by, w)


def _modal_code(model: dict, solver: dict, c: Ctx, w: ScriptWriter) -> None:
    """The eigenmodes of a model: K its tangent matrix at the current
    values, M the assembly of the time derivatives of its modules (their
    inertia term, with u for its derivative); the dofs of the Dirichlet
    conditions by simplification removed (those recorded, and the rows of
    K reduced to their diagonal); the modes nearest to the shift
    (eigen_modes). Each mode written to a VTU file (post-processed as a
    solution: its fields), scaled to a largest value 1 of the variables with
    a time derivative; the results as a series of the mode numbers; the
    values of the variables restored."""
    md, name = c.py, c.md["name"]
    order = M.modal_order(c.md)
    vals, _ = P.values(model)
    shift = P.scalar(solver.get("shift", 0.0), vals)
    sigma = (2 * math.pi * shift) ** 2 if order == 2 else shift
    k = int(solver.get("modes", 6))
    masses = []
    timed = M.modal_variables(c.md)          # (those of a lower order: quasi-static, no mass)
    for mod in c.md["modules"]:
        inertia = M.spec_of(mod).get("inertia")
        u = M.inertia_variable(mod)
        if inertia and u in timed:
            e = inertia["expr"].replace("{u}", u).replace(f"{u}__inertia", u)
            masses.append(re.sub(rf"\bDot_{re.escape(u)}\b", u, e))
    stem = Path(c.md["vtu"]).stem if c.md.get("vtu") else None
    what = "omega^2 (rad/s)^2" if order == 2 else "decay rate (1/s)"
    w(f"# The eigenmodes of {name!r}: K phi = lambda M phi, lambda = {what}, the {k} nearest to "
      f"{sigma:g}")
    w("t_modal = time.perf_counter()")
    w(f"R = results['models'][{name!r}]")
    w(f"kept = {md}.from_variables()          # (the values, restored after)")
    w(f"{md}.assembly('build_matrix')")
    w(f"Kg = {md}.tangent_matrix()")
    w(f"Mg = gf.asm_generic({c.mim}, 2, {' + '.join(masses)!r}, -1, {md})")
    w("K, Mm = scipy_csc(Kg), scipy_csc(Mg)")
    w("N = K.shape[0]")
    w("D = [np.zeros(0, dtype=int)]       # the dofs of the Dirichlet conditions by simplification")
    for u, bcs in c.dirichlet.items():
        mf = c.mfs[u]
        for rg, _d in bcs:
            w(f"D.append({md}.interval_of_variable({u!r})[0] + np.asarray({mf}.basic_dof_on_region({rg}), "
              "dtype=int))")
    w("Kr = K.tocsr()                     # (and the rows of K reduced to their diagonal)")
    w("nnz = np.diff(Kr.indptr)")
    w("single = np.where(nnz == 1)[0]")
    w("D.append(single[Kr.indices[Kr.indptr[single]] == single])")
    w("free = np.setdiff1d(np.arange(N), np.concatenate(D))")
    w(f"sigma = {sigma!r}")
    w("if sigma == 0.0:                    # (a little below 0: a free body, its rigid modes at 0)")
    w("    dK, dM = np.abs(K.diagonal()[free]), np.abs(Mm.diagonal()[free])")
    w("    sigma = -1e-8 * dK.max(initial=1.0) / max(dM.max(initial=1.0), 1e-300)")
    w(f"k = min({k}, len(free) - 2)")
    w("if k < 1:")
    w(f"    raise RuntimeError('modal analysis of {name}: too few free degrees of freedom')")
    w("lam, phi, R['eigensolver'] = eigen_modes(K, Mm, free, k, sigma, (Kg, Mg))")
    w("R['nb_dofs'] = int(N)")
    w("R['eigenvalues'] = [float(x) for x in lam]")
    if order == 2:
        w("R['frequencies'] = [float(np.sqrt(max(x, 0.0)) / (2 * np.pi)) for x in lam]   # (Hz)")
        series = "frequency"
        label = "f'mode {j + 1}: f = {np.sqrt(max(lam[j], 0.0)) / (2 * np.pi):.6g} Hz'"
    else:
        w("R['time_constants'] = [float(1 / x) if x > 0 else None for x in lam]   # (s)")
        series = "rate"
        label = "f'mode {j + 1}: rate {lam[j]:.6g} 1/s'"
    # the effective masses: the vector variables of the dimension of the mesh (displacements)
    rigid = [v["name"] for v in c.md["variables"] if v["name"] in timed and M.variable_kind(v) == M.VECTOR]
    if order == 2 and rigid:
        w("# The effective mass of each mode along each axis, (phi^T M r)^2 (phi M-normalized, r the unit")
        w("# translation of the displacements, on the free dofs); the mass moved, r^T M r")
        w("R['effective_mass'], R['mass'] = {}, {}")
        for d, ax in enumerate("xyz"[:c.dim]):
            vec = "[" + ", ".join("1" if j == d else "0" for j in range(c.dim)) + "]"
            w("r = np.zeros(N)")
            for u in rigid:
                w(f"i0, n = {md}.interval_of_variable({u!r})")
                w(f"r[i0:i0 + n] = {md}.interpolation({vec!r}, {c.mfs[u]})")
            w("r = r[free]")
            w("Mr = Mm[free][:, free] @ r")
            w(f"R['effective_mass'][{ax!r}] = [float((phi[:, j] @ Mr) ** 2) for j in range(len(lam))]")
            w(f"R['mass'][{ax!r}] = float(r @ Mr)")
    w(f"S = {{'t': [], 'vtu': [], 'labels': [], {series!r}: []}}")
    w("for j in range(len(lam)):")
    w.indent = "    "
    w("x = np.zeros(N)")
    w("x[free] = phi[:, j]")
    w(f"{md}.to_variables(x)")
    w(f"big = max(np.abs({md}.variable(u)).max(initial=0.0) for u in {timed!r})")
    w("i = max(range(N), key=lambda i: abs(x[i]))")
    w("x *= (1.0 if x[i] >= 0 else -1.0) / (big if big > 0 else 1.0)   # (largest value 1, positive)")
    w(f"{md}.to_variables(x)")
    w(f"results['models'][{name!r}] = {{}}")
    vtu = f"f'{stem}_mode{{j + 1:03d}}.vtu'" if stem else "None"
    w(f"post_{ident(name)}({vtu})")
    w(f"Rj = results['models'][{name!r}]")
    w("S['t'].append(j + 1)")
    if stem:
        w("S['vtu'].append(Rj['vtu'])")
        w("S.setdefault('state', []).append(Rj['state'])")
    w(f"S['labels'].append({label})")
    if order == 2:
        w(f"S[{series!r}].append(R['frequencies'][j])")
    else:
        w(f"S[{series!r}].append(float(lam[j]))")
    w("for key, value in list(Rj.items()) + [(q, v) for q, v in Rj.get('quantities', {}).items()]:")
    w("    if isinstance(value, float) and key not in ('time_s', 'relative_residual'):")
    w("        S.setdefault(key, []).append(value)")
    w.indent = ""
    w(f"results['models'][{name!r}] = R")
    w("R['series'] = S")
    w("if len(lam):")
    w("    R.update({key: v for key, v in Rj.items() if isinstance(v, str) and key not in ('vtu', 'state')})")
    w(f"R['mesh'] = {{'name': {c.mesh!r}, 'nb_elements': int({c.m}.nbcvs())}}")
    if stem:
        w("R['vtu'] = S['vtu'][0] if S['vtu'] else None")
    w(f"{md}.to_variables(kept)")
    w("R['time_s'] = time.perf_counter() - t_modal")
    w(f"results['solver'] = {{'name': {solver['name']!r}, 'type': 'modal', 'modes': len(lam), "
      "'shift': float(sigma)}")


def _coupled_code(solver: dict, coupling: str, by: dict, w: ScriptWriter) -> None:
    """The models of a solver solved in sequence, or by staggered iterations
    (results['solver'] set; inside the time loop: its indentation)."""
    parsed = [M.parse_step(st) for st in solver["steps"]]
    calls = [f"solve_{ident(n)}({'' if v is None else repr(v)})" for n, v in parsed]
    if coupling == "sequence":
        for call in calls:
            w(call)
        w(f"results['solver'] = {{'name': {solver['name']!r}, 'type': {solver['type']!r}}}")
        return
    names = M.step_models(solver)
    last = {n: max(j for j, (m, _) in enumerate(parsed) if m == n) for n in names}   # its last step
    outer = w.indent
    w(f"history = []")
    w(f"for iteration in range(1, {int(solver['max_iter'])} + 1):")
    w.indent = outer + "    "
    w("before = {" + ", ".join(f"{n!r}: {by[n].py}.from_variables().copy()" for n in names) + "}")
    for j, ((n, _), call) in enumerate(zip(parsed, calls)):
        w(call)
        if float(solver["relaxation"]) != 1.0 and last[n] == j:
            r = float(solver["relaxation"])
            w(f"if iteration > 1:  # relaxation")
            w(f"    {by[n].py}.to_variables({r!r} * {by[n].py}.from_variables() + {1 - r!r} * before[{n!r}])")
    w("change = max(np.linalg.norm(" + "{0}.from_variables() - before[n]) / max(np.linalg.norm({0}.from_variables()), 1e-300)"
      .format("MODELS[n]") + f" for n in {names!r})")
    w("history.append(float(change))")
    w(f"if change < {float(solver['tolerance'])!r}:")
    w("    break")
    w.indent = outer
    w(f"results['solver'] = {{'name': {solver['name']!r}, 'type': 'staggered', 'iterations': iteration, "
      f"'history': history, 'converged': bool(change < {float(solver['tolerance'])!r})}}")
    w("if not results['solver']['converged']:")
    w(f"    results.setdefault('warnings', []).append('staggered solver {solver['name']}: not converged "
      f"after {int(solver['max_iter'])} iterations')")


def _scheme_data(u: str, sc: dict) -> list[str]:
    """The data of a variable in time, of its scheme (saved with it before a
    time step, see shift)."""
    if M.is_explicit(sc):
        return [u + d for d in ("__prev", "__rate", "__rate2", "__v", "__a", "__mem")]
    if M.SCHEME_ORDER[sc["type"]] == 2:
        mem = M.second_order_coefficients(sc)["inertia"][3] != 0.0
        return [u + d for d in ("__prev", "__rate", "__rate2", "__acc", "__vel", "__inertia_c")
                + (("__mem",) if mem else ())]
    return [u + d for d in ("__prev", "__rate", "__scheme") + (("__prev2",) if sc.get("type") == "bdf2" else ())]


def _substep_code(solver: dict, cs: list[Ctx], by: dict, w: ScriptWriter) -> None:
    """solve_step(t, dt): the models solved at the time t; snapshot() and
    restore(S): the state of the models (their variables, the data of their
    schemes); substeps(t0, dt, S0): a time step whose Newton iterations did
    not converge solved again in substeps, halved at each failure (at most
    MAX_HALVINGS times), doubled again after two successes. Not with an
    explicit scheme (no Newton, a stability limit)."""
    explicit = any(M.is_explicit(sc) for c in cs for sc in c.schemes.values())
    halvings = 0 if explicit else int(solver.get("substeps", M.DEFAULT_SUBSTEPS))
    w("DT = (T_END - T_START) / N_STEPS")
    w(f"MAX_HALVINGS = {halvings}" + ("   # (an explicit scheme: no substeps)" if explicit else ""))
    w("SUBSTEPS = []   # [time step, number of substeps]")
    w("")
    w("def solve_step(t, dt):")
    w('    """The models solved at the time t (the time step dt)."""')
    w.indent = "    "
    w("set_time(t, dt)")
    _coupled_code(solver, solver["coupling"], by, w)
    if solver["coupling"] == "staggered":
        w("if not results['solver']['converged']:")
        w("    results['warnings'][-1] += f' (at t = {t:g})'")
    w.indent = ""
    w("")
    w("STATE = {}   # the variables of each model, the data of their schemes")
    for c in cs:
        names = [v["name"] for v in c.md["variables"]] + [n for u, sc in c.schemes.items()
                                                           for n in _scheme_data(u, sc)]
        w(f"STATE[{c.py}] = [n for n in {names!r} if has_variable({c.py}, n)]")
    w("")
    w("def snapshot():")
    w("    return {md: {n: np.array(md.variable(n)) for n in names} for md, names in STATE.items()}")
    w("")
    w("def restore(S):")
    w("    for md, values in S.items():")
    w("        for n, v in values.items():")
    w("            md.set_variable(n, v)")
    w("")
    w("def substeps(t0, t1, S0):")
    w('    """The time step from t0 to t1 in substeps; their number."""')
    w("    restore(S0)")
    for c in cs:
        for u, sc in c.schemes.items():
            if sc.get("type") == "bdf2":
                w(f"    {c.py}.set_variable('{u}__scheme', [1.0, -1.0, 0.0, 0.0])   # (implicit Euler)")
    w("    tau, h, level, n, easy = t0, (t1 - t0) / 2, 1, 0, 0")
    w("    while True:")
    w("        last = tau + h >= t1 - 1e-9 * (t1 - t0)")
    w("        if last:")
    w("            h = t1 - tau")
    w("        S = snapshot()")
    w("        try:")
    w("            solve_step(t1 if last else tau + h, h)")
    w("        except NewtonFailure:")
    w("            restore(S)")
    w("            level, easy = level + 1, 0")
    w("            if level > MAX_HALVINGS:")
    w("                raise")
    w("            h /= 2")
    w("            continue")
    w("        tau, n, easy = tau + h, n + 1, easy + 1")
    w("        if last:")
    w("            return n")
    w("        shift(0)")
    w("        if easy >= 2 and level > 1:")
    w("            h, level, easy = 2 * h, level - 1, 0")


def _transient_code(model: dict, solver: dict, ctxs: list[Ctx], w: ScriptWriter, previous: bool = False) -> None:
    """The time loop: the initial values, then at each time step the time
    and the data depending on it set, the models solved (in sequence or by
    staggered iterations), the previous values shifted; the results saved
    every save.every steps (VTU files and a .pvd collection, the scalar
    results as series)."""
    t0, t1, dt = M.time_values(model, solver)
    n = max(1, int(round((t1 - t0) / dt)))
    every = int(solver["save"]["every"])
    often = int(solver["save"].get("series", every))       # (the scalar results, more often than the fields)
    cs = [c for c in ctxs if c.md["name"] in M.step_models(solver)]
    by = {c.md["name"]: c for c in ctxs}
    w(f"T_START, T_END, N_STEPS = {t0!r}, {t1!r}, {n}   # time step {(t1 - t0) / n!r}")
    w("")
    w("T_NOW = [T_START]   # the current time")
    w("")
    w("def set_time(t, dt):")
    w('    """The time and the time step of the models, the data depending on t."""')
    w("    T_NOW[0] = t")
    for c in cs:
        w(f"    {c.py}.set_time(t)")
        w(f"    {c.py}.set_time_step(dt)")
        for name, mf, expr in c.timed:
            w(f"    {c.py}.set_variable({name!r}, {c.py}.interpolation({expr!r}, {mf}))")
    w("")
    w("def shift(k):")
    w('    """After the time step k: the previous values (Previous_u, Previous_Dot_u, u__prev2),')
    w('    the coefficients of the schemes after their first step."""')
    lines = 0
    for c in cs:
        for u, sc in c.schemes.items():
            if M.is_explicit(sc):                        # (the step done: u__v, u__a at the new time)
                w(f"    {c.py}.set_variable('{u}__rate', {c.py}.variable('{u}__v'))")
                w(f"    {c.py}.set_variable('{u}__rate2', {c.py}.variable('{u}__a'))")
                w(f"    {c.py}.set_variable('{u}__prev', {c.py}.variable({u!r}))")
                lines += 1
                continue
            if M.SCHEME_ORDER[sc["type"]] == 2:          # (all from the values before the shift)
                mem = M.second_order_coefficients(sc)["inertia"][3] != 0.0
                names = [("rate", f"Dot_{u}"), ("rate2", f"Dot2_{u}")] + ([("mem", f"{u}__inertia")] if mem else [])
                w(f"    new = [{', '.join(f'{c.py}.interpolation({e!r}, {c.mfs[u]})' for _, e in names)}]")
                for j, (n, _) in enumerate(names):
                    w(f"    {c.py}.set_variable('{u}__{n}', new[{j}])")
                w(f"    {c.py}.set_variable('{u}__prev', {c.py}.variable({u!r}))")
                lines += 1
                continue
            w(f"    {c.py}.set_variable('{u}__rate', {c.py}.interpolation('Dot_{u}', {c.mfs[u]}))")
            if sc.get("type") == "bdf2":
                w(f"    {c.py}.set_variable('{u}__prev2', {c.py}.variable('{u}__prev'))")
            w(f"    {c.py}.set_variable('{u}__prev', {c.py}.variable({u!r}))")
            after = list(M.scheme_coefficients(sc))
            if after != list(M.scheme_coefficients(sc, first=True)):
                w("    if k == 1:")
                w(f"        {c.py}.set_variable('{u}__scheme', {after!r})  # {M.scheme_label(sc)} from now on")
            lines += 1
    if not lines:
        w("    pass")
    w("")
    times = ", 't_vtu': []" if often != every else ""            # (the times of the fields)
    w("SERIES = {" + ", ".join(f"{c.md['name']!r}: {{'t': [], 'vtu': []{times}}}" for c in cs) + "}")
    post = []                    # the coefficients giving the derivatives at the saved time (after shift)
    for c in cs:
        for u, sc in c.schemes.items():
            if M.is_explicit(sc):                        # (u__v, u__a: those of the saved time)
                continue
            if M.SCHEME_ORDER[sc["type"]] == 2:
                post += [(c.py, f"{u}__acc", [0.0, 0.0, 1.0]), (c.py, f"{u}__vel", [0.0, 1.0, 0.0]),
                         (c.py, f"{u}__inertia_c", [0.0, 0.0, 1.0, 0.0])]
            else:
                post.append((c.py, f"{u}__scheme", [0.0, 0.0, 0.0, 1.0]))
    if post:
        w("# at a saved time (after shift), Dot_u (Dot2_u) are the derivatives kept: Previous_Dot_u...")
        w("AT_SAVE = [" + ", ".join(f"({py}, {n!r}, {v!r})" for py, n, v in post) + "]")
    mems = [(c.py, u) for c in cs for u, sc in c.explicit.items() if sc["type"] == "explicit_generalized_alpha"]
    if mems:     # (the acceleration of the scheme: at first order; its memory, M^-1 G: at second order)
        w("# at a saved time, Dot2_u of an explicit generalized-alpha: its memory (the acceleration at t)")
        w("MEMORIES = [" + ", ".join(f"({py}, {u!r})" for py, u in mems) + "]")
    w("def save(k, t, fields=True):")
    w('    """The results at a saved time: the fields (a VTU file each, if fields), the scalars."""')
    if post:
        w("    kept = [(md, name, md.variable(name)) for md, name, _ in AT_SAVE]")
        w("    for md, name, value in AT_SAVE:")
        w("        md.set_variable(name, value)")
    if mems:
        w("    algorithmic = [(md, u, md.variable(u + '__a')) for md, u in MEMORIES]")
        w("    for md, u in MEMORIES:")
        w("        md.set_variable(u + '__a', md.variable(u + '__mem'))")
    for c in cs:
        name = c.md["name"]
        stem = Path(c.md["vtu"]).stem if c.md.get("vtu") else None
        vtu = f"f'{stem}_{{k:05d}}.vtu' if fields else None" if stem else "None"
        state = f"f'{stem}_{{k:05d}}.npz'" if stem else "None"
        w(f"    post_{ident(name)}({vtu}, {state})       # (the state: at every saved time)")
        if c.md.get("plots"):     # (a time listed: the nearest saved one, within half the saving interval)
            w(f"    plot_{ident(name)}(t, k == N_STEPS, {0.5 * every * (t1 - t0) / n!r}, fields)")
        w(f"    R, S = results['models'][{name!r}], SERIES[{name!r}]")
        w("    S['t'].append(t)")
        if stem:
            w("    S.setdefault('state', []).append(R['state'])")
            w("    if fields:")
            w("        S['vtu'].append(R['vtu'])")
            if often != every:
                w("        S['t_vtu'].append(t)")
        w("    for key, value in list(R.items()) + [(q, v) for q, v in R.get('quantities', {}).items()]:")
        w("        if isinstance(value, float) and key not in ('time_s', 'relative_residual'):")
        w("            S.setdefault(key, []).append(value)")
        w("        elif isinstance(value, dict) and key != 'quantities':   # (by selection: forces.cylinder.x)")
        w("            for sel, v in value.items():")
        w("                if isinstance(v, float):")
        w("                    S.setdefault(f'{key}.{sel}', []).append(v)")
        w("                elif isinstance(v, list) and all(isinstance(x, float) for x in v):")
        w("                    for axis, x in zip('xyz', v):")
        w("                        S.setdefault(f'{key}.{sel}.{axis}', []).append(x)")
    w("    if fields:")
    stepped = [c.md["name"] for c in cs if c.md.get("vtu")]
    w(f"        progress('saved', solver={solver['name']!r}, k=k, t=t, "
      f"vtu={{name: os.path.abspath(results['models'][name]['vtu']) for name in {stepped!r}}})")
    if post:
        w("    for md, name, value in kept:")
        w("        md.set_variable(name, value)")
    if mems:
        w("    for md, u, value in algorithmic:")
        w("        md.set_variable(u + '__a', value)")
    w("")
    w("# The initial values" + (": the state left by the previous solver" if previous else ""))
    for c in cs:
        for v in c.md["variables"]:
            u, mf = v["name"], c.mfs[v["name"]]
            kind = M.variable_kind(v)
            zero = [0.0] * c.dim if kind == M.VECTOR else 0.0
            init = c.guesses[u] if u in c.guesses and "initial" not in v else c.value(v.get("initial", zero), kind)
            if previous:
                w(f"{c.py}.set_variable({u!r}, state[{c.md['name']!r}][{u!r}])")
            else:
                w(f"{c.py}.set_variable({u!r}, {c.py}.interpolation({init!r}, {mf}))")
            if u in c.schemes:
                w(f"{c.py}.set_variable('{u}__prev', {c.py}.variable({u!r}))")
                if c.schemes[u].get("type") == "bdf2":
                    w(f"{c.py}.set_variable('{u}__prev2', {c.py}.variable({u!r}))")
                if M.variable_order(c.md, u) == 2 and previous:   # its velocity, if in time before
                    vel = c.value(v.get("initial_velocity", zero), kind)
                    w(f"{c.py}.set_variable('{u}__rate', state[{c.md['name']!r}].get('{u}__rate', "
                      f"{c.py}.interpolation({vel!r}, {mf})))")
                elif M.variable_order(c.md, u) == 2:
                    vel = c.value(v.get("initial_velocity", zero), kind)
                    w(f"{c.py}.set_variable('{u}__rate', {c.py}.interpolation({vel!r}, {mf}))  # initial velocity")
    w("set_time(T_START, (T_END - T_START) / N_STEPS)")
    for c in cs:
        _initial_accelerations(c, by, w)
    for c in cs:
        tv = [u for u, sc in c.schemes.items() if M.SCHEME_ORDER[sc["type"]] == 1 and not M.is_explicit(sc)]
        if any(M.scheme_needs_rate(c.schemes[u]) for u in tv):
            w(f"# The initial time derivative of {', '.join(tv)} (needed by the first step of "
              + ", ".join(sorted({M.scheme_label(c.schemes[u]) for u in tv if M.scheme_needs_rate(c.schemes[u])}))
              + "):")
            w("# an implicit Euler step of a tiny time step from the initial values")
            eps = "1e-6 * (T_END - T_START) / N_STEPS"
            w(f"set_time(T_START + {eps}, {eps})")
            for u in tv:
                w(f"{c.py}.set_variable('{u}__scheme', [1.0, -1.0, 0.0, 0.0])")
            w(f"solve_{ident(c.md['name'])}()")
            for u in tv:
                w(f"{c.py}.set_variable('{u}__rate', ({c.py}.variable({u!r}) - {c.py}.variable('{u}__prev'))"
                  f" / ({eps}))")
                w(f"{c.py}.set_variable({u!r}, {c.py}.variable('{u}__prev'))")
                w(f"{c.py}.set_variable('{u}__scheme', {list(M.scheme_coefficients(c.schemes[u], first=True))!r})")
            w("set_time(T_START, (T_END - T_START) / N_STEPS)")
    w("save(0, T_START)")
    w("")
    _substep_code(solver, cs, by, w)
    w("")
    w("# The time steps")
    w("for k in range(1, N_STEPS + 1):")
    w.indent = "    "
    w("t = T_START + k * (T_END - T_START) / N_STEPS")
    w("S0 = snapshot()")
    w("try:")
    w("    solve_step(t, DT)")
    w("    cut = 0")
    w("except NewtonFailure:")
    w("    if not MAX_HALVINGS:")
    w("        raise")
    w("    cut = substeps(T_START + (k - 1) * (T_END - T_START) / N_STEPS, t, S0)")
    w("    SUBSTEPS.append([k, cut])")
    w("shift(k)")
    bdf2 = [(c, u) for c in cs for u, sc in c.schemes.items() if sc.get("type") == "bdf2"]
    if bdf2:
        w("if cut:   # BDF2: its two previous values, its coefficients (implicit Euler in the substeps)")
        for c, u in bdf2:
            w(f"    {c.py}.set_variable('{u}__prev2', S0[{c.py}][{u!r}])")
            w(f"    if k > 1:")
            w(f"        {c.py}.set_variable('{u}__scheme', S0[{c.py}]['{u}__scheme'])")
    w(f"progress('step', solver={solver['name']!r}, k=k, n=N_STEPS, t=t)")
    if often != every:
        w(f"if k % {every} == 0 or k % {often} == 0 or k == N_STEPS:")
        w(f"    save(k, t, k % {every} == 0 or k == N_STEPS)")
    else:
        w(f"if k % {every} == 0 or k == N_STEPS:")
        w("    save(k, t)")
    w.indent = ""
    w(f"results['solver'] = {{'name': {solver['name']!r}, 'type': 'transient', 'steps': N_STEPS, "
      f"'start': T_START, 'end': T_END}}")
    w("if SUBSTEPS:")
    w("    results['solver']['substeps'] = SUBSTEPS")
    w("    results.setdefault('warnings', []).append(")
    w(f"        f'solver {solver['name']}: Newton did not converge on the whole time step at ' + ', '.join(")
    w("            f'step {k} (t = {T_START + k * DT:g}, cut into {n} substeps)' for k, n in SUBSTEPS))")
    w("for name, S in SERIES.items():")
    w("    results['models'][name]['series'] = S")
    for c in cs:
        if c.md.get("vtu"):
            pvd = Path(c.md["vtu"]).with_suffix(".pvd").name
            w(f"write_pvd({pvd!r}, SERIES[{c.md['name']!r}])")
            w(f"results['models'][{c.md['name']!r}]['pvd'] = {pvd!r}")


def _initial_accelerations(c: Ctx, by: dict, w: ScriptWriter) -> None:
    """The initial acceleration of the second order variables of a model:
    M a0 = -G(u0, v0, t0) (G: all the terms but the inertia): r = -G
    assembled without inertia at the initial values (the residual; F - K U0
    for a linear model, whose right-hand side is F), then (M/eps^2 + K) dU =
    r (eps = 1e-6 dt): dU = eps^2 a0 + O(eps^4), with no difference of
    values (no cancellation); the memory of HHT and generalized-alpha starts
    from it. Or zero ("initial_acceleration": "zero")."""
    two = {u: sc for u, sc in c.schemes.items() if M.SCHEME_ORDER[sc["type"]] == 2 and not M.is_explicit(sc)}
    if c.explicit:
        name = ident(c.md["name"])
        w(f"# The explicit variables of {c.md['name']!r}: their mass matrices, the stability limit; their initial")
        w("# acceleration: M a0 = -G(u0, v0, t0)")
        for im in c.md["imports"]:
            w(f"{c.py}.set_variable({im['name']!r}, {by[im['model']].py}.variable({im['variable']!r}))")
        w(f"explicit_setup_{name}()")
        if c.runge_kutta:        # (the derivatives at the start: those of the first stage of the first step)
            w(f"runge_kutta_start_{name}()")
            return
        w(f"explicit_predict_{name}(predict=False)")
        w(f"explicit_solve_{name}(predict=False)")
        for u, sc in c.explicit.items():
            if sc.get("initial_acceleration", "equation") == "zero":
                w(f"{c.py}.set_variable('{u}__a', 0 * {c.py}.variable('{u}__a'))")
            w(f"{c.py}.set_variable('{u}__rate2', {c.py}.variable('{u}__a'))")
    if not two:
        return
    md = c.py
    mems = [u for u, sc in two.items() if M.second_order_coefficients(sc)["inertia"][3] != 0.0]
    solved = [u for u, sc in two.items() if sc.get("initial_acceleration", "equation") == "equation"]
    if solved:
        w(f"# The initial acceleration of {', '.join(solved)}: M a0 = -G(u0, v0, t0) (all the terms but the")
        w("# inertia, at the initial values): r = -G assembled without inertia (F - K U0 if linear), then")
        w("# (M/eps^2 + K) dU = r: dU = eps^2 a0 + O(eps^4), no difference of values")
        for im in c.md["imports"]:
            w(f"{md}.set_variable({im['name']!r}, {by[im['model']].py}.variable({im['variable']!r}))")
        w("EPS = 1e-6 * (T_END - T_START) / N_STEPS")
        w("set_time(T_START, EPS)")
        for u in solved:                      # no inertia, Dot_u = v0
            w(f"{md}.set_variable('{u}__acc', [0.0, 0.0, 0.0])")
            w(f"{md}.set_variable('{u}__vel', [0.0, 1.0, 0.0])")
            w(f"{md}.set_variable('{u}__inertia_c', [0.0, 0.0, 0.0, 0.0])")
        w(f"{md}.assembly('build_all')")
        w(f"r = {md}.rhs()")
        w(f"if LINEAR[{c.md['name']!r}]:      # (a linear model: its right-hand side F, not its residual)")
        w(f"    r = r - {md}.tangent_matrix().mult({md}.from_variables())")
        for u in solved:                      # the inertia (u - u_n)/eps^2
            w(f"{md}.set_variable('{u}__acc', [1.0, 0.0, 0.0])")
            w(f"{md}.set_variable('{u}__inertia_c', [1.0, 0.0, 0.0, 0.0])")
        w(f"{md}.assembly('build_matrix')")
        w(f"dU = gf.linsolve_superlu({md}.tangent_matrix(), r)[0]")
        for u in solved:
            k = M.second_order_coefficients(two[u])
            w(f"i0, n = {md}.interval_of_variable({u!r})")
            w(f"{md}.set_variable('{u}__rate2', dU[i0:i0 + n] / EPS**2)")
            w(f"{md}.set_variable('{u}__acc', {k['acc']!r})")
            w(f"{md}.set_variable('{u}__vel', {k['vel']!r})")
            w(f"{md}.set_variable('{u}__inertia_c', {k['inertia']!r})")
        w("set_time(T_START, (T_END - T_START) / N_STEPS)")
    for u in mems:
        w(f"{md}.set_variable('{u}__mem', {md}.variable('{u}__rate2'))  # the memory: G_0 = -M a0")


def _plots(c: Ctx, w: ScriptWriter) -> None:
    """plot_<model>(t, last, tol, fields): the curves of its plots at a saved
    time t (None: a stationary solver), in results['models'][name]['plots']
    ({plot: {'type', 'title', 'xlabel', 'curves': [{'label', 'x', 'y'}]}}):
    along a segment (the distance from its start; None outside the domain)
    at the times asked ("last", "all", a list: within tol) among those of
    the fields (fields: the fields saved at t), or a value at a
    point, an integral or an average on a selection, appended at each
    saved time."""
    plots = c.md.get("plots") or []
    if not plots:
        return
    md, name = c.py, c.md["name"]
    vals, _ = P.values(c.model)
    w(f"def plot_{ident(name)}(t, last, tol, fields=True):")
    w.indent = "    "
    w(f"P = results['models'][{name!r}].setdefault('plots', {{}})")
    for p in plots:
        kind = p.get("type", "line")
        xlabel = "distance from A" if kind == "line" else "t"
        w(f"# plot {p['name']!r} ({M.PLOT_TYPES[kind]})")
        w(f"Q = P.setdefault({p['name']!r}, {{'type': {kind!r}, 'title': {p.get('title', '')!r}, "
          f"'xlabel': {xlabel!r}, 'curves': []}})")
        for j, cv in enumerate(p.get("curves", [])):
            expr = str(cv.get("expr"))
            label = cv.get("label") or expr
            if kind == "line":
                a = [P.scalar(x, vals) for x in cv["from"]]
                b = [P.scalar(x, vals) for x in cv["to"]]
                times = cv.get("times", "last")
                when = {"last": "last", "all": "fields"}.get(times) if not isinstance(times, list) else \
                    f"t is None or (fields and any(abs(t - s) <= tol for s in {[float(x) for x in times]!r}))"
                many = times == "all" or isinstance(times, list)
                w(f"if {when}:       # curve {j + 1}: {expr} from {a} to {b}")
                w(f"    Q['curves'].append(line_curve({md}, {c.m}, {expr!r}, {a!r}, {b!r}, "
                  f"{int(cv.get('points', M.PLOT_POINTS))}, "
                  f"{label!r} + (f', t = {{t:g}}' if t is not None and {many} else '')))")
            else:
                at = cv.get("at", "point")
                w(f"while len(Q['curves']) <= {j}:")
                w("    Q['curves'].append(None)")
                w(f"if Q['curves'][{j}] is None:")
                w(f"    Q['curves'][{j}] = {{'label': {label!r}, 'x': [], 'y': []}}")
                if at == "point":
                    pt = [P.scalar(x, vals) for x in cv["point"]]
                    w(f"v = point_value({md}, {c.m}, {expr!r}, {pt!r})")
                else:
                    rg = c.rg(cv.get("selection", M.ALL))
                    w(f"v = float(gf.asm_generic({c.mim}, 0, {expr!r}, {rg}, {md}))")
                    if at == "average":
                        w(f"v /= float(gf.asm_generic({c.mim}, 0, '1', {rg}, {md}))")
                w(f"Q['curves'][{j}]['x'].append(0.0 if t is None else float(t))")
                w(f"Q['curves'][{j}]['y'].append(v)")
    w.indent = ""
    w("")


def _post(c: Ctx, w: ScriptWriter) -> None:
    """post_<model>(vtu): its results entries, its fields written to the
    VTU file vtu (None: not written); called after the solve, or at each
    saved time."""
    md, name = c.py, c.md["name"]
    w(f"def post_{ident(name)}(vtu, state=None):")
    w.indent = "    "
    w(f"R = results['models'][{name!r}]")
    w(f"R['mesh'] = {{'name': {c.mesh!r}, 'nb_elements': int({c.m}.nbcvs())}}")
    exports = []
    for v in c.md["variables"]:
        exports += [c.mfs[v["name"]], f"{md}.variable({v['name']!r})", repr(v["name"])]
    for i, mod in enumerate(c.md["modules"], start=1):
        exports += MODULES[mod["type"]][2](c, mod, i, w) or []
    if c.md["outputs"]:
        w("R['quantities'] = {}")
        for q in c.md["outputs"]:
            w(f"R['quantities'][{q['name']!r}] = float(gf.asm('generic', {c.mim}, 0, {str(q['expr'])!r}, "
              f"{c.rg(q['selection'])}, {md}))")
    for f in M.model_fields(c.model, c.md):
        kind = M.field_kind(f)
        if kind == M.SCALAR:
            exports += [c.mf_data, f"{md}.interpolation({f['name']!r}, {c.mf_data})", repr(f["name"])]
        elif kind == M.VECTOR:                    # (matrices are not written to the VTU files)
            mfv = f"mf_vdata_{ident(c.md['name'])}"
            w(f"{mfv} = gf.MeshFem({c.m}, {c.m}.dim())")
            w(f"{mfv}.set_classical_discontinuous_fem(0)")
            exports += [mfv, f"{md}.interpolation({f['name']!r}, {mfv})", repr(f["name"])]
    w("if vtu:")
    w(f"    {exports[0]}.export_to_vtu(vtu, " + ", ".join(exports) + ")")
    w("    R['vtu'] = vtu")
    w("state = state or (vtu[:-4] + '.npz' if vtu else None)")
    w("if state:")
    w(f"    save_state({md}, {state_names(c, w.text())!r}, state)")
    w("    R['state'] = state")
    w.indent = ""


# The data of a variable u in time that its macros (Dot_u...) may use
STATE_SUFFIXES = ("__prev", "__prev2", "__rate", "__rate2", "__scheme", "__v", "__vel", "__a", "__acc", "__mem",
                  "__inertia", "__inertia_c", "__phi")


def state_names(c: Ctx, script: str) -> list[str]:
    """The variables and data saved with the fields (save_state): what the
    expressions of the post-processing may depend on (the data of the time
    schemes: those the script declares)."""
    names = [v["name"] for v in c.md["variables"]] + [im["name"] for im in c.md["imports"]]
    names += [u + s for u in c.schemes for s in STATE_SUFFIXES if f"'{u}{s}'" in script]
    return names + [name for name, _, _ in c.timed if name not in names]


POST_MAIN = '''
REQUEST = json.load(open(sys.argv[1], encoding='utf-8'))
md, mesh, mim, RG, mf_export, degree = BUILD[REQUEST.get('solver') or DEFAULT]()[REQUEST['model']]
MF_POST = {}


def mf_post(q):
    """The discontinuous method of the fields of q components."""
    if q not in MF_POST:
        MF_POST[q] = gf.MeshFem(mesh, q)
        MF_POST[q].set_classical_discontinuous_fem(max(degree - 1, 0))
    return MF_POST[q]


def load(state):
    """A saved state set in the model."""
    S = np.load(state)
    md.set_time(float(S['__t']))
    md.set_time_step(float(S['__dt']))
    for name in S.files:
        if not name.startswith('__'):
            md.set_variable(name, S[name])


def failed(what, exc):
    sys.exit(f"{what}: {' '.join(str(exc).split())}")


for state, out in REQUEST.get('files', []):            # the fields of expressions
    load(state)
    args = []
    for j, (name, expr) in enumerate(REQUEST['fields'].items()):
        try:
            values = md.interpolation(expr, mf_post(1))
        except RuntimeError as exc:
            failed(f'{name} = {expr}', exc)
        args += [mf_post(values.size // mf_post(1).nbdof()), values, f'post{j}']
    mf_export.export_to_vtu(out, *args)
    with open(out, encoding='utf-8') as f:        # (the names as given: GetFEM keeps letters and digits)
        text = f.read()
    for j, name in enumerate(REQUEST['fields']):
        text = text.replace(f'Name="post{j}"', 'Name="' + html.escape(name) + '"', 1)
    with open(out, 'w', encoding='utf-8') as f:
        f.write(text)

if 'states' in REQUEST:            # the quantities and the plots, at each saved state [t, file, fields]
    states = REQUEST['states']
    timed = len(states) > 1 or states[0][0] is not None
    R = {'quantities': {}, 'series': {}, 'plots': {}}
    times = [t for t, _, fields in states if fields]
    tol = 0.5 * min(np.diff(times), default=np.inf) if timed else 0.0
    for k, (t, state, fields) in enumerate(states):
        load(state)
        for q in REQUEST['quantities']:
            try:
                v = float(gf.asm('generic', mim, 0, q['expr'], RG[q['selection']], md))
            except RuntimeError as exc:
                failed(f"{q['name']} = {q['expr']}", exc)
            R['quantities'][q['name']] = v
            R['series'].setdefault(q['name'], []).append(v)
        for p in REQUEST['plots']:
            Q = R['plots'].setdefault(p['name'], {'type': p['type'], 'title': p['title'],
                                                   'xlabel': 'distance from A' if p['type'] == 'line' else 't',
                                                   'curves': []})
            try:
                for j, cv in enumerate(p['curves']):
                    if p['type'] == 'line':
                        when = cv['times']
                        listed = isinstance(when, list) and (not timed or fields and any(
                            abs(t - s) <= tol for s in when))
                        if when == 'last' and k == len(states) - 1 or when == 'all' and fields or listed:
                            many = timed and when != 'last'
                            Q['curves'].append(line_curve(md, mesh, cv['expr'], cv['from'], cv['to'], cv['points'],
                                                          cv['label'] + (f', t = {t:g}' if many else '')))
                        continue
                    while len(Q['curves']) <= j:
                        Q['curves'].append(None)
                    if Q['curves'][j] is None:
                        Q['curves'][j] = {'label': cv['label'], 'x': [], 'y': []}
                    if cv['at'] == 'point':
                        v = point_value(md, mesh, cv['expr'], cv['point'])
                    else:
                        v = float(gf.asm('generic', mim, 0, cv['expr'], RG[cv['selection']], md))
                        if cv['at'] == 'average':
                            v /= float(gf.asm('generic', mim, 0, '1', RG[cv['selection']], md))
                    Q['curves'][j]['x'].append(0.0 if t is None else float(t))
                    Q['curves'][j]['y'].append(v)
            except RuntimeError as exc:
                failed(f"plot {p['name']}", exc)
    with open(REQUEST['out'], 'w', encoding='utf-8') as f:
        json.dump(R, f)
done = list(REQUEST.get('fields', {})) + [q['name'] for q in REQUEST.get('quantities', [])]
print('post-processed: ' + ', '.join(done + [p['name'] for p in REQUEST.get('plots', [])]))
'''


def scalar_request(model: dict, mname: str) -> dict:
    """The integrated quantities and the plots of a model, for the
    post-processing script (the values of the parameters given)."""
    model = P.resolved(M.with_defaults(model))
    md = M.model_by_name(model, mname)
    vals, _ = P.values(model)
    plots = []
    for p in md.get("plots") or []:
        kind = p.get("type", "line")
        curves = []
        for cv in p.get("curves", []):
            c = {"expr": str(cv.get("expr")), "label": cv.get("label") or str(cv.get("expr"))}
            if kind == "line":
                times = cv.get("times", "last")
                c.update({"from": [P.scalar(x, vals) for x in cv["from"]], "to": [P.scalar(x, vals) for x in cv["to"]],
                          "points": int(cv.get("points", M.PLOT_POINTS)),
                          "times": [float(x) for x in times] if isinstance(times, list) else times})
            else:
                c["at"] = cv.get("at", "point")
                if c["at"] == "point":
                    c["point"] = [P.scalar(x, vals) for x in cv["point"]]
                else:
                    c["selection"] = cv.get("selection", M.ALL)
            curves.append(c)
        plots.append({"name": p["name"], "type": kind, "title": p.get("title", ""), "curves": curves})
    quantities = [{"name": q["name"], "expr": str(q["expr"]), "selection": q.get("selection", M.ALL)}
                  for q in md.get("outputs") or []]
    return {"quantities": quantities, "plots": plots}


def generate_post(model: dict, meshes: dict[str, tuple[str | Path | None, dict]]) -> str:
    """Post-processing script: the models declared (meshes, methods, data,
    terms) as by the solve script, but not solved; it reads a request (a JSON
    file: {"solver", "model", "fields": {name: GWFL expression}, "files":
    [[state .npz, VTU file to write]]}), sets each saved state and writes the
    fields interpolated (discontinuous, of a degree less than the variables)."""
    model = P.resolved(M.with_defaults(model))
    ctxs = contexts(model)
    w = ScriptWriter()
    w("#!/usr/bin/env python3")
    w(f"# GetFEM post-processing script generated by getfem_lab on {_dt.datetime.now():%Y-%m-%d %H:%M}")
    w(f"# File: {model.get('name', '')}. Usage: python post_getfem.py request.json")
    for line in ("import html", "import json", "import os", "import sys", "import time", "", "import numpy as np",
                 "import getfem as gf"):
        w(line)
    for line in HELPERS.splitlines():
        w(line)
    _shared(model, meshes, False, ctxs, w)
    solvers = [s["name"] for s in model.get("solvers", [])] or [None]
    for name in solvers:
        view = M.solver_first(model, name) if name is not None else model
        vctxs = contexts(view)
        inner = ScriptWriter()
        inner("LINEAR = {}")
        if any(c.partial for c in vctxs):
            inner("MULTIPLIERS = {}")
        for c in vctxs:
            inner.section(f"Model {c.md['name']!r}")
            declare_model(c, inner)
            inner(f"LINEAR[{c.md['name']!r}] = True")
            if c.partial:
                inner(f"MULTIPLIERS[{c.md['name']!r}] = {{}}")
            setup_model(c, inner)
        deg = {c.md["name"]: max(int(v.get("degree", 1)) for v in c.md["variables"]) for c in vctxs}
        inner("return {" + ", ".join(f"{c.md['name']!r}: ({c.py}, {c.m}, {c.mim}, RG_{ident(c.mesh)}, "
                                     f"{c.mfs[c.md['variables'][0]['name']]}, {deg[c.md['name']]})"
                                     for c in vctxs) + "}")
        w("")
        w(f"def build_{ident(name or 'main')}():")
        w('    """The models of this global solver, declared: {model: (gf.Model, mesh, integration method,')
        w('    regions, MeshFem of the VTU files, degree of the variables)}."""')
        for line in inner.lines:
            w(("    " + line) if line else "")
    w("")
    w("BUILD = {" + ", ".join(f"{n!r}: build_{ident(n or 'main')}" for n in solvers) + "}")
    w(f"DEFAULT = {solvers[-1]!r}")
    for line in POST_MAIN.splitlines():
        w(line)
    return w.text()


def generate(model: dict, meshes: dict[str, tuple[str | Path | None, dict]] | None = None,
             standalone: bool = False) -> str:
    """Solve script for already prepared meshes: meshes = {name: (file, info)}
    (see mesher.ensure_mesh). standalone: the script follows the meshing
    script (runner.export_script), which defines m_<mesh> and RG_<mesh>.
    With several global solvers, each one is a function solver_<name>(state)
    and the script runs them in order, or one (--solver name) after those it
    starts from; each one writes its files in its folder.
    Raises ValueError if the model is invalid."""
    errors = M.solve_errors(model)
    if errors:
        raise ValueError("invalid model:\n  - " + "\n  - ".join(errors))
    model = P.resolved(M.with_defaults(model))
    meshes = meshes or {}
    ctxs = contexts(model)
    several = len(model.get("solvers", [])) > 1
    w = ScriptWriter()
    w("#!/usr/bin/env python3")
    w(f"# GetFEM script generated by getfem_lab on {_dt.datetime.now():%Y-%m-%d %H:%M}")
    w(f"# File: {model.get('name', '')}; models: {', '.join(c.md['name'] for c in ctxs)}")
    w("# This script is standalone: it can be read, modified and run again by hand.")
    if several:
        names = [s["name"] for s in model["solvers"]]
        w(f"# Global solvers: {', '.join(names)}, run in this order; one of them only (after those it")
        w("# starts from): python this_script.py --solver NAME. Each one writes its files in its folder.")
    w("import json")
    w("import os")
    if several:
        w("import sys")
    w("import time")
    w("")
    w("import numpy as np")
    w("import getfem as gf")
    for line in HELPERS.splitlines():
        w(line)
    w("")
    if not several:
        w("t0 = time.perf_counter()")
        w(f"results = {{'name': {model.get('name', '')!r}, 'status': 'error', 'models': {{"
          + ", ".join(f"{c.md['name']!r}: {{}}" for c in ctxs) + "}}")
    _shared(model, meshes, standalone, ctxs, w)
    if not several:
        _body(model, ctxs, w)
        w("with open('results.json', 'w', encoding='utf-8') as f:")
        w("    json.dump(results, f, indent=2, ensure_ascii=False)")
        w("dofs = sum(r.get('nb_dofs', 0) for r in results['models'].values())")
        w("print(f\"solved: {dofs} unknowns, {results['time_s']:.2f} s (results in results.json)\")")
        return w.text()
    for s in model["solvers"]:
        view = M.solver_first(model, s["name"])
        vctxs = contexts(view)
        start = s.get("start", "initial")
        w.section(f"Global solver {s['name']!r} ({s['type']}, from "
                  + ("the state left by the previous solver)" if start == "previous" else "the initial values)"))
        inner = ScriptWriter()
        inner("t0 = time.perf_counter()")
        inner("SOLVED.clear()")
        inner(f"results = {{'name': {model.get('name', '')!r}, 'status': 'error', 'models': {{"
              + ", ".join(f"{c.md['name']!r}: {{}}" for c in vctxs) + "}}")
        _body(view, vctxs, inner, previous=start == "previous")
        inner("state = {}   # the state left: the values of the variables, the velocities of those in time")
        for c in vctxs:
            inner(f"state[{c.md['name']!r}] = {{v: {c.py}.variable(v) for v in "
                  f"{[v['name'] for v in c.md['variables']]!r}}}")
            for u in c.schemes:
                inner(f"state[{c.md['name']!r}]['{u}__rate'] = {c.py}.variable('{u}__rate')")
        inner("return results, state")
        w(f"def solver_{ident(s['name'])}(state=None):")
        w(f'    """The global solver {s["name"]!r}: its models declared, solved, post-processed; returns its')
        w('    results and the state it leaves."""')
        for line in inner.lines:
            w(("    " + line) if line else "")
        w("")
    w.section("Run the global solvers")
    w("SOLVERS = {" + ", ".join(f"{s['name']!r}: (solver_{ident(s['name'])}, {s.get('start', 'initial')!r})"
                                for s in model["solvers"]) + "}")
    w(f"ORDER = {names!r}")
    w("def chain(name):")
    w('    """The solver named, after those it starts from."""')
    w("    i = j = ORDER.index(name)")
    w("    while j > 0 and SOLVERS[ORDER[j]][1] == 'previous':")
    w("        j -= 1")
    w("    return ORDER[j:i + 1]")
    w("run = chain(sys.argv[sys.argv.index('--solver') + 1]) if '--solver' in sys.argv else ORDER")
    w("t_all = time.perf_counter()")
    w("everything, state = {}, None")
    w("for name in run:")
    w("    os.makedirs(name, exist_ok=True)")
    w("    here = os.getcwd()")
    w("    os.chdir(name)")
    w("    try:")
    w("        r, state = SOLVERS[name][0](state if SOLVERS[name][1] == 'previous' else None)")
    w("    finally:")
    w("        os.chdir(here)")
    w("    for mr in r['models'].values():           # (the files: in the folder of the solver)")
    w("        if mr.get('vtu'):")
    w("            mr['vtu'] = f\"{name}/{mr['vtu']}\"")
    w("        if mr.get('state'):")
    w("            mr['state'] = f\"{name}/{mr['state']}\"")
    w("        for key in ('vtu', 'state'):")
    w("            if mr.get('series', {}).get(key):")
    w("                mr['series'][key] = [f'{name}/{f}' for f in mr['series'][key]]")
    w("    r['solver_name'] = name")
    w("    everything[name] = r")
    w("results = dict(everything[run[-1]])     # the last one run; each one in 'solvers'")
    w("results['solvers'] = everything")
    w("results['run'] = run")
    w("results['time_s'] = time.perf_counter() - t_all")
    w("results['status'] = 'ok' if all(r['status'] == 'ok' for r in everything.values()) else 'error'")
    w("with open('results.json', 'w', encoding='utf-8') as f:")
    w("    json.dump(results, f, indent=2, ensure_ascii=False)")
    w("print(f\"solved: {', '.join(run)}, {results['time_s']:.2f} s (results in results.json)\")")
    return w.text()


def _shared(model: dict, meshes: dict, standalone: bool, ctxs: list[Ctx], w: ScriptWriter) -> None:
    """The meshes, their integration methods, the finite element methods
    (shared by all the global solvers)."""
    w.section("Meshes, prepared by the meshing step" if not standalone else "Meshes, built above")
    integ: dict[str, int] = {}
    for c in ctxs:
        mesh = M.find_mesh(model, c.mesh)
        deg = max(int(v.get("degree", 1)) for v in c.md["variables"])
        integ[c.mesh] = max(integ.get(c.mesh, 0), int(mesh.get("integration", 2 * deg)))
    for name in used_meshes(model):
        mid = ident(name)
        if not standalone:
            path, info = meshes[name]
            w(f"m_{mid} = gf.Mesh('load', {str(Path(path).resolve())!r})")
            w(f"RG_{mid} = {info['regions']!r}")
        w(f"mim_{mid} = gf.MeshIm(m_{mid}, {integ[name]})")

    w.section("Finite element methods (shared by the variables with the same one)")
    done = set()
    for c in ctxs:
        for v in c.md["variables"]:
            key = fem_key(model, v, c.dim)
            if key in done:
                continue
            done.add(key)
            mesh, fem, degree, qdim = key
            py = fem_name(key)
            w(f"{py} = gf.MeshFem(m_{ident(mesh)}, {qdim})")
            w(f"{py}.set_classical_{'discontinuous_' if fem == 'lagrange_discontinuous' else ''}fem({degree})")


def _body(model: dict, ctxs: list[Ctx], w: ScriptWriter, previous: bool = False) -> None:
    """The models (for the main global solver of model), their
    post-processing, the resolution. previous: from the state left by the
    previous solver (state: {model: {variable: values}})."""
    w("LINEAR = {}")
    if any(c.partial for c in ctxs):
        w("MULTIPLIERS = {}   # the multipliers of the variables (disabled with them in a partial step)")
    for c in ctxs:
        w.section(f"Model {c.md['name']!r}")
        declare_model(c, w)
        w("")
        w(f"# Terms and conditions of {c.md['name']!r}")
        w(f"LINEAR[{c.md['name']!r}] = True   # False once a term is not")
        if c.partial:
            w(f"MULTIPLIERS[{c.md['name']!r}] = {{}}")
        setup_model(c, w)
    w("MODELS = {" + ", ".join(f"{c.md['name']!r}: {c.py}" for c in ctxs) + "}")

    w.section("Post-processing (functions)")
    for c in ctxs:
        _post(c, w)
        w("")
        _plots(c, w)

    w.section("Solve")
    if previous and not M.main_solver(model).get("type") == "transient":
        w("# from the state left by the previous solver")
        for c in ctxs:
            for v in c.md["variables"]:
                w(f"{c.py}.set_variable({v['name']!r}, state[{c.md['name']!r}][{v['name']!r}])")
    _solver_code(model, ctxs, w, previous)
    w("")
    for c in ctxs:
        if not c.transient and not M.is_modal(model, c.md):
            w(f"post_{ident(c.md['name'])}({c.md.get('vtu')!r})")
            if c.md.get("plots"):
                w(f"plot_{ident(c.md['name'])}(None, True, 0.0)")
    w("results['status'] = 'ok'")
    w("results['time_s'] = time.perf_counter() - t0")
