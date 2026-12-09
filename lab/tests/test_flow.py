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

"""The incompressible flow module: Navier-Stokes and Stokes, Taylor-Hood
elements, the SUPG/PSPG/grad-div stabilization (equal degrees), the heat
convected, the buoyancy (Boussinesq); walls, imposed velocity, slip, pressure (outlet), traction; the
pressure level of a closed cavity; the flow rates, the forces on the
walls, the vorticity; in time; the flow around a cylinder (the benchmark
2D-1 of Schäfer and Turek), the natural convection in a square cavity
(de Vahl Davis); editing, validation.

    python -m pytest tests/test_flow.py      (or: python tests/test_flow.py)
"""

import math
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from getfem_lab import editing as E, equations, library, model as M, runner  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
POISEUILLE = ["4*y*(1-y)", 0]


def _getfem():
    try:
        import getfem  # noqa: F401
        return True
    except ImportError:
        return False


def channel(conditions, mu=1.0, convection="navier_stokes", size=(2.0, 1.0), divisions=(8, 4), source=None):
    """A channel [0, L] x [0, H] (a box: xmin the inlet, xmax the outlet)."""
    m = M.default_model()
    dim = len(size)
    m["geometries"][0]["source"] = {"type": "box", "origin": [0.0] * dim, "size": list(size)}
    m["meshes"][0]["divisions"] = list(divisions)
    md = M.new_model("flow", "mesh", "incompressible_flow", dim)
    mod = md["modules"][0]
    mod["convection"] = convection
    mod["properties"]["mu"] = [{"selection": "all", "value": mu}]
    mod["conditions"] = conditions
    if source is not None:
        mod["sources"] = [{"selection": "all", "value": source}]
    m["models"] = [md]
    return m


def pipe(mu=1.0, convection="navier_stokes"):
    return channel([{"type": "wall", "selection": "ymin"}, {"type": "wall", "selection": "ymax"},
                    {"type": "velocity", "selection": "xmin", "value": POISEUILLE},
                    {"type": "pressure", "selection": "xmax", "value": 0.0}], mu, convection)


def run(m, name="flow"):
    assert M.validate(m) == [], M.validate(m)
    with tempfile.TemporaryDirectory() as tmp:
        r = runner.run(m, tmp)
    assert r.ok, f"{r.error}\n{r.stderr[-3000:]}"
    return r.results["models"][name]


def test_editing_and_validation():
    m = M.default_model()
    path = E.do_action(m, (), "add_model:incompressible_flow")
    md = E.get_at(m, path)
    assert md["name"] == "flow" and [(v["name"], v["degree"], v.get("components", 1)) for v in md["variables"]] \
        == [("u", 2, "dim"), ("p", 1, 1)]
    mod = md["modules"][0]
    assert (mod["variable"], mod["pressure"], mod["convection"]) == ("u", "p", "navier_stokes")
    assert "ρ (∇u) u − div σ<sub>f</sub> = f, &nbsp; div u = 0" in equations.equation(m, md, mod)
    mod["convection"] = "stokes"
    assert "−div σ<sub>f</sub> = f" in equations.equation(m, md, mod)
    assert "rho" not in M.used_properties(m, md, mod)            # (Stokes: the density only in time)
    labels = [f.label for f in E.fields(m, path + ("modules", 0))]
    assert "mu (dynamic viscosity)" in labels and "f (volume force, N/m³)" in labels
    bc = E.do_action(m, path + ("modules", 0), "add_bc")
    f = next(x for x in E.fields(m, bc) if x.key[-1] == "type")
    assert [k for k, _ in f.choices] == ["wall", "velocity", "slip", "pressure", "traction"]
    E.apply(m, f, "velocity")
    assert E.get_at(m, bc)["value"] == [0.0, 0.0]
    # the module added to a heat model: the pressure a variable of its own
    heat = m["models"][0]
    E.do_action(m, ("models", 0, "modules"), "add_module:incompressible_flow")
    assert [v["name"] for v in heat["variables"]] == ["T", "u", "p"]
    # validation
    m = pipe()
    mod = m["models"][0]["modules"][0]
    mod["conditions"] = [{"type": "pressure", "selection": "xmax", "value": 0.0}]
    assert any("rigid body motions of the fluid" in e for e in M.validate(m))
    m = pipe()
    m["models"][0]["variables"][1]["degree"] = 2
    assert any("Taylor-Hood" in e for e in M.validate(m))
    m = pipe()
    m["solvers"] = [{"name": "modes", "type": "modal", "steps": ["flow"], "modes": 4}]
    assert any("no eigenmodes for the incompressible flow module" in e for e in M.validate(m))
    assert not any(a.startswith("add_module:incompressible_flow") for a, _ in E.actions(m, ("models", 0, "modules")))
    m = pipe()
    m["solvers"] = [{"name": "main", "type": "transient", "steps": ["flow"], "time": {"end": 1, "step": 0.1},
                     "schemes": {"flow/u": {"type": "rk4"}}}]
    assert any("theta, bdf2 expected" in e for e in M.validate(m))
    f = next(x for x in E.fields(m, ("solvers", 0)) if x.key[-1] == "type" and "schemes" in x.key)
    assert [k for k, _ in f.choices] == ["stationary", "theta", "bdf2"]
    mu = {x["name"]: x["properties"].get("mu") for _, x in library.materials(library.LIBRARY)}
    assert mu["Water (20 °C)"] == 1.002e-3 and mu["Copper"] is None


def test_poiseuille():
    """The flow between two plates: the parabola 4 y (1 - y) exact (P2), the
    pressure 8 mu (L - x), the flow rate 2/3; the force on the walls."""
    if not _getfem():
        return
    for convection in ("navier_stokes", "stokes"):
        r = run(pipe(mu=0.5, convection=convection))
        assert abs(r["max_velocity"] - 1) < 1e-12 and abs(r["max_p"] - 8) < 1e-10 and abs(r["min_p"]) < 1e-10
        assert abs(r["flow_rates"]["xmin"] + 2 / 3) < 1e-12 and abs(r["flow_rates"]["xmax"] - 2 / 3) < 1e-12
        # (the pressure on the bottom wall, -int p dx = -8; the shear 2 mu x 2 less the corner nodes)
        assert abs(r["forces"]["ymin"][1] + 8) < 0.1 and abs(r["forces"]["ymin"][1] + r["forces"]["ymax"][1]) < 1e-10


def test_body_force():
    """A volume force G along a channel open at both ends: u = G y (1 - y) /
    (2 mu); the walls hold the whole force, G L H."""
    if not _getfem():
        return
    m = channel([{"type": "wall", "selection": "ymin"}, {"type": "wall", "selection": "ymax"},
                 {"type": "pressure", "selection": "xmin", "value": 0.0},
                 {"type": "pressure", "selection": "xmax", "value": 0.0}], mu=0.25, source=[3.0, 0.0])
    r = run(m)
    assert abs(r["max_velocity"] - 3 / 8 / 0.25) < 1e-10 and abs(r["max_p"]) < 1e-10
    assert abs(r["forces"]["ymin"][0] + r["forces"]["ymax"][0] - 3 * 2) < 1e-10


def test_cavity_3d_slip():
    """A closed cavity (the lid moving): the pressure of zero mean; the plane
    Poiseuille flow in 3D, slip on the side faces (the vorticity a vector)."""
    if not _getfem():
        return
    m = channel([{"type": "wall", "selection": "ymin"}, {"type": "wall", "selection": "xmin"},
                 {"type": "wall", "selection": "xmax"},
                 {"type": "velocity", "selection": "ymax", "value": [1, 0]}], convection="stokes",
                size=(1.0, 1.0), divisions=(8, 8))
    m["models"][0]["outputs"] = [{"name": "p_mean", "expr": "p", "selection": "all"}]
    r = run(m)
    assert abs(r["quantities"]["p_mean"]) < 1e-12 and abs(r["max_velocity"] - 1) < 1e-12
    assert "flow_rates" in r and r["forces"]["ymax"][0] < 0          # (the fluid holds the lid back)
    m = channel([{"type": "wall", "selection": "ymin"}, {"type": "wall", "selection": "ymax"},
                 {"type": "slip", "selection": "zmin"}, {"type": "slip", "selection": "zmax"},
                 {"type": "velocity", "selection": "xmin", "value": POISEUILLE + [0]},
                 {"type": "pressure", "selection": "xmax", "value": 0.0}], size=(1.0, 1.0, 0.5),
                divisions=(2, 2, 1))
    r = run(m)
    assert abs(r["max_velocity"] - 1) < 1e-8 and abs(r["max_p"] - 8) < 1e-7


def test_transient():
    """A uniform flow speeding up, u = (t, 0) (slip on the walls): the
    pressure rho (L - x) du/dt, exact with implicit Euler and BDF2."""
    if not _getfem():
        return
    for scheme in ({"type": "theta", "theta": 1.0}, {"type": "bdf2"}):
        m = channel([{"type": "slip", "selection": "ymin"}, {"type": "slip", "selection": "ymax"},
                     {"type": "velocity", "selection": "xmin", "value": ["t", 0]},
                     {"type": "pressure", "selection": "xmax", "value": 0.0}], divisions=(4, 2))
        m["models"][0]["modules"][0]["properties"]["rho"] = [{"selection": "all", "value": 3.0}]
        m["solvers"] = [{"name": "main", "type": "transient", "steps": ["flow"],
                         "time": {"end": 1.0, "step": 0.25}, "schemes": {"flow/u": scheme}}]
        md = m["models"][0]
        assert "ρ ∂u/∂t + (∇u) u" not in equations.equation(m, md, md["modules"][0])
        assert "ρ (∂u/∂t + (∇u) u)" in equations.equation(m, md, md["modules"][0])
        r = run(m)
        assert abs(r["max_velocity"] - 1) < 1e-8 and abs(r["max_p"] - 6) < 1e-6 and abs(r["min_p"]) < 1e-6
        S = r["series"]                   # (the forces by selection, as series: on the inlet, -rho L du/dt)
        assert len(S["forces.xmin.x"]) == 5 and abs(S["forces.xmin.x"][-1] + 6) < 1e-6
    m["solvers"][0]["save"] = {"every": 2, "series": 1}          # (the fields every 2 steps, the curves at each)
    S = run(m)["series"]
    assert len(S["t"]) == len(S["forces.xmin.x"]) == 5 and S["t_vtu"] == [0.0, 0.5, 1.0] and len(S["vtu"]) == 3


def test_stabilization():
    """SUPG/PSPG/grad-div: equal degrees valid; consistent (Poiseuille exact
    with P2 velocities); P1/P1 converging; a uniform flow speeding up exact
    in time; the cylinder with P2/P2 elements."""
    m = pipe()
    m["models"][0]["variables"][1]["degree"] = 2
    assert any("Taylor-Hood" in e for e in M.validate(m))
    m["models"][0]["modules"][0]["stabilization"] = "supg_pspg"
    assert M.validate(m) == []
    md = m["models"][0]
    assert "τ (ρ (∇v) u − ∇q)·r" in equations.equation(m, md, md["modules"][0])
    m["models"][0]["variables"][1]["degree"] = 3
    assert any("should not be below" in e for e in M.validate(m))
    if not _getfem():
        return
    for du, dp in ((2, 2), (2, 1)):
        for convection in ("navier_stokes", "stokes"):
            m = pipe(mu=0.5, convection=convection)
            m["models"][0]["modules"][0]["stabilization"] = "supg_pspg"
            m["models"][0]["variables"][0]["degree"], m["models"][0]["variables"][1]["degree"] = du, dp
            r = run(m)
            assert abs(r["max_velocity"] - 1) < 1e-10 and abs(r["max_p"] - 8) < 1e-9 and abs(r["min_p"]) < 1e-9
    errors = []
    for n in (8, 16):              # (P1/P1: the pressure gradient at first order)
        m = channel([{"type": "wall", "selection": "ymin"}, {"type": "wall", "selection": "ymax"},
                     {"type": "velocity", "selection": "xmin", "value": POISEUILLE},
                     {"type": "pressure", "selection": "xmax", "value": 0.0}], 0.5, divisions=(2 * n, n))
        m["models"][0]["modules"][0]["stabilization"] = "supg_pspg"
        m["models"][0]["variables"][0]["degree"] = 1
        r = run(m)
        errors.append(abs(r["max_p"] - r["min_p"] - 8))
    assert errors[1] < 0.65 * errors[0] and errors[1] < 1.0
    m = channel([{"type": "slip", "selection": "ymin"}, {"type": "slip", "selection": "ymax"},
                 {"type": "velocity", "selection": "xmin", "value": ["t", 0]},
                 {"type": "pressure", "selection": "xmax", "value": 0.0}], divisions=(4, 2))
    m["models"][0]["modules"][0]["stabilization"] = "supg_pspg"
    m["models"][0]["variables"][0]["degree"] = 1
    m["models"][0]["modules"][0]["properties"]["rho"] = [{"selection": "all", "value": 3.0}]
    m["solvers"] = [{"name": "main", "type": "transient", "steps": ["flow"], "time": {"end": 1.0, "step": 0.25},
                     "schemes": {"flow/u": {"type": "theta", "theta": 1.0}}}]
    r = run(m)
    assert abs(r["max_velocity"] - 1) < 1e-8 and abs(r["max_p"] - 6) < 1e-6 and abs(r["min_p"]) < 1e-6
    m = M.load(EXAMPLES / "cylinder_flow.json")
    next(p for p in m["parameters"] if p["name"] == "h")["value"] = 0.05
    m["models"][0]["modules"][0]["stabilization"] = "supg_pspg"
    m["models"][0]["variables"][1]["degree"] = 2
    r = run(m)
    cd, cl = (500 * f for f in r["forces"]["cylinder"])
    assert abs(cd - 5.5795) < 0.03 and abs(cl - 0.0106) < 0.003


def coupled(conditions, heat_conditions, heat="convection", stabilization="none", **kw):
    """A channel with a heat conduction module (T) convected by its flow."""
    m = channel(conditions, **kw)
    E.do_action(m, ("models", 0, "modules"), "add_module:heat_conduction")
    m["models"][0]["modules"][1]["conditions"] = heat_conditions
    for opt, value in (("heat", heat), ("stabilization", stabilization)):
        E.apply(m, next(f for f in E.fields(m, ("models", 0, "modules", 0)) if f.key[-1] == opt), value)
    return m


def test_heat_editing():
    m = pipe()
    path = ("models", 0, "modules", 0)
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "heat"), "boussinesq")
    mod = m["models"][0]["modules"][0]
    assert mod["gravity"] == [0.0, -9.81] and mod["T_ref"] == 0.0 and "beta" in mod["properties"]
    assert any("add one (or no heat)" in e for e in M.validate(m))
    E.do_action(m, ("models", 0, "modules"), "add_module:heat_conduction")
    heat = m["models"][0]["modules"][1]
    heat["conditions"] = [{"type": "temperature", "selection": "xmin", "value": 0.0}]
    assert M.validate(m) == []
    labels = [f.label for f in E.fields(m, ("models", 0, "modules", 1))]
    assert "cp (specific heat capacity)" in labels and "rho (density)" in labels       # (needed: convected)
    md = m["models"][0]
    assert "ρ c<sub>p</sub> u·∇T − div(k ∇T) = f" in equations.equation(m, md, heat)
    assert "−ρ β (T − T<sub>ref</sub>) <b>g</b>" in equations.equation(m, md, mod)
    heat["properties"]["cp"] = []
    assert any("needed by the convection" in e for e in M.validate(m))
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "heat"), "none")
    assert "gravity" not in mod and "beta" not in mod["properties"] and M.validate(m) == []
    beta = {x["name"]: x["properties"].get("beta") for _, x in library.materials(library.LIBRARY)}
    assert beta["Water (20 °C)"] == 2.07e-4 and beta["Air (20 °C, 1 atm)"] == 3.43e-3


def test_heat_convected():
    """A uniform flow U along a channel carrying the heat (slip walls), T = 0
    and 1 at the ends: T = (exp(Pe x/L) - 1)/(exp(Pe) - 1), Pe = U L/kappa;
    at Pe = 100 (a boundary layer at the outlet, not resolved), the
    undershoot of the Galerkin method removed by the SUPG term."""
    if not _getfem():
        return
    flow = [{"type": "slip", "selection": "ymin"}, {"type": "slip", "selection": "ymax"},
            {"type": "pressure", "selection": "xmax", "value": 0.0}]
    ends = [{"type": "temperature", "selection": "xmin", "value": 0.0},
            {"type": "temperature", "selection": "xmax", "value": 1.0}]
    out = []
    for Pe, stabilization in ((10, "none"), (100, "none"), (100, "supg_pspg")):
        m = coupled(flow + [{"type": "velocity", "selection": "xmin", "value": [Pe / 2, 0]}], ends,
                    stabilization=stabilization, divisions=(16, 8))
        m["models"][0]["outputs"] = [{"name": "T_int", "expr": "T", "selection": "all"}]
        out.append((Pe, run(m)))
    Pe, r = out[0]
    assert abs(r["quantities"]["T_int"] - (2 / Pe - 2 / (math.exp(Pe) - 1))) < 1e-6
    assert out[1][1]["min_T"] < -0.1 and out[2][1]["min_T"] > -1e-10


def test_boussinesq():
    """A cavity heated from above (T = y): the fluid at rest, the buoyancy
    balanced by the pressure, rho beta g (y^2/2 - T_ref y) up to a constant
    (exact with P3/P2 elements: with P2/P1, a small spurious velocity);
    the natural convection in a square cavity heated on a side, at Ra = 1e4
    (de Vahl Davis: the mean Nusselt number 2.243)."""
    if not _getfem():
        return
    m = coupled([{"type": "wall", "selection": "boundary"}],
                [{"type": "temperature", "selection": "ymin", "value": 0.0},
                 {"type": "temperature", "selection": "ymax", "value": 1.0}], heat="boussinesq",
                size=(1.0, 1.0), divisions=(6, 6))
    m["models"][0]["modules"][0].update(gravity=[0, -2.0], T_ref=0.25)
    m["models"][0]["variables"][0]["degree"], m["models"][0]["variables"][1]["degree"] = 3, 2   # (p quadratic)
    r = run(m)
    p = [2 * (y * y / 2 - 0.25 * y) for y in (0.0, 0.25, 1.0)]       # (its minimum at y = T_ref)
    assert r["max_velocity"] < 1e-10 and abs(r["max_p"] - r["min_p"] - (max(p) - min(p))) < 1e-10
    m = M.load(EXAMPLES / "natural_convection.json")
    next(p for p in m["parameters"] if p["name"] == "n")["value"] = 16
    q = run(m, "convection")["quantities"]
    assert abs(q["Nu_hot"] - 2.243) < 0.02 and abs(q["Nu_hot"] - q["Nu_cold"]) < 1e-8


def turbulent(m):
    """The k-epsilon model in the flow of a model (with the stabilization)."""
    path = ("models", 0, "modules", 0)
    for opt, value in (("stabilization", "supg_pspg"), ("turbulence", "k_epsilon")):
        E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == opt), value)


def test_turbulence_editing():
    m = pipe()
    path = ("models", 0, "modules", 0)
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "turbulence"), "k_epsilon")
    md = m["models"][0]
    mod = md["modules"][0]
    assert [(v["name"], v["degree"]) for v in md["variables"][2:]] == [("lnk", 1), ("lneps", 1)]
    assert (mod["log_k"], mod["log_epsilon"], mod["intensity"], mod["U_ref"]) == ("lnk", "lneps", 0.05, 1.0)
    assert mod["production"] == "strain"
    assert any("need the stabilization" in e for e in M.validate(m))
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "stabilization"), "supg_pspg")
    assert M.validate(m) == []
    assert "μ<sub>t</sub> = ρ C<sub>μ</sub> k²/ε" in equations.equation(m, md, mod)
    m["solvers"] = [{"name": "main", "type": "transient", "steps": ["flow"], "time": {"end": 1, "step": 0.1},
                     "schemes": {}}]
    assert M.timeable_variables(md) == ["u", "lnk", "lneps"]
    f = next(x for x in E.fields(m, ("solvers", 0)) if x.key[-1] == "type" and "flow/lnk" in x.key)
    assert [k for k, _ in f.choices] == ["stationary", "theta", "bdf2"]
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "turbulence"), "k_omega_sst")
    assert [v["name"] for v in md["variables"]] == ["u", "p", "lnk", "lnomega"] and "production" not in mod
    assert (mod["log_omega"], "log_epsilon" in mod) == ("lnomega", False) and M.validate(m) == []
    assert "μ<sub>t</sub> = ρ a<sub>1</sub> k/max(a<sub>1</sub> ω, S F<sub>2</sub>)" in equations.equation(m, md, mod)
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "turbulence"), "none")
    assert [v["name"] for v in md["variables"]] == ["u", "p"] and "log_k" not in mod and "intensity" not in mod


def test_turbulent_channel():
    """A turbulent flow in a plane channel (k-epsilon, k-omega SST, wall functions), U =
    1 m/s, water: Re = 1e5 on its height. Solved in time to the steady
    state; the mass conserved (the wall functions: u.n = 0 by Nitsche's
    method); the mean friction coefficient on the walls, 0.0032 on this
    coarse mesh (the developed flow, on longer channels: 0.0036 to 0.0038,
    the correlation of Dean 0.073 Re^(-1/4) = 0.0041; the documentation)."""
    if not _getfem():
        return
    m = channel([{"type": "wall", "selection": "ymin"}, {"type": "wall", "selection": "ymax"},
                 {"type": "velocity", "selection": "xmin", "value": [1.0, 0.0]},
                 {"type": "pressure", "selection": "xmax", "value": 0.0}], mu=1e-3, size=(0.8, 0.1),
                divisions=(64, 8))
    md = m["models"][0]
    md["modules"][0]["properties"]["rho"] = [{"selection": "all", "value": 1000.0}]
    turbulent(m)
    md["solver"] = {"type": "newton", "max_res": 1e-8}
    m["solvers"] = [{"name": "main", "type": "transient", "steps": ["flow"], "time": {"end": 4.0, "step": 0.5},
                     "save": {"every": 100}, "schemes": {}}]
    r = run(m)
    assert abs(r["flow_rates"]["xmin"] + r["flow_rates"]["xmax"]) < 1e-4
    cf = (r["forces"]["ymin"][0] + r["forces"]["ymax"][0]) / (2 * 0.8) / (0.5 * 1000)
    assert abs(cf - 0.0032) < 2e-4 and 0.1 < r["max_mu_t"] < 1 and 1e-3 < r["max_k"] < 1e-2, cf
    md["modules"][0]["production"] = "kato_launder"            # (a shear flow: nearly the same production)
    r = run(m)
    cf_kl = (r["forces"]["ymin"][0] + r["forces"]["ymax"][0]) / (2 * 0.8) / (0.5 * 1000)
    assert abs(cf_kl - cf) < 0.03 * cf, (cf, cf_kl)
    del md["modules"][0]["production"]
    path = ("models", 0, "modules", 0)
    E.apply(m, next(f for f in E.fields(m, path) if f.key[-1] == "turbulence"), "k_omega_sst")
    r = run(m)                         # (k-omega SST: 0.0033 here; the developed flow 0.0038, the documentation)
    cf = (r["forces"]["ymin"][0] + r["forces"]["ymax"][0]) / (2 * 0.8) / (0.5 * 1000)
    assert abs(cf - 0.0033) < 2e-4 and abs(r["flow_rates"]["xmin"] + r["flow_rates"]["xmax"]) < 1e-4, cf


def test_backward_step():
    """The backward-facing step (its first steps, on a coarse mesh)."""
    if not _getfem():
        return
    m = M.load(EXAMPLES / "backward_step.json")
    next(p for p in m["parameters"] if p["name"] == "hm")["value"] = 0.8
    m["solvers"][0]["time"].update(end=2.0)
    r = run(m)
    assert abs(r["flow_rates"]["inlet"] + r["flow_rates"]["outlet"]) < 1e-2 * r["flow_rates"]["outlet"]


def test_cylinder_wake():
    """The von Kármán vortex street (its first steps only): the force on the
    cylinder at each step, the fields every 5 steps."""
    if not _getfem():
        return
    m = M.load(EXAMPLES / "cylinder_wake.json")
    next(p for p in m["parameters"] if p["name"] == "h")["value"] = 0.08
    m["solvers"][0]["time"]["end"] = 0.1
    S = run(m)["series"]
    assert len(S["forces.cylinder.y"]) == 11 and len(S["vtu"]) == len(S["t_vtu"]) == 3
    assert 0 < S["forces.cylinder.x"][-1] < 1


def test_cylinder():
    """The flow around a cylinder at Re = 20 (Schäfer and Turek, 2D-1): the
    drag and lift coefficients 2 F/(rho U^2 D), 5.5795 and 0.0106, from the
    force on the cylinder (on a coarse mesh)."""
    if not _getfem():
        return
    m = M.load(EXAMPLES / "cylinder_flow.json")
    next(p for p in m["parameters"] if p["name"] == "h")["value"] = 0.05
    r = run(m)
    cd, cl = (500 * f for f in r["forces"]["cylinder"])            # (2/(rho U^2 D) = 500)
    assert abs(cd - 5.5795) < 0.01 and abs(cl - 0.0106) < 0.002
    assert abs(r["flow_rates"]["inlet"] + 0.082) < 1e-12 and abs(r["flow_rates"]["outlet"] - 0.082) < 1e-6


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(name, "ok")
