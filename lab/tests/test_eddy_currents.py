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

"""The eddy currents module (2D, time harmonic): -div(grad A/(mu0 mu_r)) =
J_s + sigma E, E = -i omega A + U, in real and imaginary parts; the
phase of a source; the skin
effect in a plate, the impedance of a round wire (Bessel functions), the
mean force between two conductors, the Joule heat of a heat conduction;
editing, validation.

    python -m pytest tests/test_eddy_currents.py      (or: python tests/test_eddy_currents.py)
"""

import cmath
import math
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from getfem_lab import editing as E, equations, model as M, runner  # noqa: E402

MU0 = 1.25663706212e-6


def _getfem():
    try:
        import getfem  # noqa: F401
        return True
    except ImportError:
        return False


def plate(sigma, f, H0, ny=50):
    """The unit square, a conductive plate in a field H0 along x on both
    faces (surface currents of ymin and ymax)."""
    m = M.default_model()
    m["meshes"][0]["divisions"] = [2, ny]
    md = m["models"][0]
    md.update(name="eddy", vtu="eddy.vtu")
    md["variables"] = [M.new_variable("Ar", "mesh"), M.new_variable("Ai", "mesh")]
    mod = M.new_module("eddy_currents", 2)
    mod["frequency"] = f
    mod["properties"]["sigma_e"] = [{"selection": "all", "value": sigma}]
    mod["conditions"] = [{"type": "surface_current", "selection": "ymax", "value": H0},
                         {"type": "surface_current", "selection": "ymin", "value": -H0}]
    md["modules"], md["outputs"] = [mod], []
    return m


def wires(centers, a, R, h_wire, h):
    """A disk of radius R (a flux line) with round conductors of radius a,
    part0, part1..."""
    m = plate(0.0, 50.0, 0.0)
    shapes = [{"type": "ball", "center": [0, 0], "radius": R}] + \
             [{"type": "ball", "center": list(c), "radius": a} for c in centers]
    sels = {f"part{k}": {"kind": "domain", "criteria": {"type": "regions", "regions": [[[0], [k + 1]]]}}
            for k in range(len(centers))}
    sels["outer"] = {"kind": "boundary", "criteria": {"type": "edges", "edges": [{"shape": [0], "side": "circle"}]}}
    m["geometries"] = [{"name": "g", "source": {"type": "csg", "dim": 2, "shape": {"type": "union", "of": shapes}},
                        "selections": sels}]
    m["meshes"] = [{"name": "mesh", "geometry": "g", "mesher": "getfem", "h": h, "order": 2,
                    "sizes": [{"selection": f"part{k}", "size": h_wire} for k in range(len(centers))],
                    "growth": 1.3}]
    mod = m["models"][0]["modules"][0]
    mod["conditions"] = [{"type": "flux_line", "selection": "outer"}]
    m["models"][0]["outputs"] = [{"name": f"area{k}", "expr": "1", "selection": f"part{k}"}
                                 for k in range(len(centers))]
    return m


def run(m, name="eddy"):
    assert M.validate(m) == [], M.validate(m)
    with tempfile.TemporaryDirectory() as tmp:
        r = runner.run(m, tmp)
    assert r.ok, f"{r.error}\n{r.stderr[-3000:]}"
    return r.results["models"][name]


def bessel(n, z, terms=60):
    """J_n(z), z complex (its series)."""
    return sum((-1) ** k * (z / 2) ** (2 * k + n) / (math.factorial(k) * math.factorial(k + n))
               for k in range(terms))


def test_editing_and_validation():
    m = plate(1e6, 50.0, 1.0)
    md, mod = m["models"][0], m["models"][0]["modules"][0]
    assert "E = −iω A + U" in equations.equation(m, md, mod)
    assert M.validate(m) == []
    path = E.do_action(m, ("models", 0, "modules", 0), "add_bc")
    f = next(x for x in E.fields(m, path) if x.key[-1] == "type")
    assert [k for k, _ in f.choices] == ["flux_line", "potential", "surface_current", "conductor"]
    E.apply(m, f, "conductor")
    bc = E.get_at(m, path)
    assert bc == {"type": "conductor", "selection": "all", "current": 0.0, "phase": 0.0}
    labels = {x.label: x for x in E.fields(m, path)}
    assert "Domain" in labels and "Net current I (A, amplitude, along z)" in labels
    assert M.validate(m) == []
    E.apply(m, f, "flux_line")
    assert E.get_at(m, path)["selection"] != "all"
    mod["conditions"] = mod["conditions"][:2]
    mod["properties"]["sigma_e"][0]["value"] = 0.0
    assert any("only defined up to a constant" in e for e in M.validate(m))
    path = E.do_action(m, (), "add_model:eddy_currents")
    new = E.get_at(m, path)
    assert new["name"] == "eddy2" and [v["name"] for v in new["variables"]] == ["Ar", "Ai"]
    assert new["modules"][0]["frequency"] == 50.0


def test_source_phase():
    """A current density J e^(i phase) between two flux lines, no conductor:
    A = mu0 J y (1 - y)/2 e^(i phase) (exact); a new source has a phase 0,
    shown in the form of the module."""
    m = plate(0.0, 50.0, 0.0)
    mod = m["models"][0]["modules"][0]
    mod["conditions"] = [{"type": "flux_line", "selection": s} for s in ("ymin", "ymax")]
    E.do_action(m, ("models", 0, "modules", 0), "add_source")
    assert mod["sources"] == [{"selection": "all", "value": 0.0, "phase": 0.0}]
    assert "Phase (degrees)" in [f.label for f in E.fields(m, ("models", 0, "modules", 0))]
    m2 = M.default_model()
    m2["models"][0]["modules"][0]["sources"] = [{"selection": "all", "value": 1.0, "phase": 30.0}]
    assert any("have no phase" in e for e in M.validate(m2))
    J = 1e5
    mod["sources"][0].update(value=J, phase=30.0)
    if not _getfem():
        return
    r = run(m)
    A = MU0 * J / 8
    assert abs(r["max_Ar"] / (A * math.cos(math.pi / 6)) - 1) < 1e-10
    assert abs(r["max_Ai"] / (A * math.sin(math.pi / 6)) - 1) < 1e-10


def test_skin_effect():
    """A plate of thickness 1 in a field H0 along x on its faces: H =
    H0 cosh(k (y - 1/2))/cosh(k/2), k = (1 + i)/delta, delta =
    (2/(omega mu0 sigma))^(1/2) = 0.1; its losses int |J|^2/(2 sigma), J =
    -dH/dy; |B| = mu0 H0 on the faces."""
    if not _getfem():
        return
    f, delta, H0 = 50.0, 0.1, 1000.0
    sigma = 2 / (2 * math.pi * f * MU0 * delta ** 2)
    m = plate(sigma, f, H0)
    m["models"][0]["outputs"] = [{"name": "B_face", "expr": "B_norm", "selection": "ymax"}]
    r = run(m)
    k = (1 + 1j) / delta
    n = 4000
    J = [abs(H0 * k * cmath.sinh(k * (j / n - 0.5)) / cmath.cosh(k / 2)) ** 2 for j in range(n + 1)]
    P = sum((1 if j in (0, n) else 4 if j % 2 else 2) * J[j] for j in range(n + 1)) / (3 * n) / (2 * sigma)
    assert abs(r["joule_power"] / P - 1) < 2e-3
    assert abs(r["quantities"]["B_face"] / (MU0 * H0) - 1) < 1e-3


def test_wire_impedance():
    """A round wire of radius a = 2 delta in a disk of radius R = 5a (a flux
    line), a current I: its impedance per unit length Z = k J0(ka)/(2 pi a
    sigma J1(ka)) + i omega mu0 ln(R/a)/(2 pi), k = (1 - i)/delta; its
    losses |I|^2 Re(Z)/2."""
    if not _getfem():
        return
    a, sigma, I = 1e-3, 5.8e7, 100.0
    delta = a / 2
    omega = 2 / (MU0 * sigma * delta ** 2)
    m = wires([(0, 0)], a, 5 * a, a / 10, a / 2)
    mod = m["models"][0]["modules"][0]
    mod["frequency"] = omega / (2 * math.pi)
    mod["properties"]["sigma_e"].append({"selection": "part0", "value": sigma})
    mod["conditions"].append({"type": "conductor", "selection": "part0", "current": I, "phase": 30.0})
    r = run(m)
    c = r["conductors"]["part0"]
    k = (1 - 1j) / delta
    Z = k * bessel(0, k * a) / (2 * math.pi * a * sigma * bessel(1, k * a)) \
        + 1j * omega * MU0 * math.log(5) / (2 * math.pi)
    assert abs(Z.real * sigma * math.pi * a * a - 1.2646) < 1e-4      # (R_ac/R_dc)
    assert abs(c["resistance"] / Z.real - 1) < 5e-3 and abs(c["inductance"] * omega / Z.imag - 1) < 5e-3
    assert abs(c["losses"] / (I * I * c["resistance"] / 2) - 1) < 1e-5
    U = complex(*c["U"]) / cmath.exp(1j * math.pi / 6)
    assert abs(U / (Z * I) - 1) < 5e-3


def test_force_between_conductors():
    """Two conductors d apart, of opposite currents of amplitude I (a phase
    of 180°), at a low frequency: repelled by mu0 I^2/(4 pi d) on average
    per unit length (less the attraction of their images in the flux line),
    their resistance that of a direct current, 1/(sigma S)."""
    if not _getfem():
        return
    a, d, sigma, I = 1e-3, 4e-3, 5.8e7, 100.0
    R = 4 * d
    m = wires([(-d / 2, 0), (d / 2, 0)], a, R, a / 2, a)
    mod = m["models"][0]["modules"][0]
    mod["frequency"] = 1.0
    mod["properties"]["sigma_e"].append({"selection": "part0", "value": sigma})
    mod["properties"]["sigma_e"].append({"selection": "part1", "value": sigma})
    mod["conditions"] += [{"type": "conductor", "selection": "part0", "current": I, "phase": 0.0},
                          {"type": "conductor", "selection": "part1", "current": I, "phase": 180.0}]
    r = run(m)
    s = d / 2
    F = MU0 * I * I / (4 * math.pi) * (1 / d - 1 / (R * R / s - s) - 1 / (R * R / s + s))
    assert abs(r["forces"]["part0"][0] / F + 1) < 2e-3 and abs(r["forces"]["part1"][0] / F - 1) < 2e-3
    for k in (0, 1):
        resistance = r["conductors"][f"part{k}"]["resistance"]
        assert abs(resistance * sigma * r["quantities"][f"area{k}"] - 1) < 1e-4


def test_joule_heating():
    """The plate heated by its eddy currents (option joule_heating), its
    faces at T = 0: the heat flowing out, the Joule power (the eddy currents
    solved first, then the coupled problem: one iteration)."""
    if not _getfem():
        return
    f, delta = 50.0, 0.1
    m = plate(2 / (2 * math.pi * f * MU0 * delta ** 2), f, 1000.0)
    md = m["models"][0]
    md["variables"].append(M.new_variable("T", "mesh"))
    md["modules"][0]["joule_heating"] = "heat_conduction"
    heat = M.new_module("heat_conduction", 2)
    heat["conditions"] = [{"type": "temperature", "selection": s, "value": 0.0} for s in ("ymin", "ymax")]
    md["modules"].append(heat)
    md["outputs"] = [{"name": "out", "expr": "q.Normal", "selection": "boundary"}]
    md["solver"] = {"type": "auto", "max_res": 1e-8}     # (the round-off of a residual of 7000 W/m)
    r = run(m)
    assert r["max_T"] > 0 and abs(r["quantities"]["out"] / r["joule_power"] - 1) < 1e-2



def test_busbars_example():
    """examples/busbars_ac.json: two copper bars 10 x 50 mm, 10 mm apart,
    1000 A at 50 Hz in opposite directions: their resistance 1.053 times the
    one in DC (the skin and proximity effects; 1.0532 with a mesh twice as
    fine), opposite forces, their losses |I|^2 R/2."""
    if not _getfem():
        return
    m = M.load(Path(__file__).resolve().parents[1] / "examples" / "busbars_ac.json")
    p = {q["name"]: q["value"] for q in m["parameters"]}
    r = run(m, "busbars")
    for bar in ("bar1", "bar2"):
        c = r["conductors"][bar]
        assert abs(c["resistance"] * 5.8e7 * p["e"] * p["b"] - 1.0532) < 1e-3
        assert abs(c["losses"] / (p["I0"] ** 2 * c["resistance"] / 2) - 1) < 1e-5
    F1, F2 = r["forces"]["bar1"], r["forces"]["bar2"]
    assert F1[0] < 0 and abs(F2[0] / F1[0] + 1) < 1e-3 and abs(F1[1]) < 1e-3 * abs(F1[0])

if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(name, "ok")
