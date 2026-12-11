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

"""The magnetostatics module (2D): -div((grad A - B_r^perp)/(mu0 mu_r)) =
J_z; flux line, potential, surface current; a saturation (mu_r of |B|),
magnets; the energy, the forces and torques on the parts (Maxwell stress),
the mean potential of the coils; editing, validation.

    python -m pytest tests/test_magnetostatics.py      (or: python tests/test_magnetostatics.py)
"""

import math
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from getfem_lab import editing as E, equations, model as M, runner  # noqa: E402

MU0 = 1.25663706212e-6
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _getfem():
    try:
        import getfem  # noqa: F401
        return True
    except ImportError:
        return False


def slab(conditions, mu_r=1.0, B_r=None, source=None):
    """The unit square, its field along x (flux lines ymin, ymax)."""
    m = M.default_model()
    md = m["models"][0]
    md.update(name="mag", vtu="mag.vtu")
    md["variables"] = [M.new_variable("A", "mesh", M.SCALAR, 2)]
    mod = M.new_module("magnetostatics", 2)
    mod["properties"]["mu_r"] = [{"selection": "all", "value": mu_r}]
    if B_r is not None:
        mod["properties"]["B_r"] = [{"selection": "all", "value": B_r}]
    if source is not None:
        mod["sources"] = [{"selection": "all", "value": source}]
    mod["conditions"] = conditions
    md["modules"], md["outputs"] = [mod], []
    return m


def disks(parts, R, h):
    """A disk of radius R (flux line) with disks inside, part0, part1...
    (centers, radii), meshed at the size h."""
    m = slab([{"type": "flux_line", "selection": "outer"}])
    shapes = [{"type": "ball", "center": [0, 0], "radius": R}] + \
             [{"type": "ball", "center": list(c), "radius": r} for c, r in parts]
    sels = {f"part{k}": {"kind": "domain", "criteria": {"type": "regions", "regions": [[[0], [k + 1]]]}}
            for k in range(len(parts))}
    sels["outer"] = {"kind": "boundary", "criteria": {"type": "edges", "edges": [{"shape": [0], "side": "circle"}]}}
    m["geometries"] = [{"name": "g", "source": {"type": "csg", "dim": 2, "shape": {"type": "union", "of": shapes}},
                        "selections": sels}]
    m["meshes"] = [{"name": "mesh", "geometry": "g", "mesher": "getfem", "h": h, "order": 2}]
    m["models"][0]["outputs"] = [{"name": f"area{k}", "expr": "1", "selection": f"part{k}"}
                                 for k in range(len(parts))]
    return m


def run(m):
    assert M.validate(m) == [], M.validate(m)
    with tempfile.TemporaryDirectory() as tmp:
        r = runner.run(m, tmp)
    assert r.ok, f"{r.error}\n{r.stderr[-3000:]}"
    return r.results["models"]["mag"]


def test_editing_and_validation():
    m = slab([{"type": "flux_line", "selection": "ymin"}])
    md, mod = m["models"][0], m["models"][0]["modules"][0]
    assert "= J<sub>z</sub>" in equations.equation(m, md, mod)
    labels = [f.label for f in E.fields(m, ("models", 0, "modules", 0))]
    assert "mu_r (relative permeability)" in labels and "J_z (current density, A/m²)" in labels
    assert mod["properties"]["B_r"] == [{"selection": "all", "value": [0.0, 0.0]}]
    path = E.do_action(m, ("models", 0, "modules", 0), "add_bc")
    f = next(x for x in E.fields(m, path) if x.key[-1] == "type")
    assert [k for k, _ in f.choices] == ["flux_line", "potential", "surface_current"]
    mod["conditions"] = [{"type": "surface_current", "selection": "ymax", "value": 1.0}]
    assert any("only defined up to a constant" in e for e in M.validate(m))
    mod["conditions"] = [{"type": "flux_line", "selection": "ymin"}]
    mod["properties"]["B_r"][0]["value"] = 1.0
    assert any("B_r" in e for e in M.validate(m))
    mod["properties"]["B_r"][0]["value"] = [1.0, 0.0]
    assert M.validate(m) == []
    path = E.do_action(m, (), "add_model:magnetostatics")
    assert E.get_at(m, path)["name"] == "magnetic"
    m3 = slab([{"type": "flux_line", "selection": "ymin"}])
    m3["geometries"][0]["source"] = {"type": "box", "origin": [0, 0, 0], "size": [1, 1, 1]}
    m3["meshes"][0]["divisions"] = [2, 2, 2]
    assert any("magnetostatics module is only in 2D" in e for e in M.validate(m3))
    assert not any("magnetostatics" in a for a, _ in E.actions(m3, ()))


def test_slab():
    """A surface current K on ymax: A = mu0 K y (B = mu0 K along x); a
    current density J between two flux lines: A = mu0 mu_r J y (1 - y)/2;
    a magnet: B = B_r where H = 0 (no tangential field on ymax): A = B_r y,
    the energy zero. Exact (degree 2)."""
    if not _getfem():
        return
    K = 1000.0
    r = run(slab([{"type": "flux_line", "selection": "ymin"},
                  {"type": "surface_current", "selection": "ymax", "value": K}], mu_r=3.0))
    assert abs(r["max_A"] / (MU0 * 3 * K) - 1) < 1e-10 and abs(r["min_A"]) < 1e-15
    assert abs(r["magnetic_energy"] / (MU0 * 3 * K * K / 2) - 1) < 1e-10
    J = 1e5
    r = run(slab([{"type": "flux_line", "selection": "ymin"}, {"type": "flux_line", "selection": "ymax"}],
                 mu_r=2.0, source=J))
    assert abs(r["max_A"] / (MU0 * 2 * J / 8) - 1) < 1e-10 and r["mean_A"]["all"] > 0
    r = run(slab([{"type": "flux_line", "selection": "ymin"}], mu_r=1.05, B_r=[1.2, 0.0]))
    assert abs(r["max_A"] / 1.2 - 1) < 1e-10 and abs(r["magnetic_energy"]) < 1e-12 * 1.2 ** 2 / MU0


def test_saturation():
    """A permeability of |B| (mu_r = 1 + 999/(1 + (B/1.5)^6)): with a
    surface current K, H = K along x, B the root of B = mu0 mu_r(B) K
    (Newton's method)."""
    if not _getfem():
        return
    K = 3000.0
    mu_r = "1 + 999/(1 + pow(B_norm/1.5, 6))"
    r = run(slab([{"type": "flux_line", "selection": "ymin"},
                  {"type": "surface_current", "selection": "ymax", "value": K}], mu_r=mu_r))
    lo, hi = 0.0, 3.0
    for _ in range(100):
        B = (lo + hi) / 2
        lo, hi = (B, hi) if B / (1 + 999 / (1 + (B / 1.5) ** 6)) < MU0 * K else (lo, B)
    assert 1.5 < B < 2 and abs(r["max_A"] / B - 1) < 1e-8


def test_wire():
    """A wire of radius a in a disk of radius R (a flux line): the energy
    mu0 I^2/(4 pi) (1/4 + ln(R/a)) per unit length (I = J times the area of
    the meshed wire), no force on it."""
    if not _getfem():
        return
    a, R, J = 1e-3, 5e-3, 1e6
    m = disks([((0, 0), a)], R, a / 4)
    m["models"][0]["modules"][0]["sources"] = [{"selection": "part0", "value": J}]
    r = run(m)
    I = J * r["quantities"]["area0"]
    W = MU0 * I * I / (4 * math.pi) * (0.25 + math.log(R / a))
    assert abs(r["magnetic_energy"] / W - 1) < 5e-3
    F = MU0 * I * I / (2 * math.pi * a)
    assert max(abs(f) for f in r["forces"]["part0"]) < 1e-6 * F
    assert abs(r["mean_A"]["part0"] / (MU0 * I / (2 * math.pi) * (0.25 + math.log(R / a))) - 1) < 3e-3


def test_forces():
    """Two wires of opposite currents, d apart: repelled by mu0 I^2/(2 pi d)
    per unit length (less the attraction of their images in the flux line);
    a magnet (a disk magnetized along x) in a uniform field B0 along y
    (A = -B0 x on the boundary): the torque m B0, m = B_r S/mu0, no force;
    inside, B = (B_r/2)(1 - a^2/R^2) + B0 (its image in the flux line)."""
    if not _getfem():
        return
    a, d, J = 1e-3, 4e-3, 1e6
    m = disks([((-d / 2, 0), a), ((d / 2, 0), a)], 4 * d, a / 2)
    m["models"][0]["modules"][0]["sources"] = [{"selection": "part0", "value": J},
                                               {"selection": "part1", "value": -J}]
    r = run(m)
    I0, I1 = J * r["quantities"]["area0"], J * r["quantities"]["area1"]
    s, R = d / 2, 4 * d                    # (with the images in the flux line: -I at R^2/s)
    F = MU0 * I0 * I1 / (2 * math.pi) * (1 / d - 1 / (R * R / s - s) - 1 / (R * R / s + s))
    assert abs(r["forces"]["part0"][0] / F + 1) < 1e-3 and abs(r["forces"]["part1"][0] / F - 1) < 1e-3
    assert abs(r["mean_A"]["part0"] + r["mean_A"]["part1"]) < 1e-3 * r["mean_A"]["part0"]
    Br, B0, R = 1.2, 0.1, 5e-3
    m = disks([((0, 0), a)], R, a / 5)
    mod = m["models"][0]["modules"][0]
    mod["properties"]["B_r"].append({"selection": "part0", "value": [Br, 0.0]})
    mod["conditions"] = [{"type": "potential", "selection": "outer", "value": f"-{B0}*x"}]
    m["models"][0]["outputs"] += [{"name": "Bx", "expr": "B_field(1)", "selection": "part0"},
                                  {"name": "By", "expr": "B_field(2)", "selection": "part0"}]
    r = run(m)
    S = r["quantities"]["area0"]
    assert abs(r["quantities"]["Bx"] / S / (Br / 2 * (1 - (a / R) ** 2)) - 1) < 1e-3
    assert abs(r["quantities"]["By"] / S / B0 - 1) < 1e-3
    assert abs(r["torques"]["part0"] / (Br * S * B0 / MU0) - 1) < 1e-3
    assert max(abs(f) for f in r["forces"]["part0"]) < 1e-3 * Br * S * B0 / MU0 / a



def test_electromagnet():
    """examples/electromagnet.gflab: the force on the armature, that of the
    magnetic circuit B^2 w/mu0 with B = mu0 N I/(2 g + l/mu_r) (l the mean
    path in the iron) and some more (the fringing field widens the gaps);
    the opposite one on the core."""
    if not _getfem():
        return
    m = M.load(EXAMPLES / "electromagnet.gflab")
    p = {q["name"]: q["value"] for q in m["parameters"]}
    assert M.validate(m) == []
    with tempfile.TemporaryDirectory() as tmp:
        r = runner.run(m, tmp)
    assert r.ok, r.error
    r = r.results["models"]["magnet"]
    NI = p["J0"] * 2 * p["c"] * p["tc"]
    path = 2 * (p["H"] - p["w"] / 2 + p["g"]) + 2 * (p["W"] - p["w"])
    B = MU0 * NI / (2 * p["g"] + path / p["mu_iron"])
    F = r["forces"]["armature"]
    assert 1.0 < -F[1] / (B * B * p["w"] / MU0) < 1.1 and abs(F[0]) < 1e-2 * abs(F[1])
    assert abs(r["forces"]["core"][1] / F[1] + 1) < 2e-2

if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(name, "ok")
