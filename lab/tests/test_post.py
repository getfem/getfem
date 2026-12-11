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

"""Fields computed after the solve from the saved states (post_getfem.py):
the state saved with each VTU file, the request, the fields written next to
it (stationary, in time, eigenmodes); the graphics of expressions (format,
editing, the tree).

    python -m pytest tests/test_post.py      (or: python tests/test_post.py)
"""

import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from getfem_lab import editing as E, model as M, runner  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _post(workdir: Path, mname: str, fields: dict, results: dict):
    """Run post_getfem.py on all the saved states of a model: (process, VTU files written)."""
    mr = results["models"][mname]
    files = mr.get("series", {}).get("vtu") or [mr["vtu"]]
    pairs = [[f[:-4] + ".npz", f[:-4] + ".post.vtu"] for f in files]
    (workdir / "req.json").write_text(json.dumps({"model": mname, "fields": fields, "files": pairs}))
    proc = subprocess.run([sys.executable, "post_getfem.py", "req.json"], cwd=workdir,
                          capture_output=True, text=True)
    return proc, [workdir / p for _, p in pairs]


def _arrays(path: Path) -> dict:
    import pyvista as pv
    ds = pv.read(str(path))
    return {n: np.asarray(ds.point_data[n]) for n in ds.point_data.keys()}


def test_stationary():
    model = json.load(open(EXAMPLES / "plate_inclusion.json", encoding="utf-8"))
    with tempfile.TemporaryDirectory() as tmp:
        wd = Path(tmp)
        r = runner.run(model, wd)
        assert r.ok, r.stderr
        state = np.load(wd / (r.results["models"]["heat"]["vtu"][:-4] + ".npz"))
        assert {"T", "__t", "__dt"} <= set(state.files)
        proc, (out,) = _post(wd, "heat", {"g": "Grad_T", "n": "Norm(Grad_T)"}, r.results)
        assert proc.returncode == 0 and "post-processed: g, n" in proc.stdout, proc.stderr
        a = _arrays(out)
        # (discontinuous fields at the nodes of the VTU file: the value in one of the elements)
        gap = np.abs(np.linalg.norm(a["g"], axis=1) - a["n"]) / a["n"].max()
        assert a["g"].shape[1] == 3 and a["n"].max() > 0 and np.median(gap) < 1e-5
        # an expression GWFL does not know: an error, nothing written
        out.unlink()
        proc, (out,) = _post(wd, "heat", {"x": "Grad_X"}, r.results)
        assert proc.returncode != 0 and "x = Grad_X" in proc.stderr and not out.exists()
        # solved again: the fields computed from the state before are removed
        _post(wd, "heat", {"n": "Norm(Grad_T)"}, r.results)
        assert out.exists()
        r = runner.run(model, wd)
        assert r.ok and not out.exists()


def test_in_time_and_modes():
    model = json.load(open(EXAMPLES / "plate_heating.json", encoding="utf-8"))
    with tempfile.TemporaryDirectory() as tmp:
        wd = Path(tmp)
        r = runner.run(model, wd)
        assert r.ok, r.stderr
        proc, outs = _post(wd, "heat", {"dT": "Dot_T"}, r.results)
        assert proc.returncode == 0, proc.stderr
        assert len(outs) == len(r.results["models"]["heat"]["series"]["vtu"]) > 2
        # the time derivative at a saved time (the scheme kept: Dot_T is the rate) and the
        # change between the two last saved times: the same order
        S = r.results["models"]["heat"]["series"]
        t = S.get("t_vtu", S["t"])
        T1, T0 = _arrays(wd / S["vtu"][-1])["T"], _arrays(wd / S["vtu"][-2])["T"]
        rate = np.abs(T1 - T0).max() / (t[-1] - t[-2])
        assert 0.5 * rate < np.abs(_arrays(outs[-1])["dT"]).max() < 2 * rate
    model = json.load(open(EXAMPLES / "tuning_fork.json", encoding="utf-8"))
    with tempfile.TemporaryDirectory() as tmp:
        wd = Path(tmp)
        r = runner.run(model, wd)
        assert r.ok, r.stderr
        proc, outs = _post(wd, "fork", {"e": "Norm(eps)"}, r.results)
        assert proc.returncode == 0 and len(outs) == r.results["solver"]["modes"], proc.stderr
        assert all(_arrays(f)["e"].max() > 0 for f in outs)


def test_graphics_of_expressions():
    model = json.load(open(EXAMPLES / "plate_heating.json", encoding="utf-8"))
    md = model["models"][0]
    gp = E.do_action(model, ("models", 0), "add_graphic")
    g = E.get_at(model, gp)
    assert g == {"name": "T2", "field": "T"}            # (another view of T: a node of its own)
    E.set_graphic_expr(md, g, " Grad_T ", taken={"T": 1, "heat_flux": 3, "T2": 3})
    assert g == {"name": "T2", "field": "T22", "expr": "Grad_T"} and E.derived_fields(md) == {"T22": "Grad_T"}
    assert M.validate(model) == []
    # in the tree: a graphic, pending until its field is computed; not a field node
    assert E.find_node(E.tree(model, {"heat": ["T", "heat_flux"]}), gp).kind == "graphic_pending"
    root = E.tree(model, {"heat": ["T", "heat_flux", "T22"]})
    assert E.find_node(root, gp).kind == "graphic" and E.find_node(root, (E.RESULTS, "heat", "T22")) is None
    E.set_graphic(g, {"field": "T"})                     # another field: no longer an expression
    assert g == {"name": "T2", "field": "T"}
    E.set_graphic_expr(md, g, "Norm(Grad_T)")
    E.set_graphic_expr(md, g, "")
    assert g == {"name": "T2", "field": "T"}
    bad = copy.deepcopy(model)
    bad["models"][0]["graphics"] = [{"name": "a", "field": "x", "expr": "1"}, {"name": "b", "field": "x", "expr": "2"},
                                    {"name": "c", "field": "T", "expr": " "}]
    errors = M.validate(bad)
    assert any("computed by several graphics" in e for e in errors) and any(".expr" in e for e in errors)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(name, "ok")
