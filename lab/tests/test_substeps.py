# Copyright (C) 2026 Yves Renard.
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

"""The substeps of a time step whose Newton iterations do not converge: a
load step too large for Newton's method capped at a few linear solves,
solved again in substeps; none when disabled; BDF2 kept second order on
the steps not cut; the field of the solver.

    python -m pytest tests/test_substeps.py      (or: python tests/test_substeps.py)
"""

import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from getfem_lab import editing as E, model as M, runner  # noqa: E402
import test_pde as P  # noqa: E402


def cubic(steps=1, substeps=None, scheme=None, load=100):
    """-div(grad u) + u^3 + u = load t (uniform: U(t)) from u = 0, in `steps`
    time steps, Newton's method capped at 9 linear solves."""
    m, md, mod = P.pde(4, 1)
    if scheme:
        P.option(m, "time_order", "1")
    md["terms"] = [{"name": "cubic", "expr": f"(u*u*u + u - {load}*t)*Test_u", "selection": "all"}]
    md["solver"] = {"type": "newton", "max_iter": 9}
    md["outputs"] = [{"name": "u_mean", "expr": "u", "selection": "all"}]
    s = {"name": "main", "type": "transient", "steps": ["pde"],
         "time": {"start": 0, "end": 1.0, "step": 1.0 / steps},
         "schemes": {"pde/u": scheme or {"type": "stationary"}}}
    if substeps is not None:
        s["substeps"] = substeps
    m["solvers"] = [s]
    assert M.validate(m) == [], M.validate(m)
    with tempfile.TemporaryDirectory() as tmp:
        r = runner.run(m, tmp)
    return r


def test_substeps():
    """The load step cut: converged, u(1) at the end, the step listed in
    the results and the warnings; without substeps, the solve fails."""
    r = cubic()
    assert r.ok, r.error
    R = r.results
    u1 = np.roots([1, 0, 1, -100]).real.max()                  # u^3 + u = 100
    assert abs(R["models"]["pde"]["series"]["u_mean"][-1] - u1) < 1e-6
    assert len(R["solver"]["substeps"]) == 1 and R["solver"]["substeps"][0][0] == 1
    assert R["solver"]["substeps"][0][1] > 1
    assert any("cut into" in w for w in R.get("warnings", []))
    r = cubic(substeps=0)
    assert not r.ok and "did not converge" in r.error


def test_substeps_bdf2():
    """In time (a first order term, BDF2): the step cut solved by implicit
    Euler substeps, the next ones by BDF2 again; converged."""
    r = cubic(steps=2, scheme={"type": "bdf2", "start": "implicit_euler"}, load=1000)
    assert r.ok, r.error
    assert [k for k, _ in r.results["solver"]["substeps"]] == [1]


def test_field():
    """The field of the transient solver, validated."""
    m, md, mod = P.pde(4, 1)
    m["solvers"] = [{"name": "main", "type": "transient", "steps": ["pde"],
                     "time": {"start": 0, "end": 1.0, "step": 0.5}}]
    f = next(x for x in E.fields(m, ("solvers", 0)) if x.key[-1] == "substeps")
    E.apply(m, f, 3)
    assert m["solvers"][0]["substeps"] == 3 and M.validate(m) == []
    m["solvers"][0]["substeps"] = -1
    assert any("substeps" in e for e in M.validate(m))


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(name, "ok")
