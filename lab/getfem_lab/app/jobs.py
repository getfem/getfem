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


"""Meshing and solving in separate processes, driven by QProcess so that the
window stays responsive, the output is shown as it comes, and a run can be
interrupted."""

from __future__ import annotations

import atexit
import copy
import json
import weakref
from pathlib import Path

from PySide6.QtCore import QObject, QProcess, QProcessEnvironment, Signal

from .. import gwfl, mesher, model as M, runner

_LIVE: "weakref.WeakSet[QProcess]" = weakref.WeakSet()     # the processes started


def start(proc: QProcess, program: str, args: list) -> None:
    """Starts a process, stopped when Python exits if still running (not
    destroyed while running: a window not closed, a check under way)."""
    _LIVE.add(proc)
    proc.start(program, args)


@atexit.register
def _stop_all() -> None:
    for proc in list(_LIVE):
        try:
            if proc.state() != QProcess.ProcessState.NotRunning:
                proc.kill()
                proc.waitForFinished(2000)
        except RuntimeError:          # (already deleted with its parent)
            pass


class JobRunner(QObject):
    output = Signal(str, bool)          # text, is_error_stream
    meshFinished = Signal(object)       # mesher.MeshResult
    solveFinished = Signal(object)      # runner.RunResult
    runningChanged = Signal(bool)
    progress = Signal(object)           # {"kind": "step" | "saved", ...}: a time step done, fields saved

    def __init__(self, python: str | None = None, parent=None):
        super().__init__(parent)
        self.python = python
        self._proc: QProcess | None = None
        self._job = None
        self._stdout: list[str] = []
        self._stderr: list[str] = []
        self._line = ""                 # the start of a line of the output, not ended yet
        self._then_solve = False
        self._meshes: dict = {}
        self._pending: list[str] = []
        self._model: dict | None = None
        self._workdir: Path | None = None
        self._stopped = False

    @property
    def model(self) -> dict | None:
        """The model of the last computation (a copy taken when it started)."""
        return self._model

    @property
    def running(self) -> bool:
        return self._proc is not None

    # -------------------------------------------------------------- public

    def build_mesh(self, model: dict, mesh_name: str, workdir: str | Path, force: bool = False) -> None:
        self._start_mesh(model, mesh_name, workdir, force, then_solve=False)

    def solve(self, model: dict, workdir: str | Path, solver: str | None = None) -> None:
        """Mesh (if needed) the meshes used by the models, then solve (all the
        global solvers, or one: solver, after those it starts from). The
        model file must be valid."""
        self._solver = solver
        names = runner.meshes_needed(model)
        self._meshes, self._pending = {}, list(names[1:])
        self._start_mesh(model, names[0], workdir, False, then_solve=True)

    def stop(self, wait: bool = False) -> None:
        """Stops the computation running (wait: until its process has ended,
        as when the window closes: not destroyed while running)."""
        if self._proc is not None:
            self._stopped = True
            proc = self._proc
            proc.kill()
            if wait:
                proc.waitForFinished(3000)

    # -------------------------------------------------------------- internals

    def _start_mesh(self, model, mesh_name, workdir, force, then_solve):
        if self.running:
            raise RuntimeError("a computation is already running")
        self._model = copy.deepcopy(model)     # the user may go on editing
        self._workdir = Path(workdir)
        self._then_solve = then_solve
        try:
            job = mesher.prepare_mesh(self._model, mesh_name, workdir, self.python, force)
        except (ValueError, KeyError, OSError) as exc:
            self.meshFinished.emit(mesher.MeshResult(False, Path(), stderr=f"RuntimeError: {exc}"))
            return
        if isinstance(job, mesher.MeshResult):           # up to date
            self.output.emit(f"Mesh {mesh_name!r} is up to date.\n", False)
            self._mesh_done(job)
            return
        self.output.emit(f"Building mesh {mesh_name!r}...\n", False)
        self._launch(job, job.folder)

    def _mesh_done(self, mres):
        self.meshFinished.emit(mres)
        if not (self._then_solve and mres.ok):
            return
        self._meshes[mres.info.get("mesh")] = mres
        if self._pending:                      # the next mesh
            name = self._pending.pop(0)
            model, self._proc = self._model, None
            self._start_mesh(model, name, self._workdir, False, then_solve=True)
            return
        try:
            job = runner.prepare_solve(self._model, self._workdir, self._meshes, self.python,
                                       getattr(self, "_solver", None))
        except (ValueError, KeyError, OSError) as exc:
            self.solveFinished.emit(runner.RunResult(False, self._workdir, None,
                                                     stderr=f"RuntimeError: {exc}", mesh=mres))
            return
        self.output.emit("Solving...\n", False)
        self._launch(job, job.workdir)

    def _launch(self, job, cwd):
        self._job = job
        self._stdout, self._stderr, self._line = [], [], ""
        self._stopped = False
        proc = QProcess(self)
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONUNBUFFERED", "1")
        env.insert("GETFEM_LAB_PROGRESS", "1")         # (the lines @step, @saved of the solve script)
        proc.setProcessEnvironment(env)
        proc.setWorkingDirectory(str(cwd))
        proc.readyReadStandardOutput.connect(self._read_stdout)
        proc.readyReadStandardError.connect(self._read_stderr)
        proc.finished.connect(self._finished)
        proc.errorOccurred.connect(self._error)
        self._proc = proc
        self.runningChanged.emit(True)
        start(proc, job.command[0], job.command[1:])

    def _read_stdout(self):
        self._take(bytes(self._proc.readAllStandardOutput()).decode("utf-8", "replace"))

    def _take(self, text: str) -> None:
        """Output of the process: shown, but the lines @kind {json} (progress)."""
        self._stdout.append(text)
        shown = []
        for line in (self._line + text).splitlines(keepends=True):
            if not line.endswith("\n"):
                self._line = line
                break
            self._line = ""
            if line.startswith("@"):
                self._progress(line)
            else:
                shown.append(line)
        if shown:
            self.output.emit("".join(shown), False)

    def _progress(self, line: str) -> None:
        """A line @kind {json} of the solve script, not shown."""
        kind, _, data = line[1:].partition(" ")
        try:
            info = json.loads(data)
        except ValueError:
            self.output.emit(line, False)
            return
        info["kind"] = kind
        self.progress.emit(info)

    def _read_stderr(self):
        text = bytes(self._proc.readAllStandardError()).decode("utf-8", "replace")
        self._stderr.append(text)
        self.output.emit(text, True)

    def _error(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self._stderr.append(f"RuntimeError: cannot start {self._job.command[0]!r}")
            self._finished(-1, QProcess.ExitStatus.CrashExit)

    def _finished(self, code, status):
        if self._proc is None:
            return
        proc, job = self._proc, self._job
        self._proc = None
        proc.deleteLater()
        if self._line:                          # (a last line without its end)
            self.output.emit(self._line, False)
            self._line = ""
        stderr = "".join(self._stderr)
        if self._stopped:
            stderr += "\nInterrupted: stopped by the user"
        elif status == QProcess.ExitStatus.CrashExit and code != -1:
            stderr += "\nRuntimeError: the process crashed"
        if status == QProcess.ExitStatus.CrashExit:
            code = code or -1
        self.runningChanged.emit(False)
        if isinstance(job, mesher.MeshJob):
            self._mesh_done(job.finish(code, stderr))
        else:
            self.solveFinished.emit(job.finish(code, "".join(self._stdout), stderr))


class GwflChecker(QObject):
    """Checks the GWFL expressions of a model in the background (see gwfl.py).

    `finished(key, result)`: result is the list of errors, or a string if the
    check could not run. Only the last requested check is reported."""
    finished = Signal(object, object)

    def __init__(self, python: str | None = None, parent=None):
        super().__init__(parent)
        self.python = python
        self._proc: QProcess | None = None
        self._job = None
        self._key = None

    @property
    def running(self) -> bool:
        return self._proc is not None

    def check(self, model: dict, key, folder: str | Path | None = None) -> None:
        self.cancel()
        try:
            job = gwfl.prepare(model, self.python, folder)
        except (ValueError, KeyError, TypeError, OSError) as exc:
            self.finished.emit(key, f"{type(exc).__name__}: {exc}")
            return
        if job is None:                         # no expression to check
            self.finished.emit(key, [])
            return
        self._job, self._key = job, key
        proc = QProcess(self)
        proc.setWorkingDirectory(job["cwd"])
        proc.finished.connect(lambda code, status, p=proc: self._done(p))
        proc.errorOccurred.connect(lambda err, p=proc: err == QProcess.ProcessError.FailedToStart
                                   and self._done(p))
        self._proc = proc
        start(proc, job["command"][0], job["command"][1:])

    def cancel(self) -> None:
        if self._proc is not None:
            proc, self._proc = self._proc, None
            proc.finished.disconnect()
            proc.kill()
            proc.waitForFinished(1000)
            proc.deleteLater()
            Path(self._job["script"]).unlink(missing_ok=True)

    def _done(self, proc):
        if proc is not self._proc:
            return
        self._proc = None
        try:
            out = bytes(proc.readAllStandardOutput()).decode("utf-8", "replace")
            err = bytes(proc.readAllStandardError()).decode("utf-8", "replace")
            proc.deleteLater()
        except RuntimeError:          # the process object went away with the window
            return
        Path(self._job["script"]).unlink(missing_ok=True)
        try:
            result = gwfl.parse_output(out, err)
        except (RuntimeError, ValueError) as exc:
            result = str(exc)
        self.finished.emit(self._key, result)


class PostRunner(QObject):
    """Computes fields from the saved states of the results, in the
    background (post_getfem.py of the working folder, written with the solve
    script). `finished(request, ok, message)`; a new request replaces the
    one running."""
    finished = Signal(object, bool, str)

    def __init__(self, python: str | None = None, parent=None):
        super().__init__(parent)
        self.python = python
        self._proc: QProcess | None = None
        self._request = None

    @property
    def running(self) -> bool:
        return self._proc is not None

    def run(self, workdir: str | Path, request: dict) -> None:
        """request: {"solver", "model", "fields": {name: expr}, "files": [[state, VTU file]]}."""
        import sys
        self.cancel()
        workdir = Path(workdir)
        file = workdir / "post_request.json"
        file.write_text(json.dumps(request), encoding="utf-8")
        self._request = request
        proc = QProcess(self)
        proc.setWorkingDirectory(str(workdir))
        proc.finished.connect(lambda code, status, p=proc: self._done(p, code))
        proc.errorOccurred.connect(lambda err, p=proc: err == QProcess.ProcessError.FailedToStart
                                   and self._done(p, -1))
        self._proc = proc
        start(proc, self.python or sys.executable, ["post_getfem.py", file.name])

    def cancel(self) -> None:
        if self._proc is not None:
            proc, self._proc = self._proc, None
            proc.finished.disconnect()
            proc.kill()
            proc.waitForFinished(1000)
            proc.deleteLater()

    def _done(self, proc, code):
        if proc is not self._proc:
            return
        self._proc = None
        try:
            out = bytes(proc.readAllStandardOutput()).decode("utf-8", "replace")
            err = bytes(proc.readAllStandardError()).decode("utf-8", "replace")
            proc.deleteLater()
        except RuntimeError:
            return
        ok = code == 0
        lines = [x for x in (out if ok else err).strip().splitlines() if x.strip()]
        message = lines[-1] if lines else ""
        # GetFEM writes the expression, a caret under the error, its message: that one
        caret = next((k for k, x in enumerate(lines) if "^" in x and set(x.strip()) <= set("-^")), None)
        if not ok and caret is not None and caret + 1 < len(lines) - 1:
            message = f"{message.split(': (', 1)[0]}: {lines[caret + 1].strip()}"
        self.finished.emit(self._request, ok, message)
