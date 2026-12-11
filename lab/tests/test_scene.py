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

"""3D scenes (mesh, highlighted selection, result field) rendered off screen.

Skipped when PyVista is not installed.

    python -m pytest tests/       (or: python tests/test_scene.py)
"""

import sys
import json
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    import pyvista as pv
except ImportError:  # pragma: no cover
    pv = None
    if "pytest" in sys.modules:
        import pytest
        pytest.skip("PyVista is not installed", allow_module_level=True)

from getfem_lab import mesher, model as M, runner  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def plotter():
    p = pv.Plotter(off_screen=True, window_size=(400, 300))
    p.set_background("white")
    return p


def highlight_pixels(img):
    """Number of pixels with the highlight color (orange-red)."""
    r, g, b = (img[..., i].astype(int) for i in range(3))
    return int(np.sum((r > 180) & (g < 120) & (b < 90)))


def test_mesh_and_selection():
    from getfem_lab.app import scene
    model = M.load(EXAMPLES / "plate_with_hole.gflab")
    with tempfile.TemporaryDirectory() as tmp:
        name = model["models"][0]["variables"][0]["mesh"]
        mres = mesher.ensure_mesh(model, name, tmp)
        assert mres.ok, mres.error
        mesh = scene.read(mres.view_file())
        assert mesh.n_cells == mres.info["nb_elements"]
        p = plotter()
        scene.show_mesh(p, mesh)
        img = p.screenshot(return_img=True)
        assert img.std() > 5 and highlight_pixels(img) == 0
        for sel in mres.info["view"]["selections"]:
            scene.show_mesh(p, mesh, scene.read(mres.view_file(sel)), reset=False)
            assert highlight_pixels(p.screenshot(return_img=True)) > 20, sel
        p.close()


def test_result_field_and_deformed_shape():
    from getfem_lab.app import scene
    model = M.load(EXAMPLES / "plate_hole_tension.gflab")
    with tempfile.TemporaryDirectory() as tmp:
        res = runner.run(model, tmp)
        assert res.ok, res.error
        ds = scene.read(Path(tmp) / res.results["models"]["mechanics"]["vtu"])
        names = scene.field_names(ds)
        assert {"u", "von_mises"} <= set(names)
        p = plotter()
        scale = scene.deformation_scale(ds, "u")
        assert scale > 1
        scene.show_field(p, ds, "von_mises", warp="u", scale=scale)
        img = p.screenshot(return_img=True)
        assert img.std() > 5
        scene.show_field(p, ds, "u", component=0)
        assert p.scalar_bars
        p.close()


def test_preview_and_picking_in_the_window():
    """The exact 2D preview, and edges picked with clicks (simulated at world
    coordinates, with an off-screen plotter in place of the embedded one)."""
    import os
    import shutil
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        path = shutil.copy(EXAMPLES / "plate_hole_tension.gflab", tmp)
        win = MainWindow(path)
        try:
            assert win.viewer.available
            win.select(("geometries", 0))
            assert win.viewer._last[0] == "geometry"                   # no mesh needed
            win.select(("geometries", 0, "selections"))
            win._panel_action("add_selection")
            path_sel = win.current_path()
            assert win.viewer._pieces, "the preview of a selection is pickable"
            win.viewer.pick_world((0.0, 0.03))                        # left side, above the hole
            win.viewer.pick_world((0.007, 0.007))                     # on the hole
            sel = E_get(win, path_sel)
            assert sel["criteria"] == {"type": "edges", "edges": [
                {"shape": [0], "side": "xmin"}, {"shape": [1], "side": "circle"}]}
            win.viewer.pick_world((0.007, 0.007))                     # again: removed
            win.viewer.pick_world((0.05, 0.025))                      # inside: nothing
            assert E_get(win, path_sel)["criteria"]["edges"] == [{"shape": [0], "side": "xmin"}]
            win.undo()
            assert len(E_get(win, path_sel)["criteria"]["edges"]) == 2
            win.viewer.hover_world((0.1, 0.02))
            assert win.viewer._hover.side.side == "xmax"
            assert win.errors == []
            # a boundary condition shows its support on the preview, without mesh
            win.select(("models", 0, "modules", 0, "conditions", 2))
            last = win.viewer._last
            assert last[0] == "geometry" and [p.side.side for p in last[3]] == ["xmax"]
            img = win.viewer.plotter.screenshot(return_img=True)
            assert highlight_pixels(img) > 20
            # clicking edges from the condition edits its support: a new selection,
            # since 'loaded_edge' is also used by an output
            assert win.viewer._pieces
            win.viewer.pick_world((0.05, 0.05))                       # top edge
            bc = win.model["models"][0]["modules"][0]["conditions"][2]
            assert bc["selection"] == "traction_3"
            sels = win.model["geometries"][0]["selections"]
            assert sels["traction_3"]["criteria"]["edges"] == [
                {"shape": [0], "side": "xmax"}, {"shape": [0], "side": "ymax"}]
            assert "loaded_edge" in sels and win.current_path() == ("models", 0, "modules", 0, "conditions", 2)
            assert "traction_3" in win.tree.currentItem().text(0)
            win.viewer.pick_world((0.1, 0.02))                        # xmax: removed, in place
            assert sels["traction_3"]["criteria"]["edges"] == [{"shape": [0], "side": "ymax"}]
            win.undo()
            win.undo()
            assert win.model["models"][0]["modules"][0]["conditions"][2]["selection"] == "loaded_edge"
            assert "traction_3" not in win.model["geometries"][0]["selections"]
            win.select(("materials", 0))
            assert not win.viewer._pieces                              # a domain: not pickable
        finally:
            win.setWindowModified(False)
            win.close()


def test_regions_picked_in_the_window():
    """Domain selections drawn on the preview, and regions picked with clicks
    (world coordinates, off-screen plotter), for a selection and a material."""
    import os
    import shutil
    try:
        from PySide6.QtCore import QEvent
        from PySide6.QtGui import QFocusEvent
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        path = shutil.copy(EXAMPLES / "plate_inclusion.gflab", tmp)
        win = MainWindow(path)
        try:
            # the material of the inclusion, edited in the form of the module: its region
            # is highlighted
            win.select(("models", 0, "modules", 0))
            piece = ("models", 0, "modules", 0, "properties", "k", 1)
            QApplication.sendEvent(win.props._fields[piece + ("selection",)], QFocusEvent(QEvent.Type.FocusIn))
            assert win.view_path() == piece
            last = win.viewer._last
            assert last[0] == "geometry" and callable(last[4]) and last[6] == "regions"
            img = win.viewer.plotter.screenshot(return_img=True)
            assert highlight_pixels(img) > 200
            win.viewer.hover_world((0.05, 0.05))
            assert win.viewer._hover == [[0], [1]]
            # a click in the matrix: 'inclusion' is also used by outputs, so the
            # material gets a new selection, starting from 'inclusion'
            win.viewer.pick_world((0.01, 0.01))
            sels = win.model["geometries"][0]["selections"]
            assert E_get(win, ("models", 0, "modules", 0, "properties", "k", 1))["selection"] == "copper"
            assert sels["copper"]["criteria"]["regions"] == [[[0], [1]], [[0]]]
            assert sels["inclusion"]["criteria"]["regions"] == [[[0], [1]]]
            win.viewer.pick_world((0.05, 0.05))                       # used once: edited in place
            assert sels["copper"]["criteria"]["regions"] == [[[0]]]
            win.viewer.pick_world((0.2, 0.2))                         # outside: nothing
            win.undo()
            win.undo()
            assert E_get(win, ("models", 0, "modules", 0, "properties", "k", 1))["selection"] == "inclusion"
            assert "copper" not in win.model["geometries"][0]["selections"]
            # a material on the whole domain: a new selection, from empty
            E_get(win, ("models", 0, "modules", 0, "properties", "k", 0))["selection"] = "all"
            win._piece_focused(("models", 0, "modules", 0, "properties", "k", 0))
            win.viewer.pick_world((0.05, 0.05))
            mat = E_get(win, ("models", 0, "modules", 0, "properties", "k", 0))
            assert mat["selection"] == "epoxy"
            assert win.model["geometries"][0]["selections"]["epoxy"] == {
                "kind": "domain", "criteria": {"type": "regions", "regions": [[[0], [1]]]}}
            # a domain selection replaced by picked regions
            win.select(("geometries", 0, "selections"))
            win._panel_action("add_selection")
            sp = win.current_path()
            sel = win.model["geometries"][0]["selections"][sp[3]]
            sel["kind"] = "domain"
            sel["criteria"] = {"type": "in_box", "min": [0, 0], "max": [0.05, 0.1]}
            win.update_view()
            assert callable(win.viewer._last[4]) and win.viewer._last[6] == "regions"
            win.viewer.pick_world((0.09, 0.09))
            assert win.model["geometries"][0]["selections"][sp[3]]["criteria"] == {
                "type": "regions", "regions": [[[0]]]}
            # boundary conditions keep picking edges
            win.select(("models", 0, "modules", 0, "conditions", 0))
            assert win.viewer._last[6] is True and win.viewer._pieces
        finally:
            win.setWindowModified(False)
            win.close()


def test_drawing_in_the_window():
    """Drawing a disk to subtract it from a box geometry (mouse simulated at
    world coordinates, off-screen plotter)."""
    import os
    import shutil
    try:
        from PySide6.QtWidgets import QApplication, QComboBox, QToolButton
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        path = shutil.copy(EXAMPLES / "plate.gflab", tmp)
        win = MainWindow(path)
        try:
            v = win.viewer
            win.select(("models", 0))
            assert v.draw_bar.isHidden()                               # only for a 2D geometry
            win.select(("geometries", 0))
            assert not v.draw_bar.isHidden()
            op = v.findChild(QComboBox, "draw:operation")
            op.setCurrentIndex(op.findData("difference"))
            v.findChild(QToolButton, "draw:ball").setChecked(True)
            assert v._draw_step is not None
            step = v._draw_step
            v.draw_begin((0.1 + 0.3 * step, 0.05))                     # snapped to the grid
            v.draw_move((0.12, 0.05))
            assert "rubber" in v.plotter.actors
            v.draw_end((0.12 + 0.2 * step, 0.05))
            src = win.model["geometries"][0]["source"]
            assert src["type"] == "csg" and src["shape"]["type"] == "difference"
            disk = src["shape"]["of"][1]
            assert disk["center"] == [0.1, 0.05] and abs(disk["radius"] - 0.02) < 1e-12
            assert win.errors == [] and win.current_path() == ("geometries", 0)
            assert "subtracted" in win.state.text()
            v.draw_begin((0.0, 0.0))
            v.stop_drawing()                                           # Escape
            assert v._tool is None and "rubber" not in v.plotter.actors
            win.undo()
            assert win.model["geometries"][0]["source"]["type"] == "box"
        finally:
            win.setWindowModified(False)
            win.close()


def test_handles_in_the_window():
    import os
    import shutil
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        path = shutil.copy(EXAMPLES / "plate_hole_tension.gflab", tmp)
        win = MainWindow(path)
        try:
            v = win.viewer
            ball = ("geometries", 0, "source", "shape", "of", 1)
            win.select(ball)
            assert dict(v._handles)["radius"] == [0.01, 0.0] and "handles" in v.plotter.actors
            assert not v.handle_press((0.05, 0.03))                     # nothing there: pans
            assert v.handle_press((0.0101, 0.0001))                     # the radius handle
            v.handle_move((0.0149, 0.0))
            assert "rubber" in v.plotter.actors
            v.handle_release((0.0149, 0.0))                             # snapped to the grid
            a = next(p for p in win.model["parameters"] if p["name"] == "a")
            assert abs(a["value"] - 0.015) < 1e-12 and "parameter a" in win.state.text()
            assert win.current_path() == ball and dict(v._handles)["radius"][0] == a["value"]
            win.undo()
            assert next(p for p in win.model["parameters"] if p["name"] == "a")["value"] == 0.01
            win.select(("geometries", 0))
            assert v._handles == []                                     # only on a shape node
        finally:
            win.setWindowModified(False)
            win.close()


def E_get(win, path):
    from getfem_lab import editing as E
    return E.get_at(win.model, path)


if __name__ == "__main__":
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"ok       {name}")
            except Exception as exc:  # noqa: BLE001
                failed += 1
                print(f"FAILED   {name}: {exc!r}")
    sys.exit(1 if failed else 0)


def test_field_display_options():
    """Isolines, bands, color range, arrows, values along a cut line (drawn
    with the mouse, simulated at world coordinates) and probing, after a solve."""
    import os
    import shutil
    import time
    try:
        from PySide6.QtWidgets import QApplication, QCheckBox, QComboBox, QLineEdit, QSpinBox
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab import editing as E
    from getfem_lab.app.window import MainWindow, PATH_ROLE
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        path = shutil.copy(EXAMPLES / "plate_inclusion.gflab", tmp)
        win = MainWindow(path)
        try:
            # a graphic added from the model before computing: in the results, pending
            win.select(("models", 0))
            win._panel_action("add_graphic")
            gp = win.current_path()
            assert gp == ("models", 0, "graphics", 0)
            assert win.tree.currentItem().parent().data(0, PATH_ROLE) == (E.RESULTS, "heat")
            assert "no results yet" in win.viewer.status.text()
            win.undo()
            assert not win.model["models"][0].get("graphics")
            win.compute()
            t0 = time.time()
            while (win.results is None or win.jobs.running) and time.time() - t0 < 120:
                app.processEvents()
                time.sleep(0.01)
            assert win.results is not None, win.log.toPlainText()
            win.select((E.RESULTS, "heat", "T"))
            p = win.props
            assert {"cmap", "isolines", "bands", "arrows", "cut", "range_min"} <= {
                w.objectName() for w in p.findChildren(object)}
            p.findChild(QSpinBox, "isolines").setValue(6)
            arrows = p.findChild(QComboBox, "arrows")
            arrows.setCurrentIndex(arrows.findData("heat_flux"))
            arrows.activated.emit(arrows.currentIndex())
            lo = p.findChild(QLineEdit, "range_min")
            lo.setText("30")
            lo.editingFinished.emit()
            s = win.graphic_settings("heat", "T")
            assert s["isolines"] == 6 and s["arrows"] == "heat_flux" and s["range"] == [30.0, None]
            # saved in the model, as a graphic named after the field; the results stay current
            md = win.model["models"][0]
            assert md["graphics"] == [{"name": "T", "field": "T", "isolines": 6, "arrows": "heat_flux",
                                       "range": [30.0, None]}]
            assert not win.results_stale and win.isWindowModified()
            plotter = win.viewer.plotter
            assert {"isolines", "arrows", "field"} <= set(plotter.actors)
            assert plotter.actors["field"].mapper.scalar_range[0] == 30
            # the axes, graduated: on, then off (back to the default: not stored)
            assert plotter.renderer.cube_axes_actor is None
            p.findChild(QCheckBox, "axes").setChecked(True)
            assert md["graphics"][0]["axes"] is True and plotter.renderer.cube_axes_actor is not None
            p.findChild(QCheckBox, "axes").setChecked(False)
            assert "axes" not in md["graphics"][0] and plotter.renderer.cube_axes_actor is None
            # the font size: the labels of the color bar, the title in proportion; back to the default
            bar = next(iter(plotter.scalar_bars.values()))
            assert bar.GetLabelTextProperty().GetFontSize() == 12
            p.findChild(QSpinBox, "font_size").setValue(24)
            bar = next(iter(plotter.scalar_bars.values()))
            assert md["graphics"][0]["font_size"] == 24 and bar.GetLabelTextProperty().GetFontSize() == 24
            assert bar.GetTitleTextProperty().GetFontSize() == 28
            p.findChild(QSpinBox, "font_size").setValue(12)
            assert "font_size" not in md["graphics"][0]
            # probe
            v = win.viewer.probe_world((0.05, 0.05, 0.0))
            assert abs(v - 50) < 0.5 and "T = " in win.viewer.probe_label.text()
            assert win.viewer.probe_world((0.5, 0.5, 0.0)) is None
            # cut line drawn with the tool: saved in the graphic too
            assert win.viewer.result_bar.isVisibleTo(win.viewer)
            win.viewer.cut_button.setChecked(True)
            win.viewer.draw_begin((0.0, 0.05))
            win.viewer.draw_move((0.05, 0.05))
            win.viewer.draw_end((0.1, 0.05))
            assert md["graphics"][0]["cut"] == [[0.0, 0.05], [0.1, 0.05]]
            assert not win.viewer.cut_button.isChecked()
            assert "cut" in plotter.actors and win.viewer.cut_panel.isVisibleTo(win.viewer)
            d, values, a, b, label = win.viewer._cut
            assert abs(values[0] - 20) < 1e-6 and abs(values[-1] - 80) < 1e-6
            assert abs(np.nanmax(values[(d > 0.03) & (d < 0.07)]) - np.nanmin(values[(d > 0.03) & (d < 0.07)])) < 1.0
            csv = Path(tmp) / "cut.csv"
            win.viewer.save_cut(csv)
            lines = csv.read_text().splitlines()
            assert lines[0] == "distance,x,y,T" and len(lines) == len(d) + 1
            # another field: its own settings; a cut line typed in the form
            win.select((E.RESULTS, "heat", "heat_flux"))
            assert "cut" not in plotter.actors and "magnitude" in [
                p.findChild(QComboBox, "component").itemText(i) for i in range(4)]
            line = p.findChild(QLineEdit, "cut")
            assert line.text() == ""
            line.setText("0.05, 0; 0.05, 0.1")
            line.editingFinished.emit()
            assert md["graphics"][1] == {"name": "heat_flux", "field": "heat_flux",
                                         "cut": [[0.05, 0.0], [0.05, 0.1]]}
            # the field node again: the same view; the cut line removed with the panel button
            win.select((E.RESULTS, "heat", "T"))
            assert "cut" in plotter.actors
            win.viewer.cutCleared.emit()
            assert "cut" not in md["graphics"][0] and "cut" not in plotter.actors
            assert not win.viewer.cut_panel.isVisibleTo(win.viewer)
            # a section from the view: saved in the graphic (no section bar for a 2D field)
            assert not win.viewer.section_bar.isVisibleTo(win.viewer)
            sec = {"mode": "slice", "origin": [0.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}
            win.viewer.sectionChanged.emit(sec)
            assert md["graphics"][0]["section"] == sec
            win.viewer.sectionChanged.emit(None)
            assert "section" not in md["graphics"][0]
            win.undo()
            win.undo()
            win.undo()
            md = win.model["models"][0]
            assert win.model["models"][0]["graphics"][0]["cut"] == [[0.0, 0.05], [0.1, 0.05]]
            # a second graphic of T, renamed, with bands
            win.select((E.RESULTS, "heat", "T"))
            win._panel_action("cmd:add_graphic")
            gp = win.current_path()
            assert gp == ("models", 0, "graphics", 2)
            name = p.findChild(QLineEdit, "graphic_name")
            name.setText("T bands")
            name.editingFinished.emit()
            p.findChild(QCheckBox, "bands").setChecked(True)
            g = win.model["models"][0]["graphics"][2]
            assert g == {"name": "T bands", "field": "T", "bands": True}
            assert win.viewer._last[0] == "field" and win.viewer._last[7]["bands"] is True
            # saved, reopened: the settings are back, the results still current
            win.save()
            win2 = MainWindow(path)
            try:
                assert [x["name"] for x in win2.model["models"][0]["graphics"]] == ["T", "heat_flux", "T bands"]
                assert win2.results is not None and not win2.results_stale
                assert win2.graphic_settings("heat", "T")["isolines"] == 6
            finally:
                win2.close()
            # the view leaves the results
            win.select(("models", 0, "variables"))
            assert not win.viewer.result_bar.isVisibleTo(win.viewer)
            assert not win.viewer.cut_panel.isVisibleTo(win.viewer)
        finally:
            win.setWindowModified(False)
            win.close()


def test_graphic_of_an_expression():
    """A graphic of a GWFL expression: computed from the saved states after
    the solve (each saved time), not solving again; an error reported."""
    import os
    import shutil
    import time
    try:
        from PySide6.QtWidgets import QApplication, QComboBox, QLineEdit
    except ImportError:
        return
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab import editing as E
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])

    def wait(done, limit=120):
        t0 = time.time()
        while not done() and time.time() - t0 < limit:
            app.processEvents()
            time.sleep(0.01)

    with tempfile.TemporaryDirectory() as tmp:
        path = shutil.copy(EXAMPLES / "plate_heating.gflab", tmp)
        win = MainWindow(path)
        try:
            win.compute()
            wait(lambda: win.results is not None and not win.jobs.running)
            assert win.results is not None, win.log.toPlainText()
            win.select((E.RESULTS, "heat"))
            win._panel_action("cmd:add_graphic")
            gp = win.current_path()
            assert gp == ("models", 0, "graphics", 0)
            expr = win.props.findChild(QLineEdit, "graphic_expr")
            expr.setText("Grad_T")
            expr.editingFinished.emit()
            assert win.model["models"][0]["graphics"][0] == {"name": "T2", "field": "T", "expr": "Grad_T"}
            wait(lambda: not win.post.running)
            assert win.result_fields["heat"]["Grad_T"] == 3 and not win.results_stale
            assert win.current_path() == gp and "heat: Grad_T" in win.viewer.status.text()
            field = win.props.findChild(QComboBox, "graphic_field")      # (not the fields of expressions)
            assert field.currentData() == "T" and field.findData("Grad_T") < 0
            win._time_changed(2)
            assert "t = 10" in win.viewer.status.text()
            expr = win.props.findChild(QLineEdit, "graphic_expr")
            expr.setText("Grad_X")
            expr.editingFinished.emit()
            wait(lambda: not win.post.running)
            assert "Grad_X: Unknown variable" in win.viewer.status.text() and "Grad_X" not in win.result_fields["heat"]
            win.undo()
            wait(lambda: not win.post.running)
            assert win.result_fields["heat"]["Grad_T"] == 3
            # an integrated quantity added, a plot removed: computed again, not solving again
            win.select(("models", 0, "outputs"))
            win._panel_action("add_quantity")
            md = win.model["models"][0]
            md["outputs"][-1]["expr"] = "2"
            win._changed()
            plot = md["plots"][0]["name"]
            win.select(("models", 0, "plots", 0))
            win._panel_action("remove")
            assert win.current_path() == (E.RESULTS, "heat")
            assert not win.results_stale
            wait(lambda: not win.post.running)
            mr = win.results["models"]["heat"]
            area = 0.05 * 0.05
            assert abs(mr["quantities"]["quantity"] - 2 * area) < 1e-12 and plot not in mr["plots"]
            assert len(mr["series"]["quantity"]) == len(mr["series"]["t"])
            used = json.loads((win.workdir / "model_used.json").read_text())["models"][0]
            assert used["outputs"][-1]["expr"] == "2" and json.loads(
                (win.workdir / "results.json").read_text())["models"]["heat"]["quantities"]["quantity"] > 0
        finally:
            win.setWindowModified(False)
            win.close()


def test_3d_geometry_preview():
    """3D box and CSG geometries are previewed without meshing (implicit
    surface), with their boundary selections and the selected shape."""
    import os
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    from getfem_lab import geometry3d as G3
    from getfem_lab.app import scene
    shape = {"type": "difference", "of": [
        {"type": "rectangle", "min": [0, 0, 0], "max": [2, 1, 0.5]},
        {"type": "cylinder", "origin": [1, 0.5, -0.1], "axis": [0, 0, 1], "length": 0.7, "radius": 0.25}]}
    P = np.array([[0.1, 0.1, 0.1], [1, 0.5, 0.25], [3, 0, 0], [1.0, 0.5, 0.6]])
    d = G3.sdf(shape, P)
    assert d[0] < 0 and d[1] > 0 and d[2] > 0 and d[3] > 0
    assert abs(G3.sdf(shape["of"][1], np.array([[1.25, 0.5, 0.3]]))[0]) < 1e-12
    surf = scene.geometry_surface_3d(shape)
    C, N = np.asarray(surf.cell_centers().points), np.asarray(surf.cell_data["outward"])
    top = C[:, 2] > 0.49
    assert np.mean(N[top, 2]) > 0.9                                  # outward normals
    table = {"top": {"kind": "boundary", "criteria": {"type": "plane", "point": [0, 0, 0.5], "normal": [0, 0, 1]}},
             "hole": {"kind": "boundary", "criteria": {"type": "in_ball", "center": [1, 0.5, 0.25],
                                                       "radius": 1.001 * np.hypot(0.25, 0.25)}}}
    m_top = G3.faces_matching(shape, C, N, "top", table)
    area = np.asarray(surf.compute_cell_sizes().cell_data["Area"])
    assert abs(area[m_top].sum() / (2 * 1 - np.pi * 0.25 ** 2) - 1) < 2e-3    # exact faces
    m_hole = G3.faces_matching(shape, C, N, "hole", table)
    assert abs(area[m_hole & ~m_top].sum() / (2 * np.pi * 0.25 * 0.5) - 1) < 5e-3   # the hole wall
    box = 2 * (2 * 1 + 2 * 0.5 + 1 * 0.5)
    assert abs(area.sum() - (box - 2 * np.pi * 0.25 ** 2 + 2 * np.pi * 0.25 * 0.5)) < 5e-3 * area.sum()
    # in the window
    os.environ.update(QT_QPA_PLATFORM="offscreen", GETFEM_LAB_NO_3D="", GETFEM_LAB_OFFSCREEN_3D="1")
    from getfem_lab.app.window import MainWindow
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as tmp:
        model = M.default_model()
        model["geometries"][0]["source"] = {"type": "csg", "dim": 3, "shape": shape}
        model["meshes"][0] = {"name": "mesh", "geometry": "geometry", "mesher": "getfem", "h": 0.1}
        model["models"][0]["modules"][0]["conditions"] = [
            {"type": "temperature", "selection": "boundary", "value": 0.0}]
        path = Path(tmp) / "m.gflab"
        M.save(model, path)
        win = MainWindow(path)
        try:
            win.select(("geometries", 0))
            last = win.viewer._last
            assert last[0] == "geometry3d" and last[2] is None and "surface" in win.viewer.plotter.actors
            win.select(("geometries", 0, "source", "shape", "of", 1))
            assert win.viewer._last[3]["type"] == "cylinder" and "part" in win.viewer.plotter.actors
            win.select(("models", 0, "modules", 0, "conditions", 0))
            last = win.viewer._last
            assert last[0] == "geometry3d" and np.all(last[2])               # the whole boundary
            assert "selected" in win.viewer.plotter.actors
            win.select(("models", 0, "modules", 0))
            win._piece_focused(("models", 0, "modules", 0, "properties", "k", 0))
            assert win.viewer._last[2] is True                                # the whole domain
        finally:
            win.setWindowModified(False)
            win.close()


def _ball(n=200, seed=1):
    """Tetrahedra of a ball (points on the sphere and inside)."""
    rng = np.random.default_rng(seed)
    P = rng.normal(size=(n, 3))
    P /= np.linalg.norm(P, axis=1)[:, None]
    return pv.PolyData(np.vstack([P, 0.5 * P[: n // 3]])).delaunay_3d()


def _flipped(ds):
    """The tetrahedra of ds, half of them in the other orientation."""
    T = np.array(ds.cells_dict[10])
    T[::2] = T[::2][:, [0, 2, 1, 3]]
    return pv.UnstructuredGrid(np.hstack([np.full((len(T), 1), 4), T]).ravel(),
                               np.full(len(T), 10, np.uint8), np.asarray(ds.points))


def _quadratic_ball(n=150, seed=2):
    """The ball of _ball with quadratic tetrahedra (middle nodes of the
    boundary on the sphere)."""
    ball = _ball(n, seed)
    X, T = np.asarray(ball.points), np.asarray(ball.cells_dict[10])
    edges = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]
    pts, key, conn = list(X), {}, []
    for t in T:
        c = list(t)
        for a, b in edges:
            k = tuple(sorted((t[a], t[b])))
            if k not in key:
                m = 0.5 * (X[k[0]] + X[k[1]])
                if min(np.linalg.norm(X[k[0]]), np.linalg.norm(X[k[1]])) > 1 - 1e-9:
                    m /= np.linalg.norm(m)
                key[k] = len(pts)
                pts.append(m)
            c.append(key[k])
        conn.append(c)
    conn = np.array(conn)
    return pv.UnstructuredGrid(np.hstack([np.full((len(conn), 1), 10), conn]).ravel(),
                               np.full(len(conn), 24, np.uint8), np.array(pts))


def test_edges_of_the_faces_turned_to_the_camera():
    """The edges of a solid mesh: each segment once per boundary triangle
    along it, with its corners seen from outside (the shader drops those of
    the triangles turned away: no edges of the back showing through near
    the silhouettes); drawn by the shader (edge pixels on the image); the
    same far from the origin (the coordinates of VTK in float32)."""
    from getfem_lab.app import scene
    ball, curved = _flipped(_ball()), _quadratic_ball()
    two = ball.merge(curved.translate((3.0, 0.0, 0.0)))               # two parts, linear and curved
    for ds, centers in ((ball, [(0, 0, 0)]), (ball.translate((1000.0, 2000.0, 500.0)), [(1000, 2000, 500)]),
                        (curved, [(0, 0, 0)]), (two, [(0, 0, 0), (3, 0, 0)])):
        w = scene.facing_wire(ds)
        assert w.n_lines == 2 * scene._segments(scene._padded_lines(scene._wire(ds))).shape[0]  # 2 faces/edge
        T0, T1, T2 = (np.asarray(w.point_data[k], float) for k in ("tri0", "tri1", "tri2"))
        assert not np.any(np.all(T0 == T1, axis=1))                   # all found on the surface
        n = np.cross(T1 - T0, T2 - T0)
        C = np.asarray(centers, float)
        c = C[np.argmin(np.linalg.norm(T0[:, None] - C[None], axis=2), axis=1)]
        assert np.all(np.einsum("ij,ij->i", n, T0 - c) > 0)           # all outward (convex balls)
    assert scene.facing_wire(pv.Plane().cast_to_unstructured_grid()) is None  # no solid elements
    assert scene._unique_rows(np.array([[2, 1], [0, 3], [2, 1]])).tolist() == [[0, 3], [2, 1]]
    assert scene._rows_once(np.array([[2, 1], [0, 3], [2, 1]])).tolist() == [False, True, False]
    def darkness(offset=None):
        """The ink of the image of the ball seen from near (the edges)."""
        behind = scene.behind_lines
        if offset is not None:              # the faces pushed far back: the edges behind would show
            def far(actor):
                actor.GetMapper().SetRelativeCoincidentTopologyPolygonOffsetParameters(*offset)
                return actor
            scene.behind_lines = far
        p = plotter()
        try:
            scene.show_mesh(p, ball)
            assert p.actors["edges"].GetMapper().GetInput().GetPointData().GetArray("tri0") is not None
            p.camera.focal_point, p.camera.position, p.camera.up = (0, 0, 0.6), (2.5, 0.3, -0.6), (0, 0, 1)
            p.camera.view_angle = 30
            L = p.screenshot(return_img=True)[..., :3].astype(float).mean(axis=2)
            return float(np.clip(np.median(L[L < 250]) - L, 0, None).sum())
        finally:
            scene.behind_lines = behind
            p.close()
    front = darkness()
    assert front > 1e5                                                # the edges drawn
    assert darkness((4, 400)) < 1.02 * front                          # and none of the back


def test_quadratic_tetrahedra_turned_over():
    """Quadratic tetrahedra of both orientations (as in GetFEM's structured
    meshes, or a mesh of order 3 exported as quadratic cells): read turned
    positively, the boundary of the ball then made of its outer faces only
    (VTK's surface filter took the faces of the turned over ones for
    boundary faces)."""
    import tempfile
    from getfem_lab.app import scene
    ball = _quadratic_ball()
    T = np.array(ball.cells_dict[24])
    T[::2] = T[::2][:, scene._TETRA10_FLIP]                  # half of them turned over
    flipped = pv.UnstructuredGrid(np.hstack([np.full((len(T), 1), 10), T]).ravel(),
                                  np.full(len(T), 24, np.uint8), np.asarray(ball.points))
    outer = ball.extract_surface(nonlinear_subdivision=0).n_cells
    assert flipped.extract_surface(nonlinear_subdivision=0).n_cells > outer      # the defect of VTK
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "m.vtu"
        flipped.save(f)
        ds = scene.read(f)
    X, C = np.asarray(ds.points), np.asarray(ds.cells_dict[24])
    det = np.einsum("ij,ij->i", np.cross(X[C[:, 1]] - X[C[:, 0]], X[C[:, 2]] - X[C[:, 0]]), X[C[:, 3]] - X[C[:, 0]])
    assert np.all(det > 0) and ds.extract_surface(nonlinear_subdivision=0).n_cells == outer
