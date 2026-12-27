"""The mesh window (``ansmsh [PATH]``, also d3d4msh, dfm12msh and dfm23msh).  Needs pyvista, pyvistaqt, qtpy and a Qt binding."""
from __future__ import annotations

import ctypes
import os
import sys
import traceback
from pathlib import Path

import numpy as np

from . import projects
from .scenes import MeshError, open_scene

FILTER = ("Projects and meshes (*.wbpj *.msh *.cas *.gz *.h5 *.dat *.inp *.cdb);;All files (*)")
SELECTED = "#ff00b8"


class AnsysSource:
    """Where the window gets its files and scenes; modelvue._gridvue.Viewer offers the same for the Delft3D grids."""
    filter = FILTER
    errors = MeshError
    open_scene = staticmethod(open_scene)

    @staticmethod
    def is_project(path):
        return Path(path).suffix.lower() == ".wbpj"

    @staticmethod
    def listing(path):
        return projects.scan(path) if Path(path).is_dir() else projects.project(path)


# ======================================================================
# window
# ======================================================================
def _use_windows_icu():
    """Qt 6 needs the icuuc.dll of Windows, but conda has another one of that name that is
    found first ("The specified procedure could not be found").  Load the right one before Qt."""
    if sys.platform == "win32":
        try:
            ctypes.WinDLL(os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32", "icuuc.dll"))
        except OSError:
            pass                        # older Windows has none; Qt then brings its own


def build_window(source=AnsysSource):
    _use_windows_icu()
    import pyvista as pv
    from pyvistaqt import QtInteractor
    from qtpy import QtCore, QtGui, QtWidgets
    Qt = QtCore.Qt

    class Worker(QtCore.QThread):
        """Runs one function in the background."""
        done = QtCore.Signal(object)
        failed = QtCore.Signal(str)

        def __init__(self, fn, parent):
            super().__init__(parent)
            self.fn = fn

        def run(self):
            try:
                self.done.emit(self.fn())
            except (*source.errors, OSError, EOFError) as e:
                self.failed.emit(str(e))
            except MemoryError:
                self.failed.emit("There is not enough memory for this mesh.")
            except Exception:
                self.failed.emit("The file could not be read.\n\n" + traceback.format_exc())

    class Window(QtWidgets.QMainWindow):
        def __init__(self):
            super().__init__()
            self.root = None
            self.scene = None
            self.path = None            # the mesh on screen
            self.loader = None
            self.workers = []           # still running, including replaced ones
            self.actors = {}            # actor address -> layer
            self.deep_mesh = None       # bathymetry: (rectangle, plain texture, one with relief)
            self.selected = None        # key of the highlighted part
            self.picked = None          # element row last clicked
            self.press = None
            self.setWindowTitle("Mesh viewer")
            self.resize(1400, 900)
            self.setAcceptDrops(True)
            self.plot = QtInteractor(self)
            self.plot.set_background("white", top="#dfe6ee")
            self.setCentralWidget(self.plot)
            self.plot.installEventFilter(self)      # VTK does not pass on button releases
            self.timer = QtCore.QTimer(self, singleShot=True, interval=30)
            self.timer.timeout.connect(self.redraw)
            self._build_panel()
            self._build_menu()
            self.plot.renderer.AddObserver("StartEvent", self._cells_or_smooth)
            self.options.setEnabled(False)

        # ---- widgets ---------------------------------------------------
        def _build_menu(self):
            f = self.menuBar().addMenu("&File")
            self._action(f, "&Open project or mesh...", "Ctrl+O", self.ask_open)
            self._action(f, "Choose &folder...", "Ctrl+Shift+O", self.ask_folder)
            if hasattr(source, "underlay") and source.zoom:
                self._action(f, "Open &bathymetry...", "Ctrl+B", self.ask_bathymetry)
            self._action(f, "&Refresh list", "F5", self.refresh)
            self._action(f, "Save &picture...", "Ctrl+S", self.save_picture)
            f.addSeparator()
            self._action(f, "&Quit", "Ctrl+Q", self.close)
            v = self.menuBar().addMenu("&View")
            self._action(v, "&Fit", "F", lambda: (self.plot.reset_camera(), self.plot.render()))
            self._action(v, "&Isometric", "0", lambda: self.view("iso"))
            for n, d in enumerate(("xy", "yx", "xz", "zx", "yz", "zy"), 1):
                name = {"xy": "+Z", "yx": "-Z", "xz": "-Y", "zx": "+Y", "yz": "+X", "zy": "-X"}[d]
                self._action(v, f"From {name}", str(n), lambda _=0, d=d: self.view(d))
            v.addSeparator()
            self.parallel = self._action(v, "&Parallel projection", "P", self._projection)
            self.parallel.setCheckable(True)

        def _action(self, menu, text, key, fn):
            a = QtGui.QAction(text, self)
            a.setShortcut(key)
            a.triggered.connect(fn)
            menu.addAction(a)
            return a

        def _tree(self, *headers):
            t = QtWidgets.QTreeWidget()
            t.setHeaderLabels(headers)
            t.setIndentation(14)
            h = t.header()
            h.setStretchLastSection(False)
            h.setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
            for k in range(1, len(headers)):
                h.setSectionResizeMode(k, QtWidgets.QHeaderView.ResizeToContents)
            return t

        def _build_panel(self):
            panel = QtWidgets.QWidget()
            col = QtWidgets.QVBoxLayout(panel)
            col.setContentsMargins(8, 8, 8, 8)
            split = QtWidgets.QSplitter(Qt.Vertical)
            split.setChildrenCollapsible(False)
            col.addWidget(split)
            top = QtWidgets.QWidget()
            split.addWidget(top)
            col = QtWidgets.QVBoxLayout(top)
            col.setContentsMargins(0, 0, 0, 0)
            self.search = QtWidgets.QLineEdit()
            self.search.setPlaceholderText("Find a project or file")
            self.search.setClearButtonEnabled(True)
            self.search.textChanged.connect(self._search)
            col.addWidget(self.search)
            self.projects = self._tree("Projects and meshes")
            self.projects.setMinimumHeight(110)
            self.projects.currentItemChanged.connect(self._project_chosen)
            col.addWidget(self.projects)
            bottom = QtWidgets.QWidget()
            split.addWidget(bottom)
            split.setStretchFactor(1, 1)
            split.setSizes([230, 640])
            col = QtWidgets.QVBoxLayout(bottom)
            col.setContentsMargins(0, 0, 0, 0)

            self.info = QtWidgets.QLabel("No mesh loaded")
            self.info.setWordWrap(True)
            self.info.setTextInteractionFlags(Qt.TextSelectableByMouse)
            col.addWidget(self.info)

            self.options = QtWidgets.QWidget()
            col.addWidget(self.options, 1)
            col = QtWidgets.QVBoxLayout(self.options)
            col.setContentsMargins(0, 0, 0, 0)
            self.tree = self._tree("Part", "Type", "Count")
            self.tree.itemChanged.connect(self._ticked)
            self.tree.currentItemChanged.connect(self._tree_selected)
            col.addWidget(self.tree, 1)

            box = QtWidgets.QGroupBox("Display")
            g = QtWidgets.QFormLayout(box)
            self.style = QtWidgets.QComboBox()
            self.style.addItems(["Surface with edges", "Surface", "Wireframe"])
            self.style.currentIndexChanged.connect(self.later)
            g.addRow("Style", self.style)
            self.curve = QtWidgets.QCheckBox("Curved edges (midside nodes)")
            self.curve.toggled.connect(self.later)
            g.addRow("", self.curve)
            self.color = QtWidgets.QComboBox()
            self.color.addItem("Part")
            self.color.currentIndexChanged.connect(self.later)
            g.addRow("Colour by", self.color)
            self.opacity = QtWidgets.QSlider(Qt.Horizontal)
            self.opacity.setRange(5, 100)
            self.opacity.setValue(100)
            self.opacity.valueChanged.connect(self.later)
            g.addRow("Opacity", self.opacity)
            self.deep = QtWidgets.QCheckBox()           # bathymetry below the cells
            self.deep.setChecked(True)
            self.deep.toggled.connect(self.later)
            self.relief = QtWidgets.QCheckBox("Relief shading")
            self.relief.setChecked(True)
            self.relief.toggled.connect(self.later)
            self.deep_key = QtWidgets.QLabel()
            self.deep_key.setTextFormat(Qt.RichText)
            for w in (self.deep, self.relief, self.deep_key):
                w.hide()
                g.addRow(w)
            col.addWidget(box)

            self.cut_box = QtWidgets.QGroupBox("Cut (keeps whole elements)")
            self.cut_box.setCheckable(True)
            self.cut_box.setChecked(False)
            self.cut_box.toggled.connect(self._cut_changed)
            g = QtWidgets.QFormLayout(self.cut_box)
            row = QtWidgets.QHBoxLayout()
            self.axis = QtWidgets.QComboBox()
            self.axis.addItems(["X", "Y", "Z"])
            self.axis.currentIndexChanged.connect(self._axis_changed)
            self.flip = QtWidgets.QCheckBox("Keep other side")
            self.flip.toggled.connect(self._cut_changed)
            row.addWidget(self.axis)
            row.addWidget(self.flip)
            g.addRow("Normal", row)
            self.cut_slider = QtWidgets.QSlider(Qt.Horizontal)
            self.cut_slider.setRange(0, 1000)
            self.cut_slider.setValue(500)
            self.cut_slider.valueChanged.connect(self._slider_moved)
            self.cut_value = QtWidgets.QLineEdit()
            self.cut_value.editingFinished.connect(self._cut_typed)
            g.addRow("Position", self.cut_slider)
            g.addRow("", self.cut_value)
            col.addWidget(self.cut_box)

            self.q_box = QtWidgets.QGroupBox("Show only elements with")
            self.q_box.setCheckable(True)
            self.q_box.setChecked(False)
            self.q_box.toggled.connect(self._range_toggled)
            g = QtWidgets.QFormLayout(self.q_box)
            self.q_metric = QtWidgets.QComboBox()
            self.q_metric.currentIndexChanged.connect(self._metric_changed)
            g.addRow(self.q_metric)
            row = QtWidgets.QHBoxLayout()
            self.q_lo, self.q_hi = QtWidgets.QLineEdit(), QtWidgets.QLineEdit()
            for w in (self.q_lo, self.q_hi):
                w.editingFinished.connect(self._range_changed)
            row.addWidget(self.q_lo)
            row.addWidget(QtWidgets.QLabel("to"))
            row.addWidget(self.q_hi)
            g.addRow(row)
            self.q_text = QtWidgets.QLabel()
            self.q_text.setWordWrap(True)
            g.addRow(self.q_text)
            col.addWidget(self.q_box)

            dock = QtWidgets.QDockWidget("Mesh", self)
            dock.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable)
            dock.setWidget(panel)
            panel.setMinimumWidth(390)
            self.addDockWidget(Qt.LeftDockWidgetArea, dock)

        # ---- list of projects and files --------------------------------
        def _work(self, fn, done, failed):
            w = Worker(fn, self)
            w.done.connect(done)
            w.failed.connect(failed)
            self.workers = [t for t in self.workers if t.isRunning()] + [w]
            w.start()
            return w

        def set_root(self, root, open_first=False):
            """List a folder or one project."""
            self.root = Path(root)
            self.statusBar().showMessage(f"Looking for projects in {root} ...")
            self._work(lambda r=self.root: (r, source.listing(r), open_first), self._listed, self._failed)

        def refresh(self):
            if self.root:
                self.set_root(self.root)

        def _walk(self, item=None):
            item = item or self.projects.invisibleRootItem()
            for k in range(item.childCount()):
                yield item.child(k)
                yield from self._walk(item.child(k))

        def _listed(self, found):
            root, top, open_first = found
            if root != self.root:
                return                                  # another folder was chosen meanwhile
            was_open = {i.toolTip(0) for i in self._walk() if i.isExpanded()}
            meshes = list(top.meshes())
            self.projects.blockSignals(True)
            self.projects.clear()

            def add(parent, item):
                it = QtWidgets.QTreeWidgetItem(parent, [item.name])
                it.setToolTip(0, item.tip)
                if item.path:
                    it.setData(0, Qt.UserRole, str(item.path))
                if item.kind == "note":
                    it.setFlags(Qt.NoItemFlags)
                for c in item.children:
                    add(it, c)
                it.setExpanded(item.tip in was_open or
                               (item.kind != "mesh" and len(meshes) <= 25))

            for c in (top.children if top.kind == "folder" else [top]):
                add(self.projects, c)
            self._mark_open()
            self.projects.blockSignals(False)
            self._search(self.search.text())
            n = len(meshes)
            if not n:
                self.statusBar().showMessage(f"No meshes found in {root}")
            elif open_first or (n == 1 and not self.path):
                self.load(meshes[0].path)
            elif not self.path:
                self.statusBar().showMessage(f"{n} meshes found. Choose one from the list")

        def _mark_open(self):
            """Select the row of the mesh on screen, without loading it again."""
            hit = next((i for i in self._walk() if self.path
                        and i.data(0, Qt.UserRole) == str(self.path)), None)
            blocked = self.projects.blockSignals(True)
            self.projects.setCurrentItem(hit)           # also opens the folders above it
            self.projects.blockSignals(blocked)

        def _search(self, text):
            text = text.strip().lower()

            def show(item, above):
                own = above or text in item.text(0).lower()
                below = False
                for k in range(item.childCount()):
                    below |= show(item.child(k), own)
                item.setHidden(not (own or below))
                if text and below and not above:
                    item.setExpanded(True)
                return own or below

            for k in range(self.projects.topLevelItemCount()):
                show(self.projects.topLevelItem(k), False)

        def _project_chosen(self, item, _=None):
            path = item.data(0, Qt.UserRole) if item else None
            if path:
                self.load(path)

        def ask_folder(self):
            d = QtWidgets.QFileDialog.getExistingDirectory(self, "Folder with projects or meshes",
                                                           str(self.root or Path.cwd()))
            if d:
                self.set_root(d)

        def ask_open(self):
            start = self.path or self.root or Path.cwd()
            path, _ = QtWidgets.QFileDialog.getOpenFileName(
                self, "Open", str(start if start.is_dir() else start.parent), source.filter)
            if path:
                self.open(path)

        def open(self, path):
            """A folder, a project or a mesh file."""
            path = Path(path)
            if path.is_dir():
                self.set_root(path)
            elif source.is_project(path):
                self.set_root(path, open_first=True)
            else:
                self.load(path)

        def load(self, path):
            path = Path(path)
            if self.loader and self.loader.isRunning():
                self.loader.done.disconnect()           # a newer choice replaces this one
                self.loader.failed.disconnect()
            else:
                QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)
            self.timer.stop()
            self.path = path
            self._mark_open()
            self.statusBar().showMessage(f"Reading {path} ...")
            self.options.setEnabled(False)
            self.loader = self._work(lambda: self._read(path), self._loaded, self._load_failed)

        def _read(self, path):
            scene = source.open_scene(path)
            raster = getattr(source, "bathymetry", None)
            scene.deep = source.underlay(scene, raster) if raster else (None, "")
            return scene

        def ask_bathymetry(self):
            start = self.path or self.root or Path.cwd()
            path, _ = QtWidgets.QFileDialog.getOpenFileName(
                self, "Open bathymetry", str(start if start.is_dir() else start.parent),
                "Bathymetry (*.tif *.tiff *.asc *.nc *.xyz *.txt *.csv);;All files (*)")
            if path:
                self.open_bathymetry(path)

        def open_bathymetry(self, path):
            scene = self.scene
            self.statusBar().showMessage(f"Reading {path} ...")

            def read():
                raster = source.read_bathymetry(path)
                return raster, scene, source.underlay(scene, raster) if scene else (None, "")
            self._work(read, self._bathymetry_read, self._failed)

        def _bathymetry_read(self, found):
            source.bathymetry, scene, deep = found
            if self.loader and self.loader.isRunning() or scene is not self.scene:
                if self.path:
                    self.load(self.path)                # another grid was opened meanwhile: read it with this bathymetry
                return
            self.statusBar().showMessage(f"{source.bathymetry.name} will be shown below the next grid")
            if scene:
                scene.deep = deep
                self._show_bathymetry()
                self.redraw()

        def _cells_or_smooth(self, *_):
            """Before each drawing: close by, the cells of the bathymetry show; far off they are averaged."""
            if self.deep_mesh:
                c = self.plot.camera
                half = c.parallel_scale if c.parallel_projection else c.distance * np.tan(np.radians(c.view_angle / 2))
                smooth = self.scene.deep[0]["cell"] * self.plot.height() * self.plot.devicePixelRatioF() < 1.5 * 2 * half
                for texture in self.deep_mesh[1:]:
                    if texture.interpolate != smooth:
                        texture.interpolate = smooth

        def _show_bathymetry(self):
            """Texture, colour key and message for the bathymetry of a new scene or a new file."""
            q, why = getattr(self.scene, "deep", (None, ""))
            self.deep_mesh = None
            for w in (self.deep, self.relief, self.deep_key):
                w.setVisible(bool(q))
            if q:
                pal = source.palette()
                x0, y0, x1, y1 = q["box"]
                z = -1e-4 * self.scene.size             # behind the cells
                quad = pv.PolyData(np.array([[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]]), np.array([4, 0, 1, 2, 3]))
                quad.active_texture_coordinates = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], np.float32)
                self.deep_mesh = quad, *(pv.Texture(source.bathymetry_picture(q, lit)) for lit in (False, True))
                for texture in self.deep_mesh[1:]:
                    texture.interpolate = texture.mipmap = True
                if self.opacity.value() == 100:
                    self.opacity.setValue(70)           # let it shine through
                self.deep.setText(f"Bathymetry: {q['name']}")
                strip = QtGui.QImage(np.rint(pal).astype(np.uint8)[None].repeat(10, 0).tobytes(), 255, 10, 765, QtGui.QImage.Format_RGB888)
                data = QtCore.QByteArray()
                buffer = QtCore.QBuffer(data)
                buffer.open(QtCore.QIODevice.WriteOnly)
                strip.save(buffer, "PNG")
                img = f'<img width="{{}}" height="10" src="data:image/png;base64,{bytes(data.toBase64()).decode()}">'.format(180)
                self.deep_key.setText(f"{q['low']:.3g} {img} {q['high']:.3g} m")
            elif why:
                self.statusBar().showMessage(f"{source.bathymetry.name} is not shown: {why}")

        def _failed(self, text):
            self.statusBar().showMessage("Something went wrong")
            QtWidgets.QMessageBox.warning(self, "Something went wrong", text)

        def _load_failed(self, text):
            QtWidgets.QApplication.restoreOverrideCursor()
            name = self.path.name
            self.scene = self.selected = self.picked = self.path = None
            self.tree.clear()
            self.actors.clear()
            self.plot.clear_actors()
            self._remove_bars()
            self.plot.render()
            self.setWindowTitle("Mesh viewer")
            self.info.setText("No mesh loaded")
            self.statusBar().showMessage(f"Could not open {name}")
            QtWidgets.QMessageBox.warning(self, "Could not open the mesh", f"{name}\n\n{text}")

        def _loaded(self, scene):
            QtWidgets.QApplication.restoreOverrideCursor()
            self.scene = scene
            self.selected = self.picked = None
            self.setWindowTitle(f"{scene.title} - Mesh viewer")
            lo, hi = scene.bounds
            size = " x ".join(f"{v:.4g}" for v in (hi - lo)[:2 if scene.flat else 3])
            shapes = ", ".join(f"{v:,} {k}" for k, v in scene.mesh.shape_counts().items())
            self.info.setText(f"<b>{scene.title}</b> ({scene.program}, {2 if scene.flat else 3}D)"
                              f"<br>{scene.counts}<br>{shapes}<br>Size {size} {scene.unit}")
            widgets = (self.cut_box, self.q_box, self.color, self.axis, self.q_metric, self.curve)
            for w in widgets:
                w.blockSignals(True)
            self.cut_box.setChecked(False)
            self.q_box.setChecked(False)
            self.color.clear()
            self.color.addItems(["Part", *scene.metrics])
            self.q_metric.clear()
            self.q_metric.addItems(scene.metrics)
            self.axis.setCurrentIndex(0)
            self.axis.model().item(2).setEnabled(not scene.flat)
            self.curve.setEnabled(scene.has_midside)
            if not scene.has_midside:
                self.curve.setChecked(False)
            for w in widgets:
                w.blockSignals(False)
            self.cut_box.setTitle(f"Cut (keeps whole {scene.word}s)")
            self.q_box.setTitle(f"Show only {scene.word}s with")
            for w in (self.q_lo, self.q_hi, self.q_text):
                w.clear()
            self._fill_tree()
            self._axis_changed()
            self.options.setEnabled(True)
            if scene.flat:
                self.plot.enable_2d_style()
            else:
                self.plot.enable_trackball_style()
            self.parallel.setChecked(scene.flat)
            self._projection()
            self._show_bathymetry()
            self.redraw()
            self.view("xy" if scene.flat else "iso")
            why = getattr(scene, "deep", (None, ""))[1]
            self.statusBar().showMessage((f"{source.bathymetry.name} is not shown: {why}" if why else "") or scene.warning() or
                                         f"Click a {scene.word} to identify it".replace(
                                             "a element", "an element"))

        def dragEnterEvent(self, e):
            if e.mimeData().hasUrls():
                e.acceptProposedAction()

        def dropEvent(self, e):
            path = e.mimeData().urls()[0].toLocalFile()
            if path:
                self.open(path)

        def save_picture(self):
            if not self.scene:
                return
            start = str(self.path.with_name(self.path.name + ".png"))
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save picture", start,
                                                            "PNG (*.png)")
            if path:
                try:
                    self.plot.screenshot(path, scale=2)
                    self.statusBar().showMessage(f"Saved {path}")
                except OSError as e:
                    QtWidgets.QMessageBox.warning(self, "Could not save", str(e))

        # ---- parts -----------------------------------------------------
        def _fill_tree(self):
            self.tree.blockSignals(True)
            self.tree.clear()
            for title, parts in self.scene.groups:
                top = QtWidgets.QTreeWidgetItem(self.tree, [title, "", str(len(parts))])
                top.setFlags(top.flags() | Qt.ItemIsAutoTristate | Qt.ItemIsUserCheckable)
                for p in parts:
                    it = QtWidgets.QTreeWidgetItem(top, [p.name, p.type, f"{p.count:,}"])
                    it.setTextAlignment(2, Qt.AlignRight | Qt.AlignVCenter)
                    it.setData(0, Qt.UserRole, p.key)
                    it.setToolTip(0, p.tip)
                    it.setCheckState(0, Qt.Checked if self.scene.on[p.key] else Qt.Unchecked)
                    px = QtGui.QPixmap(12, 12)
                    px.fill(QtGui.QColor(p.color))
                    it.setIcon(0, QtGui.QIcon(px))
                top.setExpanded(title != "Interior faces")
            self.tree.blockSignals(False)

        def _ticked(self, item, column):
            key = item.data(0, Qt.UserRole)
            if key and column == 0:
                self.scene.on[tuple(key)] = item.checkState(0) == Qt.Checked
                self.picked = None
                self.later()

        def _tree_selected(self, item, _=None):
            key = item.data(0, Qt.UserRole) if item else None
            self.selected = tuple(key) if key else None
            self.picked = None
            self.later()

        # ---- cut and range ---------------------------------------------
        def _limits(self):
            lo, hi = self.scene.bounds
            a = self.axis.currentIndex()
            return float(lo[a]), float(hi[a])

        def _axis_changed(self):
            if self.scene:
                self.cut_slider.blockSignals(True)
                self.cut_slider.setValue(500)
                self.cut_slider.blockSignals(False)
                self._slider_moved()

        def _slider_moved(self):
            if self.scene:
                lo, hi = self._limits()
                self.cut_value.setText(f"{lo + (hi - lo) * self.cut_slider.value() / 1000:.6g}")
                self._cut_changed()

        def _cut_typed(self):
            if not self.scene:
                return
            lo, hi = self._limits()
            try:
                x = float(self.cut_value.text())
            except ValueError:
                return self._slider_moved()
            self.cut_slider.blockSignals(True)
            self.cut_slider.setValue(int(np.clip(1000 * (x - lo) / ((hi - lo) or 1), 0, 1000)))
            self.cut_slider.blockSignals(False)
            self._cut_changed()

        def _cut_changed(self):
            if self.scene:
                self.picked = None
                self.scene.cut = ((self.axis.currentIndex(), float(self.cut_value.text()),
                                   self.flip.isChecked()) if self.cut_box.isChecked() else None)
                self.later()

        def _range_toggled(self, on):
            if on:
                self._metric_changed()
            else:
                self._range_changed()

        def _values(self, name):
            QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)     # slow the first time
            try:
                return self.scene.metric(name)
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()

        def _metric_changed(self):
            """Start from the worst elements of the chosen metric."""
            if not (self.scene and self.q_box.isChecked()):
                return
            name = self.q_metric.currentText()
            self._values(name)
            start = self.scene.worst_range(name)
            if not start:
                self.q_text.setText("This mesh has only line elements.")
                return
            self.q_lo.setText(f"{start[0]:.6g}")
            self.q_hi.setText(f"{start[1]:.6g}")
            self.color.setCurrentText(name)
            self._range_changed()

        def _range_changed(self):
            if not self.scene:
                return
            self.picked = None
            if not self.q_box.isChecked():
                self.scene.range = None
                self.q_text.clear()
                return self.later()
            try:
                lo, hi = float(self.q_lo.text()), float(self.q_hi.text())
            except ValueError:
                self.q_text.setText("Enter two numbers.")
                return
            # the boxes show rounded numbers: do not let that drop the extreme elements
            lo, hi = lo - 1e-5 * abs(lo), hi + 1e-5 * abs(hi)
            name = self.q_metric.currentText()
            v = self._values(name)
            v = v[~np.isnan(v)]
            n = int(((v >= lo) & (v <= hi)).sum())
            self.scene.range = (name, lo, hi)
            if len(v):
                self.q_text.setText(
                    f"{n:,} of {len(v):,} {self.scene.word}s ({100 * n / len(v):.2g}%). "
                    f"Whole mesh: {v.min():.4g} to {v.max():.4g}, mean {v.mean():.4g}")
            self.later()

        # ---- drawing ---------------------------------------------------
        def later(self, *_):
            if self.scene:
                self.timer.start()

        def _remove_bars(self):
            for t in list(self.plot.scalar_bars.keys()):
                self.plot.remove_scalar_bar(t, render=False)

        def redraw(self):
            if not self.scene:
                return
            s = self.scene
            s.curved = self.curve.isChecked()
            metric = self.color.currentText()
            values = clim = None
            if self.color.currentIndex() > 0:
                values, clim = self._values(metric), s.limits(metric)
            if clim is None:
                values = None
            style = self.style.currentIndex()
            opacity = self.opacity.value() / 100
            lift = 1e-4 * s.size if s.flat else 0       # lines and points in front of 2D cells
            base = dict(reset_camera=False, render=False)
            self.plot.suppress_rendering = True
            try:
                self._remove_bars()
                self.plot.clear_actors()
                self.actors.clear()
                if self.deep_mesh and self.deep.isChecked():
                    quad, texture = self.deep_mesh[0], self.deep_mesh[2 if self.relief.isChecked() else 1]
                    a = self.plot.add_mesh(quad, texture=texture, name="bathymetry", lighting=False, pickable=False, **base)
                    a.SetUseBounds(False)               # the view fits the grid
                    self._cells_or_smooth()
                bar = True
                for n, y in enumerate(s.layers(self.selected)):
                    pd = s.polydata(y.shape, y.ids, y.source, 0 if y.shape == "faces" else lift)
                    hit = y.key == self.selected
                    kw = dict(base, name=f"layer{n}", opacity=1.0 if hit else opacity,
                              color=SELECTED if hit else s.parts[y.key].color)
                    if y.shape == "points":
                        kw.update(style="points", point_size=9, render_points_as_spheres=True,
                                  opacity=1.0, pickable=s.pick_points)
                    elif y.shape == "lines":
                        kw.update(line_width=6 if hit else 3, opacity=1.0, lighting=False)
                    else:
                        kw.update(style="wireframe" if style == 2 else "surface",
                                  show_edges=style == 0, edge_color="#26313c", edge_opacity=0.7,
                                  line_width=1, ambient=0 if s.flat else 0.35,
                                  lighting=not s.flat)
                        if values is not None and y.owners is not None and not hit:
                            pd.cell_data["value"] = values[y.owners]
                            del kw["color"]
                            kw.update(scalars="value", clim=clim, show_scalar_bar=bar,
                                      cmap=s.cmap(metric),
                                      scalar_bar_args=dict(
                                          title=s.metric_title(metric), color="#20262c",
                                          vertical=True, height=0.5, width=0.08, position_x=0.86,
                                          position_y=0.25, title_font_size=16,
                                          label_font_size=14, fmt="%.3g"))
                            bar = False
                    actor = self.plot.add_mesh(pd, **kw)
                    self.actors[actor.GetAddressAsString("")] = y
                if s.range:                             # faint whole mesh, for orientation
                    for y in s.outline():
                        self.plot.add_mesh(s.polydata(y.shape, y.ids, y.source), name="ghost",
                                           opacity=0.1 if y.shape == "faces" else 1.0,
                                           color="#5b6b7c", line_width=1, pickable=False, **base)
                if self.picked is not None:
                    for y in s.element(self.picked):
                        face = y.shape == "faces"
                        a = self.plot.add_mesh(
                            s.polydata(y.shape, y.ids, y.source, 2 * lift), name="picked",
                            color=SELECTED, lighting=False, show_edges=face, edge_color="#5a0041",
                            line_width=3 if face else 8, pickable=False, **base)
                        a.mapper.SetResolveCoincidentTopologyToPolygonOffset()
                        a.mapper.SetRelativeCoincidentTopologyPolygonOffsetParameters(-4, -4)
                self.plot.add_axes(color="#20262c")
            finally:
                self.plot.suppress_rendering = False
            self.plot.render()

        def view(self, name):
            if self.scene:
                if name == "iso":
                    self.plot.view_isometric()
                else:
                    getattr(self.plot, f"view_{name}")()
                self.plot.reset_camera()
                self.plot.render()

        def _projection(self, *_):
            if self.parallel.isChecked():
                self.plot.enable_parallel_projection()
            else:
                self.plot.disable_parallel_projection()
            self.plot.render()

        # ---- picking ---------------------------------------------------
        def eventFilter(self, obj, e):
            if obj is self.plot and e.type() in (QtCore.QEvent.MouseButtonPress,
                                                 QtCore.QEvent.MouseButtonRelease) \
                    and e.button() == Qt.LeftButton:
                p = e.position() if hasattr(e, "position") else e.localPos()
                if e.type() == QtCore.QEvent.MouseButtonPress:
                    self.press = p
                elif self.press is not None:
                    d = p - self.press
                    self.press = None
                    if abs(d.x()) + abs(d.y()) <= 3:        # a click, not a drag
                        k = self.plot.devicePixelRatioF()
                        at = int(p.x() * k), int((self.plot.height() - 1 - p.y()) * k)
                        QtCore.QTimer.singleShot(0, lambda: self.pick(*at))
            return super().eventFilter(obj, e)

        def pick(self, x, y):
            if not self.scene:
                return
            picker = pv._vtk.vtkCellPicker()
            picker.SetTolerance(0.002 if self.scene.flat else 0.0005)
            picker.Pick(x, y, 0, self.plot.renderer)
            actor = picker.GetActor()
            layer = self.actors.get(actor.GetAddressAsString("")) if actor else None
            self.selected = self.picked = row = None
            text = "Nothing here"
            if layer and picker.GetCellId() >= 0:
                self.picked, text = self.scene.describe(layer, picker.GetCellId(),
                                                        np.array(picker.GetPickPosition()))
                it = QtWidgets.QTreeWidgetItemIterator(self.tree)
                while it.value() and row is None:
                    key = it.value().data(0, Qt.UserRole)
                    row = it.value() if key and tuple(key) == layer.key else None
                    it += 1
            # show which part it is, but highlight only the clicked element
            self.tree.blockSignals(True)
            self.tree.setCurrentItem(row)
            self.tree.blockSignals(False)
            self.statusBar().showMessage(text)
            self.later()

        def closeEvent(self, e):
            for t in self.workers:
                t.wait()
            self.plot.close()
            super().closeEvent(e)

    return Window


def run(path, source=AnsysSource):
    """Open the window on a folder, a project or a mesh file; returns when it is closed."""
    window_class = build_window(source)       # first: raises ImportError when a package is missing
    from qtpy import QtWidgets
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    window = window_class()
    window.show()
    path = Path(path).absolute()
    window.open(path)
    if path.is_file() and not source.is_project(path):
        window.set_root(path.parent)
    return app.exec()
