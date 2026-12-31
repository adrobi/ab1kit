"""Window controls and compositor-managed move/resize for the main window."""

from PySide6.QtCore import QEvent, Qt
from PySide6.QtWidgets import QApplication, QHBoxLayout, QMenuBar, QToolButton, QWidget

from i18n import tr
from ui.status import icon


class TitleMenu(QMenuBar):
    """The space between the last menu and the corner controls is draggable."""

    def __init__(self, parent):
        super().__init__(parent)
        self.setNativeMenuBar(False)
        self._press = None
        self.buttons = {}
        parent.installEventFilter(self)

    def add_controls(self, layout: QHBoxLayout):
        for name, callback in (
            ("minimize", self.window().showMinimized),
            ("maximize", self.toggle_maximized),
            ("close", self.window().close),
        ):
            button = QToolButton()
            button.setObjectName(name)
            button.setFixedSize(44, 34)
            button.clicked.connect(callback)
            layout.addWidget(button)
            self.buttons[name] = button

    def refresh(self):
        for key, button in self.buttons.items():
            name = "restore" if key == "maximize" and self.window().isMaximized() else key
            button.setIcon(icon("window-maximize" if name == "maximize" else name))
            button.setAccessibleName(tr("window." + name))
            button.setToolTip(tr("window." + name))

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Type.WindowStateChange:
            self.refresh()
        return super().eventFilter(obj, event)

    def toggle_maximized(self):
        win = self.window()
        if win.isMaximized():
            win.showNormal()
        else:
            win.showMaximized()

    def mousePressEvent(self, event):
        pos = event.position().toPoint()
        if event.button() == Qt.MouseButton.LeftButton and not self.actionAt(pos):
            self._press = pos
            event.accept()
            return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._press is not None and event.buttons() & Qt.MouseButton.LeftButton:
            delta = event.position().toPoint() - self._press
            if delta.manhattanLength() >= QApplication.startDragDistance():
                self._press = None
                self.window().windowHandle().startSystemMove()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        self._press = None
        super().mouseReleaseEvent(event)

    def mouseDoubleClickEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton and not self.actionAt(event.position().toPoint()):
            self._press = None
            self.toggle_maximized()
            event.accept()
            return
        super().mouseDoubleClickEvent(event)


class ResizeGrip(QWidget):
    """Transparent edge hit area. Qt delegates resizing to the window manager."""

    def __init__(self, parent, edges, cursor):
        super().__init__(parent)
        self.edges = edges
        self.setCursor(cursor)
        parent.installEventFilter(self)

    def eventFilter(self, obj, event):
        if event.type() in (QEvent.Type.Resize, QEvent.Type.Show, QEvent.Type.WindowStateChange):
            self.setVisible(not (obj.isMaximized() or obj.isFullScreen()))
            edge = Qt.Edge
            horizontal = self.edges & (edge.LeftEdge | edge.RightEdge)
            vertical = self.edges & (edge.TopEdge | edge.BottomEdge)
            corner = 9
            thickness = corner if horizontal and vertical else 4
            w = thickness if horizontal else obj.width() - 2 * corner
            h = thickness if vertical else obj.height() - 2 * corner
            x = obj.width() - w if self.edges & edge.RightEdge else (0 if horizontal else corner)
            y = obj.height() - h if self.edges & edge.BottomEdge else (0 if vertical else corner)
            self.setGeometry(x, y, w, h)
            self.raise_()
        return False

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.window().windowHandle().startSystemResize(self.edges)
            event.accept()
        else:
            super().mousePressEvent(event)


def install_grips(window):
    edge, cursor = Qt.Edge, Qt.CursorShape
    for side in (edge.LeftEdge, edge.RightEdge):
        ResizeGrip(window, side, cursor.SizeHorCursor)
    for side in (edge.TopEdge, edge.BottomEdge):
        ResizeGrip(window, side, cursor.SizeVerCursor)
    for first, second, shape in (
        (edge.TopEdge, edge.LeftEdge, cursor.SizeFDiagCursor),
        (edge.TopEdge, edge.RightEdge, cursor.SizeBDiagCursor),
        (edge.BottomEdge, edge.LeftEdge, cursor.SizeBDiagCursor),
        (edge.BottomEdge, edge.RightEdge, cursor.SizeFDiagCursor),
    ):
        ResizeGrip(window, first | second, shape)
