"""Navigation shared by the construct workspace and the single-read viewer."""

from pathlib import Path

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtWidgets import (
    QFrame, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QSizePolicy,
    QToolButton, QVBoxLayout,
)

from i18n import tr
from ui import status
from ui.construct.session_files import path_key


class Navigator(QFrame):
    open_requested = Signal(str)

    def __init__(self, tabs):
        super().__init__()
        self.setObjectName("navigator")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(7, 7, 7, 8)
        layout.setSpacing(4)
        self.toggle = QToolButton()
        self.toggle.setCheckable(True)
        self.toggle.toggled.connect(self.collapse)
        self.heading = QLabel(tr("nav.project"))
        self.heading.setObjectName("navHeading")
        header = QHBoxLayout()
        header.addWidget(self.toggle)
        header.addWidget(self.heading, 1)
        layout.addLayout(header)
        self.pages = []
        for index in range(tabs.count()):
            button = QToolButton()
            title = tabs.tabText(index)
            button.setToolTip(title)
            button.setAccessibleName(title)
            button.setText(title)
            button.setCheckable(True)
            button.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
            button.clicked.connect(lambda _, i=index: tabs.setCurrentIndex(i))
            button.clicked.connect(lambda: self.select_page(tabs.currentIndex()))
            layout.addWidget(button)
            self.pages.append(button)
        tabs.currentChanged.connect(self.select_page)
        self.select_page(tabs.currentIndex())

        self.caption = QLabel()
        self.caption.setObjectName("navHeading")
        layout.addSpacing(10)
        layout.addWidget(self.caption)
        self.files = QListWidget()
        self.files.setAccessibleName(tr("nav.reads"))
        self.files.setIconSize(QSize(15, 15))
        self.files.setTextElideMode(Qt.TextElideMode.ElideLeft)
        self.files.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.files.itemClicked.connect(self._open)
        self.files.itemActivated.connect(self._open)
        self.empty = QLabel(tr("nav.empty"))
        self.empty.setObjectName("emptyList")
        self.empty.setWordWrap(True)
        layout.addWidget(self.empty)
        layout.addWidget(self.files, 1)
        self.open_button = QToolButton()
        self.open_button.setText(tr("nav.open"))
        self.open_button.setToolTip(self.open_button.text())
        self.open_button.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        layout.addWidget(self.open_button)
        self._paths = ()
        self._current = None
        self.collapse(False)

    def select_page(self, index):
        for i, button in enumerate(self.pages):
            button.setChecked(i == index)

    def collapse(self, compact):
        self.setFixedWidth(50 if compact else 202)
        self.toggle.setToolTip(tr("nav.expand" if compact else "nav.collapse"))
        self.toggle.setAccessibleName(self.toggle.toolTip())
        for widget in (self.heading, self.caption, self.files):
            widget.setHidden(compact)
        self.empty.setVisible(not compact and not self._paths)
        style = Qt.ToolButtonStyle
        for button in [*self.pages, self.open_button]:
            button.setToolButtonStyle(style.ToolButtonIconOnly if compact else style.ToolButtonTextBesideIcon)
        self.layout().setAlignment(Qt.AlignmentFlag.AlignTop if compact else Qt.AlignmentFlag(0))

    def retranslate(self, tabs):
        self.heading.setText(tr("nav.project"))
        self.empty.setText(tr("nav.empty"))
        self.open_button.setText(tr("nav.open"))
        self.open_button.setToolTip(self.open_button.text())
        for i, button in enumerate(self.pages):
            button.setToolTip(tabs.tabText(i))
            button.setAccessibleName(button.toolTip())
        self.collapse(self.toggle.isChecked())
        self.refresh_icons()

    def refresh_icons(self):
        for i, button in enumerate(self.pages):
            full = button.toolTip()
            short = tr("nav.construct" if i == 0 else "nav.read")
            button.setText(full if button.fontMetrics().horizontalAdvance(full) <= 155 else short)
        for button, name in zip([self.toggle, *self.pages, self.open_button],
                                ["panel", "reads", "wave", "folder-open"]):
            button.setIcon(status.icon(name))
        for i in range(self.files.count()):
            self.files.item(i).setIcon(status.icon("wave"))

    def set_files(self, project_paths, recent, current):
        paths = tuple(map(str, project_paths)) or tuple(
            p for p in recent if p.lower().endswith(".ab1"))
        label = tr("nav.reads" if project_paths else "menu.file.recent").replace("&", "")
        self.caption.setText(f"{label}  ·  {len(paths)}" if paths else tr("nav.reads"))
        self.files.setAccessibleName(label)
        self.empty.setVisible(not paths and not self.toggle.isChecked())
        if paths != self._paths:
            self._paths = paths
            self.files.clear()
            for path in paths:
                item = QListWidgetItem(status.icon("wave"), Path(path).stem, self.files)
                item.setToolTip(path)
                item.setData(Qt.ItemDataRole.UserRole, path)
        self._current = path_key(current) if current else None
        self._restore_selection()

    def _restore_selection(self):
        index = next((i for i, p in enumerate(self._paths) if path_key(p) == self._current), -1)
        self.files.setCurrentRow(index)

    def _open(self, item):
        self.open_requested.emit(item.data(Qt.ItemDataRole.UserRole))
        self._restore_selection()
