"""Translation keys attached to the Qt objects that own static UI strings."""

from PySide6.QtCore import QObject
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QMenu, QMenuBar, QTableWidget

from i18n import tr


def bind(widget, key: str, prop: str = "text"):
    """Register a Qt string property without retaining the widget in a global list."""
    keys = widget.property("translationKeys") or {}
    keys[prop] = key
    widget.setProperty("translationKeys", keys)
    widget.setProperty(prop, tr(key))
    return widget


def action(key: str, parent) -> QAction:
    return bind(QAction(parent), key)


def menu(parent: QMenu | QMenuBar, key: str) -> QMenu:
    return bind(parent.addMenu(tr(key)), key, "title")


def headers(table: QTableWidget, *keys: str) -> None:
    table.setProperty("headerKeys", list(keys))
    table.setHorizontalHeaderLabels([tr(k) for k in keys])


def retranslate(root: QObject) -> None:
    # Only update explicitly bound UI strings. Names, sequences and input fields
    # can happen to contain exactly the same text as a translated label.
    for obj in root.findChildren(QObject):
        for prop, key in (obj.property("translationKeys") or {}).items():
            obj.setProperty(prop, tr(key))
        if isinstance(obj, QTableWidget) and (keys := obj.property("headerKeys")):
            obj.setHorizontalHeaderLabels([tr(key) for key in keys])
