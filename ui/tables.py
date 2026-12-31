"""Shared table behaviour: content-sized columns, stretching last column, tooltips."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QHeaderView, QTableWidget, QTableWidgetItem

from i18n import tr
from ui.status import current_theme, status_color, status_text_color


STATUS_ROLE = Qt.ItemDataRole.UserRole + 1
TRANSLATION_ROLE = Qt.ItemDataRole.UserRole + 2
TOOLTIP_MIN_CHARS = 40


def configure_table(table: QTableWidget, stretch_column: int | None = None) -> None:
    """Columns fit their content; ``stretch_column`` (default: the last) takes the rest."""
    header = table.horizontalHeader()
    header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    if stretch_column is None:
        header.setStretchLastSection(True)
    else:
        header.setStretchLastSection(False)
        header.setSectionResizeMode(stretch_column, QHeaderView.ResizeMode.Stretch)
    header.setMinimumSectionSize(40)
    table.verticalHeader().setVisible(False)
    table.setAlternatingRowColors(True)
    table.setWordWrap(False)


def set_full_text_tooltip(item: QTableWidgetItem) -> None:
    """Show the whole text on hover for long cells (a narrow column may elide them)."""
    text = item.text()
    if len(text) > TOOLTIP_MIN_CHARS:
        item.setToolTip(text)


def paint_status(item: QTableWidgetItem, verdict: str) -> None:
    """Colour a cell with the shared status palette (current theme)."""
    item.setData(STATUS_ROLE, verdict)
    theme = current_theme()
    item.setBackground(status_color(verdict, theme))
    item.setForeground(status_text_color(verdict, theme))


def repaint_statuses(table: QTableWidget) -> None:
    """Re-apply the status palette (after a theme switch) to every status cell."""
    for row in range(table.rowCount()):
        for col in range(table.columnCount()):
            item = table.item(row, col)
            verdict = item.data(STATUS_ROLE) if item is not None else None
            if verdict:
                paint_status(item, verdict)


def translate_cells(table, columns):
    """Update labels on existing items, keeping row selection and sorted order."""
    sorting = table.isSortingEnabled()
    table.setSortingEnabled(False)
    try:
        for row in range(table.rowCount()):
            for col in columns:
                item = table.item(row, col)
                if item is not None and (label := item.data(TRANSLATION_ROLE)):
                    key, args, suffix = label
                    item.setText(tr(key, **args) + suffix)
                    item.setToolTip("")
                    set_full_text_tooltip(item)
    finally:
        table.setSortingEnabled(sorting)
