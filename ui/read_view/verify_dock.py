"""Expected-SNP verification dock: verdict table with CSV/XLSX buttons."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from i18n import tr
from ui import localization as loc
from ui.tables import TRANSLATION_ROLE, configure_table, paint_status, set_full_text_tooltip


VERIFY_VERDICT_STATUS = {
    "confirmed": "ok",
    "heterozygous": "mixed",
    "not_found": "errors",
    "ref_mismatch": "errors",
    "low_quality": "incomplete",
    "no_data": "no_data",
    "unsupported": "no_data",
}


class VerifyDock(QDockWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        loc.bind(self, "verify.title", "windowTitle")
        self.verify_table = QTableWidget(0, 8)
        loc.headers(self.verify_table,
            "verify.col.name", "verify.col.pos", "verify.col.ref",
            "verify.col.alt", "verify.col.verdict", "verify.col.observed",
            "verify.col.q", "verify.col.note",
        )
        configure_table(self.verify_table)
        self.verify_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.verify_table.setSortingEnabled(True)
        buttons = QWidget()
        row = QHBoxLayout(buttons)
        self.csv_button = loc.bind(QPushButton(), "verify.save_csv")
        self.xlsx_button = loc.bind(QPushButton(), "verify.save_xlsx")
        row.addWidget(self.csv_button)
        row.addWidget(self.xlsx_button)
        row.addStretch(1)
        container = QWidget()
        layout = QVBoxLayout(container)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.verify_table)
        layout.addWidget(buttons)
        self.setWidget(container)

    def fill(self, verdicts: list) -> None:
        verdict_keys = {
            "confirmed": "verify.confirmed",
            "heterozygous": "verify.heterozygous",
            "not_found": "verify.not_found",
            "no_data": "verify.no_data",
            "ref_mismatch": "verify.ref_mismatch",
            "low_quality": "verify.low_quality",
            "unsupported": "verify.unsupported",
        }
        self.verify_table.setSortingEnabled(False)
        self.verify_table.setRowCount(len(verdicts))
        for row, v in enumerate(verdicts):
            labels = {}
            if v.verdict in verdict_keys:
                labels[4] = (verdict_keys[v.verdict], {}, "")
            if v.note_code:
                labels[7] = (f"verify.note.{v.note_code}", v.note_args, "")
            values = [
                v.variant.name,
                v.variant.position,
                v.variant.ref,
                v.variant.alt,
                v.verdict,
                v.observed,
                v.quality if v.quality is not None else "",
                v.note,
            ]
            for col, value in enumerate(values):
                item = QTableWidgetItem()
                if col in labels:
                    key, args, suffix = labels[col]
                    value = tr(key, **args) + suffix
                    item.setData(TRANSLATION_ROLE, labels[col])
                item.setData(Qt.ItemDataRole.DisplayRole, value)
                set_full_text_tooltip(item)
                if col == 4:
                    paint_status(item, VERIFY_VERDICT_STATUS.get(v.verdict, "no_data"))
                self.verify_table.setItem(row, col, item)
        self.verify_table.setSortingEnabled(True)
