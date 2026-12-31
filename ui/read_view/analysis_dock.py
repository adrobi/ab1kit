"""Reference-comparison dock: table of differences with SNP verdicts."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDockWidget, QTableWidget, QTableWidgetItem, QWidget

from chrom_core.align import ReadAlignment
from chrom_core.seqops import reverse_complement
from i18n import tr
from ui import localization as loc
from ui.tables import TRANSLATION_ROLE, configure_table, paint_status, set_full_text_tooltip


def reference_overlay(
    alignment: ReadAlignment, reference_seq: str, read_length: int
) -> tuple[str, dict[int, int]]:
    """Reference letters and ref -> index mapping in the *displayed* read's
    orientation (the alignment indexes the reverse complement on '-')."""
    if alignment.strand == "+":
        return reference_seq, alignment.ref_to_read
    n = read_length
    return (
        reverse_complement(reference_seq)[::-1],  # complement, same ref indexing
        {pos: n - 1 - idx for pos, idx in alignment.ref_to_read.items()},
    )


def displayed_diff_index(alignment: ReadAlignment, diff, read_length: int) -> int | None:
    """0-based index of ``diff`` in the displayed read (None for deletions)."""
    if diff.read_pos is None:
        return None
    if alignment.strand == "+":
        return diff.read_pos
    n = read_length
    span = len(diff.read_base) if diff.kind == "insertion" else 1
    return n - diff.read_pos - span


DIFF_VERDICT_STATUS = {"homozygous": "ok", "heterozygous": "mixed", "low_quality": "incomplete"}


class DiffDock(QDockWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        loc.bind(self, "analysis.diffs.title", "windowTitle")
        self.diff_table = QTableWidget(0, 8)
        loc.headers(self.diff_table,
            "analysis.col.pos", "analysis.col.kind", "analysis.col.ref",
            "analysis.col.read", "analysis.col.readpos", "snp.col.verdict",
            "snp.col.q", "snp.col.ratio",
        )
        configure_table(self.diff_table)
        self.diff_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.diff_table.setSortingEnabled(True)
        self.setWidget(self.diff_table)

    def fill(self, alignment: ReadAlignment | None, snp_calls: list, read_length: int) -> None:
        kind_labels = {
            "substitution": "analysis.kind.substitution",
            "deletion": "analysis.kind.deletion",
            "insertion": "analysis.kind.insertion",
        }
        verdict_labels = {
            "homozygous": "snp.homozygous",
            "heterozygous": "snp.heterozygous",
            "low_quality": "snp.low_quality",
        }
        calls_by_ref = {c.ref_pos: c for c in snp_calls}
        diffs = alignment.differences if alignment else []
        self.diff_table.setSortingEnabled(False)
        self.diff_table.setRowCount(len(diffs))
        for row, diff in enumerate(diffs):
            call = calls_by_ref.get(diff.ref_pos)
            labels = {}
            if diff.kind in kind_labels:
                labels[1] = (kind_labels[diff.kind], {}, "")
            verdict = ""
            if call is not None:
                verdict = call.kind
                if call.kind in verdict_labels:
                    suffix = f" ({call.iupac})" if call.kind == "heterozygous" else ""
                    labels[5] = (verdict_labels[call.kind], {}, suffix)
            values = [
                diff.ref_pos + 1,
                diff.kind,
                diff.ref_base,
                diff.read_base,
                (call.read_pos + 1 if call is not None
                 else shown + 1 if (shown := displayed_diff_index(alignment, diff, read_length)) is not None
                 else ""),
                verdict,
                call.quality if call is not None else "",
                f"{call.ratio:.2f}" if call is not None and call.ratio is not None else "",
            ]
            for col, value in enumerate(values):
                item = QTableWidgetItem()
                if col in labels:
                    key, args, suffix = labels[col]
                    value = tr(key, **args) + suffix
                    item.setData(TRANSLATION_ROLE, labels[col])
                item.setData(Qt.ItemDataRole.DisplayRole, value)
                set_full_text_tooltip(item)
                if call is not None and col == 5:
                    paint_status(item, DIFF_VERDICT_STATUS.get(call.kind, "no_data"))
                self.diff_table.setItem(row, col, item)
        self.diff_table.setSortingEnabled(True)

    def clear(self) -> None:
        self.diff_table.setRowCount(0)
        self.hide()
