#!/usr/bin/env python3
"""
Genome Analysis Suite
=====================
A production-level PyQt5 bioinformatics desktop application for FASTA/FASTQ
sequence analysis, motif search, GC content analysis, and protein translation.

Requirements:
    pip install PyQt5 PyQtWebEngine plotly openpyxl

Run:
    python genome_analysis_suite.py

Package:
    pyinstaller --onefile --windowed genome_analysis_suite.py
"""

from __future__ import annotations

import csv
import os
import re
import sys
import tempfile
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
# PyQt5 imports
# ---------------------------------------------------------------------------
from PyQt5.QtCore import (
    QObject, Qt, QThread, QUrl, pyqtSignal, pyqtSlot,
)
from PyQt5.QtGui import (
    QColor, QFont, QIcon, QPainter, QPainterPath, QPen, QPixmap,
)
from PyQt5.QtWidgets import (
    QAbstractItemView, QApplication, QFileDialog, QFrame,
    QHBoxLayout, QHeaderView, QLabel, QLineEdit, QListWidget,
    QListWidgetItem, QMainWindow, QMessageBox, QProgressBar,
    QPushButton, QDoubleSpinBox, QSpinBox, QSplitter,
    QStatusBar, QTabWidget, QTableWidget, QTableWidgetItem,
    QTextEdit, QVBoxLayout, QWidget,
)

# Optional: QtWebEngineWidgets (for dashboard)
try:
    from PyQt5.QtWebEngineWidgets import QWebEngineView
    HAS_WEBENGINE = True
except ImportError:
    HAS_WEBENGINE = False

# Optional: plotly (for dashboard charts)
try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    HAS_PLOTLY = True
except ImportError:
    HAS_PLOTLY = False

# Optional: openpyxl (for Excel export)
try:
    import openpyxl
    from openpyxl.styles import Font as XlFont, PatternFill, Alignment
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False


# ===========================================================================
# DATA STRUCTURES
# ===========================================================================

@dataclass
class SequenceRecord:
    """Structured representation of a parsed biological sequence."""
    seq_id: str
    sequence: str
    quality: Optional[str] = None       # FASTQ only
    source_file: str = ""
    file_type: str = "FASTA"            # "FASTA" | "FASTQ"
    warnings: List[str] = field(default_factory=list)


@dataclass
class AnalysisResult:
    """Structured representation of per-sequence analysis output."""
    record: SequenceRecord
    length: int = 0
    gc_content: float = 0.0             # percentage 0–100
    reverse_complement: str = ""
    protein_sequence: str = ""
    motif_positions: List[int] = field(default_factory=list)  # 1-based


# ===========================================================================
# BIOINFORMATICS ENGINE
# ===========================================================================

# IUPAC ambiguity codes – full set
IUPAC_PATTERN = re.compile(r'^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+$')

COMPLEMENT_TABLE = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAARYSWMKVHDBNtgcaaryswmkvhdbn"
)

# Standard genetic code (codon → amino acid, 1-letter)
CODON_TABLE: Dict[str, str] = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


class BioinformaticsEngine:
    """Pure-logic analysis engine. No Qt dependencies."""

    # ------------------------------------------------------------------
    # GC content
    # ------------------------------------------------------------------
    @staticmethod
    def gc_content(seq: str) -> float:
        seq = seq.upper()
        gc = seq.count('G') + seq.count('C')
        return (gc / len(seq) * 100) if seq else 0.0

    # ------------------------------------------------------------------
    # Reverse complement
    # ------------------------------------------------------------------
    @staticmethod
    def reverse_complement(seq: str) -> str:
        return seq.translate(COMPLEMENT_TABLE)[::-1]

    # ------------------------------------------------------------------
    # Protein translation (frame 1, stops represented as *)
    # ------------------------------------------------------------------
    @staticmethod
    def translate(seq: str) -> str:
        seq = seq.upper().replace('U', 'T')
        protein = []
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i + 3]
            aa = CODON_TABLE.get(codon, 'X')
            protein.append(aa)
            if aa == '*':
                break
        return ''.join(protein)

    # ------------------------------------------------------------------
    # Motif search – returns 1-based positions (all occurrences)
    # ------------------------------------------------------------------
    @staticmethod
    def find_motif(seq: str, motif: str) -> List[int]:
        if not motif:
            return []
        seq_upper = seq.upper()
        mot_upper = motif.upper()
        positions = []
        start = 0
        while True:
            idx = seq_upper.find(mot_upper, start)
            if idx == -1:
                break
            positions.append(idx + 1)   # convert to 1-based
            start = idx + 1
        return positions

    # ------------------------------------------------------------------
    # Validate sequence characters
    # ------------------------------------------------------------------
    @staticmethod
    def validate_sequence(seq: str) -> Tuple[bool, str]:
        if not seq:
            return False, "Empty sequence"
        if not IUPAC_PATTERN.match(seq):
            bad = set(re.findall(r'[^ACGTURYSWKMBDHVNacgturyswkmbdhvn]', seq))
            return False, f"Invalid characters: {bad}"
        return True, ""

    # ------------------------------------------------------------------
    # Analyse one record
    # ------------------------------------------------------------------
    @classmethod
    def analyse(cls, record: SequenceRecord, motif: str = "") -> AnalysisResult:
        seq = record.sequence
        return AnalysisResult(
            record=record,
            length=len(seq),
            gc_content=cls.gc_content(seq),
            reverse_complement=cls.reverse_complement(seq),
            protein_sequence=cls.translate(seq),
            motif_positions=cls.find_motif(seq, motif),
        )


# ===========================================================================
# FILE PARSER
# ===========================================================================

class FileParser:
    """Handles FASTA and FASTQ parsing with robust error handling."""

    # ------------------------------------------------------------------
    # Auto-detect file type
    # ------------------------------------------------------------------
    @staticmethod
    def detect_type(path: str) -> str:
        ext = os.path.splitext(path)[1].lower()
        if ext in ('.fasta', '.fa', '.fna'):
            return 'FASTA'
        if ext in ('.fastq', '.fq'):
            return 'FASTQ'
        # Fallback: peek at first character
        try:
            with open(path, 'r', errors='replace') as fh:
                first = fh.read(1)
                if first == '>':
                    return 'FASTA'
                if first == '@':
                    return 'FASTQ'
        except OSError:
            pass
        return 'FASTA'   # default

    # ------------------------------------------------------------------
    # Parse
    # ------------------------------------------------------------------
    @classmethod
    def parse(cls, path: str) -> List[SequenceRecord]:
        ft = cls.detect_type(path)
        if ft == 'FASTQ':
            return cls._parse_fastq(path)
        return cls._parse_fasta(path)

    # ------------------------------------------------------------------
    @staticmethod
    def _parse_fasta(path: str) -> List[SequenceRecord]:
        records: List[SequenceRecord] = []
        current_id: Optional[str] = None
        seq_parts: List[str] = []
        fname = os.path.basename(path)

        try:
            with open(path, 'r', errors='replace') as fh:
                for lineno, raw_line in enumerate(fh, 1):
                    line = raw_line.rstrip('\n\r')
                    if line.startswith('>'):
                        if current_id is not None:
                            rec = SequenceRecord(
                                seq_id=current_id,
                                sequence=''.join(seq_parts),
                                source_file=fname,
                                file_type='FASTA',
                            )
                            records.append(rec)
                        header = line[1:].split()[0] if line[1:].split() else f"seq_{lineno}"
                        current_id = header
                        seq_parts = []
                    elif line:
                        seq_parts.append(line.strip())

                # Flush last record
                if current_id is not None:
                    rec = SequenceRecord(
                        seq_id=current_id,
                        sequence=''.join(seq_parts),
                        source_file=fname,
                        file_type='FASTA',
                    )
                    records.append(rec)

        except OSError as exc:
            raise ValueError(f"Cannot open '{path}': {exc}") from exc

        return records

    # ------------------------------------------------------------------
    @staticmethod
    def _parse_fastq(path: str) -> List[SequenceRecord]:
        records: List[SequenceRecord] = []
        fname = os.path.basename(path)

        try:
            with open(path, 'r', errors='replace') as fh:
                lines = fh.readlines()
        except OSError as exc:
            raise ValueError(f"Cannot open '{path}': {exc}") from exc

        i = 0
        while i + 3 < len(lines):
            header_line = lines[i].rstrip('\n\r')
            seq_line    = lines[i + 1].rstrip('\n\r')
            plus_line   = lines[i + 2].rstrip('\n\r')  # noqa: F841
            qual_line   = lines[i + 3].rstrip('\n\r')
            i += 4

            if not header_line.startswith('@'):
                continue    # skip corrupt block

            seq_id = header_line[1:].split()[0] if header_line[1:].split() else f"seq_{i}"
            warnings: List[str] = []

            if len(seq_line) != len(qual_line):
                warnings.append(
                    f"Quality length mismatch ({len(qual_line)} vs seq {len(seq_line)})"
                )

            rec = SequenceRecord(
                seq_id=seq_id,
                sequence=seq_line,
                quality=qual_line,
                source_file=fname,
                file_type='FASTQ',
                warnings=warnings,
            )
            records.append(rec)

        return records


# ===========================================================================
# WORKER THREAD
# ===========================================================================

class AnalysisWorker(QObject):
    """Background worker: parses files and runs analysis in a QThread."""

    progress = pyqtSignal(int, str)              # (percent, message)
    finished = pyqtSignal(list)                  # list[AnalysisResult]
    error    = pyqtSignal(str)                   # error message

    def __init__(
        self,
        file_paths: List[str],
        motif: str,
        min_length: int,
        min_gc: float,
        max_gc: float,
    ) -> None:
        super().__init__()
        self.file_paths = file_paths
        self.motif      = motif
        self.min_length = min_length
        self.min_gc     = min_gc
        self.max_gc     = max_gc

    @pyqtSlot()
    def run(self) -> None:
        results: List[AnalysisResult] = []
        file_warnings: Dict[str, List[str]] = {}
        engine = BioinformaticsEngine()

        total_files = len(self.file_paths)
        for file_idx, path in enumerate(self.file_paths):
            fname = os.path.basename(path)
            self.progress.emit(
                int(file_idx / total_files * 50),
                f"Parsing {fname}…"
            )

            try:
                records = FileParser.parse(path)
            except ValueError as exc:
                self.error.emit(str(exc))
                return

            per_file_warnings: List[str] = []
            for record in records:
                per_file_warnings.extend(record.warnings)

                # Validate
                ok, msg = BioinformaticsEngine.validate_sequence(record.sequence)
                if not ok:
                    per_file_warnings.append(f"[{record.seq_id}] {msg} – skipped")
                    continue

                result = engine.analyse(record, self.motif)

                # Apply filters
                if result.length < self.min_length:
                    continue
                if not (self.min_gc <= result.gc_content <= self.max_gc):
                    continue

                results.append(result)

            if per_file_warnings:
                file_warnings[fname] = per_file_warnings

        # Second pass: just emit progress for analysis stage (already done above)
        self.progress.emit(90, "Finalising…")

        if file_warnings:
            msgs = []
            for fname, warns in file_warnings.items():
                msgs.append(f"  {fname}:\n" + "\n".join(f"    • {w}" for w in warns))
            # We attach warnings to the error signal with a special prefix so UI
            # can show them as warnings (not fatal errors).
            self.error.emit("WARNINGS:\n" + "\n".join(msgs))

        self.progress.emit(100, "Done")
        self.finished.emit(results)


# ===========================================================================
# CUSTOM ICON PAINTER (DNA helix)
# ===========================================================================

def make_dna_icon(size: int = 64) -> QIcon:
    """Draw a simple DNA double-helix using QPainter and return a QIcon."""
    pixmap = QPixmap(size, size)
    pixmap.fill(Qt.transparent)

    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.Antialiasing)

    bg_color = QColor("#0d1117")
    painter.fillRect(0, 0, size, size, bg_color)

    # Draw two sinusoidal strands
    strand1_color = QColor("#00d4aa")
    strand2_color = QColor("#7c3aed")

    pen1 = QPen(strand1_color, 2.5)
    pen2 = QPen(strand2_color, 2.5)
    rung_pen = QPen(QColor("#4a5568"), 1.5)

    import math

    steps = 60
    pts1 = []
    pts2 = []
    for i in range(steps + 1):
        t = i / steps
        y = t * size
        amp = size * 0.18
        cx = size / 2
        x1 = cx + amp * math.sin(t * math.pi * 4)
        x2 = cx - amp * math.sin(t * math.pi * 4)
        pts1.append((x1, y))
        pts2.append((x2, y))

    # Draw rungs every ~8 steps
    painter.setPen(rung_pen)
    for i in range(0, steps + 1, 8):
        painter.drawLine(int(pts1[i][0]), int(pts1[i][1]),
                         int(pts2[i][0]), int(pts2[i][1]))

    # Draw strand 1
    path1 = QPainterPath()
    path1.moveTo(*pts1[0])
    for pt in pts1[1:]:
        path1.lineTo(*pt)
    painter.setPen(pen1)
    painter.drawPath(path1)

    # Draw strand 2
    path2 = QPainterPath()
    path2.moveTo(*pts2[0])
    for pt in pts2[1:]:
        path2.lineTo(*pt)
    painter.setPen(pen2)
    painter.drawPath(path2)

    painter.end()
    return QIcon(pixmap)


# ===========================================================================
# DARK THEME STYLESHEET
# ===========================================================================

DARK_STYLE = """
QMainWindow, QWidget {
    background-color: #0d1117;
    color: #e6edf3;
    font-family: 'Segoe UI', 'SF Pro Display', sans-serif;
    font-size: 13px;
}

QSplitter::handle {
    background-color: #21262d;
    width: 2px;
}

/* ---- Sidebar ---- */
#sidebar {
    background-color: #161b22;
    border-right: 1px solid #21262d;
    min-width: 220px;
    max-width: 280px;
}

/* ---- Buttons ---- */
QPushButton {
    background-color: #21262d;
    color: #e6edf3;
    border: 1px solid #30363d;
    border-radius: 6px;
    padding: 6px 12px;
    font-weight: 500;
}
QPushButton:hover {
    background-color: #30363d;
    border-color: #484f58;
}
QPushButton:pressed {
    background-color: #161b22;
}
QPushButton#btn_primary {
    background-color: #238636;
    border-color: #2ea043;
    color: #ffffff;
    font-weight: 600;
}
QPushButton#btn_primary:hover {
    background-color: #2ea043;
}
QPushButton#btn_primary:pressed {
    background-color: #196c2e;
}
QPushButton#btn_export {
    background-color: #1f6feb;
    border-color: #388bfd;
    color: #ffffff;
}
QPushButton#btn_export:hover {
    background-color: #388bfd;
}

/* ---- Labels ---- */
QLabel {
    color: #8b949e;
    font-size: 11px;
    font-weight: 600;
    letter-spacing: 0.5px;
}
QLabel#section_label {
    color: #8b949e;
    text-transform: uppercase;
    padding: 4px 0;
}
QLabel#value_label {
    color: #e6edf3;
    font-size: 13px;
    font-weight: 400;
}

/* ---- Inputs ---- */
QLineEdit, QSpinBox, QDoubleSpinBox {
    background-color: #0d1117;
    color: #e6edf3;
    border: 1px solid #30363d;
    border-radius: 6px;
    padding: 5px 8px;
    selection-background-color: #1f6feb;
}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus {
    border-color: #1f6feb;
}
QSpinBox::up-button, QSpinBox::down-button,
QDoubleSpinBox::up-button, QDoubleSpinBox::down-button {
    background-color: #21262d;
    border: none;
    width: 16px;
}

/* ---- List ---- */
QListWidget {
    background-color: #0d1117;
    border: 1px solid #21262d;
    border-radius: 6px;
    color: #e6edf3;
    padding: 2px;
}
QListWidget::item {
    padding: 4px 6px;
    border-radius: 4px;
}
QListWidget::item:selected {
    background-color: #1f6feb;
    color: #ffffff;
}
QListWidget::item:hover {
    background-color: #21262d;
}

/* ---- Progress bar ---- */
QProgressBar {
    background-color: #21262d;
    border: 1px solid #30363d;
    border-radius: 4px;
    text-align: center;
    color: #e6edf3;
    font-size: 11px;
    height: 16px;
}
QProgressBar::chunk {
    background-color: #238636;
    border-radius: 3px;
}

/* ---- Tabs ---- */
QTabWidget::pane {
    border: 1px solid #21262d;
    border-radius: 0 6px 6px 6px;
    background-color: #0d1117;
}
QTabBar::tab {
    background-color: #161b22;
    color: #8b949e;
    border: 1px solid #21262d;
    border-bottom: none;
    padding: 8px 18px;
    border-radius: 6px 6px 0 0;
    font-weight: 500;
    margin-right: 2px;
}
QTabBar::tab:selected {
    background-color: #0d1117;
    color: #e6edf3;
    border-bottom: 2px solid #238636;
}
QTabBar::tab:hover:!selected {
    background-color: #21262d;
    color: #e6edf3;
}

/* ---- Table ---- */
QTableWidget {
    background-color: #0d1117;
    gridline-color: #21262d;
    border: none;
    color: #e6edf3;
    selection-background-color: #1f6feb33;
}
QHeaderView::section {
    background-color: #161b22;
    color: #8b949e;
    border: none;
    border-bottom: 1px solid #21262d;
    padding: 6px 8px;
    font-size: 11px;
    font-weight: 600;
    letter-spacing: 0.5px;
}
QTableWidget::item:selected {
    background-color: #1f6feb44;
    color: #e6edf3;
}
QTableWidget::item:alternate {
    background-color: #0f1419;
}

/* ---- TextEdit (Sequence Viewer) ---- */
QTextEdit {
    background-color: #0d1117;
    color: #e6edf3;
    border: 1px solid #21262d;
    border-radius: 6px;
    font-family: 'Cascadia Code', 'Fira Code', 'Consolas', monospace;
    font-size: 12px;
    padding: 8px;
}

/* ---- Scrollbars ---- */
QScrollBar:vertical {
    background: #0d1117;
    width: 8px;
    margin: 0;
}
QScrollBar::handle:vertical {
    background: #30363d;
    border-radius: 4px;
    min-height: 20px;
}
QScrollBar::handle:vertical:hover {
    background: #484f58;
}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
    height: 0;
}
QScrollBar:horizontal {
    background: #0d1117;
    height: 8px;
}
QScrollBar::handle:horizontal {
    background: #30363d;
    border-radius: 4px;
    min-width: 20px;
}
QScrollBar::handle:horizontal:hover {
    background: #484f58;
}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {
    width: 0;
}

/* ---- Status bar ---- */
QStatusBar {
    background-color: #161b22;
    color: #8b949e;
    border-top: 1px solid #21262d;
    font-size: 11px;
}

/* ---- Separator ---- */
QFrame[frameShape="4"], QFrame[frameShape="5"] {
    color: #21262d;
}
"""


# ===========================================================================
# SIDEBAR WIDGET
# ===========================================================================

class SidebarWidget(QWidget):
    """Left-hand control panel."""

    analyseRequested = pyqtSignal()
    refreshDashboard = pyqtSignal()
    exportCSV        = pyqtSignal()
    exportExcel      = pyqtSignal()
    searchSequence   = pyqtSignal(str)           # search term
    highlightMotifRequested = pyqtSignal(str)   # motif term

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("sidebar")
        self._build_ui()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(8)

        # ---- App title ----
        title = QLabel("GENOME\nANALYSIS SUITE")
        title.setStyleSheet(
            "color: #e6edf3; font-size: 15px; font-weight: 700; "
            "letter-spacing: 1.5px; line-height: 1.4;"
        )
        title.setAlignment(Qt.AlignCenter)
        layout.addWidget(title)

        layout.addWidget(self._sep())

        # ---- File section ----
        layout.addWidget(self._sec_label("FILES"))

        self.btn_open = QPushButton("⊕  Load Files")
        self.btn_open.setToolTip("Select FASTA or FASTQ files")
        layout.addWidget(self.btn_open)

        self.file_list = QListWidget()
        self.file_list.setMaximumHeight(120)
        self.file_list.setToolTip("Loaded files")
        layout.addWidget(self.file_list)

        self.btn_clear_files = QPushButton("✕  Clear Files")
        self.btn_clear_files.setToolTip("Remove all loaded files")
        layout.addWidget(self.btn_clear_files)

        layout.addWidget(self._sep())

        # ---- Filters ----
        layout.addWidget(self._sec_label("FILTERS"))

        layout.addWidget(self._field_label("Min. Sequence Length"))
        self.spin_min_len = QSpinBox()
        self.spin_min_len.setRange(0, 10_000_000)
        self.spin_min_len.setValue(0)
        self.spin_min_len.setSuffix(" bp")
        layout.addWidget(self.spin_min_len)

        layout.addWidget(self._field_label("Min. GC Content (%)"))
        self.spin_min_gc = QDoubleSpinBox()
        self.spin_min_gc.setRange(0.0, 100.0)
        self.spin_min_gc.setValue(0.0)
        self.spin_min_gc.setSingleStep(1.0)
        self.spin_min_gc.setSuffix(" %")
        layout.addWidget(self.spin_min_gc)

        layout.addWidget(self._field_label("Max. GC Content (%)"))
        self.spin_max_gc = QDoubleSpinBox()
        self.spin_max_gc.setRange(0.0, 100.0)
        self.spin_max_gc.setValue(100.0)
        self.spin_max_gc.setSingleStep(1.0)
        self.spin_max_gc.setSuffix(" %")
        layout.addWidget(self.spin_max_gc)

        layout.addWidget(self._sep())

        # ---- Motif ----
        layout.addWidget(self._sec_label("MOTIF SEARCH"))

        self.motif_input = QLineEdit()
        self.motif_input.setPlaceholderText("e.g. ATGC")
        self.motif_input.setClearButtonEnabled(True)
        layout.addWidget(self.motif_input)

        layout.addWidget(self._sep())

        # ---- Analyse button ----
        self.btn_analyse = QPushButton("▶  Analyse")
        self.btn_analyse.setObjectName("btn_primary")
        self.btn_analyse.clicked.connect(self.analyseRequested)
        layout.addWidget(self.btn_analyse)

        # ---- Progress ----
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        layout.addWidget(self.progress_bar)

        self.status_label = QLabel("")
        self.status_label.setObjectName("value_label")
        self.status_label.setWordWrap(True)
        self.status_label.setStyleSheet("color: #8b949e; font-size: 11px;")
        layout.addWidget(self.status_label)

        layout.addWidget(self._sep())

        # ---- Dashboard refresh ----
        self.btn_refresh_dash = QPushButton("⟳  Refresh Dashboard")
        self.btn_refresh_dash.clicked.connect(self.refreshDashboard)
        layout.addWidget(self.btn_refresh_dash)

        layout.addWidget(self._sep())

        # ---- Search & Highlight ----
        layout.addWidget(self._sec_label("SEARCH & HIGHLIGHT"))
        
        self.search_id_input = QLineEdit()
        self.search_id_input.setPlaceholderText("Search by Sequence ID")
        self.search_id_input.setClearButtonEnabled(True)
        layout.addWidget(self.search_id_input)
        
        btn_search_id = QPushButton("🔍  Jump to Sequence")
        btn_search_id.clicked.connect(self.searchSequenceID)
        layout.addWidget(btn_search_id)
        
        layout.addWidget(self._sep())
        
        self.highlight_motif_input = QLineEdit()
        self.highlight_motif_input.setPlaceholderText("Motif to highlight (e.g. ATG)")
        self.highlight_motif_input.setClearButtonEnabled(True)
        layout.addWidget(self.highlight_motif_input)
        
        self.btn_highlight = QPushButton("✨  Highlight in Sequence")
        self.btn_highlight.clicked.connect(self._on_highlight_button_clicked)
        layout.addWidget(self.btn_highlight)

        layout.addWidget(self._sep())

        # ---- Export ----
        layout.addWidget(self._sec_label("EXPORT"))
        self.btn_export_csv = QPushButton("⬇  Export CSV")
        self.btn_export_csv.setObjectName("btn_export")
        self.btn_export_csv.clicked.connect(self.exportCSV)
        layout.addWidget(self.btn_export_csv)

        self.btn_export_xlsx = QPushButton("⬇  Export Excel")
        self.btn_export_xlsx.setObjectName("btn_export")
        self.btn_export_xlsx.clicked.connect(self.exportExcel)
        layout.addWidget(self.btn_export_xlsx)

        layout.addStretch()

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------
    @staticmethod
    def _sep() -> QFrame:
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        line.setFrameShadow(QFrame.Sunken)
        return line

    @staticmethod
    def _sec_label(text: str) -> QLabel:
        lbl = QLabel(text)
        lbl.setObjectName("section_label")
        lbl.setStyleSheet(
            "color: #8b949e; font-size: 10px; font-weight: 700; "
            "letter-spacing: 1.5px;"
        )
        return lbl

    @staticmethod
    def _field_label(text: str) -> QLabel:
        lbl = QLabel(text)
        lbl.setStyleSheet("color: #8b949e; font-size: 11px;")
        return lbl

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------
    def set_progress(self, value: int, message: str = ""):
        self.progress_bar.setValue(value)
        if message:
            self.status_label.setText(message)

    def set_busy(self, busy: bool):
        self.btn_analyse.setEnabled(not busy)
        self.btn_open.setEnabled(not busy)

    @property
    def file_paths(self) -> List[str]:
        return [
            self.file_list.item(i).data(Qt.UserRole)
            for i in range(self.file_list.count())
        ]

    def add_files(self, paths: List[str]):
        existing = set(self.file_paths)
        for p in paths:
            if p not in existing:
                item = QListWidgetItem(os.path.basename(p))
                item.setData(Qt.UserRole, p)
                item.setToolTip(p)
                self.file_list.addItem(item)

    def clear_files(self):
        self.file_list.clear()

    @property
    def motif(self) -> str:
        return self.motif_input.text().strip()

    @property
    def min_length(self) -> int:
        return self.spin_min_len.value()

    @property
    def min_gc(self) -> float:
        return self.spin_min_gc.value()

    @property
    def max_gc(self) -> float:
        return self.spin_max_gc.value()

    def searchSequenceID(self):
        """Emit signal to search for sequence by ID."""
        search_term = self.search_id_input.text().strip()
        if search_term:
            self.searchSequence.emit(search_term)

    def _on_highlight_button_clicked(self):
        """Emit signal to highlight motif in displayed sequence."""
        motif_term = self.highlight_motif_input.text().strip()
        if motif_term:
            self.highlightMotifRequested.emit(motif_term)


# ===========================================================================
# RESULTS TABLE WIDGET
# ===========================================================================

class ResultsTableWidget(QWidget):
    """Tab 1: searchable results table."""

    rowSelected = pyqtSignal(object)    # emits AnalysisResult

    _COLUMNS = ["ID", "File", "Length (bp)", "GC Content (%)", "Motif Hits"]

    def __init__(self, parent=None):
        super().__init__(parent)
        self._results: List[AnalysisResult] = []
        self._row_map: Dict[int, AnalysisResult] = {}   # table row → result
        self._build_ui()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(8)

        # Search bar
        search_row = QHBoxLayout()
        search_lbl = QLabel("Search:")
        search_lbl.setStyleSheet("color: #8b949e;")
        self.search_box = QLineEdit()
        self.search_box.setPlaceholderText("Filter by ID, file, length, GC…")
        self.search_box.setClearButtonEnabled(True)
        self.search_box.textChanged.connect(self._apply_filter)
        search_row.addWidget(search_lbl)
        search_row.addWidget(self.search_box)
        layout.addLayout(search_row)

        # Table
        self.table = QTableWidget(0, len(self._COLUMNS))
        self.table.setHorizontalHeaderLabels(self._COLUMNS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Interactive)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setSortingEnabled(True)
        self.table.itemSelectionChanged.connect(self._on_row_changed)
        layout.addWidget(self.table)

        # Count label
        self.count_label = QLabel("0 sequences")
        self.count_label.setStyleSheet("color: #8b949e; font-size: 11px;")
        layout.addWidget(self.count_label)

    def load_results(self, results: List[AnalysisResult]):
        self._results = results
        self._populate(results)

    def _populate(self, results: List[AnalysisResult]):
        self.table.setSortingEnabled(False)
        self.table.setRowCount(0)
        self._row_map.clear()

        for row_idx, res in enumerate(results):
            self.table.insertRow(row_idx)
            self._row_map[row_idx] = res

            motif_str = str(len(res.motif_positions)) if res.motif_positions else "0"

            items = [
                QTableWidgetItem(res.record.seq_id),
                QTableWidgetItem(res.record.source_file),
                self._num_item(res.length),
                self._num_item(round(res.gc_content, 2)),
                self._num_item(len(res.motif_positions)),
            ]
            for col, item in enumerate(items):
                item.setTextAlignment(Qt.AlignVCenter | Qt.AlignLeft)
                self.table.setItem(row_idx, col, item)

        self.table.setSortingEnabled(True)
        self.count_label.setText(f"{len(results)} sequences")

    @staticmethod
    def _num_item(value) -> QTableWidgetItem:
        item = QTableWidgetItem()
        item.setData(Qt.DisplayRole, value)
        return item

    def _apply_filter(self, text: str):
        text = text.lower()
        if not text:
            self._populate(self._results)
            return
        filtered = [
            r for r in self._results
            if (text in r.record.seq_id.lower()
                or text in r.record.source_file.lower()
                or text in str(r.length)
                or text in f"{r.gc_content:.2f}")
        ]
        self._populate(filtered)

    def _on_row_changed(self):
        row = self.table.currentRow()
        res = self._row_map.get(row)
        if res:
            self.rowSelected.emit(res)

    def clear(self):
        self._results.clear()
        self._row_map.clear()
        self.table.setRowCount(0)
        self.count_label.setText("0 sequences")

    def jump_to_sequence_id(self, seq_id: str) -> bool:
        """Jump to and select row with matching sequence ID. Returns True if found."""
        seq_id_lower = seq_id.lower()
        for row_idx, result in self._row_map.items():
            if result.record.seq_id.lower() == seq_id_lower:
                self.table.setCurrentCell(row_idx, 0)
                self.table.scrollToItem(self.table.item(row_idx, 0), QAbstractItemView.EnsureVisible)
                self._on_row_changed()
                return True
        return False


# ===========================================================================
# SEQUENCE VIEWER WIDGET
# ===========================================================================

class SequenceViewerWidget(QWidget):
    """Tab 3: detailed sequence view for the selected result."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._current_result: Optional[AnalysisResult] = None
        self._current_highlight_motif: str = ""
        self._build_ui()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(8)

        # Metadata row
        meta_row = QHBoxLayout()
        self._meta_labels: Dict[str, QLabel] = {}
        for key in ("ID", "File", "Length", "GC Content", "Type"):
            col = QVBoxLayout()
            col.setSpacing(2)
            header = QLabel(key.upper())
            header.setStyleSheet(
                "color: #8b949e; font-size: 10px; font-weight: 700; "
                "letter-spacing: 1px;"
            )
            value = QLabel("—")
            value.setObjectName("value_label")
            value.setStyleSheet("color: #e6edf3; font-size: 13px;")
            col.addWidget(header)
            col.addWidget(value)
            meta_row.addLayout(col)
            self._meta_labels[key] = value
        layout.addLayout(meta_row)

        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        layout.addWidget(line)

        # Sequence panels
        for title, attr in (
            ("Original Sequence", "_seq_box"),
            ("Reverse Complement", "_rc_box"),
            ("Protein Translation", "_prot_box"),
            ("Motif Positions (1-based)", "_motif_box"),
        ):
            lbl = QLabel(title)
            lbl.setStyleSheet(
                "color: #58a6ff; font-size: 11px; font-weight: 600; "
                "letter-spacing: 0.5px; margin-top: 4px;"
            )
            layout.addWidget(lbl)
            box = QTextEdit()
            box.setReadOnly(True)
            box.setMaximumHeight(90)
            setattr(self, attr, box)
            layout.addWidget(box)

        layout.addStretch()

    def _highlight_text(self, text: str, motif: str) -> str:
        """Highlight all occurrences of motif in text with HTML."""
        if not motif or not text:
            return text
        
        motif_upper = motif.upper()
        text_upper = text.upper()
        highlighted = text
        
        # Count matches first
        match_count = text_upper.count(motif_upper)
        
        if match_count == 0:
            return text
        
        # Replace all occurrences with highlighted version
        import re
        # Use regex for case-insensitive replacement
        pattern = re.compile(re.escape(motif), re.IGNORECASE)
        highlighted = pattern.sub(
            lambda m: f"<span style='background-color: #FFD700; color: #000000; font-weight: bold;'>{m.group()}</span>",
            text
        )
        
        return f"<pre style='white-space: pre-wrap; word-wrap: break-word;'>{highlighted}</pre>"

    def display(self, result: AnalysisResult, highlight_motif: str = ""):
        """Display sequence result with optional motif highlighting."""
        self._current_result = result
        self._current_highlight_motif = highlight_motif
        
        r = result.record
        self._meta_labels["ID"].setText(r.seq_id)
        self._meta_labels["File"].setText(r.source_file)
        self._meta_labels["Length"].setText(f"{result.length:,} bp")
        self._meta_labels["GC Content"].setText(f"{result.gc_content:.2f} %")
        self._meta_labels["Type"].setText(r.file_type)

        # Display original sequence with highlighting if needed
        if highlight_motif:
            self._seq_box.setHtml(self._highlight_text(r.sequence, highlight_motif))
        else:
            self._seq_box.setPlainText(r.sequence)
        
        # Display reverse complement with highlighting if needed
        if highlight_motif:
            self._rc_box.setHtml(self._highlight_text(result.reverse_complement, highlight_motif))
        else:
            self._rc_box.setPlainText(result.reverse_complement)
        
        self._prot_box.setPlainText(result.protein_sequence)
        
        if result.motif_positions:
            self._motif_box.setPlainText(
                ", ".join(str(p) for p in result.motif_positions)
                + f"  [{len(result.motif_positions)} hit(s)]"
            )
        else:
            self._motif_box.setPlainText("No motif hits")

    def clear(self):
        self._current_result = None
        self._current_highlight_motif = ""
        for attr in ("_seq_box", "_rc_box", "_prot_box", "_motif_box"):
            getattr(self, attr).clear()
        for lbl in self._meta_labels.values():
            lbl.setText("—")

    def highlight_motif(self, motif: str):
        """Re-display current result with motif highlighted."""
        if self._current_result:
            self.display(self._current_result, motif)


# ===========================================================================
# ANALYTICS DASHBOARD WIDGET
# ===========================================================================

class DashboardWidget(QWidget):
    """Tab 2: Plotly dashboard embedded via QWebEngineView."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._results: List[AnalysisResult] = []
        self._tmp_path: Optional[str] = None
        self._build_ui()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        if not HAS_WEBENGINE or not HAS_PLOTLY:
            msg = QLabel(
                "Analytics Dashboard requires:\n"
                "  • PyQtWebEngine  (pip install PyQtWebEngine)\n"
                "  • plotly         (pip install plotly)"
            )
            msg.setAlignment(Qt.AlignCenter)
            msg.setStyleSheet("color: #8b949e; font-size: 14px;")
            layout.addWidget(msg)
            self.web_view = None
            return

        self.web_view = QWebEngineView()
        self.web_view.setStyleSheet("background: #0d1117;")
        layout.addWidget(self.web_view)

    def load_results(self, results: List[AnalysisResult]):
        self._results = results
        self.refresh()

    def refresh(self):
        if not self.web_view or not self._results:
            return
        self._render_charts()

    def _render_charts(self):
        results = self._results
        lengths  = [r.length      for r in results]
        gc_vals  = [r.gc_content  for r in results]
        ids      = [r.record.seq_id for r in results]

        fig = make_subplots(
            rows=2, cols=2,
            subplot_titles=(
                "Sequence Length Distribution",
                "GC Content Distribution",
                "Length vs GC Content",
                "",
            ),
            specs=[[{}, {}], [{"colspan": 2}, None]],
        )

        # Length histogram
        fig.add_trace(
            go.Histogram(
                x=lengths, name="Length",
                marker_color="#238636",
                opacity=0.85,
            ),
            row=1, col=1,
        )

        # GC histogram
        fig.add_trace(
            go.Histogram(
                x=gc_vals, name="GC %",
                marker_color="#1f6feb",
                opacity=0.85,
            ),
            row=1, col=2,
        )

        # Scatter
        fig.add_trace(
            go.Scatter(
                x=lengths,
                y=gc_vals,
                mode="markers",
                text=ids,
                marker=dict(
                    color=gc_vals,
                    colorscale="Viridis",
                    showscale=True,
                    size=8,
                    opacity=0.8,
                    colorbar=dict(title="GC %"),
                ),
                name="Length vs GC",
            ),
            row=2, col=1,
        )

        fig.update_layout(
            template="plotly_dark",
            paper_bgcolor="#0d1117",
            plot_bgcolor="#161b22",
            font=dict(family="Segoe UI, sans-serif", color="#e6edf3"),
            showlegend=False,
            margin=dict(l=40, r=40, t=60, b=40),
            height=600,
        )
        fig.update_xaxes(gridcolor="#21262d", zerolinecolor="#21262d")
        fig.update_yaxes(gridcolor="#21262d", zerolinecolor="#21262d")

        # Write to temp file
        html = fig.to_html(include_plotlyjs=True, full_html=True)
        # Fix QtWebEngine CSS bug
        html = html.replace(":focus-visible", ":focus")

        if self._tmp_path:
            try:
                os.unlink(self._tmp_path)
            except OSError:
                pass

        fd, self._tmp_path = tempfile.mkstemp(suffix=".html")
        with os.fdopen(fd, 'w', encoding='utf-8') as f:
            f.write(html)

        self.web_view.load(QUrl.fromLocalFile(self._tmp_path))

    def clear(self):
        self._results.clear()
        if self.web_view:
            self.web_view.setHtml(
                "<html><body style='background:#0d1117; color:#8b949e; "
                "display:flex; align-items:center; justify-content:center; "
                "height:100vh; font-family:sans-serif; font-size:14px;'>"
                "No data to display.</body></html>"
            )


# ===========================================================================
# MAIN WINDOW
# ===========================================================================

class MainWindow(QMainWindow):
    """Top-level application window."""

    def __init__(self):
        super().__init__()
        self.setWindowTitle("Genome Analysis Suite")
        self.setWindowIcon(make_dna_icon())
        self.resize(1280, 820)

        self._results: List[AnalysisResult] = []
        self._thread: Optional[QThread] = None
        self._worker: Optional[AnalysisWorker] = None

        self._build_ui()
        self._connect_signals()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------
    def _build_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        root_layout = QHBoxLayout(central)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)

        splitter = QSplitter(Qt.Horizontal)
        root_layout.addWidget(splitter)

        # Sidebar
        self.sidebar = SidebarWidget()
        splitter.addWidget(self.sidebar)

        # Main content
        content = QWidget()
        content_layout = QVBoxLayout(content)
        content_layout.setContentsMargins(0, 0, 0, 0)

        self.tabs = QTabWidget()
        self.results_tab  = ResultsTableWidget()
        self.dash_tab     = DashboardWidget()
        self.viewer_tab   = SequenceViewerWidget()

        self.tabs.addTab(self.results_tab, "  Results Table  ")
        self.tabs.addTab(self.dash_tab,    "  Analytics Dashboard  ")
        self.tabs.addTab(self.viewer_tab,  "  Sequence Viewer  ")
        content_layout.addWidget(self.tabs)
        splitter.addWidget(content)

        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([240, 1040])

        # Status bar
        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self.status_bar.showMessage("Ready  —  Load FASTA/FASTQ files to begin.")

    # ------------------------------------------------------------------
    # Signal connections
    # ------------------------------------------------------------------
    def _connect_signals(self):
        sb = self.sidebar
        sb.btn_open.clicked.connect(self._on_open_files)
        sb.btn_clear_files.clicked.connect(self._on_clear_files)
        sb.analyseRequested.connect(self._on_analyse)
        sb.refreshDashboard.connect(self._on_refresh_dashboard)
        sb.exportCSV.connect(self._on_export_csv)
        sb.exportExcel.connect(self._on_export_excel)
        sb.searchSequence.connect(self._on_search_sequence)
        sb.highlightMotifRequested.connect(self._on_highlight_motif)

        self.results_tab.rowSelected.connect(self._on_row_selected)

    # ------------------------------------------------------------------
    # File handling
    # ------------------------------------------------------------------
    def _on_open_files(self):
        paths, _ = QFileDialog.getOpenFileNames(
            self,
            "Open Sequence Files",
            "",
            "Sequence Files (*.fasta *.fa *.fna *.fastq *.fq);;"
            "FASTA (*.fasta *.fa *.fna);;"
            "FASTQ (*.fastq *.fq);;"
            "All Files (*.*)",
        )
        if paths:
            self.sidebar.add_files(paths)
            self.status_bar.showMessage(f"Loaded {len(paths)} file(s). Click Analyse to proceed.")

    def _on_clear_files(self):
        self.sidebar.clear_files()
        self._results.clear()
        self.results_tab.clear()
        self.dash_tab.clear()
        self.viewer_tab.clear()
        self.status_bar.showMessage("Files cleared.")

    # ------------------------------------------------------------------
    # Analysis
    # ------------------------------------------------------------------
    def _on_analyse(self):
        paths = self.sidebar.file_paths
        if not paths:
            QMessageBox.warning(self, "No Files", "Please load at least one FASTA/FASTQ file.")
            return

        if self._thread and self._thread.isRunning():
            QMessageBox.information(self, "Busy", "Analysis already running.")
            return

        self.sidebar.set_busy(True)
        self.sidebar.set_progress(0, "Starting…")
        self.status_bar.showMessage("Analysing…")

        self._thread = QThread()
        self._worker = AnalysisWorker(
            file_paths=paths,
            motif=self.sidebar.motif,
            min_length=self.sidebar.min_length,
            min_gc=self.sidebar.min_gc,
            max_gc=self.sidebar.max_gc,
        )
        self._worker.moveToThread(self._thread)

        self._thread.started.connect(self._worker.run)
        self._worker.progress.connect(self._on_progress)
        self._worker.finished.connect(self._on_finished)
        self._worker.error.connect(self._on_worker_error)
        self._worker.finished.connect(self._thread.quit)
        self._worker.error.connect(self._thread.quit)
        self._thread.finished.connect(self._cleanup_thread)

        self._thread.start()

    @pyqtSlot(int, str)
    def _on_progress(self, value: int, message: str):
        self.sidebar.set_progress(value, message)
        self.status_bar.showMessage(message)

    @pyqtSlot(list)
    def _on_finished(self, results: List[AnalysisResult]):
        self._results = results
        self.sidebar.set_busy(False)
        self.sidebar.set_progress(100, f"Done — {len(results)} sequences")

        if not results:
            QMessageBox.information(
                self, "No Results",
                "No sequences passed the current filters.\n"
                "Try adjusting the minimum length or GC content range."
            )
            self.status_bar.showMessage("Analysis complete — no results matched filters.")
            return

        self.results_tab.load_results(results)
        self.dash_tab.load_results(results)
        self.status_bar.showMessage(
            f"Analysis complete — {len(results)} sequences. "
            "Select a row to view details."
        )

    @pyqtSlot(str)
    def _on_worker_error(self, message: str):
        self.sidebar.set_busy(False)
        if message.startswith("WARNINGS:"):
            # Non-fatal warnings
            QMessageBox.warning(self, "Parse Warnings", message[9:].strip())
        else:
            QMessageBox.critical(self, "Analysis Error", message)
            self.status_bar.showMessage("Error during analysis.")
            self.sidebar.set_progress(0, "")

    def _cleanup_thread(self):
        if self._thread:
            self._thread.deleteLater()
            self._thread = None
        if self._worker:
            self._worker.deleteLater()
            self._worker = None

    # ------------------------------------------------------------------
    # Dashboard
    # ------------------------------------------------------------------
    def _on_refresh_dashboard(self):
        if not self._results:
            QMessageBox.information(self, "No Data", "Run an analysis first.")
            return
        self.dash_tab.load_results(self._results)
        self.tabs.setCurrentWidget(self.dash_tab)

    # ------------------------------------------------------------------
    # Row selection → sequence viewer
    # ------------------------------------------------------------------
    @pyqtSlot(object)
    def _on_row_selected(self, result: AnalysisResult):
        self.viewer_tab.display(result)
        self.tabs.setCurrentWidget(self.viewer_tab)

    # ------------------------------------------------------------------
    # Search & Highlight
    # ------------------------------------------------------------------
    @pyqtSlot(str)
    def _on_search_sequence(self, seq_id: str):
        """Jump to sequence with matching ID in results table."""
        if not self._results:
            QMessageBox.information(self, "No Data", "Run an analysis first.")
            return
        
        found = self.results_tab.jump_to_sequence_id(seq_id)
        if found:
            self.status_bar.showMessage(f"Found sequence: {seq_id}")
            self.tabs.setCurrentWidget(self.results_tab)
        else:
            QMessageBox.information(
                self, "Not Found",
                f"Sequence ID '{seq_id}' not found in results.\n"
                "Please check the spelling and try again."
            )

    @pyqtSlot(str)
    def _on_highlight_motif(self, motif: str):
        """Highlight motif in currently displayed sequence."""
        if not self._results:
            QMessageBox.information(self, "No Data", "Run an analysis first.")
            return
        
        # Validate motif
        ok, msg = BioinformaticsEngine.validate_sequence(motif)
        if not ok:
            QMessageBox.warning(
                self, "Invalid Motif",
                f"Motif validation failed:\n{msg}"
            )
            return
        
        # Update current viewer to highlight
        self.viewer_tab.highlight_motif(motif)
        self.status_bar.showMessage(f"Highlighting motif: {motif.upper()}")
        self.tabs.setCurrentWidget(self.viewer_tab)

    # ------------------------------------------------------------------
    # Export
    # ------------------------------------------------------------------
    def _export_rows(self) -> List[Dict]:
        return [
            {
                "ID": r.record.seq_id,
                "File": r.record.source_file,
                "Type": r.record.file_type,
                "Length (bp)": r.length,
                "GC Content (%)": round(r.gc_content, 4),
                "Motif Positions": "; ".join(str(p) for p in r.motif_positions),
                "Protein Sequence": r.protein_sequence,
                "Reverse Complement": r.reverse_complement,
            }
            for r in self._results
        ]

    def _export_basic_rows(self) -> List[Dict]:
        """Export only required fields: ID, Length, GC Content."""
        return [
            {
                "Sequence ID": r.record.seq_id,
                "Length (bp)": r.length,
                "GC Content (%)": round(r.gc_content, 2),
            }
            for r in self._results
        ]

    def _on_export_csv(self):
        if not self._results:
            QMessageBox.information(self, "No Data", "Run an analysis first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export CSV", "results.csv", "CSV files (*.csv)"
        )
        if not path:
            return
        rows = self._export_basic_rows()
        try:
            with open(path, 'w', newline='', encoding='utf-8') as fh:
                writer = csv.DictWriter(fh, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
                
                # Add summary statistics
                fh.write("\n\n# Summary Statistics\n")
                total_sequences = len(self._results)
                avg_length = sum(r.length for r in self._results) / total_sequences if total_sequences > 0 else 0
                
                fh.write(f"Total Sequences,{total_sequences}\n")
                fh.write(f"Average Length (bp),{avg_length:.2f}\n")
                fh.write(f"Min Length (bp),{min(r.length for r in self._results) if self._results else 0}\n")
                fh.write(f"Max Length (bp),{max(r.length for r in self._results) if self._results else 0}\n")
                fh.write(f"Average GC Content (%),{sum(r.gc_content for r in self._results) / total_sequences if total_sequences > 0 else 0:.2f}\n")
                
            self.status_bar.showMessage(f"Exported {len(rows)} sequences to {path}")
            QMessageBox.information(
                self, "Export Successful",
                f"Exported {len(rows)} sequences with summary statistics to:\n{path}"
            )
        except OSError as exc:
            QMessageBox.critical(self, "Export Failed", str(exc))

    def _on_export_excel(self):
        if not self._results:
            QMessageBox.information(self, "No Data", "Run an analysis first.")
            return
        if not HAS_OPENPYXL:
            QMessageBox.warning(
                self, "Missing Library",
                "openpyxl is required for Excel export.\n\n"
                "Install it with:  pip install openpyxl"
            )
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Excel", "results.xlsx", "Excel files (*.xlsx)"
        )
        if not path:
            return
        rows = self._export_basic_rows()
        try:
            wb = openpyxl.Workbook()
            
            # Sheet 1: Results
            ws = wb.active
            ws.title = "Results"

            # Header styling
            header_fill = PatternFill("solid", fgColor="161b22")
            header_font = XlFont(bold=True, color="8B949E")
            headers = list(rows[0].keys())
            for col_idx, h in enumerate(headers, 1):
                cell = ws.cell(row=1, column=col_idx, value=h)
                cell.font = header_font
                cell.fill = header_fill
                cell.alignment = Alignment(horizontal="center")

            # Data
            for row_idx, row in enumerate(rows, 2):
                for col_idx, val in enumerate(row.values(), 1):
                    ws.cell(row=row_idx, column=col_idx, value=val)

            # Auto column width
            for col in ws.columns:
                max_len = max(
                    len(str(cell.value or "")) for cell in col
                )
                ws.column_dimensions[col[0].column_letter].width = min(max_len + 4, 60)

            # Sheet 2: Summary Statistics
            ws_summary = wb.create_sheet("Summary")
            summary_header_fill = PatternFill("solid", fgColor="238636")
            summary_header_font = XlFont(bold=True, color="ffffff")
            
            summary_data = [
                ("Metric", "Value"),
                ("Total Sequences", len(self._results)),
                ("Average Length (bp)", round(sum(r.length for r in self._results) / len(self._results), 2)),
                ("Min Length (bp)", min(r.length for r in self._results) if self._results else 0),
                ("Max Length (bp)", max(r.length for r in self._results) if self._results else 0),
                ("Average GC Content (%)", round(sum(r.gc_content for r in self._results) / len(self._results), 2)),
                ("Min GC Content (%)", round(min(r.gc_content for r in self._results), 2) if self._results else 0),
                ("Max GC Content (%)", round(max(r.gc_content for r in self._results), 2) if self._results else 0),
            ]
            
            for row_idx, (metric, value) in enumerate(summary_data, 1):
                cell_metric = ws_summary.cell(row=row_idx, column=1, value=metric)
                cell_value = ws_summary.cell(row=row_idx, column=2, value=value)
                
                if row_idx == 1:  # Header row
                    cell_metric.font = summary_header_font
                    cell_metric.fill = summary_header_fill
                    cell_metric.alignment = Alignment(horizontal="center")
                    cell_value.font = summary_header_font
                    cell_value.fill = summary_header_fill
                    cell_value.alignment = Alignment(horizontal="center")
            
            ws_summary.column_dimensions['A'].width = 25
            ws_summary.column_dimensions['B'].width = 20

            wb.save(path)
            self.status_bar.showMessage(f"Exported {len(rows)} sequences to {path}")
            QMessageBox.information(
                self, "Export Successful",
                f"Exported {len(rows)} sequences with summary statistics to:\n{path}"
            )
        except Exception as exc:
            QMessageBox.critical(self, "Export Failed", str(exc))

    # ------------------------------------------------------------------
    # Cleanup
    # ------------------------------------------------------------------
    def closeEvent(self, event):
        if self._thread and self._thread.isRunning():
            self._thread.quit()
            self._thread.wait(2000)
        # Remove temp dashboard file
        tmp = getattr(self.dash_tab, '_tmp_path', None)
        if tmp and os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass
        super().closeEvent(event)


# ===========================================================================
# ENTRY POINT
# ===========================================================================

def main():
    # Required for QtWebEngine on some platforms
    if hasattr(Qt, 'AA_EnableHighDpiScaling'):
        QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)
    if hasattr(Qt, 'AA_UseHighDpiPixmaps'):
        QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)

    app = QApplication(sys.argv)
    app.setApplicationName("Genome Analysis Suite")
    app.setApplicationVersion("1.0.0")
    app.setOrganizationName("BioLab")
    app.setStyleSheet(DARK_STYLE)

    window = MainWindow()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
