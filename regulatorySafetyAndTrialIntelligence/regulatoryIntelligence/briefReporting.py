"""briefReporting.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Figures and the Word evidence brief for stage 06.
        signal_trend_plot()        lower credibility bound of the information
                                   component by quarter for selected pairs
        approval_curve_plot()      cumulative share approved by months since
                                   submission, by review pathway
        enrollment_rate_plot()     enrollment per site per month for completed
                                   phase 2 and 3 trials, by condition
        BriefBuilder               python-docx brief with numbered tables and figures

Expected inputs
    Result tables from data/analysisResults/.

Expected outputs
    PNG figures and a .docx brief, written by stage 06.

How to run
    Not run directly.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.shared import Inches, Pt


def signal_trend_plot(cumulative, pairs, path):
    figure, axis = plt.subplots(figsize=(8, 5))
    for product, term in pairs:
        rows = cumulative[(cumulative["product"] == product) & (cumulative["pt"] == term)]
        axis.plot(rows["throughQuarter"], rows["ic025"], marker="o", label=f"{product} / {term}")
    axis.axhline(0, color="grey", linestyle="--", linewidth=1)
    axis.set_ylabel("IC025 (cumulative to quarter end)")
    axis.set_xlabel("Quarter")
    axis.tick_params(axis="x", rotation=60, labelsize=8)
    axis.legend(fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def approval_curve_plot(curves, path):
    figure, axis = plt.subplots(figsize=(8, 5))
    for pathway, rows in curves.groupby("pathway"):
        axis.step(rows["months"], 1 - rows["notYetApproved"], where="post", label=pathway)
    axis.axvline(12, color="grey", linestyle=":", linewidth=1)
    axis.set_xlim(0, 48)
    axis.set_xlabel("Months from submission")
    axis.set_ylabel("Cumulative share approved")
    axis.legend()
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def enrollment_rate_plot(completed, path):
    subset = completed[completed["phase"].isin(["PHASE2", "PHASE3"])]
    order = subset.groupby("condition")["enrollmentPerSitePerMonth"].median().sort_values().index
    figure, axis = plt.subplots(figsize=(8, 6))
    axis.boxplot([subset.loc[subset["condition"] == c, "enrollmentPerSitePerMonth"].dropna() for c in order], vert=False,
                 showfliers=False)
    axis.set_yticks(np.arange(1, len(order) + 1))
    axis.set_yticklabels(order, fontsize=8)
    axis.set_xlabel("Patients enrolled per site per month (completed phase 2 and 3 trials)")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


class BriefBuilder:
    def __init__(self, title, notices):
        self.document = Document()
        section = self.document.sections[0]
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width, section.page_height = section.page_height, section.page_width
        for margin in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
            setattr(section, margin, Inches(0.7))
        self.document.add_heading(title, level=1)
        for notice in notices:
            self.document.add_paragraph(notice)

    def section_heading(self, text):
        self.document.add_heading(text, level=2)

    def paragraph(self, text):
        self.document.add_paragraph(text)

    def table(self, identifier, title, frame, note=None):
        run = self.document.add_paragraph().add_run(f"{identifier}. {title}")
        run.bold = True
        table = self.document.add_table(rows=1, cols=len(frame.columns))
        table.style = "Light List"
        for cell, name in zip(table.rows[0].cells, frame.columns):
            cell.text = str(name)
        for _, row in frame.iterrows():
            for cell, value in zip(table.add_row().cells, row):
                cell.text = "" if value is None or (isinstance(value, float) and np.isnan(value)) else str(value)
        for row in table.rows:
            for cell in row.cells:
                for paragraph in cell.paragraphs:
                    for text_run in paragraph.runs:
                        text_run.font.size = Pt(8)
        if note:
            self.document.add_paragraph(note)

    def figure(self, identifier, title, path, note=None):
        run = self.document.add_paragraph().add_run(f"{identifier}. {title}")
        run.bold = True
        self.document.add_picture(path, width=Inches(7.5))
        if note:
            self.document.add_paragraph(note)

    def save(self, path):
        self.document.save(path)
