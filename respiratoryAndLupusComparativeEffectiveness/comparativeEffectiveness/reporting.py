"""reporting.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Formatting helpers, figures and the Word report for stage 07.
        format_interval()      estimate (lower, upper) with fixed decimals
        love_plot()            standardized mean differences before and after weighting
        forest_plot()          hazard ratios with 95% intervals across analyses
        cumulative_incidence_plot()  weighted Kaplan-Meier cumulative incidence by arm
        ReportBuilder          python-docx report: numbered tables and figures,
                               each with its SAP section and producing script

Expected inputs
    Result tables from data/analysisResults/.

Expected outputs
    PNG figures and a .docx report, written by stage 07.

How to run
    Not run directly. Called by stage07_reportingOutputs/produceTablesFiguresAndReport.py.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.shared import Inches, Pt


def format_interval(estimate, lower, upper, digits=2):
    if any(value is None or (isinstance(value, float) and np.isnan(value)) for value in (estimate, lower, upper)):
        return ""
    return f"{estimate:.{digits}f} ({lower:.{digits}f}, {upper:.{digits}f})"


def love_plot(balance, title, path):
    pivot = balance.pivot_table(index="covariate", columns="weighting", values="standardizedMeanDifference").abs()
    pivot = pivot.sort_values("unweighted")
    figure, axis = plt.subplots(figsize=(8, 6))
    positions = np.arange(len(pivot))
    axis.scatter(pivot["unweighted"], positions, label="Unweighted", color="#9b2c2c")
    axis.scatter(pivot["iptw"], positions, label="IPTW", color="#2b6cb0")
    axis.axvline(0.1, linestyle="--", color="grey", linewidth=1)
    axis.set_yticks(positions)
    axis.set_yticklabels(pivot.index, fontsize=8)
    axis.set_xlabel("Absolute standardized mean difference")
    axis.set_title(title, fontsize=11)
    axis.legend(loc="lower right")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def forest_plot(rows, title, path, reference_line=1.0):
    figure, axis = plt.subplots(figsize=(8, 0.45 * len(rows) + 1.2))
    positions = np.arange(len(rows))[::-1]
    axis.errorbar(rows["hazardRatio"], positions, xerr=[rows["hazardRatio"] - rows["lower"], rows["upper"] - rows["hazardRatio"]],
                  fmt="o", color="#2b6cb0", ecolor="#2b6cb0", capsize=3)
    axis.axvline(reference_line, linestyle="--", color="grey", linewidth=1)
    axis.set_yticks(positions)
    axis.set_yticklabels(rows["analysis"], fontsize=8)
    axis.set_xscale("log")
    low = min(rows["lower"].min(), reference_line) * 0.95
    high = max(rows["upper"].max(), reference_line) * 1.05
    ticks = [value for value in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0) if low <= value <= high]
    axis.set_xlim(low, high)
    axis.set_xticks(ticks)
    axis.set_xticklabels([f"{value:g}" for value in ticks])
    axis.minorticks_off()
    axis.set_xlabel("Hazard ratio (95% CI), log scale")
    axis.set_title(title, fontsize=11)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def cumulative_incidence_plot(curves, title, ylabel, path):
    figure, axis = plt.subplots(figsize=(8, 5))
    for arm, curve in curves.groupby("arm"):
        axis.step(curve["days"], 1 - curve["survival"], where="post", label=arm)
    axis.set_xlabel("Days from treatment initiation")
    axis.set_ylabel(ylabel)
    axis.set_title(title, fontsize=11)
    axis.legend()
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


class ReportBuilder:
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

    def heading(self, text):
        paragraph = self.document.add_paragraph()
        run = paragraph.add_run(text)
        run.bold = True
        run.font.size = Pt(12)

    def table(self, identifier, title, sap_section, script, frame, footnotes=()):
        self.document.add_page_break()
        self.heading(f"{identifier}. {title}")
        self.document.add_paragraph(f"SAP section {sap_section}. Produced by {script}.")
        table = self.document.add_table(rows=1, cols=len(frame.columns))
        table.style = "Light List"
        for cell, name in zip(table.rows[0].cells, frame.columns):
            cell.text = str(name)
        for _, row in frame.iterrows():
            cells = table.add_row().cells
            for cell, value in zip(cells, row):
                cell.text = "" if value is None or (isinstance(value, float) and np.isnan(value)) else str(value)
        for row in table.rows:
            for cell in row.cells:
                for paragraph in cell.paragraphs:
                    for run in paragraph.runs:
                        run.font.size = Pt(8)
        for footnote in footnotes:
            self.document.add_paragraph(footnote)

    def figure(self, identifier, title, sap_section, script, path, footnotes=()):
        self.document.add_page_break()
        self.heading(f"{identifier}. {title}")
        self.document.add_paragraph(f"SAP section {sap_section}. Produced by {script}.")
        self.document.add_picture(path, width=Inches(8))
        for footnote in footnotes:
            self.document.add_paragraph(footnote)

    def save(self, path):
        self.document.save(path)
