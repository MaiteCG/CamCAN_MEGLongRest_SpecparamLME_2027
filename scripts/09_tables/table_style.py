"""Shared publication PNG style for manuscript tables; never changes source data."""

from pathlib import Path
import re
import textwrap


def _display_text(value):
    """Render scientific notation and inline bold markers in formatted cells."""
    parts = re.split(r"(\*\*[^*]+\*\*)", str(value))
    rendered = []
    for part in parts:
        bold = part.startswith("**") and part.endswith("**")
        if bold:
            part = part[2:-2]
        part = re.sub(
            r"(-?\d+(?:\.\d+)?) x 10\^(-?\d+)",
            lambda match: (("" if bold else "$") + match[1]
                           + r"\times 10^{" + match[2] + "}"
                           + ("" if bold else "$")),
            part,
        )
        rendered.append(r"$\mathbf{" + part + "}$" if bold else part)
    return "".join(rendered)


def save_table_png(rows, output_file, *, header_rows=(0,), section_rows=None,
                   column_widths=None, figure_width=12, footnote=None):
    """Save formatted rows as a 300-dpi PNG using the Supplementary S03 style.

    rows includes all headings. header_rows and section_rows are zero-based.
    Column widths are relative fractions; height scales with wrapped row content.
    Optional footnote text is placed below the table.
    Bold markers affect only rendering. Numerical values are never recomputed.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = [[str(value) for value in row] for row in rows]
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("Expected a nonempty rectangular table")
    n_columns = len(rows[0])
    if column_widths is None:
        column_widths = [1 / n_columns] * n_columns
    if len(column_widths) != n_columns or any(w <= 0 for w in column_widths):
        raise ValueError("Supply one positive width per column")
    total_width = sum(column_widths)
    column_widths = [width / total_width for width in column_widths]
    header_rows = set(header_rows)
    if section_rows is None:
        section_rows = {i for i, row in enumerate(rows)
                        if i not in header_rows and row[0] and not any(row[1:])}
    section_rows = set(section_rows)
    display_rows = []
    heights = []
    for index, row in enumerate(rows):
        display_row = []
        for column, value in enumerate(row):
            # Wrap headings and descriptive labels; keep statistical cells intact.
            if index in header_rows or column == 0:
                width = max(12, int(figure_width * column_widths[column] * 8))
                value = "\n".join(textwrap.fill(line, width=width,
                                               break_long_words=False,
                                               break_on_hyphens=False)
                                  for line in value.split("\n"))
            display_row.append(_display_text(value))
        display_rows.append(display_row)
        lines = max(cell.count("\n") + 1 for cell in display_row)
        heights.append(0.42 + 0.23 * (lines - 1))
    # Typography remains active through rendering and savefig.
    with plt.rc_context({"mathtext.fontset": "custom",
                         "mathtext.rm": "Nimbus Sans",
                         "mathtext.bf": "Nimbus Sans:bold",
                         "mathtext.cal": "Nimbus Sans",
                         "mathtext.default": "regular"}):
        plt.rcParams["font.family"] = "sans-serif"
        plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
        fig, ax = plt.subplots(figsize=(figure_width, sum(heights)))
        try:
            ax.set_axis_off()
            table = ax.table(cellText=display_rows, cellLoc="left",
                             colWidths=column_widths, bbox=[0, 0, 1, 1])
            table.auto_set_font_size(False)
            table.set_fontsize(11)
            for (row, column), cell in table.get_celld().items():
                cell.set_height(heights[row] / sum(heights))
                cell.set_linewidth(0)
                cell.PAD = 0.06
                if row in header_rows:
                    cell.set_text_props(weight="bold")
                    if row == max(header_rows):
                        cell.visible_edges = "B"
                        cell.set_linewidth(0.8)
                elif row in section_rows:
                    cell.set_facecolor("#eeeeee")
                    cell.set_text_props(weight="bold")
                elif column == 0:
                    cell.set_text_props(weight="bold")
            if footnote:
                wrapped = textwrap.fill(footnote, width=int(figure_width * 11),
                                        break_long_words=False)
                ax.text(0, -0.025, wrapped, transform=ax.transAxes,
                        ha="left", va="top", fontsize=9)
            output_file = Path(output_file)
            output_file.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(output_file, dpi=300, bbox_inches="tight",
                        pad_inches=0.15, facecolor="white")
        finally:
            plt.close(fig)
