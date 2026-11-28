#!/usr/bin/env python3
"""Write several DataFrames to one formatted xlsx (bold header, frozen header row, auto column widths, wrapped names)."""
import pandas as pd
from openpyxl.styles import Font, Alignment, PatternFill


def write_xlsx(path, sheets, readme_rows):
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame(readme_rows, columns=["item", "description"]).to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets:
            df.to_excel(xw, sheet_name=name[:31], index=False)
        for ws in xw.book.worksheets:
            ws.freeze_panes = "A2"
            for c in ws[1]:
                c.font = Font(bold=True); c.fill = PatternFill("solid", fgColor="E9E8E3"); c.alignment = Alignment(wrap_text=True, vertical="top")
            for col in ws.columns:
                head = str(col[0].value or "")
                L = max([len(str(c.value)) if c.value is not None else 0 for c in col[1:200]] + [len(head) * 0.8, 6])
                w = min(L + 2, 70 if ("name" in head or "description" in head or "name" in head) else 40)
                ws.column_dimensions[col[0].column_letter].width = w
                if w >= 40:
                    for c in col[1:]:
                        c.alignment = Alignment(wrap_text=True, vertical="top")
