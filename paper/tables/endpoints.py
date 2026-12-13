"""Render additional published endpoints and cache their arithmetic for non-Excel readers."""
from io import BytesIO
import re
from zipfile import ZipFile

from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


def add_endpoints(ws, spec):
    width = len(spec["headers"])
    for block in spec.get("blocks", []):
        top = ws.max_row + 2
        labels = [(top, block["title"], True), (top + 1, block["note"], False)]
        if block.get("footnote"):
            labels.append((top + 3 + len(block["records"]), block["footnote"], False))
        for row, value, heading in labels:
            ws.merge_cells(start_row=row, end_row=row, start_column=1, end_column=width)
            cell = ws.cell(row, 1, value)
            cell.alignment = Alignment(vertical="center", wrap_text=True)
            cell.font = Font(name="Arial", size=10, bold=heading, color="173E42")
            if heading:
                cell.fill = PatternFill("solid", fgColor="DDEDEB")
        for offset, row in enumerate([block["headers"], *block["records"]]):
            if len(row) != width:
                raise ValueError(f"Unexpected field count in {ws.title}")
            for column, value in enumerate(row, 1):
                cell = ws.cell(top + 2 + offset, column, value)
                cell.font = Font(name="Arial", size=10, bold=not offset,
                                 color="1E2E32" if offset else "FFFFFF")
                cell.fill = PatternFill("solid", fgColor=(
                    ("EDF4F3" if offset % 2 else "FFFFFF") if offset else "21575C"))
                cell.alignment = Alignment(vertical="center", wrap_text=True)
                if offset:
                    cell.number_format = block["formats"][column - 1]
    for n, height in enumerate(spec["heights"], 1):
        if height:
            ws.row_dimensions[n].height = height
    ws.page_setup.paperSize = str(spec["paper_size"])
    ws.page_setup.fitToHeight = 1
    ws.print_options.horizontalCentered = True
    ws.print_area = f"A1:{get_column_letter(width)}{ws.max_row}"


def calculated_cells(ws):
    """S1 and S8 use paired differences. S2 adds the two qualifying vote bins."""
    values = {}
    for row in ws:
        for cell in row:
            if cell.data_type != "f":
                continue
            difference = re.fullmatch(r"=([A-Z]+\d+)-([A-Z]+\d+)", cell.value)
            addition = re.fullmatch(r"=SUM\(([A-Z]+\d+):([A-Z]+\d+)\)", cell.value)
            if difference:
                a, b = difference.groups()
                value = ws[a].value - ws[b].value
            elif addition:
                a, b = addition.groups()
                value = sum(c.value for line in ws[a:b] for c in line)
            else:
                raise ValueError(f"Unsupported expression in {ws.title}!{cell.coordinate}")
            values[cell.coordinate] = value
    return values


def save_tables(book, target):
    """Retain native Excel formulas and make calculated values readable offline."""
    stream = BytesIO()
    book.save(stream)
    cache = {f"xl/worksheets/sheet{n}.xml": calculated_cells(ws)
             for n, ws in enumerate(book, 1)}
    with ZipFile(stream) as source, ZipFile(target, "w") as dest:
        for entry in source.infolist():
            data = source.read(entry.filename)
            for address, value in cache.get(entry.filename, {}).items():
                pattern = rb'(<c r="' + address.encode() + rb'"[^>]*><f>[^<]*</f>)<v(?:\s*/>|></v>)'
                data, count = re.subn(pattern, lambda m: m[1] + f"<v>{value}</v>".encode(), data)
                if count != 1:
                    raise ValueError(f"Could not cache {entry.filename} {address}")
            dest.writestr(entry, data)

