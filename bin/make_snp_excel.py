#!/usr/bin/env python3
import argparse
import csv
import re
import zipfile
from itertools import chain
from pathlib import Path
from xml.sax.saxutils import escape


LOW_DP = 10
LOW_ALT_FRACTION = 0.8


def col_name(index):
    name = ""
    while index:
        index, rem = divmod(index - 1, 26)
        name = chr(65 + rem) + name
    return name


def xlsx_cell(row, col, value, style=0, number=False):
    ref = f"{col_name(col)}{row}"
    if value is None:
        value = ""
    if number and value != "":
        return f'<c r="{ref}" s="{style}"><v>{escape(str(value))}</v></c>'
    return f'<c r="{ref}" s="{style}" t="inlineStr"><is><t>{escape(str(value))}</t></is></c>'


def write_worksheet(stream, rows, column_count, freeze_row=1):
    if column_count > 16384:
        raise ValueError("SNP matrix exceeds Excel's column limit")
    cols = "".join(
        f'<col min="{idx}" max="{idx}" width="{width}" customWidth="1"/>'
        for idx, width in enumerate([14, 10, 8, 8, 10, 10] + [24] * max(0, column_count - 6), start=1)
    )
    freeze = ""
    if freeze_row:
        freeze = (
            '<sheetViews><sheetView workbookViewId="0">'
            f'<pane ySplit="{freeze_row}" topLeftCell="A{freeze_row + 1}" '
            'activePane="bottomLeft" state="frozen"/>'
            '</sheetView></sheetViews>'
        )
    stream.write((
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'{freeze}{cols}<sheetData>'
    ).encode())
    for row_idx, row in enumerate(rows, start=1):
        if row_idx > 1048576:
            raise ValueError("SNP matrix exceeds Excel's row limit")
        cells = (xlsx_cell(row_idx, col, *cell) for col, cell in enumerate(row, start=1))
        stream.write(f'<row r="{row_idx}">{"".join(cells)}</row>'.encode())
    stream.write(f'</sheetData><autoFilter ref="A1:{col_name(column_count)}1"/></worksheet>'.encode())


def parse_gt_dp_ad(raw):
    parts = raw.split(":")
    gt = parts[0] if parts else ""
    dp = None
    ad = []
    if len(parts) > 1 and parts[1] not in ("", "."):
        try:
            dp = int(parts[1])
        except ValueError:
            dp = None
    if len(parts) > 2 and parts[2] not in ("", "."):
        for value in parts[2].split(","):
            try:
                ad.append(int(value))
            except ValueError:
                ad.append(0)
    return gt, dp, ad


def has_alt_call(gt):
    return bool(re.search(r"(^|[|/])1($|[|/])", gt))


def alt_fraction(ad):
    if len(ad) < 2:
        return None
    total = ad[0] + ad[1]
    if total == 0:
        return None
    return ad[1] / total


def matrix_rows(reader):
    for record in reader:
        chrom, pos, ref, alt, qual, filt = record[:6]
        excel_row = [
            (chrom, 0, False),
            (pos, 0, True),
            (ref, 0, False),
            (alt, 0, False),
            (qual, 0, True),
            (filt, 0, False),
        ]

        for raw in record[6:]:
            gt, dp, ad = parse_gt_dp_ad(raw)
            if not has_alt_call(gt):
                excel_row.append(("", 0, False))
                continue

            frac = alt_fraction(ad)
            low_depth = dp is None or dp < LOW_DP
            low_fraction = frac is None or frac < LOW_ALT_FRACTION
            if low_depth:
                style = 2
            elif low_fraction:
                style = 3
            else:
                style = 0
            excel_row.append((alt, style, False))

        yield excel_row


def legend_rows(sample_count, tsv_path):
    rows = [
        [("Legend", 1, False), ("", 0, False)],
        [("Blank sample cell", 0, False), ("Sample matches REF or has no ALT call at this position.", 0, False)],
        [("ALT base without fill", 0, False), ("ALT call with acceptable support.", 0, False)],
        [("ALT base with yellow fill", 2, False), (f"Low read depth: DP < {LOW_DP}.", 0, False)],
        [("ALT base in red text", 3, False), (f"Low ALT fraction: ALT fraction < {LOW_ALT_FRACTION:.2f}, with acceptable DP.", 0, False)],
        [("DP", 0, False), ("Read depth at this position.", 0, False)],
        [("ALT fraction", 0, False), ("ALT reads / (REF reads + ALT reads), calculated from AD.", 0, False)],
        [("Input TSV", 0, False), (str(tsv_path), 0, False)],
        [("Sample columns", 0, False), (str(sample_count), 0, True)],
    ]
    return rows


def styles_xml():
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="3">
    <font><sz val="11"/><name val="Calibri"/></font>
    <font><b/><sz val="11"/><name val="Calibri"/><color rgb="FFFFFFFF"/></font>
    <font><sz val="11"/><name val="Calibri"/><color rgb="FFC00000"/></font>
  </fonts>
  <fills count="3">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF1F4E78"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFFEB9C"/><bgColor indexed="64"/></patternFill></fill>
  </fills>
  <borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>
  <cellXfs count="4">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="1" borderId="0" xfId="0" applyFont="1" applyFill="1"/>
    <xf numFmtId="0" fontId="0" fillId="2" borderId="0" xfId="0" applyFill="1"/>
    <xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"/>
  </cellXfs>
</styleSheet>"""


def write_xlsx(out_path, rows, column_count, legend):
    workbook = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets>
    <sheet name="SNP matrix" sheetId="1" r:id="rId1"/>
    <sheet name="Legend" sheetId="2" r:id="rId2"/>
  </sheets>
</workbook>"""
    workbook_rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet2.xml"/>
  <Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>"""
    root_rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>"""
    content_types = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
</Types>"""

    with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", root_rels)
        zf.writestr("xl/workbook.xml", workbook)
        zf.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        zf.writestr("xl/styles.xml", styles_xml())
        with zf.open("xl/worksheets/sheet1.xml", "w", force_zip64=True) as sheet:
            write_worksheet(sheet, rows, column_count)
        with zf.open("xl/worksheets/sheet2.xml", "w") as sheet:
            write_worksheet(sheet, legend, len(legend[0]), freeze_row=0)


def main():
    parser = argparse.ArgumentParser(description="Convert SNP matrix TSV to a readable Excel table.")
    parser.add_argument("input", type=Path, help="Input SNP matrix TSV")
    parser.add_argument("output", type=Path, help="Output XLSX")
    args = parser.parse_args()

    with args.input.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        legend = legend_rows(len(header) - 6, args.input)
        rows = chain([[(value, 1, False) for value in header]], matrix_rows(reader))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        write_xlsx(args.output, rows, len(header), legend)


if __name__ == "__main__":
    main()
