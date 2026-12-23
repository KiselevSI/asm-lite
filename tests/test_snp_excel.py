import subprocess
import tempfile
import unittest
import zipfile
from pathlib import Path
from xml.etree import ElementTree

RENDERER = Path(__file__).resolve().parents[1] / "bin" / "make_snp_excel.py"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


class TestSnpExcel(unittest.TestCase):
    def test_quality_boundaries_and_legend(self):
        calls = ["0:12:12,0", ".:.:.", "1:9:9,0", "1:10:2,8",
                 "1:10:3,7", "1:.:0,8", "1:10:.", "1:10:0,0"]
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "reference.snp_matrix.tsv"
            xlsx = tsv.with_suffix(".xlsx")
            header = ["CHROM", "POS", "REF", "ALT", "QUAL", "FILTER"]
            header.extend(f"sample_{i}" for i in range(len(calls)))
            data = ["contig", "1", "C", "T", "20", ".", *calls]
            tsv.write_text("\t".join(header) + "\n" + "\t".join(data) + "\n")
            subprocess.run([RENDERER, tsv, xlsx], check=True)
            with zipfile.ZipFile(xlsx) as workbook:
                matrix = ElementTree.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
                legend = ElementTree.fromstring(workbook.read("xl/worksheets/sheet2.xml"))

        row = matrix.findall(".//s:row", NS)[1]
        cells = [(c.find("s:is/s:t", NS).text, c.get("s")) for c in list(row)[6:]]
        self.assertEqual(cells, [(None, "0"), (None, "0"), ("T", "2"), ("T", "0"),
                                 ("T", "3"), ("T", "2"), ("T", "3"), ("T", "3")])
        self.assertEqual(legend.find(".//s:c[@r='B9']/s:v", NS).text, "8")
