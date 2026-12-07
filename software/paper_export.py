"""Export the paper to Word and PDF: paper/paper.md -> paper/paper_v<N>.docx and paper/paper_v<N>.pdf.

  python software/paper_export.py 1
Needs pandoc (on PATH or in %LOCALAPPDATA%/Pandoc), python-docx and LibreOffice (soffice). The Markdown stays the
source; this only lays it out: A4 pages, 2 cm margins, figures at text width, tables with thin borders and a shaded
header row, and the long Stage 1 table in a landscape section.
"""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parent.parent
PAPER = ROOT / "paper"
BLUE = RGBColor(0x1F, 0x4E, 0x79)

LUA = r"""
function Image(el)
  el.attributes['width'] = '100%'
  return el
end
"""


def tool(name, extra):
    found = shutil.which(name)
    if found:
        return found
    for p in extra:
        if Path(p).exists():
            return str(p)
    sys.exit(f"{name} not found")


def borders(tbl):
    tblPr = tbl._tbl.tblPr
    b = OxmlElement("w:tblBorders")
    for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement(f"w:{side}")
        e.set(qn("w:val"), "single")
        e.set(qn("w:sz"), "4")
        e.set(qn("w:space"), "0")
        e.set(qn("w:color"), "7A8A99")
        b.append(e)
    tblPr.append(b)


def full_width(tbl):
    """Table across the full text width, columns sized by content (autofit)."""
    tblPr = tbl._tbl.tblPr
    for old in tblPr.findall(qn("w:tblW")) + tblPr.findall(qn("w:tblLayout")):
        tblPr.remove(old)
    w = OxmlElement("w:tblW")
    w.set(qn("w:w"), "5000")
    w.set(qn("w:type"), "pct")
    tblPr.append(w)
    lay = OxmlElement("w:tblLayout")
    lay.set(qn("w:type"), "autofit")
    tblPr.append(lay)
    grid = tbl._tbl.find(qn("w:tblGrid"))
    if grid is not None:
        for gc in grid.findall(qn("w:gridCol")):
            gc.attrib.pop(qn("w:w"), None)
    for row in tbl.rows:
        for cell in row.cells:
            tcPr = cell._tc.get_or_add_tcPr()
            for old in tcPr.findall(qn("w:tcW")):
                tcPr.remove(old)


def shade(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    s = OxmlElement("w:shd")
    s.set(qn("w:val"), "clear")
    s.set(qn("w:color"), "auto")
    s.set(qn("w:fill"), fill)
    tcPr.append(s)


def set_page(section, landscape=False):
    w, h = Cm(21.0), Cm(29.7)
    section.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    section.page_width, section.page_height = (h, w) if landscape else (w, h)
    for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(section, side, Cm(2.0))


def tidy(path):
    doc = Document(path)
    st = doc.styles
    st["Normal"].font.name = "Calibri"
    st["Normal"].font.size = Pt(11)
    for name, size in (("Title", 20), ("Heading 1", 16), ("Heading 2", 13), ("Heading 3", 11.5)):
        if name in [s.name for s in st]:
            f = st[name].font
            f.name, f.size, f.bold, f.color.rgb = "Calibri", Pt(size), True, BLUE
            st[name].paragraph_format.keep_with_next = True
    for tbl in doc.tables:
        borders(tbl)
        full_width(tbl)
        for i, row in enumerate(tbl.rows):
            for cell in row.cells:
                if i == 0:
                    shade(cell, "DCE3EA")
                for p in cell.paragraphs:
                    p.paragraph_format.space_after = Pt(0)
                    for r in p.runs:
                        r.font.size = Pt(8.5)
                        if i == 0:
                            r.bold = True
    set_page(doc.sections[0])
    # Landscape section for Appendix A (the 75-row Stage 1 table): a section break before its heading.
    body = doc.element.body
    paras = doc.paragraphs
    idx = next((i for i, p in enumerate(paras)
                if p.text.startswith("Appendix A") and p.style.name.startswith("Heading")), None)
    if idx is not None and idx > 0:
        prev = paras[idx - 1]
        pPr = prev._p.get_or_add_pPr()
        sect = OxmlElement("w:sectPr")
        pgSz = OxmlElement("w:pgSz")
        pgSz.set(qn("w:w"), str(Cm(21.0).twips))
        pgSz.set(qn("w:h"), str(Cm(29.7).twips))
        sect.append(pgSz)
        mar = OxmlElement("w:pgMar")
        for k in ("top", "right", "bottom", "left"):
            mar.set(qn(f"w:{k}"), str(Cm(2.0).twips))
        mar.set(qn("w:header"), "708")
        mar.set(qn("w:footer"), "708")
        mar.set(qn("w:gutter"), "0")
        sect.append(mar)
        pPr.append(sect)
        set_page(doc.sections[-1], landscape=True)
    doc.save(path)
    return len(doc.tables)


def main():
    v = sys.argv[1] if len(sys.argv) > 1 else "1"
    pandoc = tool("pandoc", [Path(os.environ.get("LOCALAPPDATA", "")) / "Pandoc" / "pandoc.exe"])
    soffice = tool("soffice", [r"C:\Program Files\LibreOffice\program\soffice.exe"])
    out = PAPER / f"paper_v{v}.docx"
    with tempfile.TemporaryDirectory() as td:
        lua = Path(td) / "img.lua"
        lua.write_text(LUA, encoding="utf-8")
        subprocess.run([pandoc, "paper.md", "-f", "gfm", "-o", str(out), "--lua-filter", str(lua),
                        "--resource-path", ".", "--toc=false"], cwd=PAPER, check=True)
    n = tidy(out)
    with tempfile.TemporaryDirectory() as prof:
        subprocess.run([soffice, f"-env:UserInstallation=file:///{prof.replace(os.sep, '/')}", "--headless",
                        "--convert-to", "pdf", "--outdir", str(PAPER), str(out)], check=True,
                       stdout=subprocess.DEVNULL)
    print(f"wrote {out.name} ({n} tables) and {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
