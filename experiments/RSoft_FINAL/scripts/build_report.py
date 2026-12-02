"""Build the editable Chinese report from its frozen Markdown and figure files."""

import re
from pathlib import Path

from PIL import Image
from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE
from docx.shared import Cm, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "RSOFT_FINAL_REPORT.md"
IMAGE = re.compile(r"!\[(.+?)\]\(([^)]+)\)$")
LINK_OR_CODE = re.compile(r"(\[([^\]]+)\]\(([^)]+)\)|`([^`]+)`)")


def set_font(obj, east="Microsoft YaHei", west="Calibri"):
    obj.font.name = west
    obj._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), east)


def add_field(paragraph, instruction):
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"), instruction)
    paragraph._p.append(field)


def add_inline(paragraph, value):
    end = 0
    for match in LINK_OR_CODE.finditer(value):
        paragraph.add_run(value[end:match.start()])
        if match[4]:
            run = paragraph.add_run(match[4])
            run.font.name = "Consolas"
            run.font.size = Pt(10)
        else:
            link = OxmlElement("w:hyperlink")
            rid = paragraph.part.relate_to(match[3], RELATIONSHIP_TYPE.HYPERLINK, is_external=True)
            link.set(qn("r:id"), rid)
            run = paragraph.add_run(match[2])
            run.font.color.rgb = RGBColor.from_string("225778")
            run.underline = True
            link.append(run._r)
            paragraph._p.append(link)
        end = match.end()
    paragraph.add_run(value[end:])


def configure(doc):
    section = doc.sections[0]
    section.page_width, section.page_height = Cm(21), Cm(29.7)
    section.top_margin, section.bottom_margin = Cm(2.05), Cm(1.8)
    section.left_margin = section.right_margin = Cm(2.1)
    section.header_distance = section.footer_distance = Cm(0.8)
    section.different_first_page_header_footer = True

    styles = doc.styles
    for name, size in (("Normal", 11), ("Title", 27), ("Heading 1", 17),
                       ("Heading 2", 13), ("Caption", 9), ("Subtitle", 11)):
        style = styles[name]
        set_font(style)
        style.font.size = Pt(size)
        style.font.color.rgb = RGBColor.from_string("000000")
        border = style._element.xpath("./w:pPr/w:pBdr")
        for node in border:
            node.getparent().remove(node)
    normal = styles["Normal"].paragraph_format
    normal.line_spacing = 1.32
    normal.space_after = Pt(6)
    for name, before, after in (("Heading 1", 15, 7), ("Heading 2", 10, 5)):
        style = styles[name].paragraph_format
        style.space_before, style.space_after = Pt(before), Pt(after)
        style.keep_with_next = True
    title = styles["Title"]
    title.font.bold = True
    title.paragraph_format.space_before = Pt(22)
    title.paragraph_format.space_after = Pt(18)
    styles["Subtitle"].font.italic = False
    styles["Caption"].font.italic = False
    styles["Caption"].paragraph_format.keep_with_next = False
    styles["Caption"].paragraph_format.keep_together = True
    for name, size in (("Research Table", 9.3), ("Research Contents", 11)):
        style = styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
        style.base_style = styles["Normal"]
        set_font(style)
        style.font.size = Pt(size)
        style.paragraph_format.space_after = Pt(3)
        style.paragraph_format.line_spacing = 1.18
    header = section.header.paragraphs[0]
    header.alignment = WD_ALIGN_PARAGRAPH.LEFT
    header_run = header.add_run("1024 通道三维光波导光学仿真研究")
    set_font(header_run)
    header_run.font.size = Pt(8)
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    footer.add_run("RSoft 7 μm / 1310 nm   ·   ")
    add_field(footer, "PAGE")


def add_contents(doc, chapters):
    doc.add_heading("目录", level=1)
    split = (len(chapters) + 1) // 2
    table = doc.add_table(rows=split, cols=2)
    for i, label in enumerate(chapters):
        paragraph = table.cell(i % split, i // split).paragraphs[0]
        paragraph.style = "Research Contents"
        paragraph.add_run(label)


def add_image(doc, label, reference):
    file = ROOT / reference
    with Image.open(file) as png:
        width, height = png.size
    extent = min(16.2, 9.4 * width / height)
    image = doc.add_paragraph()
    image.alignment = WD_ALIGN_PARAGRAPH.CENTER
    image.paragraph_format.keep_with_next = True
    image.paragraph_format.space_before = Pt(4)
    image.paragraph_format.space_after = Pt(1)
    image.add_run().add_picture(str(file), width=Cm(extent))
    caption = doc.add_paragraph(label, "Caption")
    caption.alignment = WD_ALIGN_PARAGRAPH.CENTER


def add_table(doc, lines):
    split = lambda line: [v.strip() for v in line.strip().strip("|").split("|")]
    headers = split(lines[0])
    rows = [headers] + [split(line) for line in lines[2:]]
    table = doc.add_table(rows=0, cols=len(headers))
    table.style = "Table Grid"
    numeric = [item.startswith(":") is False or item.endswith(":") for item in split(lines[1])]
    for i, records in enumerate(rows):
        row = table.add_row()
        props = row._tr.get_or_add_trPr()
        props.append(OxmlElement("w:cantSplit"))
        if i == 0:
            props.append(OxmlElement("w:tblHeader"))
        for j, (cell, value) in enumerate(zip(row.cells, records)):
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            paragraph = cell.paragraphs[0]
            paragraph.style = "Research Table"
            if i and j and numeric[j] and re.match(r"^(?:−|[0-9])", value):
                paragraph.alignment = WD_ALIGN_PARAGRAPH.RIGHT
            run = paragraph.add_run(value)
            run.bold = i == 0
            if i == 0 or i % 2 == 0:
                shade = OxmlElement("w:shd")
                shade.set(qn("w:fill"), "E3ECF3" if i == 0 else "F5F7FA")
                cell._tc.get_or_add_tcPr().append(shade)
    spacer = doc.add_paragraph()
    spacer.paragraph_format.space_after = Pt(3)
    spacer.paragraph_format.line_spacing = Pt(3)


def build():
    lines = SOURCE.read_text(encoding="utf-8").splitlines()
    doc = Document()
    configure(doc)
    doc.core_properties.title = lines[0][2:]
    doc.core_properties.subject = "RSoft 光学仿真综合报告"
    doc.core_properties.keywords = "光波导, RSoft, 三维布线, 损耗, 串扰"
    chapters = [line[3:] for line in lines if line.startswith("## 第")]
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("# "):
            doc.add_paragraph(line[2:].replace("布线的光学", "布线的\n光学"), "Title")
        elif line.startswith("## "):
            if line == "## " + chapters[0]:
                add_contents(doc, chapters)
                doc.add_page_break()
            doc.add_heading(line[3:], level=1)
        elif line.startswith("### "):
            doc.add_heading(line[4:], level=2)
        elif line.startswith("|"):
            end = i + 1
            while end < len(lines) and lines[end].startswith("|"):
                end += 1
            add_table(doc, lines[i:end])
            i = end - 1
        elif match := IMAGE.fullmatch(line):
            add_image(doc, *match.groups())
        elif line:
            paragraph = doc.add_paragraph(style="Subtitle" if i < 6 else "Normal")
            add_inline(paragraph, line)
        i += 1
    doc.save(ROOT / "RSOFT_FINAL_REPORT.docx")


if __name__ == "__main__":
    build()
