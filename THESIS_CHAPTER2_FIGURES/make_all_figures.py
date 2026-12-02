"""Build all Chapter 2 figures, validate exports, and assemble the overview."""
import csv
import importlib
import json
import logging
import re
import warnings
import xml.etree.ElementTree as ET

from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont
import pymupdf
from common.data_loader import ROOT, verify_baseline
from common.plot_style import export, plt, set_fonts

FIGURES = (
    (2,"光波导损耗与串扰机制示意图","解析圆弧；定性模式场；APL 87, 191107 (2005) 与 JLT 17, 1682–1692 (1999)",""),
    (4,"三维玻璃光波导布线空间及四边端口分布示意图","fslw/config.py、fslw/ports.py、inputs.py；冻结 layer_planes.json",""),
    (5,"双排16列光学接口几何结构示意图","fslw/config.py、fslw/ports.py、inputs.py；20 高度接口 Z 值",""),
    (6,"四边接口的三种基本光波导连接关系","解析直线与圆弧；inputs.py 边界定义",""),
    (7,"玻璃基板截面及20个物理布线高度分布示意图","冻结 layer_planes.json；coldstart20/model20.py",""),
    (8,"三种基本三维光波导路径形式","冻结 routes_l3d.json；crossing_stats.json；validation.json","852;856;458"),
    (9,"直波导与圆弧波导的基本几何参数","解析直线与一般角度圆弧",""),
    (10,"U型光波导连接结构及几何参数","解析 U 型闭合条件",""),
    (11,"Z型光波导连接结构及几何参数","解析 Z 型；patent_structures.py",""),
    (12,"S型组合圆弧结构及几何关系","解析 S 型；patent_structures.py",""),
    (13,"相邻侧光波导转向连接结构","直线与解析四分之一圆弧",""),
    (14,"面向不同端口连接关系的多圆弧组合结构","冻结 routes_l3d.json；patent_structures.py 6a–6d、7a–7c","2;4;233;31;836;634;947"),
    (15,"双圆弧S型光波导升降结构","冻结 process_rules.json；variable_bend_radius_1024/SPEC.md；解析双圆弧",""),
    (16,"同高度光波导间距及局部交叉约束示意图","d56/index.py 正交直线分支；冻结 process_rules.json；fslw/config.py",""),
    (17,"跨高度波导及升降结构的三维间距约束示意图","冻结 process_rules.json；解析 R15 曲线与线段最近距离",""),
)


class RejectMissingGlyph(logging.Handler):
    def emit(self, record):
        if re.search("does not have a glyph|substituting with a dummy symbol",record.getMessage()):
            raise ValueError(record.getMessage())


def inspect_export(name):
    sig="{http://www.w3.org/2000/svg}"
    svg=ET.parse(ROOT/"figures/svg"/f"{name}.svg")
    assert not list(svg.iter(sig+"image"))
    paths=len(list(svg.iter(sig+"path")))
    assert paths>0
    with pymupdf.open(ROOT/"figures/pdf"/f"{name}.pdf") as doc:
        assert len(doc)==1
        page=doc[0]
        assert not page.get_images()
        assert page.get_fonts()
        drawings=len(page.get_drawings())
        assert drawings>0
        width=page.rect.width/72*25.4
        assert abs(width-150)<.001
        assert "\ufffd" not in page.get_text()
    png=ROOT/"figures/png"/f"{name}.png"
    with Image.open(png) as picture:
        px=picture.size
        dpi=picture.info["dpi"]
        assert all(abs(v-600)<.01 for v in dpi)
        assert px[0] in (3543,3544)
        assert picture.convert("RGB").getpixel((0,0))==(255,255,255)
        image=picture.convert("RGB")
        image.thumbnail((1350,1450),Image.Resampling.LANCZOS)
        image.save(ROOT/"preview"/f"{name}.png",optimize=True)
    return dict(svg_paths=paths,pdf_vector_drawings=drawings,pdf_width_mm=width,
                raster_px=list(px),raster_dpi=list(dpi))


def overview(entries):
    """Place original PDF pages as vector forms below indexed captions."""
    from io import BytesIO
    width,height=595.28,841.89
    with pymupdf.open() as out:
        for part in range(0,len(entries),3):
            fig=plt.figure(figsize=(width/72,height/72))
            fig.text(.092,.959,"第二章插图总览",fontsize=17,ha="left",va="top")
            fig.text(.908,.954,f"{part//3+1} / 5",fontsize=9,ha="right",va="top")
            page=out.new_page(width=width,height=height)
            for j,r in enumerate(entries[part:part+3]):
                y=88+j*237
                fig.text(.092,1-(y+5)/height,f"{r['figure']}  {r['title_zh']}",
                         fontsize=10,ha="left",va="bottom")
                with pymupdf.open(ROOT/"figures/pdf"/r["pdf"]) as item:
                    page.show_pdf_page(pymupdf.Rect(54,y+14,width-54,y+231),item,0)
            buf=BytesIO()
            fig.savefig(buf,format="pdf",metadata={"CreationDate":None,"ModDate":None})
            plt.close(fig)
            with pymupdf.open(stream=buf.getvalue(),filetype="pdf") as labels:
                page.show_pdf_page(page.rect,labels,0,overlay=False)
        out.set_metadata({"title":"第二章插图总览","subject":"第三维光波导几何与物理机制"})
        out.save(ROOT/"preview/figure_overview.pdf",garbage=4,deflate=True,no_new_id=True)


def contact_sheet(entries):
    width, height=480,325
    grid=Image.new("RGB",(width*3,height*5),"white")
    ink=ImageDraw.Draw(grid)
    times=ImageFont.truetype(font_manager.findfont("Times New Roman"),22)
    song=ImageFont.truetype(font_manager.findfont("SimSun"),20)
    for i,r in enumerate(entries):
        x,y=i%3*width,i//3*height
        ink.text((x+16,y+5),r["figure"].replace("图","Fig. "),font=times,fill="#22496b")
        ink.text((x+16,y+32),r["title_zh"],font=song,fill="#20262c")
        with Image.open(ROOT/"preview"/r["png"]) as im:
            im.thumbnail((width-29,height-66),Image.Resampling.LANCZOS)
            grid.paste(im,(x+(width-im.width)//2,y+62))
    grid.save(ROOT/"preview/thumbnail_overview.png",optimize=True)


def main():
    if not __debug__:
        raise RuntimeError("Geometry assertions require Python without -O.")
    warnings.filterwarnings("error",message=r"Glyph .* missing from font")
    logging.getLogger("matplotlib").addHandler(RejectMissingGlyph())
    font_names=set_fonts()
    provenance=verify_baseline()
    (ROOT/"preview").mkdir(exist_ok=True)
    (ROOT/"validation").mkdir(exist_ok=True)
    checks, entries={},[]
    for i,title,source,ids in FIGURES:
        module=importlib.import_module("scripts.fig_2_%02d"%i)
        fig,geometry=module.build()
        name=module.NAME
        fig.canvas.draw()
        export(fig,name)
        files=inspect_export(name)
        checks[f"2-{i}"]=dict(status="PASS",geometry=geometry,exports=files)
        entries.append(dict(figure=f"图2-{i}",title_zh=title,filename=name,
                            source=source,route_ids=ids,script="scripts/fig_2_%02d.py"%i,
                            svg=name+".svg",pdf=name+".pdf",png=name+".png"))
        print(f"PASS  {name}",flush=True)
    with (ROOT/"figure_manifest.csv").open("w",encoding="utf-8-sig",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(entries[0]))
        writer.writeheader()
        writer.writerows(entries)
    overview(entries)
    with pymupdf.open(ROOT/"preview/figure_overview.pdf") as doc:
        assert len(doc)==5 and all(not page.get_images() for page in doc)
        for j,r in enumerate(entries):
            assert r["title_zh"] in doc[j//3].get_text()
    contact_sheet(entries)
    report=dict(status="PASS",figure_count=len(checks),fonts=font_names,
                frozen_baseline=provenance,figures=checks)
    (ROOT/"validation/geometry_checks.json").write_text(
        json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print("PASS  15 figures · 45 exports · 5-page overview",flush=True)


if __name__=="__main__":
    main()
