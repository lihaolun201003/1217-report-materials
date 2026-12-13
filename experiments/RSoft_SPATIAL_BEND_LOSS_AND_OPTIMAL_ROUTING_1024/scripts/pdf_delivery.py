"""Merge vector pages, resolve the registered destinations and verify every page."""
from pathlib import Path
import os,sys,json,hashlib,math
from urllib.parse import quote,unquote
import pymupdf as pdf
from fig_index import CAPTIONS
ROOT=Path(__file__).resolve().parents[1]
TMP=Path(os.environ.get('SP3D',Path.home()/'sp3d_1212'))/'tmp'/'pdfs'
REPORT=ROOT/'15_final_report'/'RESEARCH_BRIEF.pdf'
BASE='https://github.com/lihaolun201003/1217-report-materials/blob/main/experiments/'+ROOT.name+'/'
def valid_source(dest,strict):
    path=ROOT/dest
    assert path.resolve().is_relative_to(ROOT) and '\\' not in dest and not dest.startswith('/')
    if not path.is_file() and strict:raise FileNotFoundError(path)
    return path.is_file()
def load(key):return json.loads((TMP/(key+'.json')).read_text(encoding='utf8'))
def compose(preview):
    stem='trial_navigation' if preview else 'navigation'
    nav=load(stem);body=load('trial_flow' if preview else 'flow')
    sections=[[1,'1024 通道三维光波导',1],[1,'阅读目录',2],[1,'研究报告',3]]
    sections.extend([2,t,p+2] for l,t,p in body['entries'])
    idx=body['body_pages']+3
    sections.append([1,'图件索引',idx])
    navmap={1:1,2:2,3:idx}
    atlas={}
    doc=pdf.open()
    def append(key,first=0,last=-1):
        with pdf.open(TMP/(key+'.pdf')) as src:
            doc.insert_pdf(src,from_page=first,to_page=last,links=False,annots=False,widgets=False)
    append(stem,0,1)
    for t in body['sources']:append(t)
    append(stem,2,2)
    assert len(doc)==idx
    for i,title in enumerate(CAPTIONS,1):
        files=list((ROOT/'13_figures').glob(f'{i:02d}_*.pdf'))
        if preview and not files:continue
        assert len(files)==1
        with pdf.open(files[0]) as src:
            assert len(src)==1
            doc.insert_pdf(src,links=False,annots=False,widgets=False)
        atlas[i]=len(doc)
        sections.append([2,f'{i:02d}   '+title,len(doc)])
    doc.set_toc(sections,collapse=1)
    doc.set_pagemode('UseOutlines')
    doc.set_pagelayout('SinglePage')
    doc.set_page_labels([dict(startpage=0,prefix='',style='r',firstpagenum=1),
                       dict(startpage=2,prefix='',style='D',firstpagenum=1),
                       dict(startpage=idx-1,prefix='Index',style='',firstpagenum=1),
                       dict(startpage=idx,prefix='Fig. ',style='D',firstpagenum=1)])
    doc.set_metadata({'title':'1024 通道三维光波导的零交叉布线、损耗预测与光学优化',
                      'author':'1217-report-materials','subject':'1310 nm · BeamPROP · FemSIM · FullWAVE · MILP',
                      'creator':'ReportLab / Matplotlib','producer':'PyMuPDF'})
    links=0
    def go(pg,r,to,ext=False):
        nonlocal links
        anchor=pdf.Rect(*r)
        assert doc[pg-1].rect.contains(anchor)
        if ext:
            if not valid_source(to,not preview):return
            goal=dict(kind=pdf.LINK_URI,uri=BASE+quote(to,safe='/.-_'))
        else:
            if isinstance(to,int):num=atlas.get(to)
            elif to=='@body':num=2
            elif to=='@plates':num=idx
            else:assert to[0]=='@';num=int(to[1:])+2
            if preview and num is None:return
            assert 1<=num<=len(doc) and num!=pg,(pg,num,r)
            goal=dict(kind=pdf.LINK_GOTO,page=num-1,to=pdf.Point(0,0))
        doc[pg-1].insert_link({'from':anchor,**goal})
        links+=1
    for p,key,to,r,ext in nav['jumps']:go(navmap[p],r,to,ext)
    for p,key,to,r,ext in body['jumps']:go(p+2,r,to,ext)
    for i in range(1,idx-2):
        go(i+2,[39,20,220,43],'@body')
        go(i+2,[415,800,560,828],'@plates')
    for i,p in atlas.items():
        go(p,[30,8,285,39],'@plates')
    path=TMP/'joined_preview.pdf' if preview else REPORT
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.part'+str(os.getpid()))
    doc.save(tmp,garbage=4,deflate=True,deflate_fonts=True,deflate_images=True,no_new_id=True,use_objstms=1)
    doc.close()
    print('resolved',links,'size',tmp.stat().st_size,flush=True)
    test=check(tmp,preview,links)
    os.replace(tmp,path)
    if not preview:
        out=ROOT/'evidence/audit/report.json'
        out.write_text(json.dumps(test,ensure_ascii=False,indent=2)+'\n',encoding='utf-8',newline='\n')
    return test
def check(path,preview=False,expected=None):
    numbers=[];urls=set();links=0;meta=[];records=[]
    import numpy as np
    with pdf.open(path) as d:
        toc=d.get_toc();n=len(d)
        k=next(p for depth,t,p in toc if t=='图件索引')
        assert toc[0][2]==1 and toc[-1][2]==n
        assert len(toc)==n+1
        if not preview:assert n-k==len(CAPTIONS)
        dests=set()
        for i,p in enumerate(d):
            x=p.get_text()
            r=p.rect
            assert '\ufffd' not in x and len(x)>32,(i,len(x),x[:45])
            if i<k:
                assert r.width<r.height
            else:assert r.width>r.height
            for cell in p.get_text('blocks'):
                if cell[-1]!=0:continue
                assert cell[0]>-3 and cell[1]>-4 and cell[2]<r.width+3 and cell[3]<r.height+4,(i,cell[:4])
            a=p.get_pixmap(matrix=pdf.Matrix(.7,.7),colorspace=pdf.csGRAY,alpha=False)
            px=np.frombuffer(a.samples,np.uint8)
            assert px.std()>8.
            links_here=p.get_links()
            assert links_here
            for link in links_here:
                if link['kind']==pdf.LINK_GOTO:
                    assert 0<=link['page']<n and link['page']!=i,(i,link)
                    dests.add(link['page'])
                else:
                    assert link['kind']==pdf.LINK_URI and link['uri'].startswith(BASE)
                    valid_source(unquote(link['uri'][len(BASE):]),True)
                    urls.add(link['uri'])
                links+=1
            records.append(dict(page=i+1,words_or_blocks=len(p.get_text('blocks')),links=len(links_here),gray_std=round(float(px.std()),2)))
        assert set(range(1,n))<=dests
        if expected is not None:assert links==expected,(links,expected)
        out=dict(pdf_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),pages=n,body=k-3,
           vector_figures=n-k,outlines=len(toc),links=links,distinct_source_files=len(urls),pages_tested=records)
    print('verified',n,'pages',n-k,'plates',len(urls),'source links',flush=True)
    return out
if __name__=='__main__':
    if '--check' in sys.argv:
        v=check(REPORT)
        assert v==json.loads((ROOT/'evidence/audit/report.json').read_text(encoding='utf8'))
    else:compose('--preview' in sys.argv)
