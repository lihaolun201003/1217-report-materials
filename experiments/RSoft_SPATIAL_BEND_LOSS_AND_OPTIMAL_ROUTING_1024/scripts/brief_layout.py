"""Chinese print edition. All coordinates are points measured from top left.
The plate collection is vector artwork; the cover re-renders the audited
analytic interchange directly, so there are no stock or inferred routes.
"""
import os,math,json,gzip,csv,sys,re,hashlib,datetime as dt
from pathlib import Path
from functools import lru_cache
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor,Color
ROOT=Path(__file__).resolve().parents[1]
S=Path(os.environ.get('SP3D',Path.home()/'sp3d_1212'))
W,H=A4
LEFT=42;RIGHT=W-42;WIDTH=RIGHT-LEFT
TOP=35;CAP=H-52
TMP=S/'tmp/pdfs'
TMP.mkdir(parents=True,exist_ok=True)
FIG=ROOT/'13_figures'
REPORT=ROOT/'15_final_report'
INK='#103148';TEAL='#006F67';BLUE='#176794';SUB='#425E72';LITE='#CCDCE3'
DIM='#5D7687';PALE='#EDF5F6';GREEN='#027C71';ORANGE='#B64A1D';WHITE='#FFFFFF'
REG='zh';BOLD='zhBold'
def fonts():
    folder=Path(os.environ.get('WINDIR',r'C:\Windows'))/'Fonts'
    for name,key,filename in [(REG,'REPORT_REGULAR','msyh.ttc'),(BOLD,'REPORT_BOLD','msyhbd.ttc')]:
        path=Path(os.environ.get(key,folder/filename))
        if not path.is_file():raise FileNotFoundError('Set '+key+' to an embeddable Chinese TrueType font')
        pdfmetrics.registerFont(TTFont(name,str(path),subfontIndex=0,validate=1))
@lru_cache(maxsize=16384)
def measure(s,font,pt):return pdfmetrics.stringWidth(s,font,pt)
def flow(t,pt,w,font):
    # Keep decimal measurements, identifiers and punctuation together.
    atoms=re.findall(r"[−+\-]?[0-9]+(?:[,，][0-9]{3})*(?:\.[0-9]+)?(?:[⁰¹²³⁴⁵⁶⁷⁸⁹%°‰]| (?:dB/cm|dB|μm|µm|nm|mm|cm|GiB|GB|MHz|kHz|GHz|s)(?![a-zA-Z]))?|[A-Za-z]+(?:[0-9]+|[_.-][A-Za-z0-9]+)*|.",t)
    lines=[];line=''
    forbidden='。〕，、！？）》】％〉”’：；℃…,.%°)]'
    opening='（【《〔〈“‘('
    bound=[]
    for token in atoms:
        if bound and (token[0] in forbidden or bound[-1][-1] in opening):bound[-1]+=token
        else:bound.append(token)
    for a in bound:
        if not line and a==' ':continue
        if line and measure(line+a,font,pt)>w-.01:
            carry=''
            while line and ((not carry and a[0] in forbidden) or line[-1] in opening):
                part=re.search(r'[A-Za-z0-9.]+$|.$',line)[0]
                carry=part+carry;line=line[:-len(part)]
            if line.strip():lines.append(line.rstrip())
            line=(carry+a).lstrip()
        else:line+=a
    if line.strip():lines.append(line.rstrip())
    assert all(measure(l,font,pt)<w+.15 for l in lines),(w,pt,lines)
    return lines
class Edition:
    def __init__(self,name='document'):
        fonts()
        self.stem=name
        self.path=TMP/(name+'.pdf')
        self.pdf=Canvas(str(self.path),pagesize=A4,pageCompression=1,invariant=1)
        self.pdf.setTitle('1024 通道三维光波导 | 零交叉布线的损耗与优化')
        self.pdf.setAuthor('1217-report-materials')
        self.pdf.setCreator('SP3D analytical report')
        self.pdf.setSubject('1310 nm · RSoft · 1024 通道 · 离散布线')
        self.items=[];self.pg=0;self.y=0;self.used={REG:set(),BOLD:set()}
        self.entries=[];self.jumps=[]
    def line(self,x1,y1,x2,y2,color=LITE,width=.65):
        g=self.pdf;g.setStrokeColor(HexColor(color));g.setLineWidth(width);g.line(x1,H-y1,x2,H-y2)
    def rect(self,x,y,w,h,color):
        g=self.pdf;g.setFillColor(HexColor(color));g.rect(x,H-y-h,w,h,stroke=0,fill=1)
    def text(self,x,y,text,size=10.6,bold=False,color=INK,align='left',maxw=None):
        F=BOLD if bold else REG;t=str(text)
        self.used[F].update(t)
        self.pdf.setFont(F,size); self.pdf.setFillColor(HexColor(color))
        w=measure(t,F,size)
        if align=='right':x-=w
        elif align=='center':x-=w*.5
        if maxw is not None and w>maxw+.1:raise ValueError(('width',self.pg,t,w,maxw))
        assert x>=3 and x+w<W-3 and 4<y<H-6,(self.pg,t,x,w,y)
        self.items.append([self.pg,round(x,3),round(y,3),size,F,t,round(w,3)])
        self.pdf.drawString(x,H-y,t)
    def finish(self):
        assert self.y<=CAP+5,(self.pg,self.y,CAP)
        self.pdf.showPage()
    def title(self,chapter,title,subtitle='',key=None):
        self.pg+=1
        if not key:key=title
        self.entries.append([1,key,self.pg])
        self.text(LEFT,TOP,'集成光学    /    三维波导互连',8.5,True,TEAL)
        self.text(RIGHT,TOP,chapter,8.5,False,SUB,'right')
        self.line(LEFT,TOP+11,RIGHT,TOP+11,LITE,.8)
        self.text(LEFT,82,title,20.0,True,maxw=WIDTH)
        if subtitle:self.text(LEFT,105,subtitle,10.25,color=SUB,maxw=WIDTH)
        self.line(LEFT,H-40,RIGHT,H-40)
        self.text(LEFT,H-24,'1024 通道三维光波导    /    1310 nm',8.4,color=SUB)
        self.text(RIGHT,H-24,f'{self.pg:02}',9.6,True,TEAL,'right')
        self.y=124 if subtitle else 101
    def section(self,title,space=7):
        self.y+=space
        self.text(LEFT,self.y+12,title,12.4,True,TEAL,maxw=WIDTH)
        self.y+=23
    def paragraph(self,txt,color=INK,bold=False,size=10.7,line=18.2,after=8,width=WIDTH,indent=0):
        for t in flow(txt,size,width-indent,BOLD if bold else REG):
            self.text(LEFT+indent,self.y+size,t,size,bold,color,maxw=width-indent)
            self.y+=line
        self.y+=after
    def stripe(self,txt):
        size=10.5;line=17
        lines=flow(txt,size,WIDTH-30,BOLD)
        self.rect(LEFT,self.y,WIDTH,17+line*len(lines),PALE)
        self.rect(LEFT,self.y,2.4,17+line*len(lines),TEAL)
        self.y+=9
        for s in lines:
            self.text(LEFT+14,self.y+size,s,size,True,INK,maxw=WIDTH-28)
            self.y+=line
        self.y+=17
    def table(self,widths,values,head=1,emph=(),left=(0,),pt=9.6,height=23.,after=11.,notes=None):
        assert all(len(v)==len(widths) for v in values)
        den=sum(widths); widths=[WIDTH*w/den for w in widths]
        for j,row in enumerate(values):
            high=j in emph
            color=WHITE if j<head else TEAL if high else INK
            if j<head:self.rect(LEFT,self.y,WIDTH,height,INK)
            elif high:self.rect(LEFT,self.y,WIDTH,height,PALE)
            base=self.y+(height-pt)/2+pt*.82
            self.y+=height
            a=LEFT
            for i,(t,w) in enumerate(zip(row,widths)):
                align=i in left
                self.text(a+6 if align else a+w-6,base,t,pt,j<head or high,color,'left' if align else 'right',w-11)
                a+=w
            if not j<head:self.line(LEFT,self.y,RIGHT,self.y,LITE,.5)
        self.y+=after
        if notes:self.note(notes)
    def note(self,t):
        self.paragraph(t,size=8.8,line=14.,color=SUB,after=6)
    def link(self,anchor,target,rect,external=False):
        self.jumps.append([self.pg,anchor,target,list(rect),external])
    def sources(self,links,y=768):
        self.line(LEFT,y-10,RIGHT,y-10)
        self.text(LEFT,y+4,'证据',8.6,True,DIM)
        x=LEFT+31
        for name,to in links:
            w=measure(name,REG,8.6)
            self.text(x,y+4,name,8.6,False,BLUE)
            self.link(name,to,(x-1,y-7,x+w+1,y+8),not isinstance(to,int))
            x+=w+20
        assert x-20<=RIGHT
        assert self.y<=y-17,(self.pg,self.y)
        self.finish()
    def save(self):
        self.pdf.save()
        missing={}
        for f in self.used:
            ranges=pdfmetrics.getFont(f).face.charWidths
            missing[f]=''.join(sorted(c for c in self.used[f] if ord(c) not in ranges and c.strip()))
        assert not any(missing.values()),missing
        meta=dict(entries=self.entries,text=self.items,jumps=self.jumps,format='A4',body_pages=self.pg)
        (TMP/(self.stem+'.json')).write_text(json.dumps(meta,ensure_ascii=False),encoding='utf-8')
        print('text',self.pg,len(self.items),self.path.stat().st_size)
def xyz(x):
    xa,ya,za=x
    return (xa-ya)*.70710678118655, .335*(xa+ya)+18*math.sqrt(1-2*.335**2)*za
def trajectory(r):
    for q in r['parts']:
        for p in q['curves']:
            a=p['start'];b=p['end']
            yield a
            if p['type']=='A':
                ax=p['normal'];ctr=p['center']
                u=[a[i]-ctr[i] for i in range(3)]
                v=[ax[(i+1)%3]*u[(i+2)%3]-ax[(i+2)%3]*u[(i+1)%3] for i in range(3)]
                m=max(4,math.ceil(p['radians']/.041))
                for j in range(1,m+1):
                    t=p['radians']*j/m
                    y=[ctr[k]+math.cos(t)*u[k]+math.sin(t)*v[k] for k in range(3)]
                    if j<m:yield y
                    else:assert math.dist(y,b)<.000001,(r['route_id'],j)
    yield b
def wire(c,x,y,w):
    guide=ROOT/'12_robustness/G3/Z1778_line_arc.json.gz'
    with gzip.open(guide,'rt',encoding='utf-8-sig') as f:records=json.load(f)['routes']
    assert len(records)==1024
    def p(v):
        a,b=xyz(v);return x+w*(.5+a/212.132035),y+w*(.50-b/212.132035)
    chosen={610:'#D34A13',741:'#007F70'}
    def render(path,width,code):
        g=c.pdf;g.setStrokeColor(HexColor(code));g.setLineWidth(width)
        seq=g.beginPath()
        for k,point in enumerate(path):
            a,b=p(point)
            if k==0:seq.moveTo(a,H-b)
            else:seq.lineTo(a,H-b)
        g.drawPath(seq,stroke=1,fill=0)
    c.pdf.saveState()
    c.pdf.setLineJoin(1);c.pdf.setLineCap(1)
    cols=['#B8CCD6','#ACCAD7','#9FBFCC','#90B0C4','#85ACC1','#79A0B7','#82A7B8','#638FA9']
    def mid(r):return sum(r['parts'][0]['curves'][0]['start'][:2])
    for r in sorted(records,key=mid,reverse=True):
        if r['route_id'] in chosen:continue
        z=r['parts'][0]['curves'][0]['start'][2]
        render(trajectory(r),.28,cols[min(7,max(0,int((z+.325)*8)))])
    for k,h in chosen.items():
        r=records[k-1];assert r['route_id']==k
        render(trajectory(r),2.35,'#FFFFFF')
        render(trajectory(r),1.12,h)
        v=list(trajectory(r))
        for pos in [v[0],v[-1]]:
            a,b=p(pos);g=c.pdf
            g.setFillColor(HexColor(h)); g.setStrokeColor(HexColor(WHITE));g.setLineWidth(.8)
            g.circle(a,H-b,2.5,stroke=1,fill=1)
    c.pdf.restoreState()
def cover(c):
    c.pg=1
    c.entries.append([1,'1024 通道三维光波导',1])
    c.text(LEFT,46,'集成光学     /     三维波导互连',10.1,True,TEAL)
    c.text(RIGHT,46,'1310 nm     /     7 × 7 μm',10.1,False,SUB,'right')
    c.line(LEFT,60,RIGHT,60,INK,1.05)
    c.text(LEFT-1,123,'1024 通道三维光波导',31.5,True,INK)
    c.text(LEFT-1,174,'零交叉布线的损耗与优化',31.5,True,INK)
    c.text(LEFT,211,'局部模式转换、整板损耗预测与有限路径库优化',13,False,SUB)
    wire(c,LEFT,269,WIDTH)
    c.text(LEFT,562,'1778 次升降方案的 1024 条实际中心线，垂直方向放大 18 倍。',9.4,color=SUB)
    c.line(RIGHT-126,559,RIGHT-111,559,ORANGE,1.5);c.text(RIGHT-106,562,'第 610 路',9.1,color=SUB)
    c.line(RIGHT-57,559,RIGHT-42,559,TEAL,1.5);c.text(RIGHT-37,562,'第 741 路',9.1,color=SUB)
    c.line(LEFT,608,RIGHT,608,INK,.85)
    for x,n,u in [(LEFT,'2048','固定位姿端口'),(LEFT+126,'20','物理高度'),(LEFT+249,'15 mm','最小空间半径'),(LEFT+389,'9427','完整路径候选')]:
        c.text(x,648,n,21.,True,INK)
        c.text(x,670,u,10.4,False,SUB)
    c.line(LEFT,697,RIGHT,697)
    c.text(LEFT,742,'光学仿真与组合优化研究报告',13,True,TEAL)
    c.text(LEFT,767,'BeamPROP    /    FemSIM    /    FullWAVE    /    MILP',10.,False,SUB)
    c.text(RIGHT,767,'OpticalDB v3.0',10.,False,SUB,'right')
    c.finish()
if __name__=='__main__':
    z=Edition('cover_check');cover(z);z.save()

