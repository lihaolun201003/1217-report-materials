"""Print layout for the Chinese report. Real text, embedded CJK fonts,
native vector plots, source-table footers, bookmarks and verification hooks."""
from results import *
sys.path.insert(0,str(WORK/'deps'))
import pymupdf as pm
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from fontTools.ttLib import TTFont as FontInfo
from figures import NAMES
from functools import lru_cache
FOLDER=Path(os.environ.get("XT_FONTS",'C:/Windows/Fonts'))
CMAP={}
for key,file in [('cn','msyh.ttc'),('cb','msyhbd.ttc')]:
    p=str(FOLDER/file)
    pdfmetrics.registerFont(TTFont(key,p,subfontIndex=0))
    CMAP[key]=FontInfo(p,fontNumber=0,lazy=True).getBestCmap()
W,H=A4
L=37.;R=W-L;U=R-L
INK='#102C42';TXT='#213E52';MUTE='#506A7C';TEAL='#006F6B';BLUE='#185380';RED='#A64827'
LINE='#D1E0E6';LIGHT='#EEF5F5';BAND='#F3F7F9';WHITE='#FFFFFF'
@lru_cache(maxsize=24000)
def width(s,f='cn',n=10.45):return pdfmetrics.stringWidth(s,f,n)
def wrap(s,w,size,font):
    if not s:return ['']
    arr=[]
    for par in str(s).split('\n'):
        line=''
        parts=re.findall(r'[−+\-]?[0-9]+(?:\.[0-9]+)? (?:µm|mm|nm|dB)|[A-Za-z0-9_/.%µ×°−→+\-]+|.',par)
        for word in parts:
            if not line and word==' ':continue
            if line and width(line+word,font,size)>w and word not in '）】、，。）》？！％”’':
                stay=''
                if line[-1] in '（【《“‘':stay=line[-1];line=line[:-1]
                arr.append(line.rstrip());line=stay+word.lstrip()
            else:line+=word
        if line:arr.append(line.rstrip())
    return arr
class Report:
    def __init__(self,filename,figdir,created=None):
        self.created=created
        self.buffer=io.BytesIO();self.c=Canvas(self.buffer,pagesize=A4,pageCompression=1,invariant=1)
        self.c.setTitle('1024 通道三维光波导串扰研究报告')
        self.c.setAuthor('三维光互连研究项目');self.c.setSubject('波导交叉、三维近邻与有向整板累计串扰')
        self.i=0;self.y=0;self.file=filename;self.toc=[];self.figdirs=figdir;self.embed=[];self.ends=[];self.messages=[]
    def line(self,x,y,x1,y1,color=LINE,lw=.65):
        c=self.c;c.setStrokeColor(HexColor(color));c.setLineWidth(lw);c.line(x,H-y,x1,H-y1)
    def fill(self,x,y,w,h,col):
        self.c.setFillColor(HexColor(col));self.c.rect(x,H-y-h,w,h,fill=1,stroke=0)
    def txt(self,x,top,s,n=10.45,f='cn',col=TXT,align='l',clip=None):
        s=str(s)
        if not s:return
        require(not [c for c in s if ord(c) not in CMAP[f]],'unsupported '+str([c for c in s if ord(c) not in CMAP[f]])+s[:35])
        w=width(s,f,n);x-=w if align=='r' else w/2 if align=='c' else 0.
        if clip and w>clip+.2:self.messages.append((self.i,'width',round(w-clip,2),s[:50]))
        if x<16 or x+w>W-16:self.messages.append((self.i,'page_width',round(x,1),s[:50]))
        c=self.c;c.setFont(f,n);c.setFillColor(HexColor(col));c.drawString(x,H-top-n*.94,s)
    def endpage(self):
        if not self.i:return
        self.ends.append(round(self.y,1))
        if self.y>794:self.messages.append((self.i,'overflow',round(self.y-794,1)))
        self.line(L,799,R,799,LINE,.7)
        self.txt(L,806,'数据表  '+self.source,8.05,'cn',MUTE,clip=U-55)
        self.txt(R,804,'%02d'%self.i,10.1,'cb',TEAL,'r')
        self.c.showPage()
    def page(self,section,title,source,sub=None):
        self.endpage();self.i+=1;self.source=source
        self.toc.append([1,title,self.i])
        self.txt(L,22,'1024  /  三维光互连',9.25,'cb',TEAL)
        self.txt(L+112,22,section,9.2,'cn',MUTE)
        self.txt(R,22,'RSoft 2026     ·     1310 nm     /     7 µm × 7 µm',8.9,'cn',MUTE,'r')
        self.line(L,40,R,40,TEAL,1.0)
        n=23.5 if self.i==1 else 19.85
        self.txt(L,50,title,n,'cb',INK,clip=U)
        self.y=54+n+9
        if sub:self.para(sub,10.4,16.7,MUTE,gap=9)
    def section(self,title,pre=5):
        self.y+=pre
        self.txt(L,self.y,title,12.9,'cb',TEAL,clip=U)
        self.y+=22
    def para(self,text,n=10.45,lead=17.35,col=TXT,gap=6,bold=False):
        f='cb' if bold else 'cn'
        for line in wrap(text,U-12,n,f):
            self.txt(L,self.y,line,n,f,col,clip=U+1)
            self.y+=lead
        self.y+=gap
    def note(self,s,gap=6):self.para(s,9.12,14.65,MUTE,gap)
    def focus(self,text,style=0,gap=9):
        n=10.6;l=17.1;lines=wrap(text,U-34,n,'cb');h=14+len(lines)*l
        self.fill(L,self.y,U,h,LIGHT if not style else '#F9F2ED');self.fill(L,self.y,2.7,h,TEAL if not style else RED)
        for j,s in enumerate(lines):self.txt(L+12,self.y+7+j*l,s,n,'cb',INK if not style else '#773B23',clip=U-20)
        self.y+=h+gap
    def table(self,head,rows,widths,align=None,n=9.5,rowh=21.,gap=7,accent=(),compact=False):
        require(len(head)==len(widths),'table header')
        widths=np.array(widths)*U/sum(widths);x=np.r_[L,L+np.cumsum(widths)]
        align=align or ('l'+'r'*(len(head)-1));require(len(align)==len(widths),'table align '+str(head))
        data=[head]+list(rows)
        for r,row in enumerate(data):
            require(len(row)==len(widths),'table width '+str(row))
            size=n if r else n-.18
            f='cb' if (not r or (r-1) in accent) else 'cn'
            cells=[str(z).split('\n') for z in row]
            lineh=size*1.39
            h=rowh+(max(len(s) for s in cells)-1)*lineh
            col=WHITE if not r else (TEAL if (r-1) in accent else TXT)
            if not r:self.fill(L,self.y,U,h,'#1E4159')
            elif (r-1) in accent:self.fill(L,self.y,U,h,LIGHT)
            elif r%2==0:self.fill(L,self.y,U,h,BAND)
            for j,cell in enumerate(cells):
                a=align[j];pad=4.1 if compact else 5.7;w=widths[j]-pad*2
                xp=x[j]+pad if a=='l' else x[j+1]-pad if a=='r' else (x[j]+x[j+1])/2
                for t,s in enumerate(cell):
                    wn=width(s,f,size)
                    use=max(size-.6,size*w/wn) if wn>w else size
                    y0=self.y+(h-(len(cell)-1)*lineh-use)/2-.65
                    self.txt(xp,y0+t*lineh,s,use,f,col,a,clip=w+.4)
            self.y+=h
        self.line(L,self.y,R,self.y);self.y+=gap
    def figure(self,i,margin=0,gap=8):
        p=self.figdirs/(NAMES[i-1]+'.pdf')
        with pm.open(p) as src:r=src[0].rect
        w=U-2*margin;h=w*r.height/r.width
        self.embed.append((self.i-1,p,pm.Rect(L+margin,self.y,R-margin,self.y+h)))
        self.y+=h+gap
    def finish(self):
        self.endpage();self.c.save()
        print('page content ends (limit 794)',self.ends,flush=True)
        if self.messages:print('layout checks',self.messages[:50],flush=True)
        doc=pm.open(stream=self.buffer.getvalue(),filetype='pdf')
        for i,path,r in self.embed:
            with pm.open(path) as src:doc[i].show_pdf_page(r,src,0,overlay=True)
        doc.set_toc(self.toc)
        if self.created:
            from datetime import datetime,timezone
            instant=datetime.fromisoformat(self.created).astimezone(timezone.utc).strftime("D:%Y%m%d%H%M%SZ")
            meta=doc.metadata;meta.update(creationDate=instant,modDate=instant,title='1024 通道三维光波导串扰研究报告')
            doc.set_metadata(meta)
        for page in doc:page.wrap_contents()
        raw=doc.tobytes(garbage=4,deflate=True);doc.close();atomic(self.file,raw)
        return self.messages
