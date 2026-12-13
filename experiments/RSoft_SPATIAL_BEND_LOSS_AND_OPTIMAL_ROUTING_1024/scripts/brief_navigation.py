"""Chinese navigation pages for the report and the plate appendix."""
from brief_layout import *
from fig_index import CAPTIONS
TRIAL=['chapter_check','real_check','mechanism_check','evidence_check']
def inputs(check):
    return TRIAL if check else ['report']
def flow_meta(check):
    merged=dict(entries=[],jumps=[],body_pages=0)
    for fn in inputs(check):
        r=json.loads((TMP/(fn+'.json')).read_text(encoding='utf8'))
        n=merged['body_pages']
        for j,title,p in r['entries']:merged['entries'].append([j,title,p+n])
        for p,key,to,rect,ext in r['jumps']:merged['jumps'].append([p+n,key,to,rect,ext])
        merged['body_pages']+=r['body_pages']
    assert [r[2] for r in merged['entries']]==list(range(1,merged['body_pages']+1))
    return merged
def bar(c,num,title,txt):
    c.pg=num
    c.text(LEFT,36,'集成光学    /    三维波导互连',8.5,True,TEAL)
    c.text(RIGHT,36,'研究报告' if num==2 else '图件索引',8.5,False,SUB,'right')
    c.line(LEFT,47,RIGHT,47,LITE,.8)
    c.text(LEFT,83,title,20.0,True,maxw=WIDTH)
    c.text(LEFT,107,txt,10.2,color=SUB,maxw=WIDTH)
def make(check):
    c=Edition('trial_navigation' if check else 'navigation')
    cover(c)
    c.link('正文目录','@body',(LEFT,730,LEFT+240,750))
    c.link('图件索引','@plates',(RIGHT-110,747,RIGHT,775))
    meta=flow_meta(check);n=meta['body_pages']
    assert n<=36
    bar(c,2,'阅读目录','选择题名可跳转至对应的正文页。页脚的图号链接到图集，数据链接打开仓库中的相应文件。')
    h=min(30.,598/n);pt=10.35 if h>=22 else 9.3
    y0=141
    c.text(LEFT,y0-9,'正文',9.,True,TEAL)
    c.text(RIGHT,y0-9,'页码',9.,True,TEAL,'right')
    c.line(LEFT,y0,RIGHT,y0,INK,1.)
    for i,(_,title,page) in enumerate(meta['entries']):
        y=y0+i*h
        if i%2==1:c.rect(LEFT,y,WIDTH,h,PALE)
        c.text(LEFT+6,y+h*.5+pt*.36,title,pt,color=INK,maxw=WIDTH-50)
        c.text(RIGHT-5,y+h*.5+pt*.36,f'{page:02d}',pt,True,TEAL,'right')
        c.link(title,'@'+str(page),(LEFT,y+.5,RIGHT,y+h-.5))
    y=y0+n*h
    c.line(LEFT,y,RIGHT,y,INK,.75)
    c.text(LEFT,771,'图件索引',10.8,True,TEAL);c.text(RIGHT,771,f'{len(CAPTIONS)} 幅研究图',10.2,True,TEAL,'right')
    c.link('前往图集','@plates',(LEFT,753,RIGHT,779))
    c.line(LEFT,794,RIGHT,794)
    c.text(LEFT,813,'单路损耗单位为 dB。除特殊注明外，改善对应更小的损耗。',8.8,color=SUB)
    c.finish()
    bar(c,3,'图件索引','选择图名查看横向原图。图页顶部的编号可以返回本页。平面分布、功率和几何的比例尺各自标注。')
    split=math.ceil(len(CAPTIONS)/2.)
    w=(WIDTH-24)*.5;h=min(28.,592/split)
    for i,title in enumerate(CAPTIONS):
        j=i%split;x=LEFT if i<split else LEFT+w+24
        y=136+h*j
        if j==0:c.line(x,y,x+w,y,INK,.85)
        c.text(x+3,y+h/2+3.6,f'{i+1:02d}',10.0,True,TEAL)
        c.text(x+29,y+h/2+3.6,title,10.,color=INK,maxw=w-32)
        c.line(x,y+h,x+w,y+h,LITE,.55)
        c.link(title,i+1,(x,y+.5,x+w,y+h-.5))
    c.text(LEFT,758,'可编辑数据及绘图命令',10.5,True,TEAL)
    c.link('图件数据','13_figures/README.md',(LEFT,743,LEFT+170,767),True)
    c.text(RIGHT,758,'返回正文目录',10.5,True,TEAL,'right')
    c.link('正文目录','@body',(RIGHT-125,743,RIGHT,767))
    c.line(LEFT,794,RIGHT,794)
    c.text(LEFT,813,'正文与图件使用独立编号。部分阅读器可能要求确认后才打开外部链接。',8.8,color=SUB)
    c.finish();c.save()
    (TMP/('trial_flow.json' if check else 'flow.json')).write_text(json.dumps(dict(sources=inputs(check),**meta),ensure_ascii=False),encoding='utf-8')
if __name__=='__main__':make('--preview' in sys.argv)
