"""Small, directly measured graphics in the PDF body, in addition to plates."""
from brief_chapters import *
def bins_plot(c,groups):
    colors=[ORANGE,'#DBA665',TEAL,BLUE]
    order=['[5,10]','(10,20]','(20,40)','[40,90]']
    q={r['level']:r for r in groups if r['dimension']=='bin'}
    assert set(q)==set(order)
    y=c.y+8
    c.text(LEFT,y,'可变半径方案',9,True,INK)
    for k,v in enumerate(['5° 至 10°','10° 至 20°','20° 至 40°','40° 至 90°']):
        left=LEFT+98+k*100
        c.rect(left,y-7,8,8,colors[k])
        c.text(left+13,y,v,8.5,False,SUB)
    y+=12
    for i,(f,tag) in enumerate([('physical_events','交点数量占比'),('fund_share','基模损耗占比')]):
        c.text(LEFT,y+12,tag,9.3,color=INK)
        s=sum(float(v[f]) for v in q.values())
        a=LEFT+98
        for k,key in enumerate(order):
            v=float(q[key][f])/s
            w=v*(WIDTH-98)
            c.rect(a,y,w-.5,17,colors[k])
            if w>39:c.text(a+w/2,y+11.9,pct(v),8.3,True,INK if k==1 else WHITE,'center')
            a+=w
        y+=22
    c.y=y+6
    c.markup.extend(['| 交叉角 | 交点数 | 基模交叉损耗占比 |','|---|---:|---:|'])
    for k in order:c.markup.append(f'| {k}° | '+q[k]['physical_events']+' | '+pct(q[k]['fund_share'])+' |')
    c.markup.append('')
def phase_plot(c,rows):
    y=c.y+8;L=LEFT+36;B=RIGHT-8
    c.text(LEFT,y,'第 117 路    /    附加损耗（dB）',9.1,True,INK)
    for j,(color,tag) in enumerate([(ORANGE,'基模'),(TEAL,'三导模')]):
        x=RIGHT-125+j*60;c.line(x,y-3,x+13,y-3,color,1.5);c.text(x+17,y,tag,8.6,color=SUB)
    y+=12
    X=lambda v:L+(B-L)*(float(v)+300)/600.
    Y=lambda v:y+73*(.3-float(v))/.3
    assert len(rows)==301
    for v in [0,.1,.2,.3]:
        c.line(L,Y(v),B,Y(v),LITE,.6)
        c.text(L-8,Y(v)+2.5,f'{v:.1f}',8.1,False,SUB,'right')
    for v in (-300,-150,0,150,300):
        if not v:c.line(X(0),Y(.30),X(0),Y(0),DIM,.6)
        c.text(X(v),Y(0)+11,delta(v,0) if v else '原长',8.1,False,SUB,'center')
    for key,color in [('fund_db',ORANGE),('guided_db',TEAL)]:
        data=[(float(r['change_in_line_um']),float(r[key]))for r in rows]
        assert max(b for _,b in data)<.3 and min(b for _,b in data)>0
        path=c.pdf.beginPath()
        for i,(x,u) in enumerate(data):
            if i==0:path.moveTo(X(x),H-Y(u))
            else:path.lineTo(X(x),H-Y(u))
        c.pdf.setStrokeColor(HexColor(color));c.pdf.setLineWidth(1.5)
        c.pdf.drawPath(path,stroke=1,fill=0)
        value=next(b for a,b in data if abs(a)<1.e-8)
        c.pdf.setFillColor(HexColor(color));c.pdf.circle(X(0),H-Y(value),2.6,stroke=0,fill=1)
    c.text((B+L)/2,Y(0)+23,'直段长度改变量（μm）',8.3,False,SUB,'center')
    c.y=Y(0)+34
