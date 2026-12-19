"""Two independent consequences of using a finite receiver window."""
from plot_style import *
from matplotlib.patches import Rectangle
C=JOB/'flux_readout_01'
def render(ledger):
    a0=JOB/'flux312_U/components.csv';b0=C/'native_contrast.csv';c0=C/'source_check.csv'
    elements={(r['in_mode'],r['out_mode']):r for r in cread(a0)}
    records={(r['source'],r['launch'],r['tier']):r for r in cread(b0)if r['assumption']=='projected'}
    assert len(records)==10
    fig=plt.figure(figsize=(7.16,3.88))
    a=fig.add_axes([.094,.23,.339,.607]);b=fig.add_axes([.646,.23,.323,.607])
    mark(a,'a','312 → 324   ·   finite section')
    mark(b,'b','Model minus native projection')
    modes=[('fund','Y'),('Y','fund'),('Y','Y')]
    grid(a,'y')
    for i,key in enumerate(modes):
        r=elements[key]
        first=float(r['K_source_db']);second=float(r['K_receiver_db']);both=float(r['projection_by_receiver_db'])
        assert abs(float(r['projection_by_source_db'])-both)<1.e-5
        a.plot([i-.21,i-.21,i+.21,i+.21],[first,min(first,second),min(first,second),second],lw=.78,c='#d0d7dc',zorder=2)
        for dq,z,style,color in [(-.21,first,'o',BLUE),(.21,second,'s',GOLD),(0.,both,'D',TEAL)]:
            a.scatter(i+dq,z,s=23,marker=style,c=color,lw=.35,edgecolor='white',zorder=5)
        if i<2:
            a.text(i,both-15.,fmt(both,1),color=TEAL,fontsize=6.35,ha='center',va='center',
                  bbox=dict(fc='white',ec='none',pad=.35))
        else:
            a.text(i,both-15.,fmt(both,1),color=TEAL,fontsize=6.35,ha='center',va='center')
    a.set(xlim=(-.51,2.49),ylim=(-225.,-33.),yticks=[-210,-180,-150,-120,-90,-60],ylabel='Squared element magnitude (dB)',
        xticks=[0,1,2],xticklabels=['0 → Y','Y → 0','Y → Y'],xlabel='Source → receiver mode')
    leg=[Line2D([],[],c=col,ms=4.4,lw=0,marker=m,label=label) for col,m,label in [(BLUE,'o','Source core'),(GOLD,'s','Receiver core'),(TEAL,'D','With faces')]]
    a.legend(handles=leg,loc='upper center',bbox_to_anchor=(.46,1.209),ncol=3,fontsize=6.23,columnspacing=.71,handlelength=.95)
    grid(b,'x');b.axvline(0,color='#7b8e9c',lw=.72,ls=':')
    names=[];keys=[];ypos=[]
    pos=-.2
    for src,kind,tiers in [('312','extended_Y','CMFW'),('530','extended_Y','CMFW'),('530','mixed','CM')]:
        pos+=.41
        for tier in tiers:
            r=records[src,kind,tier]
            suffix='Y'if kind=='extended_Y'else'mixed'
            keys.append((r,pos));names.append(f'{src}   {suffix}   {tier}');ypos.append(pos);pos+=1.
    b.axhspan(ypos[4]-.5,ypos[7]+.5,fc=LIGHT,ec='none',zorder=-2)
    b.axhspan(ypos[8]-.5,ypos[-1]+.5,fc='#faeeee',ec='none',zorder=-2)
    for k,(r,p)in enumerate(keys):
        A=float(r['active_modeled_minus_raw_db']);B=float(r['blank_modeled_minus_raw_db'])
        b.plot([A,B],[p,p],color='#aebec8',lw=.84,zorder=1)
        b.scatter(A,p-.12,color=TEAL,marker='o',s=19,lw=.3,edgecolor='white',zorder=3)
        b.scatter(B,p+.12,color=RED,marker='s',s=16,lw=.3,edgecolor='white',zorder=3)
        if abs(B)>7:
            txtx=B-1.8 if k<8 else B+2.
            b.text(txtx,p+.06,fmt(B,1),va='center',ha='right'if k<8 else 'left',color=RED,fontsize=6.12,
                   bbox=dict(fc=LIGHT if k<8 else '#faeeee',ec='none',pad=.2))
    b.set(xlim=(-55,5),xticks=[-50,-40,-30,-20,-10,0],ylim=(ypos[-1]+.6,ypos[0]-.6),yticks=ypos,
       yticklabels=names,xlabel='Prediction error (dB)')
    b.tick_params(axis='y',length=0,labelsize=6.4,pad=4.2);b.spines['left'].set_visible(False)
    for y in b.get_yticklabels()[-2:]:y.set_color(RED);y.set_fontweight('bold')
    b.legend(handles=[Line2D([],[],marker=m,ms=4.4,c=col,lw=0,label=n)for m,col,n in [('o',TEAL,'Two cores'),('s',RED,'Matched blank')]],
         loc='upper center',bbox_to_anchor=(.46,1.209),ncol=2,columnspacing=1.2,fontsize=6.35)
    fig.text(.092,.069,'The surface term restores the scalar flux identity.  Mode 0 is fundamental.  Y denotes the odd mode in the local Y direction.',**keyfig())
    fig.text(.092,.025,'Right panel uses the finite detector and measured entrance fields.  W increases the M-grid window.  All signals are local.',**keyfig())
    save(fig,'B12_finite_window','相同首尾观察面下，比较 312→324 两侧芯区体积项与加入相应端面后的标量互易重叠。后者对两种积分侧给出相同数值。右侧按原生有限接收窗口分别预测双芯和配对空白。530 的真实前程在两种网格下均出现约 49 dB 的空白差异，不能用双芯读数接近证明可分辨性。',ledger,[a0,b0,c0,C/'closure.csv'])
    return [a0,b0,c0,C/'closure.csv']
if __name__=='__main__':
    ledger=[];files=render(ledger)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'plot_style.py',HERE/'board_base.py',*files]))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=len(ledger),outside=sum(len(i['label_boundary_check'])for i in ledger),absolute_valid=False))
