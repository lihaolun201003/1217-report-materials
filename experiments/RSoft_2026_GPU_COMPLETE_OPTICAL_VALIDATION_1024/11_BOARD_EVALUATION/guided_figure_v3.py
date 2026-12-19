"""Matched full-field and projected launch controls in a fixed native local window."""
from plot_style import *
ROOT=JOB/'guided530_C_02'
def submit(name):
    return feed(name,[(name,'guided_figure_v3.py',[],['B17_guided_control.pdf','B17_guided_control.png','sources.csv','checks.json','figures.json'],
        dict(lane='post',priority=9.27,ram=433,deps=['board_guided530_C_02']))])
def run():
    inputs=[ROOT/'fields.npz',ROOT/'native.csv',ROOT/'normalization.csv',JOB/'ctrl530_C_setup/launches.csv']
    d=cread(inputs[1]);assert [q['component']for q in d]==['raw','guided','flip']
    fig=plt.figure(figsize=(7.18,3.86))
    top=fig.add_gridspec(2,2,width_ratios=(1.57,1.),left=.092,right=.977,bottom=.245,top=.89,wspace=.392,hspace=.78)
    a=fig.add_subplot(top[:,0]);b=fig.add_subplot(top[0,1]);c=fig.add_subplot(top[1,1])
    mark(a,'a','Z1778   ·   530 → 666   ·   6 mm native segment')
    mark(b,'b','Terminal readout')
    mark(c,'c','Signal over background')
    with np.load(inputs[0],allow_pickle=False)as f:
        z=f['z_um']*.001
        for key,color,lab,ls in [('raw_live',RED,'Raw, active','-'),('raw_blank',INK,'Raw, blank','-'),
             ('guided_live',GOLD,'Guided, active','--'),('guided_blank',TEAL,'Guided, blank','-')]:
            y=dbmat(np.sum(abs(f[key])**2,axis=1))
            a.plot(z,y,lw=1. if key!='guided_live'else 1.26,color=color,ls=ls,label=lab)
    grid(a,'both');a.set(xlim=(0,6.06),ylim=(-147,-58),xticks=range(7),yticks=[-140,-120,-100,-80,-60],
       xlabel='Distance from local entry (mm)',ylabel='Power relative to prefix launch (dB)')
    a.legend(ncol=2,loc='lower left',bbox_to_anchor=(.043,.011),frameon=True,framealpha=.97,facecolor='white',
       edgecolor='none',fontsize=6.35,columnspacing=1.,borderpad=.44)
    for axis in (b,c):
        axis.set(yticks=range(3),yticklabels=['Raw','Guided','Flipped'],ylim=(2.54,-1.26))
        grid(axis,'x')
    for j,v in enumerate(d):
        x=[float(v[k])for k in ('blank_db','active_db')];y=[float(v[k])for k in ('tail_margin_db','whole_margin_db')]
        b.plot(x,[j,j],color='#aec1ce',lw=1.2)
        for i,(text,col,symbol)in enumerate([('Blank',INK,'s'),('Active',RED,'o')]):
            b.scatter(x[i],j,color=col,marker=symbol,s=17.,zorder=4,label=text if not j else None)
        for i,(text,col,symbol)in enumerate([('Last 25 µm',GOLD,'o'),('Entire path',TEAL,'s')]):
            c.scatter(y[i],j+(.115 if i else -.115),color=col,marker=symbol,s=16.,zorder=4,label=text if not j else None)
    b.set(xlim=(-124,-66),xticks=[-120,-105,-90,-75],xlabel='Power (dB)')
    b.legend(loc='upper center',bbox_to_anchor=(.5,1.01),ncol=2,handlelength=1.,fontsize=6.1,columnspacing=1.)
    c.axvline(10.,ymax=.805,color=MUTE,lw=.85,ls='--')
    c.set(xlim=(-26,36),xticks=[-20,0,10,30],xlabel='Margin (dB)')
    c.legend(loc='upper center',bbox_to_anchor=(.5,1.01),ncol=2,handlelength=1.,fontsize=6.1,columnspacing=1.)
    fig.text(.082,.084,'Guided retains 99.9824% of the incident window power.  Flipped reverses both odd modes relative to the fundamental.',**keyfig())
    fig.text(.082,.039,'C grid only.  None of the three launches clears 10 dB over the largest blank anywhere along the 6 mm path.',**keyfig())
    data=[]
    save(fig,'B17_guided_control','Z1778 530→666 C 级原生 6 mm 同窗成对干预。三种注入均沿用源前程的原始基模发射功率作分母。Guided 表示只保留三导模投影，Flipped 同时反转两个奇模相对基模的相位。末端局部裕量和全程空白裕量分开判断，原场均未作空白相减。',data,inputs)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'plot_style.py',*inputs]))
    jwrite('figures.json',data);jwrite('checks.json',dict(figures=1,outside=len(data[0]['label_boundary_check']),absolute_valid=False))
if __name__=='__main__':run()
