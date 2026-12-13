"""Independent checks of the odd-Y launch. Figures use archived observables."""
from figstyle import *
D=XT/'modal'
def chart(draft=False):
    raw=np.load(D/'carrier_178_oddY_M.npz')
    u=raw['active'];v=raw['control']
    z=u[:,0]/1000
    m=cread(D/'odd_extended_M.csv')
    a,b,g=np.array([[float(r[q]) for r in m] for q in ('native','blank','green')])
    assert np.array_equal(u[:,0],v[:,0]) and np.array_equal(u[:,0],np.array([float(r['s_um']) for r in m]))
    c=v[:,8:11].sum(axis=1)/v[0,4];e=u[:,8:11].sum(axis=1)/u[0,4]
    data=[dict(layer='track',clipped_source=e[j],clipped_blank=c[j],**r) for j,r in enumerate(m)]
    old=next(r for r in cread(D/'upstream_control.csv') if r['tier']=='M' and r['role']=='oddY')
    new=next(r for r in cread(D/'odd_extended.csv') if r['tier']=='M')
    if draft:
        from xt_deembed import reduce_modes
        extra=reduce_modes(new)
    else:extra=next(r for r in cread(D/'odd_receiver.csv') if r['tier']=='M')
    data+=[dict(layer='endpoint',test=k,**r) for k,r in [('archived',old),('extended',new),('orthogonal',extra)]]
    fig=head(31,'近邻串扰  /  入射尾场检验','延长奇模尾场后，局部耦合信号仍在，空白读数明显下降',
       '1778 方案，第 178 → 391 路。两芯中心距 50.19 μm，仅计算 6.75 mm 并行段。强制以纯 Y 奇模入射，逐项改变投影和尾场。')
    L=fig.add_axes([.092,.226,.379,.462]);R=fig.add_axes([.602,.226,.342,.462])
    label(L,'A   沿程投影功率',y=1.112);label(R,'B   并行段末端的三组对照',y=1.112)
    for y,name,color,style,w in [(e,'截断入射 · 双芯',SUB,'-',1.05),(g,'标量耦合模计算',TEAL,(0,(4,2.5)),1.65),
             (c,'截断入射 · 空白',ORANGE,'-',1.3),(a,'延伸入射 · 双芯',BLUE,'-',1.95),(b,'延伸入射 · 空白',RED,(0,(5,2)),1.65)]:
        L.plot(z,1e6*y,color=color,ls=style,lw=w,label=name)
    L.set(xlim=(0,6.85),ylim=(-.45,24.65),xticks=[0,1,2,3,4,5,6],yticks=np.arange(0,25,4),
          xlabel='实际并行距离 / mm',ylabel='接收侧三模功率与入射功率之比  /  10⁻⁶')
    L.legend(loc='upper left',bbox_to_anchor=(.337,1.),fontsize=9.2,handlelength=2.25,ncol=1,handletextpad=.65,labelspacing=.57)
    R.set_xlim(-103,-40);R.set_ylim(-.6,2.68);R.set_xticks([-100,-90,-80,-70,-60,-50,-40])
    R.set_yticks([2,1,0],['截断至\n±24 μm','保留\n尾场','再消去\n直接重叠'])
    R.tick_params(axis='y',length=0,pad=8)
    R.set_xlabel('接收侧功率比 / dB');R.grid(False,axis='y')
    for i,row in enumerate((old,new,extra)):
        score,base=[float(row[k]) for k in (['active_db','blank_db'] if i<2 else ['orthogonal_db','orthogonal_blank_db'])]
        y=2-i
        R.plot([score,base],[y,y],lw=1.35,c='#91A9B8',zorder=2)
        for x,h,marker,color in [(score,.152,'o',BLUE),(base,-.218,'s',ORANGE)]:
            R.scatter(x,y,s=57,marker=marker,c=color,edgecolors='white',lw=.9,zorder=3)
            halo(R.text(x,y+h,f'{x:.2f}'.replace('-','−'),ha='center',va='center',fontsize=10.1,weight='bold',color=color))
        if i>0:
            halo(R.text(.5*(score+base),y+.186,f'{score-base:.1f} dB',fontsize=9.1,ha='center',color=SUB))
    R.legend(handles=[Line2D([],[],ls='',marker=m,c=c,ms=6,label=l) for m,c,l in [('o',BLUE,'双芯'),('s',ORANGE,'空白')]],
            loc='upper left',ncol=2,handlelength=.75,columnspacing=1.75,bbox_to_anchor=(-.015,1.0))
    footer='BeamPROP M。空白仅停用接收芯，保留同一检测面。第三行用出口复场将接收基底投影至发射模的正交补。局部强制激励不代表整路串扰。'
    if draft:
        note(fig,footer);fig.savefig(S/'previews/31_tail.png',dpi=91);plt.close(fig)
    else:save(fig,'31_tail',footer,data)
if __name__=='__main__':chart('--layout' in sys.argv)
