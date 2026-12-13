"""Vector modes of the same 178-to-391 section. Contrast with conditional XT."""
from figstyle import *
U=XT/'modal/femsim'
def read(draft):
    if not draft:
        a=dict(np.load(U/'evidence/178_MW_samples.npz'))
        return U/'sections',a
    from postbeam import read_field
    d=next((S/'fem_ok/178_MW').glob('*/*/out.nef')).parent
    a={}
    for k in ['m00_ex','m01_ex','m02_ey','m03_ey']:
        i,c=k.split('_')
        x,y,w,_=read_field(d/('out_'+c+'.'+i))
        a[k]=w[::3,::3]
    a.update(x_um=x[::3],y_um=y[::3])
    return S/'partial/fem_sections',a
def chart(draft):
    p,a=read(draft)
    x,y=a['x_um'],a['y_um']
    xx=np.flatnonzero(abs(x)<10.3);yy=np.flatnonzero(abs(y)<40.1)
    meta=sorted([r for r in cread(U/'mode_parities.csv') if r['case']=='178_MW' and r['group']=='fund'],key=lambda r:int(r['index']))
    ne=np.array([float(r['neff']) for r in meta])
    assert ne[0]==ne[1]>ne[2]==ne[3]
    assert [float(r['Ex_norm_fraction'])>.99 for r in meta]==[True,True,False,False]
    assert [round(float(r['transverse_inversion'])) for r in meta]==[1,-1,1,-1]
    q=next(r for r in cread(p/'conditional.csv') if r['case']=='178_MW')
    b={v['axis']:v for v in cread(p/'axes.csv') if v['case']=='178_MW'}
    rows=[dict(layer='sections',**q),*[dict(layer='axes',**r) for r in b.values()]]
    fig=head(32,'全矢量验证  /  FemSIM','双芯基模的两个有效折射率对应不同偏振',
            '第 178 → 391 路，网格 0.25 μm、外扩 28 μm。每个偏振的偶、奇组合在输出文件内数值相同，芯间基模耦合未分辨。')
    ax=fig.add_axes([.052,.155,.395,.539]);plain(ax)
    label(ax,'A   双芯基模的主电场分量',y=1.067)
    for xp,lab0,al in [(0.,'分量','left'),(.399,'横轴为层高 Y，纵轴为 X','center'),(.759,'奇偶','center'),(.97,'有效折射率','center')]:
        ax.text(xp,.97,lab0,color=SUB,ha=al,va='center',fontsize=9.7)
    for i,k in enumerate(['m00_ex','m01_ex','m02_ey','m03_ey']):
        c=meta[i];w=a[k][np.ix_(yy,xx)].T
        # Fix a global sign, preserving the physical relative phase of the two lobes.
        sign=np.sign(w[:,y[yy]<0].sum());assert sign!=0
        w=w*sign/abs(w).max();pos=.824-.218*i
        r=fig.add_axes([.095,.155+.539*pos-.044,.219,.088])
        h=.5*(x[1]-x[0]);ext=[y[yy[0]]-h,y[yy[-1]]+h,x[xx[0]]-h,x[xx[-1]]+h]
        r.grid(False);r.imshow(w,origin='lower',extent=ext,aspect='equal',cmap=DIV,interpolation='nearest',vmin=-1,vmax=1)
        r.set_yticks([]);r.set_xticks([]);[v.set_visible(False) for v in r.spines.values()]
        ax.text(.014,pos,'Eₓ' if i<2 else 'Eᵧ',color=INK,fontsize=12,weight='bold',ha='left',va='center')
        ax.text(.76,pos,'偶' if i%2==0 else '奇',color=SUB,fontsize=10.4,ha='center',va='center')
        ax.text(.97,pos,f'{ne[i]:.9f}',color=TEAL if i<2 else BLUE,fontsize=10.5,weight='bold',ha='center',va='center')
        rows.append(dict(layer='mode',component=k,orientation=int(sign),**c))
        for t,rx in enumerate(x[xx]):
            for j,ry in enumerate(y[yy]):
                rows.append(dict(layer='map',component=k,x_um=rx,y_um=ry,displayed_relative_amplitude=w[t,j]))
    ax.plot([0,1.09],[.496,.496],color=GRID,lw=1.1,transform=ax.transAxes)
    scale=fig.add_axes([.155,.127,.094,.011]);scale.grid(False)
    scale.imshow(np.linspace(-1,1,301)[None,:],aspect='auto',cmap=DIV,extent=(-1,1,0,1),interpolation='nearest')
    scale.set(xticks=[-1,0,1],yticks=[]);scale.tick_params(labelsize=8.6,pad=1,length=1)
    ax.set_xlim(0,1);ax.set_ylim(0,1)
    B=fig.add_axes([.596,.207,.343,.487]);label(B,'B   高阶模的转移随入口状态变化',y=1.074)
    items=[('纯 Y 奇模',b['y'],'',BLUE),('纯 X 奇模',b['x'],'',BLUE),( '按前段入射',q,'local_',TEAL),('接收端',q,'after_',ORANGE)]
    B.set(xlim=(-124,-38),ylim=(-.57,3.94),xticks=[-120,-100,-80,-60,-40],yticks=[3,2,1,0],yticklabels=[v[0] for v in items],
          xlabel='接收功率与相应入射功率之比 / dB')
    B.grid(False,axis='y');B.tick_params(axis='y',length=0,pad=8)
    B.axhline(1.5,color=GRID,lw=1.1)
    for i,(t,row,f,c) in enumerate(items):
        lo,hi=[float(row[f+n+'_db']) for n in ['min','max']]
        assert lo<=hi
        v=3-i
        B.plot([lo,hi],[v,v],lw=3.4,color=c)
        B.scatter([lo,hi],[v,v],s=33,c=c,ec='white',lw=.65,zorder=4)
        s=f'{lo:.2f} 至 {hi:.2f}'.replace('-','−')
        align='right' if i<2 else 'left'
        B.text(lo-3 if i<2 else hi+3,v,s,ha=align,va='center',fontsize=10.0,weight='bold',color=c)
    B.text(.0,1.01,'区间为遍历入射偏振得到的最小值和最大值',va='bottom',transform=B.transAxes,color=SUB,fontsize=9.7)
    B.text(.0,-.210,f"前段模型给出的奇模占比为 {100*float(q['pre_odd_fraction']):.3f}%。",transform=B.transAxes,color=TEAL,fontsize=9.8)
    note0='A   电场在各模式内独立归一化。B   前两行只看并行段，后两行引入标量前段与接收路径。仅高阶模耦合，未包含无法分辨的基模和辐射项。'
    if draft:
        note(fig,note0);fig.savefig(S/'previews/32_vector.png',dpi=91);plt.close(fig)
    else:save(fig,'32_vector',note0,rows)
if __name__=='__main__':chart('--layout' in sys.argv)
