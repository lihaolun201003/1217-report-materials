"""Interpret conditional crosstalk, registration error and non-additivity
without ever filling an unmeasured interaction with zero.
"""
from figstyle import *
import argparse
def coupling():
    tag='Z1778'
    raw=XT/(tag+'_crosstalk.npz')
    with np.load(raw) as m:
        assert not m['native_valid'].any() and np.isnan(m['native_power']).all()
        near=m['near_100um'];par=m['parallel_coprop_partial_mask']
        w=m['engineering_stress_power']
        assert np.all(w[near]>0.) and near.shape==(1024,1024)
        assert np.all(near.T==near) and not np.diag(near).any()
        code=np.where(near,10*np.log10(w),np.nan)
        peak=np.unravel_index(np.nanargmax(code),code.shape)
        n=int(near.sum());npar=int(par.sum())
        inbound=np.nansum(w,axis=0)
        victim=int(np.argmax(inbound))
    b=cread(XT/'modal/Z1778_scenarios.csv')
    vi=cread(XT/'modal/Z1778_sections.csv')
    a=next(g for g in vi if g['i']==b[0]['i'] and g['j']==b[0]['j'])
    assert npar==int(b[0]['directed_with_sections']) and len(vi)==106
    s=cread(XT/'Z1778_nearest.csv')
    assert max(float(r['upper_um']) for r in s)<50.01
    fig=head(16,'串扰与证据覆盖','1778 次方案的近邻耦合风险',
        '1024 路均有相距约 50 μm 的邻线。原生求解尚未分辨出任何一对线路的端到端串扰，图中为工程估计。',size=(12.6,7.6))
    ax=fig.add_axes([.096,.225,.314,.52])
    label(ax,'A   近邻基模耦合估计（100 μm 范围内）',y=1.042)
    shade=LinearSegmentedColormap.from_list('xt_level',['#BFCFCF','#83BCC3','#339598','#115E82','#0D344F'])
    shade.set_bad('#FBFCFD')
    pic=ax.imshow(np.ma.masked_invalid(code),interpolation='none',aspect='equal',extent=(.5,1024.5,1024.5,.5),
                  origin='upper',cmap=shade,norm=Normalize(-295,-135),rasterized=True)
    ax.grid(False)
    ticks=[1,256,512,768,1024]
    ax.set(xlabel='受扰通道编号',ylabel='激励通道编号',xticks=ticks,yticks=ticks)
    for k in ('top','right'):ax.spines[k].set_visible(True)
    # Contour at the peak only. Pixel data are shown without smoothing.
    ax.scatter([peak[1]+1],[peak[0]+1],s=88,facecolor='none',edgecolor=ORANGE,lw=1.25,zorder=5)
    tx=peak[1]+1;ty=peak[0]+1
    arrow=ax.annotate(f'{ty} → {tx}',xy=(tx,ty),xytext=(tx+156,ty-121),color=ORANGE,weight='bold',
                size=10,arrowprops=dict(arrowstyle='-',lw=.9,color=ORANGE,shrinkB=5))
    halo(arrow,3.6)
    bar=fig.add_axes([.096,.113,.315,.013])
    fig.colorbar(pic,cax=bar,orientation='horizontal',ticks=[-295,-255,-215,-175,-135])
    bar.tick_params(labelsize=8.3,pad=1,length=1.8);bar.grid(False)
    bar.set_title('dB',loc='right',fontsize=8.5,color=MUTED,pad=2)
    text=fig.add_axes([.503,.590,.449,.164]);plain(text)
    label(text,'B   有向通道对的覆盖范围',y=1.067)
    nfull=1024*1023
    stats=[('几何近邻筛查',nfull,'有向通道对'),('进入左图',n,'对近邻'),('同向平行段模型',npar,'对，局部覆盖')]
    for k,(name,value,desc) in enumerate(stats):
        y=.9-.365*k
        text.text(.0,y,name,fontsize=10.8,va='center')
        text.text(.65,y,f'{value:,}',ha='right',fontsize=13,weight='bold',va='center',color=[INK,BLUE,TEAL][k])
        text.text(.708,y,desc,fontsize=10.2,va='center',color=MUTED)
        text.add_line(Line2D([0,1],[y-.176]*2,c=GRID,lw=.9))
    ax=fig.add_axes([.561,.193,.377,.274])
    label(ax,'C   高阶模占比改变局部预测',x=-.154,y=1.223)
    ax.text(-.154,1.085,
        f"第 {a['i']}、{a['j']} 路同向平行 {float(a['length_mm']):.2f} mm，间距 {float(a['gap_um']):.2f} μm，取耦合最强的奇模方向。",
        fontsize=9.7,color=MUTED,transform=ax.transAxes)
    y=np.arange(len(b))[::-1]
    q=np.array([float(x['max_pair_db']) for x in b])
    pc=np.array([float(x['assumed_odd_power_fraction'])*100 for x in b])
    assert all([g['i'],g['j']]==[a['i'],a['j']] for g in b)
    for x0,y0,t in zip(q,y,pc):
        c=TEAL if t==0 else ORANGE if t in (1,100) else BLUE
        ax.plot([-185,x0],[y0]*2,color=c,alpha=.5,lw=1.7)
        ax.plot(x0,y0,'o',color=c,ms=6.3)
        ax.text(x0+4.2,y0,f'{x0:.1f}',va='center',color=c,fontsize=9.9,weight='bold')
    ax.set(ylim=(-.45,5.5),xlim=(-185,-24),xticks=[-180,-150,-120,-90,-60,-30],
               xlabel='局部串扰估计  (dB)',yticks=y,yticklabels=[f'{v:g}%' for v in pc])
    ax.set_ylabel('假设奇模功率占比')
    ax.yaxis.grid(False);ax.tick_params(axis='y',length=0)
    fig.text(.502,.103,f'按左图模型并计入远端项，第 {victim+1} 路累计最高，为 {10*math.log10(inbound[victim]):.1f} dB。',color=MUTED,fontsize=9.7)
    out=[dict(figure_source=raw.relative_to(ROOT).as_posix(),source_sha=sha(raw),near_count=n,local_count=npar,
              matrix_peak_source=ty,matrix_peak_victim=tx,peak_pair_db=code[peak],peak_inbound_db=10*np.log10(inbound[victim]),victim_channel=victim+1,
              **row) for row in b]
    save(fig,'16_crosstalk','左图仅显示筛选范围内的估计。留白表示未显示或自身，不能视作零串扰。累计按线性功率求和，右图采用另一套局部耦合模型。',out)

def interference():
    a=cread(ME/'line117.csv')
    # Repeat the archived figure's M / direct22 comparison. The separate
    # C diagnostic in line117_diagnosis.csv is not plotted in this panel.
    keys=[('legacy','M'),('verified','direct22'),('verified','M')]
    records=cread(ME/'line117_diagnosis.csv')
    lookup={(v['source'],v['tier']):v for v in records}
    assert len(lookup)==len(records)
    d=[lookup[k] for k in keys]
    x=np.array([float(r['change_in_line_um']) for r in a])
    y=np.array([float(r['fund_db']) for r in a]);v=np.array([float(r['guided_db']) for r in a])
    q=next(r for r in d if r['source']=='verified' and r['tier']=='M')
    r=next(r for r in d if r['source']=='verified' and r['tier']=='direct22')
    shift=float(q['axis_stretch_equivalent_um'])
    n=float(q['scalarF_db']);obs=float(q['beam_fund_db']);m=float(q['equivalent_phase_fund_db'])
    assert len(a)==301 and abs(n-y[x==0].item())<1.e-6
    fig=head(20,'沿程相位与模式转换','第 117 路的损耗为何对直段长度敏感',
         f"基模与奇模在 {float(q['length_um'])/1000:.3f} mm 的直段内发生相对相位积累。仅改变该直段，其余曲线与模式定义保持一致。")
    ax=fig.add_axes([.083,.217,.512,.492])
    label(ax,'A   连续传播对直段长度的响应',y=1.09)
    ax.plot(x,y,color=BLUE,lw=2.15,label='基模损耗')
    ax.plot(x,v,color=TEAL,lw=2.15,label='三导模损耗')
    ax.axvline(0,lw=1.,ls=(0,(3,3)),c=MUTED)
    ax.plot(0,n,'o',markersize=7.8,c=BLUE,mec='white',mew=1.2,zorder=5)
    ax.plot(shift,m,'o',markersize=7.8,c=ORANGE,mec='white',mew=1.2,zorder=5)
    for xx,yy,tx,ty,tag,c in [(0,n,-57,n+.095,'名义长度',BLUE),(shift,m,-100,m+.062,'等效相位偏移',ORANGE)]:
        t=ax.annotate(tag,(xx,yy),(tx,ty),color=c,weight='bold',size=10,
               arrowprops=dict(arrowstyle='-',color=c,shrinkB=4,shrinkA=4,lw=1))
        halo(t)
    ax.set(xlim=(-300,300),ylim=(.025,.324),xticks=np.arange(-300,301,100),ylabel='结构附加损耗  (dB)',xlabel='直段长度相对名义值的变化  (μm)')
    ax.legend(loc='upper right',ncol=2,fontsize=9.4,handlelength=1.7,columnspacing=1.4)
    fig.text(.082,.127,f'基模极差 {np.ptp(y):.4f} dB，三导模极差 {np.ptp(v):.4f} dB。',fontsize=10.2,color=MUTED)
    box=fig.add_axes([.663,.278,.284,.431]);plain(box)
    label(box,'B   从拍长差到基模残差',y=1.105)
    textrows(box,['独立标量 F 拍长','BeamPROP M 拍长','累计相位差','等效长度偏移','直接比较的残差','相位平移后的残差'],
             [f"{float(q['fftF_beat_um']):.2f} μm",f"{float(q['beam_beat_um']):.2f} μm",
              f"{float(q['phase_slip_deg']):.2f}°",f"{shift:.2f} μm",f"{abs(n-obs):.4f} dB",f"{abs(m-obs):.4f} dB"],
              [INK,INK,INK,ORANGE,INK,TEAL],top=.956,step=.171)
    fig.text(.662,.182,'另一项同网格宽角求解也呈现拍长差。',fontsize=10.1,color=MUTED)
    fig.text(.662,.128,f"ADI (2,2) 的累计相位差为 {float(r['phase_slip_deg']):.2f}°。",fontsize=10.1,color=MUTED)
    save(fig,'20_phase_memory','长度扫描来自独立标量模型。等效相位平移仅用于解释差异，改变该直段也会移动端点，未将平移值用于修正整板预算。',
          [dict(type='sweep',**v) for v in a]+[dict(type='diagnostic',**v) for v in d])
if __name__=='__main__':
    arg=argparse.ArgumentParser();arg.add_argument('figures',nargs='*')
    a=arg.parse_args()
    for name in a.figures or ['16','20']:{'16':coupling,'20':interference}[name]()

