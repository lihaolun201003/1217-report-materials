"""Two geometries, same three labelled routes. No reference-field resets."""
from figstyle import *
from event_positions import read_positions,HERE
D=HERE/'clusters'
def build():
    data=[];runs=[]
    lookup={(v['board'],int(v['neighbor'])):v for v in read_positions() if v['source']=='699'
            and v['board'] in ['G4','variable_radius'] and v['neighbor'] in ['15','16']}
    for name,lab0,clr,part,stress in [('G4','G4',BLUE,'modal_cuts','separation_stress'),
          ('variable_radius','可变半径',ORANGE,'alternate_cuts','alternate_stress')]:
        sel=lambda src:[r for r in cread(D/(src+'.csv')) if r['route']=='699' and r['tier']=='F']
        rows=sel(part);trace=sel(stress)
        assert len(rows)==3 and len(trace)==301
        p=rows[1];assert p['position']=='center' and p['board']==name
        d=float(p['separation_um']);rad=abs(1./float(p['curvature_mm_inv']))
        angles=[float(lookup[name,k]['folded_deg']) for k in [15,16]]
        pre=[r for r in cread(D/'summary.csv') if r['source']=='699' and r['scope']=='fund' and r['board']==name][0]
        assert pre['finest']=='U' and abs(float(pre['F0_db'])-float(p['nonadditive_db']))<1e-9
        assert abs(float(trace[0]['nonadditive_db'])-float(p['nonadditive_db']))<1.e-9
        data.append(dict(layer='mesh',angle_15_deg=angles[0],angle_16_deg=angles[1],**pre))
        for which,cases in [('split',rows),('stress',trace)]:
            for v in cases:data.append(dict(layer=which,**{**v,'board':name}))
        runs.append((lab0,clr,d,rad,angles,p,trace,pre))
    assert float(runs[0][7]['signed_max_db'])<0<float(runs[1][7]['signed_min_db'])
    fig=head(30,'连续交叉  /  复振幅分解','第 699 路先后与第 15、16 路相交，两种几何的相加误差方向相反',
      '对照两块板的原始几何。图中差值为联合传播的基模损耗减去两个交叉的独立损耗，负值表示逐项相加高估。')
    a=fig.add_axes([.05,.206,.35,.483]);b=fig.add_axes([.488,.206,.45,.483])
    label(a,'A   两个交叉的实际布置',y=1.072)
    label(b,'B   只在交叉之间延长等曲率主臂',y=1.072)
    a.set_xlim(0,1);a.set_ylim(0,1);plain(a)
    labels=['主臂半径 / mm','交点间隔 / μm','两处交角 / °','独立之和 / dB','联合损耗 / dB','联合减去相加 / dB','奇模相对相位 / °','扣除奇模项后 / dB']
    y=.82-np.arange(len(labels))*.112
    for j,(key,h) in enumerate(zip(labels,y)):
        a.text(0,h,key,color=SUB,ha='left',va='center',fontsize=9.5)
        a.plot([0,1],[h+.056]*2,c=LITE if j in [0,3,5] else GRID,lw=.82)
    a.plot([0,1],[y[-1]-.056]*2,c=LITE,lw=.8)
    b.set_ylim(-.082,.082);b.set_xlim(-9,600)
    b.set_xticks(np.arange(0,601,100));b.set_yticks([-.06,-.03,0,.03,.06])
    b.set_ylabel('基模损耗差 / dB');b.set_xlabel('假设额外插入的主臂长度 / μm')
    b.axhline(0,color=MUTED,lw=.8)
    for i,(n,c,d,r,angles,p,trace,mesh) in enumerate(runs):
        col=[.651,.988][i];a.text(col,.95,n,color=c,ha='right',va='center',fontsize=10.7,weight='bold')
        row=[f'{r:g}',f'{d:,.1f}',f'{angles[0]:.2f} / {angles[1]:.2f}',
             *[f'{float(p[k]):.5f}' for k in ('independent_db','joint_db')],
             f"{float(p['nonadditive_db']):+.5f}",f"{float(p['odd_relative_deg']):+.1f}",f"{float(p['without_odd_db']):+.5f}"]
        for j,(h,v) in enumerate(zip(y,row)):
            a.text(col,h,v.replace('-','−'),color=c if j in (5,6,7) else INK,ha='right',va='center',
                    fontsize=9.3 if j==2 else 10.1,weight='bold' if j==5 else 'normal')
        x=[float(v['extra_um']) for v in trace]
        for key,style,w in [('nonadditive_db','-',2.),('without_odd_db',(0,(4,2.6)),1.35)]:
            z=[float(v[key]) for v in trace]
            b.plot(x,z,c=c,ls=style,lw=w)
            if style=='-':b.scatter(0,z[0],s=46,c=c,edgecolor='white',lw=.85,zorder=5)
    artists=[Line2D([],[],lw=2,c=v[1],label=v[0]) for v in runs]
    artists.append(Line2D([],[],lw=1.35,ls=(0,(4,2.6)),c=MUTED,label='扣除奇模项后'))
    b.legend(handles=artists,ncol=3,loc='upper center',bbox_to_anchor=(.5,1.016),fontsize=9.,columnspacing=1.8)
    save(fig,'30_pair_phase','同一细网格 F，圆点对应真实间隔。奇模项来自中面复振幅投影，虚线为代数分解。两板交角、曲率与间隔同时变化，不能单独归因。',data)
if __name__=='__main__':build()
