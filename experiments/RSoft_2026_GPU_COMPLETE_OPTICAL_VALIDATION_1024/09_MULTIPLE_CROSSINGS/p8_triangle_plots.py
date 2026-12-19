"""Measured XY profile correction and independently projected primary losses."""
from p8_render import *
from matplotlib.lines import Line2D
from p8_triangle_geometry import TRI
def record(fig,name,paths,cap,details):
    details=dict(cases=details,driver=sha(Path(__file__)))
    export(fig,name,paths,cap,details)
    q=jread(DEST/(name+'.json'))
    q.update(plot_script_sha=details['driver'],helper_sha=sha(ROOT/'p8_render.py'))
    save(DEST/(name+'.json'),q)
def projection():
    src=[JOBS/n/m for n in ('tri_index_read','tri_index_final')for m in ('profiles.csv.gz','gates.csv')]
    dig=snapshot(src)
    rows0=defaultdict(list)
    for p in (src[0],src[2]):
        for r in rows(p):
            if r['id'].endswith(('559_1','980_4')):rows0[r['id']].append(r)
    fig,ax=plt.subplots(2,2,figsize=(7.1,4.16),sharey=True)
    fig.subplots_adjust(left=.105,right=.974,top=.91,bottom=.25,wspace=.12,hspace=.65)
    obs={}
    for i,(route,plane)in enumerate([(559,1),(980,4)]):
        old=rows0[f'p8_tri_i{route}_{plane}'];new=rows0[f'p8_tri_j{route}_{plane}']
        x=col(old,'x_um');assert np.array_equal(x,col(new,'x_um'))
        target=col(new,'predicted_fraction');a=col(old,'observed_fraction');b=col(new,'observed_fraction')
        assert np.max(abs(target-col(old,'predicted_fraction')))==0.
        for j,limits in enumerate(([(-80,-69),(73,85)]if i==0 else[(-88,-76),(82,90)])):
            c=ax[i,j];c.grid(axis='both',lw=.38,c='#e4e9ee')
            c.fill_between(x,np.minimum(a,target),np.maximum(a,target),color='#f4dfd3')
            c.plot(x,a,c=GOLD,lw=1.35)
            c.plot(x,b,c=BLUE,lw=2.2)
            c.plot(x,target,c='white',ls=(0,(3,2)),lw=.95)
            c.set(xlim=limits,ylim=(-.065,1.07),yticks=[0,.5,1])
            c.xaxis.set_major_locator(MultipleLocator(2))
            if j==0:c.set_ylabel('Core fraction')
            if i==1:c.set_xlabel('Local transverse x (μm)')
            note(c,'abcd'[i*2+j],f"Route {route}, "+('left edge'if j==0 else'right edge'))
        obs[route]=dict(z_um=float(old[0]['z_um']),old=old[0]['id'],new=new[0]['id'],extent=[float(x[0]),float(x[-1])])
    fig.legend([Line2D([],[],c=GOLD,lw=1.4),Line2D([],[],c=BLUE,lw=2.2),Line2D([],[],c=INK,lw=1.,ls='--')],
        ['Original arc','Corrected profile','Exact annular boundary (white dashes)'],loc='lower center',
        bbox_to_anchor=(.52,.055),ncol=3,columnspacing=1.8)
    fig.text(.52,.031,'Shading marks the original discrepancy.  The computational window ends at x = 90 μm.',ha='center',color=TONE,fontsize=7.6)
    record(fig,'P8_05_triangle_widths',dig,
       '近垂交叉的折射率截面。上、下分别为 559 路与 980 路入射，均取 690 号交叉的位置。纵轴为相对折射率增量。填色为原始圆弧与理论同心圆带的差异。蓝色为修正后的原生输出，白色虚线为理论边界的网格分数。',obs)
def power(tier):
    files=[JOBS/f'tri_fft_{n}_{tier}'/'trace.csv.gz'for n in TRI]+[ROOT/'triangle_690_geometry.json']
    dig=snapshot(files)
    fig,ax=plt.subplots(3,2,figsize=(7.15,5.52),sharex=True,sharey='col')
    fig.subplots_adjust(left=.11,right=.977,top=.922,bottom=.18,wspace=.32,hspace=.43)
    geom=jread(files[-1]);obs={}
    for i,n in enumerate(TRI):
        data=cread(files[i]);s=col(data,'arc_from_first_um')
        g=geom['arcs'][str(n)];sep=g['spacing_um']
        total=col(data,'AB_fund_db');alone=col(data,'A_fund_db')+col(data,'B_fund_db')
        diff=col(data,'fund_interaction_db');guided=col(data,'guided_interaction_db')
        assert np.max(abs(total-alone-diff))<1.e-8
        for j in range(2):
            c=ax[i,j];axis(c)
            for x in (0,sep):c.axvline(x,c=TONE,lw=.7,ls=(0,(2,2)))
            c.set_xlim(-60,180);c.xaxis.set_major_locator(MultipleLocator(40))
            if i==2:c.set_xlabel('Arc distance from first crossing (μm)')
        a,b=ax[i]
        a.plot(s,total,lw=1.45,c=BLUE);a.plot(s,alone,lw=1.25,c=GOLD,ls=(0,(4,2)))
        a.set(ylim=(-.007,.082),yticks=[0,.02,.04,.06,.08],ylabel='Excess loss (dB)')
        b.axhspan(-.005,.005,color='#e9f3f0',lw=0,zorder=-4)
        b.plot(s,diff,c=BLUE,lw=1.4)
        b.plot(s,guided,c=TEAL,lw=1.2,ls=(0,(4,2)))
        b.set(ylim=(-.022,.006),yticks=[-.02,-.01,0,.005],ylabel='ΔL (dB)')
        note(a,'ace'[i],f"Route {n}    #{g['first']} to #{g['last']}")
        note(b,'bdf'[i],f"{sep:.2f} μm spacing")
        obs[n]=dict(events=[g['first'],g['last']],distance_um=sep,samples=len(data),fund_delta_db=float(diff[-1]),guided_delta_db=float(guided[-1]))
    fig.legend([Line2D([],[],c=BLUE,lw=1.5),Line2D([],[],c=GOLD,lw=1.3,ls='--')],['Joint fundamental','Sum of isolated losses'],
         loc='lower center',bbox_to_anchor=(.304,.048),ncol=2,columnspacing=1.1)
    fig.legend([Line2D([],[],c=BLUE,lw=1.5),Line2D([],[],c=TEAL,lw=1.3,ls='--')],['Fundamental','Guided modes'],
         loc='lower center',bbox_to_anchor=(.793,.048),ncol=2,columnspacing=1.1)
    fig.text(.54,.026,'Vertical lines mark the two crossings along each input route.  Shading marks ±0.005 dB.',ha='center',fontsize=7.5,color=TONE)
    record(fig,'P8_06_triangle_power_'+tier,dig,
       '三角交叉群中三个入射方向的沿程损耗和相加偏差。独立正向标量模型，'+tier+' 档。每个方向保留两支臂在主路之外相交的第三个顶点。竖线仅标出主路两个交点。左列基模相对附加损耗，右列基模与导模相加误差。',obs)
def main():
    p=argparse.ArgumentParser();p.add_argument('--tier',choices=['F','U'],default='F')
    a=p.parse_args()
    projection();power(a.tier)
    meta=[]
    for p in sorted(DEST.glob('P8*.json')):
        f=jread(p)
        meta.append(dict(name=f['name'],caption=f['caption'],plot_script_sha=f['plot_script_sha'],source_hashes=f['sources'],
             products=f['products'],frozen_tables=f.get('frozen_tables',{}),metadata=rooted(p)))
    table(DEST/'figure_index.csv',meta)
if __name__=='__main__':main()

