"""Generate the six report figures and their plotted source tables."""
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,colors
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from study import *
from finish import EX,identity,collection
from validate import vc
from vbr import geometry as vg
F=ROOT/'09_figures'
NAMES={'variable_radius':'可变半径','G4':'G4','G5':'G5','G6':'G6','G7':'G7','variable_radius_theta5':'可变半径 → E3','G4_theta5':'G4 → E3','G6_theta45':'G6 → E3 · 45°','G6_theta5':'G6 → E3','G7_theta45':'G7 → E3 · 45°','G7_theta5':'G7 → E3'}
font=next((f.name for f in font_manager.fontManager.ttflist if f.name=='Microsoft YaHei'),'SimHei')
plt.rcParams.update({'font.family':font,'axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white','axes.titlelocation':'left','axes.titlesize':14,'savefig.dpi':180,'axes.grid':True,'grid.color':'#e5e9ed','axes.axisbelow':True})
def finish(fig,name):
    fig.tight_layout(pad=1.4);fig.savefig(F/(name+'.png'),bbox_inches='tight');plt.close(fig)
def main():
    named={}
    for e in evidence():
        k=e['scheme'];named[k]=read(geom_path(k).parent/'raw_replay.json')
    for p in (ROOT/'04_joint_geometry_optimization/refinement').glob('*/metrics.json'):named[p.parent.name]=read(p)
    runs=[r for r in collection() if r['status']=='searched']
    fig,ax=plt.subplots(figsize=(8,4.9))
    rset={identity(r):r for r in runs}
    ax.scatter([r['events'] for r in rset.values()],[r['mean_db'] for r in rset.values()],s=15,c='#aabec9',label='种子试验与标签投影')
    for k in ('G4','variable_radius','G5','G6','G7','G4_theta5','variable_radius_theta5','G6_theta45','G6_theta5'):
        m=named[k];new='theta' in k
        ax.scatter(m['events'],m['mean_db'],s=38,marker='D' if new else 'o',color='#be5a2c' if new else '#16667e',zorder=3)
    for k,offset in [('variable_radius_theta5',(14,-8)),('G4',(-28,7)),('G6',(6,4)),('G6_theta5',(8,-8)),('G6_theta45',(-4,-20))]:
        m=named[k];ax.annotate(NAMES[k],(m['events'],m['mean_db']),xytext=offset,textcoords='offset points',fontsize=9)
    ax.set(xlabel='实际同层交叉事件数',ylabel='平均综合基模损耗 (dB)',title='同一交叉数可以对应不同的整板平均损耗');ax.legend(loc='upper left',frameon=False)
    finish(fig,'01_crossings_vs_loss')
    fig,ax=plt.subplots(figsize=(8.5,4.7));ks=['G4','variable_radius','variable_radius_theta5','G6','G6_theta5','G6_theta45']
    x=np.arange(len(ks));bottom=np.zeros(len(ks))
    for field,lbl,c in [('propagation_db','传播','#568698'),('lift_db','完整升降','#e3aa65'),('crossing_db','交叉','#a8585c'),('planar_db','平面弯曲包络','#33495a')]:
        vals=np.array([named[k][field] for k in ks]);ax.bar(x,vals,bottom=bottom,color=c,label=lbl,width=.68);bottom+=vals
    for i,v in enumerate(bottom):ax.text(i,v+.017,f'{v:.3f}',ha='center',fontsize=9)
    ax.set_xticks(x,[NAMES[k] for k in ks],rotation=12);ax.set(ylabel='单通道平均分量 (dB)',ylim=(0,1.43),title='完整三维路径的损耗分量');ax.legend(ncol=4,loc='upper left',frameon=False)
    finish(fig,'02_components')
    fig,axes=plt.subplots(1,2,figsize=(10,4.5))
    for seed in (17,41,83):
        r=read(ROOT/'03_simulated_annealing'/f'variable_radius_E2_{seed}.json'); h=r['history']
        axes[0].plot([v['step'] for v in h],[v['best']/1024 for v in h],label=str(seed))
        r=read(EX/'runs'/f'variable_radius_B_5_{seed}.json');h=r['history']
        axes[1].plot([v['step'] for v in h],[v['best']/1024 for v in h],label=str(seed))
    axes[0].set(title='全高度标签退火 E2',xlabel='标签提议次数',ylabel='历次最低代理均值 (dB)')
    axes[1].set(title='真实几何损耗退火 B',xlabel='单线或双线提议次数',ylabel='历次最低物理均值 (dB)')
    axes[1].legend(title='种子',frameon=False)
    finish(fig,'03_convergence')
    fig,axes=plt.subplots(1,2,figsize=(10,4.4),sharex=True)
    for ax,k in zip(axes,['G6','G7']):
        xx=[];yy=[]
        for t in (5,10,15,20,30,40,45):
            ys=[r['mean_db'] for r in runs if r['start']==k and r['theta']==t and r['mode']==('B' if t==5 else 'C' if t==45 else 'scan')]
            if ys:xx.append(t);yy.append(min(ys));ax.scatter([t]*len(ys),ys,c='#92a8b0',s=15)
        ax.plot(xx,yy,'o-',color='#14667a',linewidth=1.5);ax.set(title=k+' 同起点',xlabel='最小交叉角门槛 (°)');ax.set_xticks([5,15,30,45,60]);ax.axvline(60,ls=':',c='#aaa')
        ax.text(.98,.04,'60°：候选库无可行解',transform=ax.transAxes,ha='right',fontsize=9)
    axes[0].set_ylabel('完整 1024 路方案平均损耗 (dB)')
    finish(fig,'04_angle_policy')
    fig,axes=plt.subplots(1,2,figsize=(10,4.5))
    for k in ['G4','variable_radius','variable_radius_theta5','G6_theta45']:
        if 'theta' in k: v=np.array([float(r['total_db']) for r in rows(ROOT/'04_joint_geometry_optimization/refinement'/k/'per_route_loss.csv')])
        else:v=np.load(geom_path(k).parent/'budget.npy')[:,:4].sum(1)
        for ax in axes:ax.plot(np.sort(v),np.arange(1,1025)/1024,label=NAMES[k],linewidth=1.4)
    axes[0].set(title='全部通道',xlabel='通道基模损耗 (dB)',ylabel='通道累计比例',xlim=(0,4.5));axes[1].set(title='高损耗尾部',xlabel='通道基模损耗 (dB)',ylim=(.94,1.002),xlim=(1.45,4.5))
    axes[0].legend(frameon=False,fontsize=9)
    finish(fig,'05_loss_distribution')
    doc=read(ROOT/'04_joint_geometry_optimization/refinement/variable_radius_theta5/routes_l3d.json')
    fig=plt.figure(figsize=(10.5,5.6));ax=fig.add_subplot(121,projection='3d'); side=fig.add_subplot(122)
    norm=colors.Normalize(-.325,.625); cm=plt.get_cmap('viridis')
    lines=[];cs=[];pairs=[]
    for r in doc['routes']:
        points=[]
        for p in r['parts']:
            if p['kind']=='transition':points.extend(vc.sample_transition_3d(p,.15))
            else:points.extend([(q[0],q[1],p['z_mm']) for q in vg.sample_chain(p['primitives'],step=2,arc_step_deg=5)])
        lines.append(np.asarray(points));cs.append(cm(norm(r['target_z_mm'])))
        if int(r['route_id']) in (1,26,444):
            ar=np.array(points);dist=np.r_[0,np.linalg.norm(np.diff(ar,axis=0),axis=1).cumsum()]
            side.plot(dist,ar[:,2],label='路线 '+str(r['route_id']))
    ax.add_collection3d(Line3DCollection(lines,colors=cs,linewidths=.35,alpha=.52),autolim=False)
    ax.set(xlim=(0,150),ylim=(0,150),zlim=(-.35,.65),xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title='全板 1024 条路线');ax.set_box_aspect((1,1,.43));ax.view_init(26,-54)
    side.set(title='三条路线的高度剖面',xlabel='沿路径距离 (mm)',ylabel='物理高度 (mm)',ylim=(-.35,.65));side.legend(frameon=False)
    fig.suptitle('最低名义损耗方案  ·  3D 视图放大了高度轴',fontsize=14)
    finish(fig,'06_best_routes_3d')
if __name__=='__main__':main()

