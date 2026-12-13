"""Model, process and peak sensitivity. All non-nominal data are pre-existing records."""
from figstyle import *
D=MILP/'ceilings'
def compare():
    rows=cread(D/'evaluation.csv')
    keys=['O1','O2','R0','R1','R3','O3','O6','O7']
    labels=['O1    定次均值','O2    定次峰值','R0    22 组守峰','R1    保留峰值¹','R3    完整数据','O3    自由均值','O6    多目标','O7    稳健均值']
    fig=head(43,'稳健性   /   整路模型与单因素扰动','平均损耗的改善能跨模型保持，峰值的改善取决于情景',
        '每点均与同一模型、同一参数下的 O0 相减。菱形为 v3.0 名义值，圆点含 7 种整路传播模型及 7 个扰动的两级分辨率。',size=(13.2,7.8))
    pos=np.arange(len(keys))
    a=fig.add_axes([.162,.193,.312,.503]);b=fig.add_axes([.572,.193,.303,.503])
    label(a,'a    均值差    /    全部小于零')
    label(b,'b    峰值差    /    向右越过零线表示变差')
    for ax,title,lim,xt,field in [(a,'平均损耗',(-14,.45),[-12,-9,-6,-3,0],'delta_mean_db'),
                                  (b,'最大损耗',(-102,98),[-80,-40,0,40,80],'delta_peak_db')]:
        ax.set(xlim=lim,ylim=(7.63,-.64),xticks=xt,yticks=pos,yticklabels=labels if ax==a else [],xlabel=title+'相对 O0 的变化  /  mdB')
        ax.tick_params(axis='y',length=0,pad=9)
        ax.yaxis.grid(False);ax.axhspan(1.5,4.5,color='#EFF6F6',zorder=-2)
        ax.axvline(0,lw=1.0,color=INK,ls=(0,(4,2)))
        for i,tag in enumerate(keys):
            group=[v for v in rows if v['board']==tag]
            assert len(group)==22 and group[0]['profile']=='v3'
            v=np.array([float(r[field]) for r in group])*1000
            assert v.min()>=lim[0] and v.max()<=lim[1]
            ax.hlines(i,v.min(),v.max(),color=MUTED,lw=.8,alpha=.6)
            jitter=(np.arange(21)*8%21-10)*.021
            ax.scatter(v[1:],jitter+i,c=[ORANGE if x>1.e-9 else TEAL if x< -1.e-9 else MUTED for x in v[1:]],
                   edgecolors='white',lw=.35,s=24,alpha=.83,zorder=3)
            ax.scatter(v[0],i,c=DEEP,edgecolor='white',marker='D',lw=.85,s=54,zorder=4)
            if ax==b:
                bad=sum(int(x['delta_peak_ndb'])>0 for x in group)
                ax.text(1.224,i,f'{bad} / 22',ha='right',va='center',transform=ax.get_yaxis_transform(),
                        color=ORANGE if bad else TEAL,weight='bold',fontsize=10.5)
    b.text(1.224,1.048,'变差组数',ha='right',va='bottom',color=SUB,transform=b.transAxes,fontsize=10.1)
    save(fig,'43_ensemble_peak_changes','¹ R1 保留 O2 名义峰值，最小化最坏峰值增量。22 组含相关模型和重复工况，不能用组数估计概率。前五种方案均为 1778 次。',rows)
def stresses():
    folder=ROB/'board'
    data=cread(folder/'process_board_summary.csv')
    coverage=cread(folder/'process_coverage.csv')
    example=cread(D/'process_report.csv')
    ks=[r['profile'] for r in example]
    tags=['O0','O2','O3','R0','R3']
    stats={(r['board'],r['scenario']):r for r in data if r['scope']=='fund'}
    L=['边长  6.75 µm','7.25 µm','折射率差  −5%','+5%','波长  1290 nm','1330 nm','层距  49 µm','51 µm','XY  −0.1%','+0.1%']
    fig=head(44,'工程压力   /   独立局部复场计算','假设折射率差减小 5%，原板的平均损耗上升 0.0168 dB',
       '局部 M 档以同网格的扰动减名义值。右图统计 1024 条路线中具备全部所需数据的条数。缺一条就不报告该情景的整板均值。',size=(13.35,8.24))
    a=fig.add_axes([.163,.179,.28,.524]);b=fig.add_axes([.504,.179,.14,.524]);c=fig.add_axes([.711,.179,.239,.524])
    label(a,'a    O0 均值相对名义值的变化')
    label(b,'b    R3 减 O0')
    label(c,'c    各情景的已覆盖路线')
    pos=np.arange(len(ks))
    for ax in [a,b,c]:
        ax.set(ylim=(9.55,-.55),yticks=pos,yticklabels=L if ax==a else [])
        ax.yaxis.grid(False);ax.tick_params(axis='y',length=0,pad=10)
        for k in range(1,10,4):ax.axhspan(k-.5-1,k+.5,color=PALE,zorder=-2)
        for k in [1.5,3.5,5.5,7.5]:ax.axhline(k,color=LITE,lw=.9)
    a.set(xlim=(-10.2,21.6),xticks=[-5,0,5,10,15,20],xlabel='差值  /  mdB')
    b.set(xlim=(-6.45,.4),xticks=[-6,-4,-2,0],xlabel='差值  /  mdB')
    c.set(xticks=range(5),xticklabels=tags,xlim=(-.5,4.5));c.xaxis.grid(False)
    c.spines['bottom'].set_visible(False);c.spines['left'].set_visible(False)
    c.tick_params(axis='x',length=0,pad=8)
    for ax in [a,b]:ax.axvline(0,color=SUB,lw=.95)
    source=[]
    by={(v['board'],v['scenario']):int(v['complete_routes']) for v in coverage}
    for i,s in enumerate(ks):
        v=1.e3*float(stats['O0',s]['mean_change_db'])
        r=1.e3*float(example[i]['mean_change_db'])
        assert abs(r-1e3*(float(stats['R3',s]['v3_plus_delta_mean_db'])-float(stats['O0',s]['v3_plus_delta_mean_db'])))<1.e-6
        for ax,loss in [(a,v),(b,r)]:
            col=ORANGE if loss>0 else TEAL
            ax.barh(i,loss,height=.48,color=col)
            ax.text(loss+(.4 if ax is a else .11)*np.sign(loss),i,f'{loss:+.2f}',color=col,
                 ha='right' if loss<0 else 'left',va='center',fontsize=9.35,weight='bold')
        for j,t in enumerate(tags):
            n=by[t,s];cl=TEAL if n==1024 else '#F3E4D9'
            assert (n==1024)==((t,s) in stats)
            c.add_patch(Rectangle((j-.483,i-.476),.966,.952,ec='white',fc=cl))
            c.text(j,i,str(n),ha='center',va='center',fontsize=9.3,color='white' if n==1024 else '#8D4121')
            source.append(dict(board=t,scenario=s,covered=n,omitted=1024-n,
                         difference_R3_minus_O0_db=r/1e3 if t=='R3' else None,**{k:w for k,w in stats.get((t,s),{}).items() if k not in ('scenario','board')}))
    save(fig,'44_process_coverage','单因素假设，无实测容差分布。R3 排除任何一项缺测的路径并另设峰值约束。几何缩放可能违反间距或半径要求。',source)
if __name__=='__main__':
    compare();stresses()
