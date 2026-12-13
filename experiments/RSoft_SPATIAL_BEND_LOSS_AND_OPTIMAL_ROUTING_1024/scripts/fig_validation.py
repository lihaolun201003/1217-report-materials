"""Prespecified tests. The grid ladder uses common support, never unmatched rows."""
import figstyle as fs
from figstyle import *
from collections import Counter,defaultdict
import argparse
G=ROOT/'01_geometry_extraction'
NAMES={
 'jump_nnls':'曲率跳变 NNLS','inverse_distance':'反距离加权','piecewise_ridge':'分类岭回归',
 'quadratic_ridge':'二次响应面','matern_gp':'Matérn 高斯过程','independent_M':'分步傅里叶 M',
 'independent_F':'分步傅里叶 F','field_residual':'傅里叶 + 残差回归','paraxial_s28w':'近轴谱元 28',
 'forward_h28w':'单向谱元 28','straight_s16w':'校准谱元 16','straight_s24w':'校准谱元 24'}
SETS={'real_priority':'真实结构','angle_30_to_60':'30°–60°','height_400_plus':'≥ 400 μm',
      'radius_40_plus':'≥ 40 mm','adaptive_native':'补充扫描'}
PRIMARY='straight_s24w'
def ladder(review=False):
    if review:fs.FIG=S/'provisional_figures'/'grid'
    items=[r for r in cread(ROOT/'numerical_convergence.csv') if r['priority']=='True']
    by=defaultdict(dict)
    for r in items:by[r['scope']][r['id']]=r
    assert len(by['fund'])==len(by['guided'])==49
    def block(key):return [r for r in cread(G/'occurrences.csv') if r['board']==key]
    ids={int(r['route_id']):r['id'] for r in block('Z1778')}
    matches={int(r['route_id']):r for r in cread(G/'matched_endpoints.csv')}
    labels=[(matches[637]['new_id'],'637  E',TEAL,'o'),(ids[741],'741  F',BLUE,'D'),
       (matches[637]['control_id'],'637  D',MUTED,'s'),(ids[117],'117  F',PURPLE,'^'),(ids[593],'593  F',ORANGE,'v')]
    tiers=['C','M'] if review else ['C','M','F','U']
    def get(r,k):return float(r['bpm_'+k+'_db'])
    a={s:np.array([[get(r,t) for t in tiers] for r in by[s].values()]) for s in by}
    dif={s:abs(np.diff(v,axis=1)) for s,v in a.items()}
    c=(dif['fund'][:,-1]<=.005).sum();g=(dif['guided'][:,-1]<=.005).sum()
    fig=head(10,'数值可靠性   /   同一几何的网格加密','网格加密对出口附加损耗的影响',
       f'49 个重点结构包含 38 个实际空间组合件和 11 个传统对照。{tiers[-2]} 到 {tiers[-1]} 档的差值在 0.005 dB 以内的有 {c} 个基模结果和 {g} 个三导模结果。',size=(13.,7.67))
    ax=fig.add_axes([.096,.211,.325,.493]);bx=fig.add_axes([.552,.211,.352,.493])
    label(ax,'a    五个重点结构的出口基模附加损耗',y=1.091)
    label(bx,'b    49 个结构的逐次加密差值',y=1.091)
    data=[];xi=np.arange(len(tiers))
    for k,name,col,m in labels:
        y=[get(by['fund'][k],t) for t in tiers]
        ax.plot(xi,y,lw=2.,marker=m,ms=7,color=col,mec='w',mew=.7)
        ax.text(xi[-1]+.126,y[-1],name,ha='left',va='center',color=col,fontsize=10.4,weight='bold')
    ax.xaxis.grid(False);ax.set_ylabel('基模附加损耗（dB）')
    ax.set_xticks(xi,tiers);ax.set_xlim(-.16,xi[-1]+.955)
    ax.set_ylim(0.,max(get(by['fund'][k],t) for k,_,_,_ in labels for t in tiers)*1.088)
    ax.set_xlabel('BeamPROP 网格档位')
    names={k:name for k,name,_,_ in labels}
    allchanges=np.concatenate(list(dif.values())).ravel()*1000.
    assert allchanges.min()>=0
    # asinh near zero avoids inventing a floor in logarithmic plots.
    bx.set_xscale('asinh',linear_width=.5)
    hi=max(10.,max(allchanges)*1.24)
    ticks=[v for v in [0,.25,1,2.5,5,10,25,50,100,250,500] if v<hi]
    bx.set_xlim(-.05,hi);bx.set_xticks(ticks,[f'{x:g}' for x in ticks]);bx.minorticks_off()
    bx.yaxis.grid(False)
    rows=[];pos=[]
    bx.axvspan(-.05,5,color='#EFF7F5',zorder=-2)
    bx.axvline(5,color=RED,lw=1.05,ls=(0,(4,3)))
    bx.text(5,1.014,'5 mdB',va='bottom',ha='center',transform=bx.get_xaxis_transform(),fontsize=9.,color=RED)
    for j,(p,q) in enumerate(zip(tiers,tiers[1:])):
        if j:bx.axhline(j*2.45-.73,color=LITE,lw=.8)
        for l,(s,desc,col) in enumerate([('fund','基模',BLUE),('guided','三导模',TEAL)]):
            y0=j*2.45+l
            rows.append(p+' → '+q+'   '+desc);pos.append(y0)
            v=dif[s][:,j]*1000
            order=np.argsort(np.argsort(v,kind='stable'),kind='stable')
            jitter=((order*17)%49-24)*.011
            bx.scatter(v,y0+jitter,color=col,alpha=.63,s=20,linewidths=.34,edgecolors='w')
            m=float(np.median(v))
            bx.scatter([m],[y0],marker='|',s=190,linewidths=2.1,color=INK,zorder=6)
            bx.text(1.138,y0,f'{int((v<=5).sum()):2d} / 49',transform=bx.get_yaxis_transform(),ha='right',va='center',
                 color=col,fontsize=9.8,weight='bold')
            for i,(k,r) in enumerate(by[s].items()):
                data.append(dict(id=k,highlight=names.get(k),kind=r['kind'],scope=s,lower_tier=p,upper_tier=q,
                      left_loss_db=a[s][i,j],right_loss_db=a[s][i,j+1],absolute_difference_mdb=v[i],target_mdb=5,display_jitter=jitter[i]))
    bx.text(1.137,1.023,'达标数',transform=bx.transAxes,ha='right',va='bottom',fontsize=9.4,color=MUTED)
    bx.set_yticks(pos,rows);bx.set_ylim(pos[-1]+.56,-.55)
    bx.spines['left'].set_visible(False);bx.tick_params(axis='y',length=0,pad=6)
    bx.set_xlabel('相邻档绝对差值（mdB，反双曲正弦刻度）')
    save(fig,'10_grid_convergence','C、M、F、U 的横向网格依次为 0.35、0.25、0.25、0.20 μm，步长为 1、1、0.5、0.5 μm。深色短线为中位数，达标数只统计该次加密。',data)

def ranking(real=False):
    if real:fs.FIG=S/'provisional_figures'/'real'
    src=FIT/'real_priority' if real else FIT
    score=[r for r in cread((src if real else ROOT)/'model_validation.csv') if r['scope']=='fund' and r['split']=='real_priority']
    pred=[r for r in cread(src/'held_out_predictions.csv') if r['scope']=='fund' and r['split']=='real_priority']
    assert len(score)==12 and len(pred)==12*38
    by={r['method']:r for r in score}
    assert set(by)==set(NAMES)
    row=by[PRIMARY]
    assert {int(row['n_train']),int(row['n_cal']),int(row['n_test'])}=={108,27,38}
    p=[r for r in pred if r['method']==PRIMARY]
    fig=head(11,'模型验证   /   真实结构留出','在 38 个真实空间组合件上检验附加损耗预测',
       f'训练 108 个，校准 27 个，留出 38 个。用直波导拍长校准的谱元模型（24）对留出基模损耗的 MAE 为 {float(row["mae_db"]):.4f} dB，最大偏差 {float(row["max_abs_db"]):.4f} dB。',size=(13.05,7.92))
    ax=fig.add_axes([.09,.194,.319,.526]);bx=fig.add_axes([.636,.194,.271,.526])
    ax.set_aspect('equal',adjustable='box')
    tx='a    校准谱元 24 与 BeamPROP 中档'
    label(ax,tx,y=1.05);label(bx,'b    十二种方法的留出 MAE',x=-.383,y=1.05)
    vals=[float(r[k]) for r in p for k in ['true_db','estimate_db']]
    lo=math.floor((min(vals)-.006)*20.)/20;hi=math.ceil((max(vals)+.008)*20.)/20
    xx=np.linspace(lo,hi,80)
    ax.plot(xx,xx,c=MUTED,lw=1.1,ls='--')
    for kind,col,m,name in [('through_ramp',BLUE,'o','穿弯长坡'),('skew_turn',ORANGE,'^','倾斜双圆弧'),('long_ramp',TEAL,'s','长坡')]:
        d=[r for r in p if r['kind']==kind]
        if d:ax.scatter([float(r['true_db']) for r in d],[float(r['estimate_db']) for r in d],
                     c=col,s=49,marker=m,alpha=.92,edgecolors='white',linewidths=.8,label=f'{name}  {len(d)}',zorder=3)
    ax.set_xlim(lo,hi);ax.set_ylim(lo,hi)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6));ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.legend(loc='upper left',frameon=False,handletextpad=.25,labelspacing=.3,borderaxespad=.5)
    ax.set_xlabel('原生基模附加损耗（dB）');ax.set_ylabel('模型预测值（dB）')
    ax.text(.96,.074,'R² = '+f'{float(row["r2"]):.3f}',fontsize=11.,transform=ax.transAxes,color=TEAL,ha='right',weight='bold')
    vals=np.array([float(by[k]['mae_db']) for k in NAMES])*1000
    yp=np.arange(len(NAMES));mx=max(vals)
    bx.grid(axis='y',visible=False);bx.tick_params(axis='y',length=0,pad=8)
    bx.set_xlim(0,mx*1.06)
    bx.set_yticks(yp,list(NAMES.values()))
    bx.set_ylim(11.62,-.62)
    bx.axhline(4.5,ls=(0,(4,3)),lw=.85,color='#94AABA')
    for i,(k,name) in enumerate(NAMES.items()):
        col=TEAL if k==PRIMARY else '#597E9F' if i>=5 else '#BD794F'
        bx.barh(i,vals[i],height=.5,color=col)
        bx.text(1.17,i,f'{vals[i]:.2f}',va='center',ha='right',transform=bx.get_yaxis_transform(),fontsize=9.4,color=col,weight='bold' if k==PRIMARY else 'regular')
        if k==PRIMARY:
            bx.get_yticklabels()[i].set_color(TEAL);bx.get_yticklabels()[i].set_weight('bold')
    bx.text(1.17,1.04,'mdB',va='bottom',ha='right',transform=bx.transAxes,color=MUTED,fontsize=9.4)
    bx.xaxis.set_major_locator(MaxNLocator(nbins=5))
    bx.set_xlabel('平均绝对误差（mdB）')
    save(fig,'11_native_prediction','模型按方法族排列。五种纯几何拟合列在上方，七种含场传播的方法列在下方。校准谱元只使用直波导拍长。v3 空间条目取自实际几何的原生求解。',pred)


def grid():
    from matplotlib.colors import LogNorm
    score=cread(ROOT/'model_validation.csv')
    assert len(score)==72
    SETS={k:v for k,v in globals()['SETS'].items() if k in ('real_priority','angle_30_to_60','height_400_plus')}
    table={(r['method'],r['split'],r['scope']):r for r in score}
    n=len(NAMES);m=len(SETS)
    fields=[]
    for s in ['fund','guided']:
        fields.append(np.array([[float(table[k,f,s]['mae_db'])*1000 for f in SETS] for k in NAMES]))
    lo,hi=np.min(fields),np.max(fields)
    assert lo>0
    norm=LogNorm(vmin=lo,vmax=hi)
    fig=head(24,'模型验证   /   适用范围','不同留出条件下的预测误差',
       '三组均取真实几何的 BeamPROP M 档结果。色深表示平均绝对误差增大，两图共用对数色标。',size=(13.25,8.41))
    for k,(d,s,name) in enumerate(zip(fields,['fund','guided'],['a    基模','b    三导模合计'])):
        ax=fig.add_axes([.19+.372*k,.195,.346,.516])
        label(ax,name,y=1.127)
        ax.grid(False);ax.set_frame_on(False)
        q=ax.imshow(d,aspect='auto',cmap=SEQ,norm=norm)
        for b in np.arange(.5,n,1):ax.axhline(b,lw=1.2,color='white')
        for b in np.arange(.5,m,1):ax.axvline(b,lw=1.2,color='white')
        ax.set_yticks(np.arange(n),list(NAMES.values()) if not k else ['']*n)
        ax.set_xticks(np.arange(m),list(SETS.values()))
        ax.tick_params(axis='x',labeltop=True,labelbottom=False,labelsize=9.5,pad=7,length=0)
        ax.tick_params(axis='y',labelsize=9.8,pad=8,length=0)
        for i in range(n):
            for j in range(m):
                v=d[i,j]
                col='white' if norm(v)>.64 else INK
                ax.text(j,i,f'{v:.2f}' if v<10. else f'{v:.1f}',color=col,va='center',ha='center',fontsize=9.9)
        for j,f in enumerate(SETS):
            counts={int(table[method,f,s]['n_test']) for method in NAMES}
            assert len(counts)==1
            ax.text(j,n+.01,f'n = {next(iter(counts))}',color=MUTED,fontsize=9.2,ha='center',va='center')
    c=fig.add_axes([.925,.195,.011,.516])
    cb=fig.colorbar(q,cax=c)
    cb.outline.set_visible(False);cb.ax.tick_params(length=0,pad=4,labelsize=9.4,which='both')
    ticks=[a for a in [.01,.05,.1,.5,1,5,10,50,100,500] if lo<=a<=hi]
    cb.set_ticks(ticks,labels=[f'{a:g}' for a in ticks])
    cb.ax.set_title('mdB',loc='left',fontsize=9.9,color=INK,pad=10)
    save(fig,'24_holdout_conditions','第一列使用原定的重点留出集。后两列在预设区间内保留有原生结果的真实几何，属于回顾性比较。三组测试集有重叠。',score)
if __name__=='__main__':
    if '--layout' in sys.argv:ladder(True)
    elif '--real' in sys.argv:ranking(True)
    else:
        ladder()
        ranking()
        grid()

