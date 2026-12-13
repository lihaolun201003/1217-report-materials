"""High-density views of the 1024-channel budgets, physical port order and tails."""
import figstyle as fs
from figstyle import *
from collections import Counter,defaultdict
import re,argparse
SCOPES=['fund','guided']
ORDER=ORD
COLORS={'G4':GOLD,'variable_radius':PURPLE,'Z8204':ORANGE,'Z2993':BLUE,'Z2177':'#567995','Z1778':TEAL}
COMPARE=['Z8204','variable_radius','Z2177','Z1778']
COMP=[('propagation','传播','#496A83'),('planar_bend','平面弯','#7AB7BE'),('vertical_transition','垂直升降',TEAL),
      ('combination','空间组合件',GOLD),('crossing','同层交叉',ORANGE)]
def load(layout=False):
    source=defaultdict(list);summary={}
    if layout:
        # A layout review on actual, independent continuous runs only. Stay outside Git.
        fs.FIG=S/'provisional_figures'/'continuous'
        d=ROOT/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
        q={(r['board'],r['route_hash']):r for r in cread(d/'frozen_crossings.csv')}
        with gzip.open(ME/'coherent/h28w_history.csv.gz','rt') as f:
            for r in csv.DictReader(f):
                b=r['board']
                if b not in ORDER:continue
                for s in SCOPES:
                    v=float(r[s+'_without_crossing_db'])
                    if r['crossing_excluded']=='True':v+=float(q[b,r['route_hash']][s+'_db'])
                    source[b,s].append(dict(board=b,scope=s,route_id=int(r['route_id']),route_hash=r['route_hash'],total_db=v))
        summary={(r['board'],r['scope']):r for r in cread(BE/'coherent_summary.csv') if r['model']=='h28w'}
    else:
        from board import require_accepted
        require_accepted()
        for r in cread(ROOT/'per_route_loss.csv'):source[r['board'],r['scope']].append(r)
        summary={(r['board'],r['scope']):r for r in cread(ROOT/'board_comparison.csv')}
    assert len(source)==len(summary)==24
    for k,v in source.items():
        assert [int(r['route_id']) for r in v]==list(range(1,1025))
        assert abs(mean([float(r['total_db']) for r in v])-float(summary[k]['mean_db']))<1.e-8,k
    return source,summary

def heatmap(src,stats,layout=False):
    rows=src['Z1778','fund']
    P=jread(Z/'result/routes_ramp.json')
    if not isinstance(P['routes'],list):raise ValueError('input')
    hmap={}
    for r in P['routes']:
        i=int(r['route_id'])
        assert uid(r)==rows[i-1]['route_hash']
        for s in ['source','target']:
            name=r[s+'_endpoint']
            m=re.fullmatch('([NSEW])([0-9]+):([12]):([0-9]+)',name)
            assert m is not None
            direction=m[1];block=int(m[2]);layer=int(m[3]);port=int(m[4])
            k=direction,block,layer,port
            assert k not in hmap
            hmap[k]=dict(side=direction,block=block,port_row=layer,channel=port,role=s,endpoint=name,
                      route_id=i,route_hash=rows[i-1]['route_hash'],fund_db=float(rows[i-1]['total_db']),
                      guided_db=float(src['Z1778','guided'][i-1]['total_db']))
    assert len(hmap)==2048
    V=np.array([float(r['total_db']) for r in rows])
    m=int(np.argmax(V))+1
    p=np.quantile(V,.95)
    lo=math.floor(min(V)*10)/10;hi=math.ceil(max(V)*10)/10
    norm=Normalize(lo,hi)
    fig=head(12,'整板性能   /   物理端口',f'1778 次方案的逐路基模损耗与端口位置',
        ('独立连续传播布局检查。' if layout else '')+f'每条路线在输入与输出端各显示一次。橙框标出损耗最高的第 {m} 路，基模总损耗 {max(V):.3f} dB。',size=(13.0,8.65))
    x0=.092;w=.176;h=w*13./8.65;step=.202
    for layer in (1,2):
        bottom=.464 if layer==1 else .137
        fig.text(.036,bottom+h/2,'端口第 '+str(layer)+' 排',va='center',ha='center',rotation=90,fontsize=11.2,weight='bold',color=DEEP)
        for j,(d,name) in enumerate(zip('NESW',['北侧 N','东侧 E','南侧 S','西侧 W'])):
            ax=fig.add_axes([x0+step*j,bottom,w,h])
            arr=np.array([[hmap[d,b,layer,k]['fund_db'] for k in range(1,17)] for b in range(1,17)])
            ax.grid(False)
            q=ax.imshow(arr,cmap=SEQ,norm=norm,interpolation='nearest')
            if layer==1:label(ax,name,y=1.06)
            ax.set_xticks([0,3,7,11,15],[1,4,8,12,16]);ax.set_yticks([0,3,7,11,15],[1,4,8,12,16])
            ax.tick_params(length=0,labelsize=8.6,pad=3.3)
            for v in np.arange(.5,15,1):
                ax.axhline(v,color='white',lw=.45,alpha=.42)
                ax.axvline(v,color='white',lw=.45,alpha=.42)
            for i,k in np.argwhere(arr==V[m-1]):
                ax.add_patch(Rectangle((k-.5,i-.5),1.,1.,edgecolor='#FF9D4A',lw=2.4,fill=False,clip_on=False))
            if j==0:ax.set_ylabel('组号',labelpad=3)
            if layer==2:ax.set_xlabel('组内通道号',labelpad=3)
            for a in ax.spines.values():a.set_visible(False)
    cbax=fig.add_axes([.897,.137,.014,.591])
    cb=fig.colorbar(q,cax=cbax)
    cb.outline.set_visible(False);cb.ax.tick_params(length=0,pad=4,labelsize=8.9)
    cb.ax.set_title('dB',loc='left',fontsize=10.5,color=INK,pad=10)
    cb.ax.axhline(p,color='w',lw=1.4)
    cb.ax.plot([.5],[p],marker='<',ms=5,color='w')
    fig.text(.887,.744,'基模',fontsize=10,color=MUTED,ha='right')
    ids=[a['endpoint'] for a in hmap.values() if a['route_id']==m];assert len(ids)==2
    save(fig,'12_endpoint_heatmap',f'横轴按组内通道 1–16，纵轴按端口组 1–16 排列。第 {m} 路连接 {ids[0]} 和 {ids[1]}。色标白线标记全板 P95，即 {p:.3f} dB。',list(hmap.values()))

def distributions(src,stats,layout=False):
    c='fund';A=lambda b:np.array([float(x['total_db']) for x in src[b,c]])
    b0,b1='Z1778','variable_radius'
    g0,g1=stats[b0,c],stats[b1,c]
    pr=lambda r:float(r['p95_db'])
    fig=head(13,'整板性能   /   分布与累积概率','逐路损耗分布与高损耗尾部',
        ('独立连续模型布局检查。' if layout else '')+f'每个方案均包含 1024 路。由可变半径方案改为 1778 次方案，基模 P95 从 {pr(g1):.3f} dB 变为 {pr(g0):.3f} dB。')
    ax=fig.add_axes([.083,.207,.381,.486]);cx=fig.add_axes([.564,.207,.378,.486])
    label(ax,'a    每 0.08 dB 区间内的通道占比',y=1.075)
    label(cx,'b    由低到高的经验累积分布',y=1.075)
    limit=max(np.max(A(b)) for b in COMPARE)
    bins=np.arange(0.,limit+.161,.08)
    data=[];handles=[]
    for b in COMPARE:
        v=A(b)
        col=COLORS[b]
        h,_=np.histogram(v,bins)
        assert h.sum()==1024
        y=h*100/1024
        patt='--' if b=='Z2177' else ':' if b=='variable_radius' else '-'
        ax.stairs(y,bins,color=col,alpha=.97,ls=patt,lw=2.1 if b=='Z1778' else 1.65)
        if b=='Z1778':ax.stairs(y,bins,color=col,alpha=.09,fill=True)
        asc=np.argsort(v,kind='stable')
        ux=v[asc];perc=np.arange(1,len(v)+1)*100/1024
        line,=cx.step(np.r_[0,ux,bins[-1]],np.r_[0.,perc,100.],where='post',lw=2.3 if b=='Z1778' else 1.75,ls=patt,c=col,label=lab(b))
        handles.append(line)
        for ix,j in enumerate(asc):
            data.append(dict(board=b,route_id=int(j)+1,fund_db=v[j],rank=ix+1,cumulative=perc[ix]/100,
              bin_left=bins[np.searchsorted(bins,v[j],side='right')-1],bin_width=.08))
        p=np.quantile(v,.95)
        cx.scatter([p],[95],s=30,fc=col,edgecolors='w',lw=.7,zorder=7)
    cx.axhline(95,lw=.9,c=MUTED,ls=(0,(3,3)))
    halo(cx.text(.04,96.1,'P95',fontsize=9.7,color=MUTED))
    for k in [ax,cx]:
        k.set_xlabel('基模总损耗（dB）')
        k.set_xlim(0,bins[-1]);k.yaxis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g}%'))
    ax.set_ylabel('区间占比');cx.set_ylabel('通道累计占比')
    cx.set_ylim(-1,103)
    cx.legend(handles=handles,loc='lower right',labelspacing=.72,handlelength=2.45)
    save(fig,'13_channel_distribution','颜色与线型在两图中保持一致。阶梯分布使用实际通道数，圆点为按线性分位数计算的 P95。均值与分位数均在 dB 域统计。',data)


def compare(src,stats,layout=False):
    code='fund'
    t=lambda b,s,k:float(stats[b,s][k+'_db'])
    x=np.arange(len(ORDER))
    diff=t('variable_radius',code,'mean')-t('Z1778',code,'mean')
    dt=t('Z2188',code,'mean')-t('Z2177',code,'mean')
    fig=head(14,'整板性能   /   统一口径','各布线方案的平均损耗、P95 和最大值',
       ('独立连续模型布局检查。' if layout else '')+f'以 1778 次方案为基准，可变半径方案的基模均值高出 {diff:.3f} dB。2188 次与 2177 次方案的基模均值之差为 {dt:+.5f} dB。',size=(13.1,7.9))
    data=[];handles=[]
    cap=math.ceil(max(t(b,s,'max') for b in ORDER for s in SCOPES)*2.)/2.
    for j,(scope,desc,col) in enumerate(zip(SCOPES,['a    基模接收','b    三导模合计接收'],[BLUE,TEAL])):
        ax=fig.add_axes([.125+j*.443,.179,.34,.541])
        label(ax,desc,y=1.049)
        ax.grid(axis='y',visible=False)
        ax.set_xlim(0,cap*1.035);ax.set_ylim(len(ORDER)-.45,-.55)
        ax.set_yticks(x,[lab(b) for b in ORDER])
        ax.tick_params(axis='y',length=0,pad=9,labelsize=10)
        ax.set_xlabel('总损耗（dB）')
        ax.axhline(4.5,ls=(0,(4,3)),color='#A9BDC6',lw=.95)
        ax.spines['left'].set_visible(False)
        ax.text(1.049,1.013,'均值 / dB',fontsize=9.4,va='bottom',ha='center',color=MUTED,transform=ax.transAxes)
        for i,b in enumerate(ORDER):
            v,p,w=[t(b,scope,a) for a in ['mean','p95','max']]
            assert v<p<=w
            if b=='Z1778':
                ax.axhspan(i-.45,i+.45,facecolor='#E7F5F2',zorder=-2,ec='none')
                ax.get_yticklabels()[i].set_color(TEAL);ax.get_yticklabels()[i].set_weight('bold')
            ax.plot([v,p,w],[i]*3,lw=1.65,c='#97B1BC',zorder=1)
            for u,c,m,sz in [(v,col,'o',49),(p,GOLD,'D',33),(w,ORANGE,'|',98)]:
                ax.scatter([u],[i],color=c,marker=m,s=sz,linewidths=1.85 if m=='|' else .78,
                        **(dict(edgecolors='w') if m!='|' else {}),zorder=4)
            ax.text(1.049,i,f'{v:.3f}',ha='center',va='center',transform=ax.get_yaxis_transform(),
                fontsize=10.2,weight='bold' if b=='Z1778' else 'regular',color=TEAL if b=='Z1778' else INK)
            data.append(dict(board=b,scope=scope,mean_db=v,p95_db=p,max_db=w))
        curve=[Line2D([],[],c=c,marker=m,linestyle='',markersize=z,label=d,markeredgewidth=1.6 if m=='|' else .5)
           for c,m,z,d in [(col,'o',6.8,'均值'),(GOLD,'D',5.5,'P95'),(ORANGE,'|',10,'最大值')]]
        ax.legend(handles=curve,ncols=3,loc='lower right',bbox_to_anchor=(.878,1.047),borderaxespad=0,
             fontsize=9.3,columnspacing=.82,handletextpad=.18,handlelength=1.05)
    save(fig,'14_board_comparison','虚线上方为保留同层交叉的五块板，下方为零交叉方案，数字表示升降次数。圆点到竖线的距离反映高损耗尾部的跨度。',data)

def components(src,stats):
    def take(r,k):
        if k=='combination':
            return math.fsum(float(r[h+'_mean_db']) for h in ('skew_turn','long_ramp','through_ramp'))
        return float(r[k+'_mean_db'])
    a=stats['Z1778','fund'];mu=float(a['mean_db'])
    prop=take(a,'propagation');part=take(a,'combination')
    fig=head(15,'整板性能   /   损耗构成','传播、弯曲、升降与同层交叉的平均损耗',
       f'1778 次方案的传播损耗为 {prop:.4f} dB，占基模均值的 {prop/mu:.1%}。17 个空间组合件分摊至 1024 路后，平均贡献为 {part:.4f} dB。',size=(13.1,7.9))
    ax=fig.add_axes([.124,.182,.492,.528]);bx=fig.add_axes([.707,.182,.23,.528])
    label(ax,'a    每条路线的平均损耗构成',y=1.045)
    label(bx,'b    空间组合件的平均贡献',y=1.045)
    arr=np.array([[take(stats[b,'fund'],k) for k,_,_ in COMP] for b in ORDER])
    assert np.all(arr>=0) and np.allclose(np.sum(arr,axis=1),[float(stats[b,'fund']['mean_db']) for b in ORDER],atol=1.e-8)
    ii=np.arange(len(ORDER))
    for axis in [ax,bx]:
        axis.set_yticks(ii,[lab(b) for b in ORDER] if axis is ax else ['']*len(ORDER))
        axis.set_ylim(len(ORDER)-.45,-.55)
        axis.grid(axis='y',visible=False)
        axis.axhline(4.5,ls=(0,(4,3)),color='#A9BDC6',lw=.95)
        axis.spines['left'].set_visible(False)
        axis.tick_params(axis='y',length=0,pad=8,labelsize=10)
        axis.axhspan(len(ORDER)-1.44,len(ORDER)-.56,facecolor='#E7F5F2',zorder=-2,ec='none')
    for j,(k,l,c) in enumerate(COMP):
        ax.barh(ii,arr[:,j],height=.589,left=arr[:,:j].sum(axis=1),color=c,label=l,ec='none')
    ax.set_xlabel('基模总损耗（dB）');bx.set_xlabel('平均基模附加损耗（mdB）')
    ax.set_xlim(0,arr.sum(axis=1).max()*1.022)
    ax.legend(ncols=5,bbox_to_anchor=(.0,-.153),loc='upper left',borderaxespad=0,handlelength=1.12,columnspacing=.95,handletextpad=.4)
    data=[]
    extent=arr[:,3].max()*1000
    assert extent>0
    bx.set_xlim(0.,extent*1.5)
    bx.xaxis.set_major_locator(MaxNLocator(nbins=4))
    for j,(b,row) in enumerate(zip(ORDER,arr)):
        x=row[3]*1000.
        n=int(stats[b,'fund']['n_spatial'])
        if n:
            bx.barh([j],[x],height=.43,color=GOLD)
            bx.text(x+.045*extent,j,f'{x:.2f}  ({n})',ha='left',va='center',fontsize=9.2,color=INK)
        else:
            assert x==0.
            bx.text(.024*extent,j,'无',va='center',color='#7E929F',fontsize=9.1)
        data.append(dict(board=b,scope='fund',**{k+'_db':v for (k,_,_),v in zip(COMP,row)},n_spatial=n,total_db=row.sum()))
    save(fig,'15_loss_components','右图放大左图的金色部分，括号内为实际空间组合件数。1 mdB = 0.001 dB。组合件内的升降与圆弧只在组合件一项中计费。',data)


def worst(src,stats,layout=False):
    from postbeam import db,powers
    h=ME/'whole'
    tier='historyM' if layout else 'historyF'
    rid=610;board='Z1778'
    entry,=[r for r in cread(h/'native_whole.csv') if r['board']==board and int(r['route_id'])==rid and r['tier']==tier and r['scope']=='fund']
    f=h/entry['sample'];assert sha(f)==entry['sample_sha256']
    a=np.load(f)
    m,q=a['monitor'],a['straight']
    x=(m[:,0]-a['stations_um'][0])/1000
    y=powers(m);z=powers(q)
    w=db(y/y[0],z/z[0]);w0=float(entry['native_isolated_full_route_db'])
    assert abs(w[-1,0]-w0)<.00005
    l=float(entry['length_mm'])
    prop=float(entry['propagation_db'])
    n=prop+w0
    vals=src[board,'fund']
    v=np.array([float(r['total_db']) for r in vals])
    vg=np.array([float(r['total_db']) for r in src[board,'guided']])
    rank=np.argsort(np.argsort(-v))+1
    rows=np.argsort(-v)[:6]
    if rid-1 not in rows:rows[-1]=rid-1
    suffix='独立连续模型' if layout else 'v3 分项预算'
    fig=head(17,'整板性能   /   尾部通道',f'1778 次方案的最大损耗及第 {rid} 路全程原生复核',
       f'{suffix}中第 {rows[0]+1} 路基模损耗最高，为 {max(v):.3f} dB。第 {rid} 路在该预算中排第 {rank[rid-1]}，其 {l:.2f} mm 连续仿真保留全部弯曲历史。',size=(13.,7.62))
    ax=fig.add_axes([.09,.209,.258,.475]);bx=fig.add_axes([.452,.209,.493,.475])
    label(ax,'a    重点通道的总损耗',y=1.109)
    label(bx,f'b    第 {rid} 路的沿程附加损耗',y=1.109)
    xx=np.arange(len(rows));ax.grid(axis='y',visible=False)
    ax.set_yticks(xx,[str(t+1) for t in rows]);ax.tick_params(axis='y',length=0,pad=5)
    ax.invert_yaxis();ax.set_ylabel('通道编号');ax.set_xlabel(f'{suffix}（dB）')
    ax.spines['left'].set_visible(False)
    data=[]
    for i,t in enumerate(rows):
        if t==rid-1:
            ax.axhspan(i-.415,i+.415,color='#EAF5F4',zorder=-2)
            ax.get_yticklabels()[i].set_color(TEAL);ax.get_yticklabels()[i].set_weight('bold')
        ax.plot([v[t],vg[t]],[i,i],lw=1.85,c='#A4B9C3')
        ax.scatter([v[t],vg[t]],[i]*2,s=45,c=[BLUE,TEAL],edgecolors='w',lw=.8,zorder=3)
        ax.text(v[t]+.013,i,f'{v[t]:.3f}',va='center',fontsize=9.4,color=BLUE)
        data.append(dict(item='total',route_id=t+1,rank=int(rank[t]),fund_total_db=v[t],guided_total_db=vg[t],model=suffix))
    xmin=math.floor(min(vg[rows].min(),v[rows].min())*10)*.1-.04
    ax.set_xlim(xmin,max(v)+max(.093,(max(v)-xmin)*.224))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.legend(handles=[Line2D([],[],c=c,marker='o',ls='',label=d) for c,d in [(BLUE,'基模'),(TEAL,'三导模')]],ncols=2,
             bbox_to_anchor=(-.035,1.005),loc='lower left',borderaxespad=0,columnspacing=.9,handletextpad=.3,handlelength=1.)
    bounds=[r for r in cread(h/'boundaries.csv') if r['board']==board and int(r['route_id'])==rid and r['tier']==tier]
    assert len(bounds)==len(a['sequence'])+1
    for r,p in zip(bounds[1:],bounds[:-1]):
        key=r['role']
        axis_color={'vertical_arc':ORANGE,'planar_arc':PURPLE}
        left,right=[float(g['centerline_mm']) for g in [p,r]]
        data.append(dict(item='segment',route_id=rid,node=r['node'],role=key,start_mm=left,end_mm=right))
        if key not in axis_color:continue
        bx.axvspan(left,right,fc=axis_color[key],alpha=.145,lw=0,zorder=-1)
    for i,c,tag in zip([0,1,2],[BLUE,TEAL,MUTED],['基模','三导模','窗口']):
        bx.plot(x,w[:,i],lw=1.5 if i<2 else 1.,color=c,label=tag,ls='--' if i==2 else '-',zorder=4-i)
    bx.set_xlim(min(x),max(x))
    bx.set_ylabel('相对等长直波导（dB）');bx.set_xlabel('三维弧长（mm）')
    bx.set_ylim(min(-.015,float(w.min())-.015),w.max()*1.085)
    bx.legend(loc='lower left',bbox_to_anchor=(-.012,1.005),ncols=3,handlelength=1.5,handletextpad=.42,columnspacing=1.05,borderaxespad=0.)
    bx.text(1.,1.041,'垂直升降',transform=bx.transAxes,ha='right',va='center',color=ORANGE,fontsize=9.1)
    bx.text(.862,1.041,'平面弯',transform=bx.transAxes,ha='right',va='center',color=PURPLE,fontsize=9.1)
    for j,(s,(b0,bg,bw)) in enumerate(zip(x,w)):
        data.append(dict(item='native_station',route_id=rid,tier=tier,monitor_row=int(a['row'][j]),s_mm=s,
                 fund_excess_db=b0,guided_excess_db=bg,window_excess_db=bw,nominal_prop_db=prop))
    save(fig,'17_worst_route',f'右图按实际监视面取样，底色标注弯曲区间。第 {rid} 路 BeamPROP {entry["grid"]} 档的出口基模附加损耗 {w0:.4f} dB，加上传播项 {prop:.4f} dB 后为 {n:.4f} dB。',data)

if __name__=='__main__':
    review='--layout' in sys.argv
    src,stats=load(review)
    if '--tail' not in sys.argv:
        heatmap(src,stats,review)
        distributions(src,stats,review)
    compare(src,stats,review)
    if not review:components(src,stats)
    worst(src,stats,review)

