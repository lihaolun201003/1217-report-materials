"""One-at-a-time geometric substitutions on real boards. No optimization."""
from fig_geometry import *
def trials():
    alt=jread(SCANS/'installed_sites'/'site_geometry.json')
    pick=[v['metadata'] for n,v in alt.items() if not n.endswith('D')]
    assert len(pick)==22 and sum(r['clearance_pass'] for r in pick)==2
    source=next(r for r in cread(ROOT/'geometry_inventory.csv') if r['board']=='Z1778' and r['route_id']=='741')
    trial=next(r for r in pick if r['board']=='Z1778' and r['route_id']==741)
    centers[trial['id']]=alt[trial['id']]
    fig=head(21,'实际布线的替换约束','22 个转弯升降位置中，只有两处通过本次换型的间距检查',
             '保持起点、终点及两端切向，逐处将穿弯长坡与倾斜双圆弧互换。其余 1023 路固定，每次只测试一种可放入的构形。')
    a=fig.add_axes([.092,.245,.376,.455])
    label(a,'a    第 741 路与第 713 路的相遇位置',y=1.10)
    out=[]
    def marker(q,key='point_mm'):
        p=q[key];p=json.loads(p) if type(p)==str else p
        return (np.subtract(p[:2],p0[:2])@u,p[2]*1.e3)
    s=centers[source['id']]['stats'];p0=s['start_mm'];u=np.subtract(s['end_mm'][:2],p0[:2]);L=np.linalg.norm(u);u/=L
    for q,txt,col,ls in [(source,'原路径 · 长坡',TEAL,'-'),(trial,'替换 · 双圆弧',ORANGE,(0,(4.1,1.8)))]:
        parts,rows=path(q['id']);out.extend(dict(type='side',**v) for v in rows)
        x=np.concatenate([t['x'] for t in parts]);y=np.concatenate([t['z'] for t in parts])
        a.plot(x,y,color=col,lw=2.3,ls=ls,label=txt)
        mx,my=marker(q);nx,ny=marker(q,'neighbour_mm')
        a.scatter(mx,my,s=53,color=col,edgecolor='white',lw=1,zorder=5)
        out.append(dict(type='point_pair',id=q['id'],other_id=q['nearest_route'],x_chord_mm=mx,z_um=my,
                        other_chord_mm=nx,other_z_um=ny,distance_lower_um=q['lower_um'],distance_upper_um=q['upper_um']))
    x,y=marker(source);xx,yy=marker(trial)
    assert abs(xx-x)<.002
    a.vlines(x,yy,y,colors=MUTED,linewidth=1.1,linestyles=':')
    a.scatter(xx,yy,s=120,facecolor='none',edgecolor=RED,lw=1.1,zorder=5)
    a.annotate('原间距约 50.07 μm',xy=(x,y),xytext=(17.7,473),ha='center',fontsize=10,color=TEAL,weight='bold',
               arrowprops=dict(arrowstyle='-',lw=1.1,color=TEAL,shrinkB=5))
    a.annotate('替换后距第 713 路不足 0.001 μm',xy=(xx,yy),xytext=(12.6,339),ha='center',fontsize=9.6,color=RED,weight='bold',
               arrowprops=dict(arrowstyle='-',lw=1.1,color=RED,shrinkB=6))
    a.set(xlim=(-.65,L+.65),ylim=(323,548),xticks=np.arange(0,30,5),yticks=[350,375,425,475,525],
          xlabel='中心线在水平端点连线上的投影位置 (mm)',ylabel='器件高度 (μm)')
    a.legend(loc='upper right',ncol=2,handlelength=1.6,handletextpad=.6,columnspacing=1.,fontsize=9.2)
    fig.text(.091,.124,'高度图仅作定位。间距由三维解析中心线计算。',color=SUB,fontsize=9.4)
    for j,tag in enumerate(['Z1778','Z2177']):
        a=fig.add_axes([.56,.52-.325*j,.386,.184])
        if j==0:label(a,'b    换型后的最小三维间距 (μm)',y=1.23)
        rows=[v for v in pick if v['board']==tag];assert len(rows)==11
        a.set_axisbelow(True);a.grid(False)
        a.set(xlim=(-.55,10.55),ylim=(-7,99),xticks=np.arange(len(rows)),xticklabels=[str(v['route_id']) for v in rows],
              yticks=[0,50,80])
        a.axhline(50,color=SUB,lw=1.,ls=(0,(3,3)),zorder=1)
        a.axhline(0,color=LITE,lw=.9)
        a.text(.005,.98,lab(tag)+' 次方案',ha='left',va='top',weight='bold',color=INK,transform=a.transAxes)
        for i,r in enumerate(rows):
            ok=r['clearance_pass']
            val=r['upper_um'];col=TEAL if ok else RED
            a.vlines(i,0,val,color=col,alpha=.38,lw=2.5)
            a.scatter(i,val,s=41,c=col,marker='o' if ok else 'X',edgecolors='white',linewidths=.5,zorder=4)
            if ok or val>1:
                a.text(i,val+6,f'{val:.1f}',ha='center',va='bottom',fontsize=8.7,color=col)
            out.append(dict(type='distance',id=r['id'],tag=tag,route_id=r['route_id'],trial=r['other_family'],
                  other_id=r['nearest_route'],distance_lower_um=r['lower_um'],distance_upper_um=r['upper_um'],clear=ok))
        if j:a.set_xlabel('通道编号')
    fig.legend([Line2D([],[],color=TEAL,marker='o',ls='None'),Line2D([],[],color=RED,marker='X',ls='None')],
                ['通过','存在冲突'],loc='center right',bbox_to_anchor=(.954,.757),ncol=2,fontsize=9.1,columnspacing=.8,handletextpad=.1)
    save(fig,'21_site_clearance','虚线为 50 μm 中心线间距门槛，同层水平段按 80 μm 检查。替换试验不改变原整板，未穷举其他半径、位置和坡度。',out)
if __name__=='__main__':trials()
