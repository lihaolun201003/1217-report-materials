"""Native output-plane signals next to their locally missing-core control."""
from figstyle import *
M=XT/'modal'
def render():
    rows=cread(M/'local_margins.csv')
    proofs=jread(ROOT/'evidence/audit/port_contrast.json')
    assert proofs['complete_native_pairs']==0 and len(rows)==24
    fig=head(47,'局部串扰   /   接收余段与空白对照','空白背景随传播距离剧烈变化，出口的弱读数只代表局部算例',
        '左图、右图采用相同纵轴。对比保留接收芯与移除接收芯的三模投影，均按单位输入基模功率归一。F 档沿程点取自原生监视器。',
        size=(13.45,7.95))
    data=[]
    for i,(tag,folder) in enumerate([('Z1778','port_1778'),('Z2177','bent_neighbour')]):
        d=M/folder/'F'
        g=jread(d/'projection.json')
        sub=[r for r in rows if r['board']==tag and r['location']=='output']
        assert len(sub)==4 and all(r['full_pair_valid']=='False' for r in sub)
        pp=next(r for r in sub if r['tier']=='F')
        ax=fig.add_axes([.092+.475*i,.332,.363,.368])
        label(ax,'ab'[i]+f'    {tag}      {g["source"]} → {g["victim"]}    /    共线投影长度 {g["overlap_um"]*.001:.2f} mm',y=1.072)
        with np.load(d/'monitor.npz',allow_pickle=False) as bundle:
            a,b=bundle['active'],bundle['blank']
            assert np.array_equal(a[:,0],b[:,0])
        t=(a[:,0]-g['peel_um'])*.001
        ok=t>=0.
        x=t[ok]
        def val(a):
            z=a[ok,8:11].sum(1)/a[0,1]
            assert np.all(z>0)
            return 10*np.log10(z)
        u,v=val(a),val(b)
        assert abs(u[-1]-float(pp['active_db']))<1.e-9 and abs(v[-1]-float(pp['blank_db']))<1.e-9
        for s,q,w in zip(x,u,v):
            data.append(dict(kind='trace',board=tag,tier='F',source=g['source'],receiver=g['victim'],after_common_mm=s,
                   active_db=q,blank_db=w,full_pair_valid=False))
        xmax=x[-1]*1.23
        ax.set(xlim=(-.016*x[-1],xmax),ylim=(-194,-35),ylabel='三模接收功率比  /  dB',
              yticks=[-180,-150,-120,-90,-60],xlabel='自共同直段末端向后的弧长  /  mm')
        ax.plot(x,u,color=TEAL,lw=1.65,zorder=3)
        ax.plot(x,v,color=ORANGE,lw=1.2,zorder=2)
        for j,z,col in [('有芯',u,TEAL),('空白',v,ORANGE)]:
            ax.scatter(x[-1],z[-1],color=col,edgecolor='white',s=40,lw=.9,zorder=4)
            ax.text(x[-1]*1.038,z[-1],j+'\n'+f'{z[-1]:.2f}',va='center',color=col,weight='bold',fontsize=9.6)
        pk=int(v.argmax())
        ax.annotate(f'空白 {v[pk]:.2f} dB',(x[pk],v[pk]),(.23*x[-1],-47),
                 va='center',ha='left',fontsize=9.75,color=ORANGE,arrowprops=dict(arrowstyle='-',color=ORANGE))
        ax.set_xticks(np.arange(0,101,20) if i==0 else np.arange(0,31,5))
        tab=fig.add_axes([.092+.475*i,.103,.363,.114]);plain(tab)
        tab.set(xlim=(0,5.5),ylim=(0,3))
        tab.add_patch(Rectangle((0,2),5.5,1,color=PALE))
        for j,title in enumerate(['出口  /  dB','有芯读数','局部余量']):
            tab.text(.03,2.5-j,title,ha='left',va='center',color=SUB,fontsize=9.)
        for h,k in enumerate(['C','M','W','F']):
            r=next(r for r in sub if r['tier']==k)
            for j,text in enumerate([k if k!='W' else 'W 宽窗',f'{float(r["active_db"]):.2f}',f'{float(r["contrast_db"]):.2f}']):
                tab.text(2.04+h*.976,2.5-j,text,ha='center',va='center',color=TEAL if j==1 else INK,weight='bold' if j==0 else 'normal',fontsize=9.15)
    data.extend([dict(kind='station',**r) for r in rows])
    save(fig,'47_port_blank_response','余量取有芯读数相对前 25 μm 空白最大值和有芯极差中较强者的功率比。未覆盖其他耦合路径，未填入整板原生有效掩码。',data)
if __name__=='__main__':render()
