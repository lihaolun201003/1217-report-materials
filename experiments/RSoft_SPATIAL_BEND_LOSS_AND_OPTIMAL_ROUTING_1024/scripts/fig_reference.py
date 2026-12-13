"""Observed #116 trajectory and separate falsification of a fixed-beat approximation."""
from figstyle import *
def figure():
    B=FIT/'propagator/full_route'
    a=np.load(B/'trajectory/Z1778_116_historyM.npz')
    w=[u for u in cread(ME/'straight_beat/fraction/fixed/comparison.csv') if u['tier']=='M']
    q=np.array([float(u['odd_share']) for u in w])
    x=np.unique(q)
    def at(name):
        return np.array([np.mean([float(u[name]) for u in w if float(u['odd_share'])==f]) if all(u[name] for u in w if float(u['odd_share'])==f) else np.nan for f in x])
    v=at('auto_um');p=at('prediction_um');b=at('kbar_only_um');c=at('fixed_manual_um')
    assert np.nanmax(abs(v-b))<1e-10 and np.nanmax(abs(v-p))<.0021
    s=a['z_um']/1000.
    k=a['nearest_rows']
    r=np.argmax(np.diff(s[k]));i,j=k[r:r+2]
    L=s[j]-s[i]
    assert abs(L-126.427)<.001
    f=[u for u in cread(B/'variable_reference/predictions.csv') if u['board']=='Z1778' and u['route_id']=='116' and u['tier']=='M'][0]
    err=a['errors_db']*1000
    improved=1000*(float(f['fund_db'])-a['native_db'][-1,0])
    assert abs(improved)<.5 and err[-1,0]>30
    fig=head(28,'相位与数值验证','直段上积累的相位偏差，在下一个弯道转化为功率偏差',
        '1778 次方案第 116 路  ·  M 网格  ·  原模型用 10% 奇模功率标定拍长，修正时按每段入口的奇模占比更新直段相位。',size=(13.1,7.25))
    A=fig.add_axes([.095,.253,.232,.414]);D=fig.add_axes([.401,.253,.23,.414]);E=fig.add_axes([.707,.253,.239,.414])
    for ax,t in [(A,'A   直波导的模式拍长'),(D,'B   长直段上的相位差'),(E,'C   末段的损耗预测误差')]:label(ax,t,y=1.16)
    A.plot(100*x,p,color=BLUE,lw=1.65)
    A.scatter(100*x,v,s=37,color=BLUE,edgecolor='white',lw=.7,zorder=6)
    A.scatter(100*x,b,s=98,facecolor='none',edgecolor=ORANGE,linewidth=1.1,zorder=5)
    A.plot(100*x[np.isfinite(c)],c[np.isfinite(c)],marker='s',color=TEAL,ms=4.3,lw=1.8)
    A.set(xlabel='奇模入射功率占比 / %',ylabel='拍长 / µm',xlim=(-2,42),ylim=(390.53,390.965),xticks=[0,10,20,30,40],yticks=[390.55,390.65,390.75,390.85,390.95])
    A.yaxis.set_major_formatter(FuncFormatter(lambda u,_:f'{u:.2f}'))
    A.text(39,390.849,'已关闭动态更新',ha='right',color=TEAL,weight='bold',fontsize=9.3)
    A.text(3,390.598,'默认设置',color=BLUE,weight='bold',fontsize=9.3)
    A.text(3,390.556,'空圈为仅填写参考波数',color=ORANGE,fontsize=9.1)
    D.plot(s[i:j+1]-s[i],a['phase_residual_deg'][i:j+1,0],color=BLUE,lw=1.45)
    D.plot(s[i:j+1]-s[i],a['phase_residual_deg'][i:j+1,1],color=TEAL,lw=1.35)
    D.set(xlabel='从长直段入口起算 / mm',ylabel='模型与原生仿真的相位差 / °',xlim=(0,129),ylim=(-30,4.5),xticks=[0,30,60,90,120])
    D.text(8,-21,'奇模 X',color=BLUE,weight='bold',fontsize=9.7)
    D.text(8,-24.3,'奇模 Y',color=TEAL,weight='bold',fontsize=9.7)
    D.text(124,-3.9,f'{L:.3f} mm',ha='right',color=INK,weight='bold',fontsize=11)
    D.text(124,-6.8,'出口相差约 23° 至 24°',ha='right',color=MUTED,fontsize=9)
    # Retain every actual 20 um sample. Label endpoint errors independently.
    ss=s[j:]-s[j]
    for m,tag in [(1,'转弯'),(3,'升降弧'),(4,'升降弧')]:
        u0,u1=s[k[r+m:r+m+2]]-s[j]
        E.axvspan(u0,u1,facecolor='#E0EAF1' if m==1 else '#DDEFEC',alpha=.64,lw=0,zorder=0)
        E.text((u0+u1)/2,38,tag,ha='center',fontsize=8.3,color=SUB)
    for idx,col in [(1,TEAL),(0,BLUE)]:E.plot(ss,err[j:,idx],color=col,lw=1.55)
    E.scatter([ss[-1]],[improved],color=ORANGE,s=47,marker='D',edgecolor='white',zorder=5)
    E.set(xlabel='从长直段出口起算 / mm',ylabel='预测减原生 / 毫分贝',xlim=(-.15,7.13),xticks=[0,2,4,6],ylim=(-6,42))
    E.text(.25,31,'基模',color=BLUE,fontsize=10,weight='bold')
    E.text(.25,26.2,'全导模',color=TEAL,fontsize=10,weight='bold')
    E.text(6.2,-3.65,'修正后的基模端值',ha='right',color=ORANGE,fontsize=9.1,weight='bold')
    for ax,capt,col in [(A,'固定后拍长极差小于 0.001 µm',TEAL),(D,f'直段出口基模误差 {err[j,0]:+.2f} 毫分贝',BLUE),(E,f'端值由 {err[-1,0]:+.2f} 降至 {improved:+.2f} 毫分贝',ORANGE)]:
        ax.text(0,1.045,capt,ha='left',fontsize=9.6,color=col,weight='bold',transform=ax.transAxes)
    rows=[dict(panel='A',**u) for u in w]
    for l in range(i,len(s)):
        rows.append(dict(panel='B' if l<j else 'C',z_mm=s[l],cut_mm=s[l]-s[i if l<j else j],phi_X=a['phase_residual_deg'][l,0],phi_Y=a['phase_residual_deg'][l,1],
             err_fund_db=err[l,0]/1000,err_guided_db=err[l,1]/1000,corrected_terminal_db=improved/1000 if l==len(s)-1 else None,
             boundary=bool(l in k)))
    save(fig,'28_reference_phase','直段用两种奇模相对基模的相位计算拍长。第 116 路用于发现问题，修正后的误差属于回代诊断。独立比较另见锁定后完成的路线。',rows)
if __name__=='__main__':figure()

