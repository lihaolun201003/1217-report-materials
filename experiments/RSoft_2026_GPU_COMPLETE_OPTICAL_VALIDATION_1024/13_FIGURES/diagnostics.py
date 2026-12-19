from plate import *
def speed():
 waves=[a for a in get(F1,'waves') if a['aligned']=='True' and a['cohort_eligible']=='True' and a['cpu_reference']=='True' and a['n']==a['lossless_screen'] and fmt(a['grid']) in (.12,.18)]
 tests=[a for a in get(F1,'speedup') if fmt(a['gpu_pass_h'])>0 and a['threads']=='4' and a['cpu_width']=='1' and fmt(a['grid']) in (.12,.18)]
 head=prepare('F01_gpu_scaling',dict(cohorts=waves,relative_rates=tests),__file__)
 if not head:return
 fig,a,c=pair()
 axis(a,'(a)   Valid straight-guide checks','FullWAVE processes on one GPU','Diagnostic throughput (cases/h)')
 axis(c,'(b)   Rate relative to a 4-thread CPU job','FullWAVE processes on one GPU','Throughput ratio')
 for ax in (a,c):ax.set(xticks=[1,2,4],xlim=(.75,4.27))
 for h,color,mark in [(.18,b,'o'),(.12,o,'s')]:
  q=pick(tests,'gpu_width',grid=h);w=v(q,'gpu_width')
  rates=[v(pick(waves,grid=h,n=int(i),backend='gpu'),'lossless_screen_per_hour') for i in w]
  a.vlines(w,[min(r) for r in rates],[max(r) for r in rates],color=color,lw=.9)
  for i,r in zip(w,rates):a.scatter(np.full_like(r,i),r,s=14,marker='_',c=color,zorder=1)
  a.plot(w,[np.median(t) for t in rates],'-'+mark,c=color,mfc='white',label=f'{h:.2f} μm')
  c.plot(w,v(q,'ratio'),'-'+mark,c=color,mfc='white')
  for u,value in zip(w,v(q,'ratio')):
   c.annotate(f'{value:.1f}×',(u,value),xytext=(0,7 if h==.12 else -12),textcoords='offset points',ha='center',color=color,fontsize=7.5)
 a.set_ylim(0,510);c.set_ylim(0,58)
 a.legend(loc='upper left',ncols=2);notes(c,'RTX 4060 Laptop GPU',.048,.95,color=slate)
 publish(fig,head,'单卡并发与有效直导诊断率','FullWAVE 单精度、相同物理面与物理模型。左图为各组每小时有效直导数的中位数，短线示各次测量。右图由组运行时间中位数计算，单进程点对应单件加速比。CPU 参考为单实例四线程，后台其他独立队列继续运行。每个条件只有 1–2 组有效测量，不能外推至整板。','01_GPU_BENCHMARK/waves.csv 和 speedup.csv')
def stagger():
 a=pick(get(F2,'offset_planes'),case='offset_00')
 q=[z for z in get(F2,'offset_summary') if z['id'] in ('offset_00','offset_01','offset_02','offset_08','offset_09')]
 q.sort(key=lambda z:float(z['h']))
 head=prepare('F02_yee_monitor',dict(raw_planes=a,mesh=q),__file__)
 if not head:return
 fig,ax,c=pair()
 axis(ax,'(a)   Lossless guide,  h = 0.12 μm','Monitor shift / grid step','Apparent insertion loss (dB)')
 for z,col,mark in [(-6,b,'o'),(2,o,'s'),(6,g,'^')]:
  sel=pick(a,'offset_grid',ref_um=z)
  ax.plot(v(sel,'offset_grid'),v(sel,'discrete_Yee_db'),lw=1.05,c=col if z!=6 else g,ls='--' if z==6 else '-',zorder=1)
  ax.plot(v(sel,'offset_grid'),v(sel,'native_IL_db'),marker=mark,markersize=6.1 if z==-6 else 3.6,ls='none',color=col,mfc='white',label=f'{z:+d} μm',zorder=3)
 ax.set_ylim(-.295,.061);ax.set_xticks([0,.25,.5,.75,1])
 ax.legend(loc='lower center',ncols=3,columnspacing=1.00,title='Base plane',title_fontsize=7.5)
 axis(c,'(b)   Monitor variation and residual','Grid step (μm)','Magnitude (dB)')
 x=v(q,'h')
 c.semilogy(x,v(q,'peak_to_peak_dB'),'-o',c=b,mfc='white',label='Raw peak-to-peak')
 c.semilogy(x,v(q,'discrete_max_abs_db'),'-s',c=o,mfc='white',label='Largest |residual|')
 c.axhline(.005,ls=':',lw=1.1,c=g,label='0.005 dB screen')
 c.set_xticks(x);c.set_ylim(1.9e-4,1.0)
 c.legend(loc='center left',bbox_to_anchor=(.01,.55),facecolor='white',frameon=True,framealpha=.98,edgecolor='none',borderpad=.28)
 publish(fig,head,'无损直波导的端面位置偏差与 Yee 插值','左侧标记来自原生监视器，连线经过相同坐标的离散预测点。端面相隔半个网格时近似重复，−6 与 +6 μm 两组符号重合。右侧每档 27 个面，残差为逐面相减的最大绝对值。结果限定于直导相对功率校准。','02_POWER_NORMALIZATION/offset_planes.csv 和 offset_summary.csv')
def reflect():
 data=pick(get(F2,'fresnel_summary'),tag='normal',pol=1,backend='gpu',requested_precision=1)
 if len(pick(data,delta=.0065))<3:return
 head=prepare('F03_reflection_control',dict(measurements=data),__file__)
 if not head:return
 fig,a,c=pair()
 axis(a,'(a)   Normal incidence,  Δn = 0.0065','Grid step (μm)','Reflected power / incident power (dB)')
 q=pick(data,'h',delta=.0065);x=v(q,'h')
 a.axhline(fmt(q[0]['analytic_db']),color=g,ls='--',label='Continuum')
 a.plot(x,v(q,'centered_E_db'),c=o,label='Discrete interface')
 a.plot(x,v(q,'corrected_R_db'),'o',ms=4.8,color=b,mfc='white',label='FullWAVE')
 a.set_xticks(x);a.margins(y=.16);a.legend(loc='lower left')
 axis(c,'(b)   Straight-through blank','Grid step (μm)','Apparent reflected power (dB)')
 q=pick(data,'h',delta=0);x=v(q,'h')
 c.plot(x,v(q,'raw_R_median_db'),'-d',c=slate,mfc='white',label='Uncorrected')
 c.plot(x,v(q,'corrected_R_db'),'-o',c=b,mfc='white',label='E and H')
 c.plot(x,v(q,'Eonly_R_db'),'-s',c=o,mfc='white',label='E-only fit')
 c.plot(x,v(q,'Honly_R_db'),'-^',c=g,mfc='white',label='H-only fit')
 c.set_xticks(x);c.legend(loc='center left',ncols=2,columnspacing=.8)
 publish(fig,head,'平面波反射阳性对照与空白','左图为空间周期边界下的法向入射。圆点为原生电磁场去错位后的反射率。右图同介质没有界面，残余读数刻画此项方法与此种窗口下的底噪，不可套用到有限截面四端口。','02_POWER_NORMALIZATION/fresnel_summary.csv')
def run():
 speed();stagger();reflect();catalog()
if __name__=='__main__':run()
