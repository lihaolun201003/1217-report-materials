"""Physical validation plots. Plot source records are a subset, never filled below a sensitivity flag."""
from plate import *
def sheet():
 results=get(F2,'sheet_tests')
 derived=pick(results,'h',type='derivation')
 held=pick(results,'h',family='nominal')
 ref=[r for r in get(F2,'sheet_waveguide') if r['id']in ('pnx_raw_s2_u0_p2','pnx_raw_s2_h150','pnx_raw_s2_h100','pnx_raw_s2_h80')]
 head=prepare('F10_source_sheet',dict(derivation=derived,held_out=held,extrapolation=ref),__file__)
 if not head:return
 fig,ax,ay=pair((6.96,2.92))
 axis(ax,'(a)  Forward power gain','Grid spacing (nm)','Power bias (dB)')
 axis(ay,'(b)  Backward launch','Grid spacing (nm)','Rear / forward power (dB)')
 D0=sorted(derived+held,key=lambda r:float(r['h']))
 lines=1e3*v(D0,'h')
 for a,t,u in [(ax,'predicted_forward_db','observed_forward_db'),(ay,'predicted_rear_db','observed_rear_db')]:
  a.plot(lines,v(D0,t),color=k,label='Discrete sheet',lw=1.25)
  a.plot(1e3*v(derived,'h'),v(derived,u),'o',ms=4.8,mfc='white',mec=b,mew=1.15,color=b,label='FullWAVE')
  if held:a.plot(1e3*v(held,'h'),v(held,u),'^',ms=5.5,mfc='white',mec=o,mew=1.15,color=o,label='Held out')
  a.set_xticks([40,60,80,100,120,150,180]);a.set_xlim(33,187)
 ax.set_yscale('log');ax.set_ylim(1.8e-4,.36)
 ax.legend(loc='upper left')
 ay.set_ylim(-79,-24)
 err=np.max(np.abs(v(derived,'rear_delta_db')))
 notes(ay,'Matched monitor phases\n'+r'$\max|\Delta|$ = '+f'{err:.3f} dB'+'\n(original six grids)',.39,.27,color=slate)
 publish(fig,head,'离散发射面引入的前向偏差和后向漏波','均匀介质 n = 1.5，横向周期、法向单色入射。空心圆是原六档测量，离散预测只在实测网格及时步求值。补充三角点按登记表读回，用于留出验证。后侧功率按监视面相位对齐。这里的源后波不能用作器件反射。','02_POWER_NORMALIZATION/sheet_tests.csv, sheet_waveguide.csv')
def arrays():
 a0=get(F4,'array_model/detuning')
 data=[r for r in a0 if fmt(r['d_um'])==50 and fmt(r['delta_neff'])>0 and fmt(r['L_mm'])in (1,10,100)]
 geometries=['pair','triple','corner','plus5','square9','ring7']
 fixed=[r for r in get(F4,'array_model/simultaneous')if fmt(r['d_um'])==50 and fmt(r['L_mm'])==100 and r['layout'] in geometries]
 fixed.sort(key=lambda x:geometries.index(x['layout']))
 head=prepare('F11_neighbours',dict(detuning=data,simultaneous=fixed),__file__)
 if not head:return
 fig,ax,ay=pair((7.06,3.04),[1.08,1.])
 axis(ax,'(a)  Index mismatch','Effective-index offset','Transfer to second core (dB)')
 for L,color,mk in [(1,slate,'v'),(10,b,'o'),(100,o,'s')]:
  r=pick(data,'delta_neff',L_mm=L)
  ax.plot(v(r,'delta_neff'),v(r,'one_percent_worse_db'),color=color,marker=mk,mfc='white',label=f'{L} mm',ms=4.5)
 ax.legend(loc='upper left',bbox_to_anchor=(.012,.85),ncols=1)
 ax.set_xscale('log');ax.set_xticks([1e-9,1e-8,1e-7,1e-6,1e-5,1e-4])
 ax.set_ylim(-86,-39)
 axis(ay,'(b)  Simultaneous inputs','Power at central core (dB)','',grid='x')
 tt=np.arange(len(fixed))[::-1]
 labels=['Pair','Line, 3','Corner, 3','Cross, 5','Square, 9','Ring, 7']
 for i,tr in enumerate(fixed):
  a1,a2=fmt(tr['incoherent_db']),fmt(tr['equal_phase_db'])
  ay.plot([a1,a2],[tt[i],tt[i]],c='#A8B4BC',lw=1.3)
 for prop,color,mk,legend in [('incoherent_db',b,'o','Independent'),('equal_phase_db',o,'|','In phase')]:
  ay.plot(v(fixed,prop),tt,mk,color=color,ms=5.7 if mk=='o' else 9,mfc='white',mew=1.3 if mk=='o' else 2.1,label=legend)
 ay.set_yticks(tt,labels);ay.set_xticks([-44,-42,-40,-38,-36,-34]);ay.set_ylim(-.5,6.18);ay.set_xlim(-45,-33.4)
 ay.legend(loc='upper center',ncols=2,handletextpad=.2,columnspacing=.6)
 publish(fig,head,'有效折射率失配与多邻同时输入','理想平行直芯，每相邻中心距 50 μm。左图给出 1% 较强奇模、固定长度、垂直偏移的双芯估计。右图各外芯含 1% Y 奇模，100 mm，中心芯不发光，接收功率相对于一个外芯的输入功率。圆环是等距机理试件，未套用整板高度约束。两图均使用同模族的标量模型。','04_INTERLAYER_COUPLING/array_model/detuning.csv, simultaneous.csv')
def skew():
 zs=[r for r in get(F4,'skew/survey/summary') if fmt(r['d_um'])==50 and fmt(r['length_mm'])in (1,5,10,100) and fmt(r['yaw_deg'])<=2.]
 directions=get(F4,'skew/bare_O2/summary')
 directions.sort(key=lambda r:-fmt(r['limited_primary_db']))
 head=prepare('F12_skew',dict(ideal=zs,finite_O2=directions),__file__)
 if not head:return
 fig,ax,ay=pair((7.06,3.11),[1.05,1])
 axis(ax,'(a)  Finite straight pair','Relative angle (deg)','Transfer, 1% odd power (dB)')
 for s0,color,mk in [(1,slate,'v'),(5,g,'s'),(10,b,'o'),(100,o,'^')]:
  r=pick(zs,'yaw_deg',length_mm=s0)
  ax.plot(v(r,'yaw_deg'),v(r,'screened_one_percent_db'),color=color,label=f'{s0} mm',marker=mk,mfc='white',ms=3.4,markevery=2)
 ax.set_xscale('symlog',linthresh=.01,linscale=.4);ax.set_xticks([0,.01,.03,.1,.3,1,2],['0','0.01','0.03','0.1','0.3','1','2'])
 ax.set_xlim(-.0015,2.41);ax.set_ylim(-107,-37)
 ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
 ax.legend(loc='upper right',ncols=2,columnspacing=.65,handletextpad=.33)
 axis(ay,'(b)  O2 finite segments','Local estimate (dB)','',grid='x')
 tt=np.arange(len(directions))[::-1]
 for i,item in enumerate(directions):
  first,second=fmt(item['limited_primary_db']),fmt(item['limited_dual_db'])
  ay.plot([first,second],[tt[i],tt[i]],lw=1.6,color='#9BABB7',zorder=1)
 ay.plot(v(directions,'limited_primary_db'),tt,'o',mfc='white',color=b,mew=1.4,ms=6.1,label='Receiver')
 ay.plot(v(directions,'limited_dual_db'),tt,'x',color=o,mew=1.3,ms=4.2,label='Emitter')
 ay.set_yticks(tt,[r['source']+' → '+r['receiver'] for r in directions])
 ay.set_ylim(-.5,6.24);ay.set_xlim(-224,-87);ay.set_xticks([-220,-190,-160,-130,-100])
 ay.legend(loc='upper center',ncols=2,handletextpad=.15,columnspacing=.55)
 publish(fig,head,'有限倾角与局部积分截断敏感性','左图为最短中心距 50 μm、1% 奇模功率的标量直段试件，省去未通过数值筛查的读数。右图为 O2 实际入口和后程条件下的六个局部定向子域。标记分别采用受芯和源芯体积分，间距表示对有限端面选择的敏感性。右图所有读数均未获绝对串扰认证。','04_INTERLAYER_COUPLING/skew/survey/summary.csv, skew/bare_O2/summary.csv')
def run():
 sheet();arrays();skew()
if __name__=='__main__':run();catalog()
