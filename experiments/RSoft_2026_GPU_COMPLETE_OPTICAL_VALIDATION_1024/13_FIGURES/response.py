from plate import *
def limits(a):
 raw=np.array(json.loads(a['readings']),float)
 return min(raw),max(raw)
def segment(ax,rows,x,marker,c,legend=None,connect=False,open_test=None):
 if not rows:return
 X=v(rows,x);Y=v(rows,'center_db')
 low,hi=zip(*(limits(row) for row in rows))
 ax.vlines(X,low,hi,color=c,lw=.86)
 ax.plot(X,Y,'-',lw=.85,color=c,alpha=.75) if connect else None
 for i,q in enumerate(rows):
  valid=open_test(q) if open_test else q['plane_screen']=='True' and q['projection_screen']=='True'
  ax.plot(X[i],Y[i],marker,ms=4.25,mfc=c if valid else 'white',mec=c,color=c,label=legend if i==0 else None)
def angles():
 rows=[a for a in get(F3,'directional_gates') if a['series']=='lin' and fmt(a['h'])>=.18 and a['source']=='P1' and a['role']!='return']
 if not rows:return
 head=prepare('F04_angle_observations',dict(ports=rows),__file__)
 if not head:return
 fig,a,c=pair((6.92,3.05))
 axis(a,'(a)   Relative through loss','Crossing angle (degrees)','Paired excess loss (dB)')
 axis(c,'(b)   Receiver projections','Crossing angle (degrees)','Raw guided ratio (dB)')
 for ax in (a,c):
  ax.set_xlim((0,95) if min(v(rows,'angle'))<30 else (35,95))
  ax.set_xticks([5,15,30,45,60,75,90] if min(v(rows,'angle'))<30 else [40,50,60,70,80,90])
 for mode,c1,marker,label in [('fund',b,'o','Fundamental'),('all',o,'^','All guided')]:
  q=pick(rows,'angle',mode=mode,port='P2')
  segment(a,q,'angle',marker,c1,label)
 for port,c1,mk,label in [('P3',b,'o','P3 forward'),('P4',o,'^','P4 reverse')]:
  q=pick(rows,'angle',mode='all',port=port)
  segment(c,q,'angle',mk,c1,label)
 for ax in (a,c):
  ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncols=2,columnspacing=1)
  ax.title.set_y(1.12);ax.set_title(ax.get_title(loc='left'),loc='left',pad=24)
  ax.margins(y=.15)
 publish(fig,head,'四端口角度筛查与接收端原始读数','P1 归一化、对称线偏振。左图同面配对直导的附加损耗，右图为交叉臂全部接收导模与实际输入导模的功率比。符号为中间面，竖线为三个面范围。实心仅表示入口、面间差、空白（适用时）和独立投影筛查通过，空心点不可报为可靠绝对串扰。此组按相交净距布面，5°、10°、其余分别取 0.24、0.20、0.18 μm，缺角留白。','03_DIRECTIONAL_CROSSTALK/directional_gates.csv，lin 原始配对')
def fixed():
 rows=[a for a in get(F3,'directional_gates') if a['series']=='far' and a['source']=='P1' and a['mode']=='all' and a['role']=='branch']
 head=prepare('F05_fixed_mesh',dict(ports=rows),__file__)
 if not head:return
 fig,a,c=pair((6.92,2.95))
 for ax,port,title in [(a,'P3','(a)   P3 forward'),(c,'P4','(b)   P4 reverse')]:
  axis(ax,title,'Grid step (μm)','Raw guided ratio (dB)')
  for angle,color,marker in zip((45,60,75,90),[m,b,o,g],['D','o','s','^']):
   q=pick(rows,'h',angle=angle,port=port)
   segment(ax,q,'h',marker,color,f'{angle}°',True)
  ax.set_xticks(sorted(set(v(rows,'h'))))
  ax.set_xlim(min(v(rows,'h'))-.005,max(v(rows,'h'))+.005)
  ax.set_ylim(-103,-56);ax.legend(loc='upper center',ncols=4,columnspacing=.75,handletextpad=.06)
 publish(fig,head,'固定物理面上的四端口网格响应','三面距交叉中心分别为 21.6、23.4 和 25.2 μm。符号为中间面读数，竖线为面间范围，连线只连接同一角度的测量点。实心表示该档三面通过入口、位置、背景及双方法投影检查。需另按相邻网格和独立物理扰动检查，不能据此直接填写绝对串扰。','03_DIRECTIONAL_CROSSTALK/directional_gates.csv，far 原始配对')
def layer():
 rows=[a for a in get(F4/'sem_scan','initial_sweep') if fmt(a['orientation_xy_deg'])==0 and (fmt(a['distance_um'])==50 or (fmt(a['length_mm'])==10 and 25<=fmt(a['distance_um'])<=80))]
 head=prepare('F06_spacing_length',dict(weak_coupling=rows),__file__)
 if not head:return
 fig,a,c=pair()
 axis(a,'(a)   Parallel length of 10 mm','Center spacing (μm)','Power transfer (dB)')
 axis(c,'(b)   Center spacing of 50 μm','Parallel length (mm)','Power transfer (dB)')
 for ax,x,q in [(a,'distance_um',pick(rows,'distance_um',length_mm=10)),(c,'length_mm',pick(rows,'length_mm',distance_um=50))]:
  for name,marker,col,label in [('fundamental','o',slate,'Fundamental'),('X_odd','s',o,'Odd along separation'),('Y_odd','^',b,'Odd across separation')]:
   ax.plot(v(q,x),v(q,name),'-'+marker,ms=3.4,mfc='white',c=col,label=label)
  ax.margins(y=.115)
 logticks(c,[.1,.25,.5,1,2,5,10,20,50,100]);a.axvline(50,lw=.9,c=k,ls=':')
 a.set_xticks([25,35,50,60,70,80]);c.legend(loc='center right',bbox_to_anchor=(1,.47),labelspacing=.42)
 publish(fig,head,'理想直段的模态选择、间距和共行长度','标量弱导谱元尾场耦合模估算，两条等截面直导零失谐，中心连线沿 X。三个激励各归一到单位导模功率。曲线是模型条件下的转移，极低基模值未获原生分辨。小于 50 μm 区段仅用于机理验证。','04_INTERLAYER_COUPLING/sem_scan/initial_sweep.csv')
def scenarios():
 rows=[a for a in get(F4/'sem_scan','thresholds') if fmt(a['max_length_mm'])<=100 and (fmt(a['odd_fraction'])==.01 or fmt(a['max_length_mm'])==100)]
 head=prepare('F07_spacing_targets',dict(thresholds=rows),__file__)
 if not head:return
 fig,a,c=pair()
 axis(a,'(a)   Odd-mode fraction of 1%','Maximum parallel length (mm)','Model spacing (μm)')
 axis(c,'(b)   Parallel length up to 100 mm','Odd-mode power (%)','Model spacing (μm)')
 for ax in (a,c):
  ax.axhspan(0,25,color='#F3EEE0',zorder=0)
  ax.axhline(50,color=slate,ls=(0,(4,2)),lw=1.05)
  ax.set_ylim(5,103);ax.set_yticks([10,25,40,50,65,80,95])
 for n,col,mark in zip((-30,-40,-50,-60),[g,b,m,o],['o','s','D','^']):
  for ax,x,q,scale in [(a,'max_length_mm',pick(rows,'max_length_mm',odd_fraction=.01,target_dB=n),1),
    (c,'odd_fraction',[r for r in pick(rows,'odd_fraction',max_length_mm=100,target_dB=n) if fmt(r['odd_fraction'])>0],100)]:
   ax.plot(v(q,x)*scale,v(q,'spacing_model_um'),'-'+mark,ms=3.6,c=col,mfc='white',label=f'{n} dB')
 logticks(a,[.1,.25,.5,1,2,5,10,20,50,100]);logticks(c,[.001,.01,.1,1,10,100])
 a.legend(loc='upper left',ncols=2);notes(a,'Below weak-coupling screen',.44,.108,color='#77592B')
 notes(c,'Nominal spacing: 50 μm',.03,.935,color=slate)
 publish(fig,head,'四种串扰目标下的条件间距','直线等截面、零失谐、采样方向最不利奇模、最大长度范围内的正弦平方包络。虚线为原板 50 μm，浅色区低于 25 μm 弱耦合筛查范围。小于 50 μm 的估算均不授权降低版图规则。这些目标用于研究情景，未作为器件验收规范。','04_INTERLAYER_COUPLING/sem_scan/thresholds.csv')
def open_boundary():
 summary=get(F5,'open_pair_results');planes=get(F5,'open_ports')
 head=prepare('F08_separation',dict(open_pairs=summary,observations=planes),__file__)
 if not head:return
 fig,a,c=pair((6.92,2.97))
 for ax,board,title in [(a,'Z1778','(a)   Z1778,   323 → 197'),(c,'Z2177','(b)   Z2177,   367 → 196')]:
  axis(ax,title,'Observation plane','Signal above local floor (dB)')
  labels=['common_end','plus_5mm','receiver_end']
  ax.axhspan(-36,10,color='#F1F4F6')
  ax.axhline(10,color=slate,lw=1,ls='--')
  for n,(tier,color,marker) in enumerate(zip(('C','M','F','CW','MW'),palette,['o','s','^','D','v'])):
   q=[pick(planes,board=board,tier=tier,port=port)[0]for port in labels]
   x=np.arange(3)+(n-2)*.095
   ax.plot(x,v(q,'margin_db'),marker,ms=4.1,mfc='white',c=color,label=tier)
  ax.set_xticks([0,1,2],labels=['Split','+5 mm','Local exit'])
  ax.set(xlim=(-.4,2.4),ylim=(-36,36),yticks=[-30,-20,-10,0,10,20,30])
 a.legend(loc='upper left',ncols=5,columnspacing=.25,handletextpad=.02)
 notes(c,'10 dB screen',.07,.338,color=slate)
 publish(fig,head,'共行末端与分离后的背景裕量','独立标量开边界，用同样前程复场和相同数值参数比较接收芯存在和移除两种几何。背景按观测面 ±50 μm 内的空白峰值和活动信号极差取较大者。浅灰区低于 10 dB。图中各面的判据独立，后程信号通过背景筛查不能替代跨模型、网格和绝对端口校准。','05_REAL_3D_PROXIMITY/open_ports.csv 和 open_pair_results.csv')
def run():
 angles();fixed();layer();scenarios();open_boundary();catalog()
if __name__=='__main__':run()
