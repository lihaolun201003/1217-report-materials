"""Seven vector figures from the evidence database. No digitization or hand-set
observation points. Figure sizes are calibrated for a 514 pt printed width."""
from results import *
os.environ.setdefault('MPLCONFIGDIR',str(CACHE/'mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import FixedLocator,ScalarFormatter,NullFormatter
from matplotlib.lines import Line2D
import warnings
FONTDIR=Path(os.environ.get('XT_FONTS','C:/Windows/Fonts'))
for font in ['msyh.ttc','msyhbd.ttc','arial.ttf']:
    fm.fontManager.addfont(str(FONTDIR/font))
CN=fm.FontProperties(fname=str(FONTDIR/'msyh.ttc')).get_name()
INK='#162E43';TEXT='#314B61';MUTE='#556B7C';GRID='#DBE4E9'
TEAL='#007C78';NAVY='#1A568E';RED='#B14B25';OCHRE='#A57512';VIOLET='#735193';MID='#78909F'
DARK='#112F44';GOLD='#C97419';LIGHT='#EFF4F6'
COLORS={'G4':RED,'Z2177':VIOLET,'Z1778':NAVY,'O2':TEAL}
LABELS={'G4':'G4','Z2177':'Z2177','Z1778':'O0','O2':'O2'}
NAMES=['01_交叉角与双向串扰','02_75度网格与孔径','03_间距与奇模容限','04_近邻信号与数值背景','05_G4强交叉与接收端贡献','06_整板累计串扰分布','07_O2与O0配对差异']
def configure():
    plt.rcParams.update({'font.family':[CN,'DejaVu Sans'],'axes.unicode_minus':True,'font.size':10.0,'axes.labelsize':10.6,
        'axes.titlesize':11.8,'axes.labelcolor':TEXT,'text.color':INK,'xtick.color':MUTE,'ytick.color':MUTE,
        'axes.edgecolor':'#9EB0BE','axes.linewidth':.8,'axes.spines.right':False,'axes.spines.top':False,
        'lines.linewidth':1.7,'xtick.labelsize':9.5,'ytick.labelsize':9.5,'xtick.major.size':3,'ytick.major.size':3,
        'legend.fontsize':9.35,'legend.handlelength':1.8,'legend.handletextpad':.5,'legend.columnspacing':1.4,
        'legend.frameon':False,'savefig.dpi':170,'pdf.fonttype':42,'ps.fonttype':42,'pdf.compression':8,
        'path.simplify':False,'mathtext.fontset':'dejavusans','figure.facecolor':'white'})
def page(i,title,h=4.76):
    f=plt.figure(figsize=(8.5,h))
    f.text(.017,.968,'%02d'%i,color=TEAL,va='top',fontsize=14.6,fontweight='bold')
    f.text(.076,.968,title,fontsize=14.1,fontweight='bold',color=INK,va='top')
    f.add_artist(Line2D([.017,.983],[.894,.894],lw=.85,color=GRID,transform=f.transFigure))
    return f
def axis(f,box,title=None,grid='y'):
    a=f.add_axes(box)
    if title:a.set_title(title,fontsize=10.7,pad=8,fontweight='bold',loc='left',color=INK)
    if grid:a.grid(which='major',axis=grid,lw=.58,color=GRID)
    a.set_axisbelow(True);a.margins(x=.03)
    return a
def finish(f,i,dest,note):
    f.text(.018,.018,note,color=MUTE,fontsize=8.75,va='bottom')
    f.canvas.draw()
    renderer=f.canvas.get_renderer()
    for artist in list(f.texts)+[s for a in f.axes for s in (list(a.texts)+[label for label in a.get_xticklabels() if a.get_xlim()[0]<=label.get_position()[0]<=a.get_xlim()[1]]+[label for label in a.get_yticklabels() if a.get_ylim()[0]<=label.get_position()[1]<=a.get_ylim()[1]]+[a.xaxis.label,a.yaxis.label])]:
        if not artist.get_visible() or not artist.get_text():continue
        b=artist.get_window_extent(renderer);x,y,w,h=f.bbox.bounds
        require(min(b.x0+2,b.y0+2,w-b.x1+2,h-b.y1+2)>=0,'label outside figure '+artist.get_text())
    fn=dest/(NAMES[i-1]+'.pdf')
    f.savefig(fn,format='pdf',metadata={'Title':NAMES[i-1],'Creator':'XT_1024 • figures.py','Author':'1024 通道串扰研究','CreationDate':None})
    plt.close(f);return fn
def sample(color,marker=None,label='',line='-',face=None):
    return Line2D([],[],label=label,color=color,marker=marker,mfc=face or color,mew=1.4,ms=5.8,ls=line,lw=1.65)
def annotate(a,x,y,s,c=INK,dx=0,dy=6,ha='center',fs=9.15,**kw):
    a.annotate(s,(x,y),xytext=(dx,dy),textcoords='offset points',ha=ha,va='bottom' if dy>=0 else 'top',fontsize=fs,color=c,**kw)
def legend(f,items,y=.847,n=None):
    f.legend(handles=items,ncol=n or len(items),loc='center',bbox_to_anchor=(.5,y),borderpad=0)
def curve(d,dest):
    f=page(1,'直波导交叉角与侧臂导模功率',5.35)
    legend(f,[sample(MID,None,'一阶切线模型','--'),sample(TEAL,'o','相邻网格通过','None'),sample(NAVY,'o','单档通过','None','white'),
              sample(RED,'x','未过局部检验','None'),sample(VIOLET,'D','独立标量','None','white')])
    s=d.t('primary_crossings',"mode='all'").copy()
    # At each angle plot the finest available selected reading for that port.
    s=s.sort_values('h').drop_duplicates(['angle','port'])
    for j,p in enumerate(['P3','P4']):
        a=axis(f,[.105,.496-.349*j,.854,.288],grid='both')
        t=d.t('raw_angle_survey','receive=? ORDER BY angle',(p,)).drop_duplicates('angle')
        x=t.angle.to_numpy();y=t.branch_all_db.where(t.approximate_status=='PARTIALLY_VALIDATED').to_numpy()
        a.plot(x,y,color=MID,lw=1.13,ls=(0,(3,2)),zorder=1)
        a.set_xlim(2,93);a.set_xticks([5,10,15,20,30,40,45,60,75,90])
        if j==0:
            a.set_ylim(-134,3);a.set_yticks([-120,-90,-60,-30,0]);a.tick_params(labelbottom=False)
            v=d.t('check_straight',"tier='F' and shape_id in (101,102)")
            a.scatter(v.angle,v.xt_db,marker='D',edgecolors=VIOLET,linewidth=1.15,facecolors='white',s=86,zorder=2)
        else:a.set_ylim(-140,-66);a.set_yticks([-135,-120,-105,-90,-75]);a.set_xlabel('折叠交叉角（°）',labelpad=3)
        a.set_ylabel(('P3 正向' if not j else 'P4 反向')+'（dB）',labelpad=4)
        for v in s[s.port==p].itertuples():
            c=TEAL if v.grid_pass else NAVY if v.plane_pass else RED
            if v.plane_pass:
                a.scatter(v.angle,v.center_db,marker='o',s=37,edgecolors=c,facecolors=c if v.grid_pass else 'white',zorder=5,linewidths=1.5)
            else:a.scatter(v.angle,v.center_db,marker='x',s=32,color=c,zorder=4,linewidths=1.45)
            if v.angle==75:
                annotate(a,v.angle,v.center_db,dbn(v.center_db),c,dy=7,fs=9.6)
            if v.angle==45 and j:annotate(a,45,v.center_db,dbn(v.center_db),c,dx=4,dy=-6,ha='left')
    return finish(f,1,dest,'圆点与叉号为 FullWAVE 各端口最细的所选网格读数。曲线只显示一阶近似通过内部筛选的角度。')
def convergence(d,dest):
    f=page(2,'75° 交叉的网格细化与数值敏感性',4.85)
    legend(f,[sample(TEAL,'o','P3 正向'),sample(NAVY,'s','P4 反向'),sample(RED,None,'1 dB 判据','--')],.846)
    a=axis(f,[.095,.169,.348,.554],'A   三截面导模读数')
    c=axis(f,[.663,.169,.297,.554],'B   匹配截面的最大变化','x')
    c.axvline(1,color=RED,lw=1.15,ls=(0,(4,2)))
    v=d.t('cross_results',"angle=75 AND family='far' AND mode='all' and src='P1'")
    hs=sorted(v.h.unique(),reverse=True);ix=np.arange(len(hs));maxv=1.2
    fine='fine_75_94737_P1' in v.key.values
    labels=['0.12 至 0.10','改变半孔径','移动网格原点','加厚 PML','延长时间']
    if fine:labels.insert(1,'0.10 至 0.0947')
    for j,(p,col,mk) in enumerate([('P3',TEAL,'o'),('P4',NAVY,'s')]):
        sub=v[v.port==p].sort_values('h',ascending=False)
        a.errorbar(ix,sub.center_db,yerr=[sub.center_db-sub.min_db,sub.max_db-sub.center_db],color=col,marker=mk,
             ms=5.2,capthick=1.1,capsize=3,elinewidth=1.2,zorder=3)
        a.annotate(dbn(sub.iloc[-1].center_db),(ix[-1],sub.iloc[-1].center_db),xytext=(-2,8 if j==0 else -11),
                  textcoords='offset points',color=col,ha='right',va='bottom' if j==0 else 'top',fontsize=9.5)
        u=d.cross('far_75_100_P1',p)
        coarse=d.cross('far_75_120_P1',p)
        stats=[u.mesh_max_db,u.aperture_change_db,coarse.origin_max_db,coarse.pml_max_db,u.late_max_db]
        if fine:stats.insert(1,sub.iloc[-1].mesh_max_db)
        for idx,val in enumerate(stats):
            pos=len(stats)-1-idx+.115*(1-2*j)
            c.plot([0,val],[pos,pos],color=col,lw=1.1,alpha=.65)
            c.scatter(val,pos,s=28,marker=mk,color=col,zorder=3)
            maxv=max(maxv,val)
    a.set_ylim(-90,-70);a.set_yticks([-90,-85,-80,-75,-70]);a.set_xlim(-.28,len(ix)-.72)
    a.set_xticks(ix,[format(v,'.4f') if v<.1 else format(v,'.2f') for v in hs],rotation=18 if fine else 0)
    a.set_xlabel('网格档位（µm）',labelpad=3);a.set_ylabel('相对导模功率（dB）')
    c.set_xlim(-maxv*.04,maxv*1.07);c.set_ylim(-.5,len(labels)-.5);c.set_yticks(np.arange(len(labels))[::-1],labels);c.tick_params(axis='y',length=0)
    c.set_xlabel('最大绝对差（dB）',labelpad=3)
    return finish(f,2,dest,'A 中误差棒表示三个截面的极差。孔径和时间对照以 0.10 µm 为主，原点与吸收层对照使用 0.12 µm。')
def spacing(d,dest):
    f=page(3,'50 µm 中心距的适用范围随平行长度和奇模份额变化',4.84)
    a=axis(f,[.104,.185,.366,.583],'A   单对串扰与中心距')
    b=axis(f,[.601,.185,.359,.583],'B   50 µm 时允许的奇模份额','both')
    v=d.t('raw_radial','d BETWEEN 36 AND 68 ORDER BY d')
    for L,odd,col,sty,lab in [(100,1,RED,'-','100 mm，纯强奇模'),(100,.01,TEAL,'-','100 mm，1% 奇模'),(10,.01,NAVY,'--','10 mm，1% 奇模')]:
        q=(1-odd)*np.sin(L*1000*v.max_k0)**2+odd*np.sin(L*1000*v.max_kodd)**2
        a.plot(v.d,dba(q),color=col,lw=1.8,ls=sty,label=lab)
        a.scatter(50,dba(q[v.d==50])[0],s=24,color=col,zorder=5)
    a.axvline(50,ls=(0,(2,2)),color=MUTE,lw=1.)
    a.set_xticks([36,42,50,56,62,68]);a.set_xlim(36,68);a.set_ylim(-101,1)
    a.set_ylabel('条件串扰（dB）');a.set_xlabel('中心距（µm）')
    a.legend(loc='lower left',fontsize=8.75,frameon=True,framealpha=.96,edgecolor='none',borderpad=.35)
    r=v[v.d==50].iloc[0];L=np.linspace(4,108.75,512)
    u=np.sin(L*1e3*r.max_k0)**2;w=np.sin(L*1e3*r.max_kodd)**2
    b.set_yscale('log');b.set_xlim(0,110);b.set_ylim(.009,135)
    b.set_yticks([.01,.1,1,10,100],['0.01','0.1','1','10','100'])
    b.yaxis.set_minor_formatter(NullFormatter())
    for q,col in [(-40,RED),(-50,TEAL),(-60,NAVY)]:
        y=100*np.clip((lin(q)-u)/(w-u),0,1)
        b.plot(L,y,color=col,lw=1.8)
        xx=76;yy=np.interp(xx,L,y)
        annotate(b,xx,yy,'目标 '+dbn(q,0)+' dB',col,dy=8,fs=8.7,bbox=dict(fc='white',ec='none',pad=.25,alpha=.86))
    b.axhline(1,color=MUTE,ls='--',lw=1.0)
    for q,col in [(-50,TEAL),(-60,NAVY)]:
        s=d.one('near_spacing','length_mm=100 and odd_fraction=0.01 and target_db=?',(q,))
        b.scatter(s.max_length_mm_in_range,1,color=col,s=25,zorder=4)
        annotate(b,s.max_length_mm_in_range,1,dbn(s.max_length_mm_in_range,1),col,dx=9 if q==-60 else 11,dy=6,fs=8.55)
    b.set_ylabel('最大奇模功率份额（%）');b.set_xlabel('共向平行长度（mm）')
    return finish(f,3,dest,'等芯、相位匹配、基模与奇模按功率叠加。两族各取采样方位中的最大耦合系数。曲线为单对模型条件值。')


def background(d,dest):
    f=page(4,'局部信号能否分辨，取决于空白背景与传播方法',4.87)
    a=axis(f,[.215,.19,.281,.575],'A   局部信噪裕量','x')
    b=axis(f,[.658,.19,.308,.575],'B   分段末端的跨方法差异','x')
    q=d.t('near_observations').set_index('case_key')
    cases=[('cp_run_axial_0_50_M_Y_10000','层间平行 · Y 奇模'),('cp_run_axial_0_50_M_0_10000','层间平行 · 基模'),
           ('178_mesh','178→391 · Y 奇模'),('741_O2_pre','741→713 · O2'),('741_Z1778_pre','741→713 · O0')]
    a.axvline(10,ls=(0,(4,2)),lw=1.15,color=RED)
    a.text(10.7,4.53,'10 dB',color=RED,va='bottom',fontsize=8.7)
    a.axvline(0,lw=.8,color=MID)
    for j,(k,n) in enumerate(cases):
        r=q.loc[k];y=len(cases)-1-j;x=r.margin_db;col=TEAL if x>=10 else RED
        a.hlines(y,0,x,lw=2.3,color=col,alpha=.78);a.scatter(x,y,s=33,color=col,zorder=4)
        annotate(a,x,y,dbn(x,1,True),col,dx=-2 if x<0 else 3,dy=6)
    a.set_yticks(range(len(cases))[::-1],[r[1] for r in cases]);a.set_ylim(-.45,4.89);a.tick_params(axis='y',length=0)
    a.set_xlim(-26,27);a.set_xticks([-20,-10,0,10,20]);a.set_xlabel('信号相对于数值背景（dB）')
    handles=[sample(TEAL,'o','BeamPROP F','None'),sample(NAVY,'s','独立 F','None'),sample(VIOLET,'D','独立 MW','None','white')]
    s=d.t('near_tail_checks','1 order by source')
    b.set_xlim(-119,-82);b.set_ylim(-.57,1.56);b.set_yticks([1,0],[pairname(a.source,a.receiver) for a in s.itertuples()]);b.tick_params(axis='y',length=0)
    for j,r in enumerate(s.itertuples()):
        x=[r.native_f_terminal_db,r.ind_f_terminal_db,r.fft_mw_db];y=1-j
        b.hlines(y,min(x),max(x),lw=1.25,color=MID)
        for t,(c,m) in enumerate([(TEAL,'o'),(NAVY,'s'),(VIOLET,'D')]):
            b.scatter(x[t],y,s=40,marker=m,edgecolors=c,linewidths=1.3,facecolors=c if t!=2 else 'white',zorder=4+t)
        b.text(np.mean(x[:2]),y+.166,dbn(abs(r.cross_solver_delta_db))+' dB',ha='center',color=INK,fontsize=9.7)
    b.set_xticks([-115,-105,-95,-85]);b.set_xlabel('末端导模相对功率（dB）')
    b.legend(handles=handles,loc='lower left',bbox_to_anchor=(-.03,.018),borderaxespad=0,ncol=1,labelspacing=.2,fontsize=8.25)
    return finish(f,4,dest,'A 中 741→713 使用既有前程复场。B 中标注为两种 F 计算的差值，MW 是独立传播的加宽窗口对照。')
def strong(d,dest):
    f=page(5,'G4 的小角交叉与 743 号接收端',4.93)
    a=axis(f,[.098,.18,.415,.58],'A   44 处交叉的两个方向')
    b=axis(f,[.687,.18,.279,.58],'B   交叉功率贡献率','x')
    t=d.t('g4_projected','screen=1')
    a.scatter(t.angle,t.xt_db,s=24,edgecolor=TEAL,facecolor='white',linewidth=1.15,label='独立标量传播',zorder=3)
    h=d.t('near_g4_agreement','local_screen=1 order by h,dz').drop_duplicates(['event','source'])
    a.scatter(h.angle,h.active_db,s=37,marker='D',edgecolor='white',facecolor=RED,lw=.55,label='原生 BeamPROP',zorder=4)
    a.set_xlim(4.4,18.2);a.set_ylim(-48,-8.3);a.set_xticks([5,8,11,14,17])
    a.set_xlabel('局部切线交角（°）');a.set_ylabel('侧臂导模相对功率（dB）')
    a.legend(loc='lower left',fontsize=8.85)
    for e,s,dx,dy in [(581,723,4,-9),(542,699,13,6)]:
        u=t[(t.event==e)&(t.source==s)].iloc[0]
        annotate(a,u.angle,u.xt_db,'#'+str(e),INK,dx=dx,dy=dy,ha='left',fs=9.1)
    x=d.t('g4_event_terms','receiver=743 ORDER BY p_local DESC')
    p=x.p_local.sum();share=100*x.p_local.to_numpy()/p
    ids=[str(int(r.source))+'→743' for r in x.iloc[:2].itertuples()]+['其余交叉']
    vals=[share[0],share[1],share[2:].sum()]
    for j,(v,col) in enumerate(zip(vals,[TEAL,NAVY,MID])):
        y=2-j
        b.barh(y,v,height=.34,color=col)
        b.text(v+1.55,y,dbn(v,2)+'%',va='center',ha='left',color=INK,fontsize=9.35)
    b.tick_params(axis='y',length=0);b.set_yticks([2,1,0],ids)
    b.set_xlim(0,78);b.set_ylim(-.59,2.78);b.set_xticks([0,20,40,60]);b.set_xlabel('占 743 交叉项的比例（%）')
    b.text(1,2.50,'功率和  '+dbn(db(p))+' dB',fontsize=10.0,fontweight='bold',va='center',color=INK)
    return finish(f,5,dest,'各交叉采用单位局部基模。B 只累计通往 743 输出方向的交叉功率，未经后程模式传输。相同几何的点可能重合。')
def distribution(d,dest):
    f=page(6,'1024 个接收端的条件累计串扰分布',4.92)
    a=axis(f,[.102,.176,.383,.54],'A   四种方案与 G4 非交叉对')
    b=axis(f,[.593,.176,.372,.54],'B   零交叉方案中最强的 64 个接收端')
    legend(f,[sample(COLORS[k],None,LABELS[k],'--' if k=='Z1778' else '-') for k in FOCUS]+[sample(MID,None,'G4 排除交叉对',':')],.84)
    v=d.t('board_receivers',"board IN ('G4','Z2177','Z1778','O2') and method in ('sem_1','combined')")
    for tag,key in [('G4','sem_1')]+[(k,'combined') for k in ['G4','Z2177','O2','Z1778']]:
        r=v[(v.board==tag)&(v.method==key)].sort_values('sum_db',ascending=False)
        require(len(r)==1024,'all receivers')
        c=MID if key=='sem_1' else COLORS[tag];sty=':' if key=='sem_1' else '--' if tag=='Z1778' else '-'
        a.plot(np.arange(1,1025),r.sum_db,color=c,lw=1.65,ls=sty)
        if tag!='G4':
            b.plot(range(1,65),r.sum_db.iloc[:64],color=c,lw=1.65,ls=sty)
            b.plot(1,r.sum_db.iloc[0],marker='o',ms=4,color=c)
    a.set_xscale('log');a.set_xlim(1,1024);a.set_xticks([1,4,16,64,256,1024],['1','4','16','64','256','1024']);a.set_ylim(-90,-5);a.set_yticks([-80,-60,-40,-20])
    a.set_ylabel('累计接收端串扰（dB）')
    a.set_xlabel('从强到弱的端口排名（对数轴）')
    b.set_ylim(-80,-59);b.set_xticks([1,16,32,48,64]);b.set_xlim(0,65);b.set_yticks([-80,-75,-70,-65,-60])
    b.set_xlabel('从强到弱的端口排名');b.set_ylabel('累计接收端串扰（dB）')
    return finish(f,6,dest,'按每板分别降序排列。非交叉对采用 1% 奇模压力情景，G4 的交叉对采用单位基模局部功率和。')
def trade(d,dest):
    f=page(7,'O2 相对 O0 的受端变化与方向敏感性',4.85)
    a=axis(f,[.104,.186,.348,.574],'A   同一编号接收端配对','both')
    b=axis(f,[.647,.186,.319,.574],'B   O2 减 O0 的汇总差值','x')
    v=d.t('check_o2_changes')
    a.plot([-87,-61],[-87,-61],ls='--',color=MID,lw=1.25)
    a.scatter(v.old_db,v.new_db,s=10,alpha=.42,color=NAVY,edgecolor='none',zorder=3)
    for j,dx,dy in [(387,-1,6),(396,-9,6),(391,3,7),(324,-6,-7)]:
        row=v[v.receiver==j].iloc[0];c=RED if row.change_db>0 else TEAL
        a.scatter(row.old_db,row.new_db,color=c,edgecolor='white',s=37,lw=.55,zorder=4)
        annotate(a,row.old_db,row.new_db,str(j),c,dx=dx,dy=dy,ha='right' if dx<0 else 'center',fs=9.0)
    a.set_xlim(-87,-61);a.set_ylim(-87,-61);a.set_xticks([-85,-80,-75,-70,-65]);a.set_yticks([-85,-80,-75,-70,-65])
    a.set_xlabel('O0 接收端累计值（dB）');a.set_ylabel('O2 接收端累计值（dB）')
    b.axvline(0,color=MID,lw=1.)
    keys=['max_pair_db','max_rx_db','mean_db','p95_db','p99_db'];labels=['最大单对','累计峰值','功率均值','P95','P99']
    for i,(key,col,m,lab) in enumerate([('sem_1',RED,'o','全部编号对'),('same_no_counter',TEAL,'s','共同排除反向平行对')]):
        z=d.change(key)
        for k,s in enumerate(keys):
            value=float(z[s]);y=4-k+.114*(1-2*i)
            b.hlines(y,min(0,value),max(0,value),color=col,lw=1.25)
            b.scatter(value,y,marker=m,s=28,color=col,label=lab if not k else None,zorder=4)
            if not i or k==1:
                xx=value-.065;yy=y+.06
                b.text(xx,yy,dbn(value,3,abs(value)>.0005),va='bottom' if i==0 else 'top',ha='right',fontsize=8.4,color=col)
    b.set_yticks(range(5)[::-1],labels);b.tick_params(axis='y',length=0);b.set_xlim(-2.62,.18);b.set_ylim(-.52,4.78)
    b.set_xticks([-2.5,-2,-1.5,-1,-.5,0]);b.set_xlabel('变化量（dB）')
    b.legend(loc='upper left',bbox_to_anchor=(-.01,1.01),fontsize=8.5,borderpad=.1,handletextpad=.2)
    return finish(f,7,dest,'1% 奇模条件压力情景。A 中对角线上方表示串扰增加。B 采用相同的有向对集合，负差值表示 O2 较低。')
def build(d,preview=False):
    configure()
    dest=CACHE/'preview_figures' if preview else FIG
    dest.mkdir(exist_ok=True)
    files=[]
    with warnings.catch_warnings():
        warnings.filterwarnings('error',message='Glyph .* missing.*')
        for fn in [curve,convergence,spacing,background,strong,distribution,trade]:
            p=fn(d,dest);files.append(p);print(p.name,flush=True)
    return files
if __name__=='__main__':build(*arguments())
