"""Joint plan view from exact circular sections. No optical field inference."""
from p8_render import *
from matplotlib.lines import Line2D
from p8_triangle_geometry import TRI
def frame(ax,t,profile,points,offsets,xlim,ylim,caption):
    ax.set(xlim=xlim,ylim=ylim,aspect='equal')
    ax.grid(which='major',lw=.34,color='#e2e9ef')
    palette={559:BLUE,744:TEAL,980:GOLD}
    for n in TRI:
        q=[u for u in t if int(u['route'])==n]
        x,y=col(q,profile[0]),col(q,profile[1]);p=palette[n]
        u,v=np.gradient(x),np.gradient(y);d=np.hypot(u,v)
        l=3.5*v/d;r=3.5*u/d
        ax.fill(np.r_[x+l,x[::-1]-l[::-1]],np.r_[y-r,y[::-1]+r[::-1]],fc=p,ec='none',alpha=.24)
        ax.plot(x,y,lw=1.2,c=p)
        ss=col(q,'s_from_first_um')
        j=np.argmin(abs(ss+14))
        ax.annotate('',xy=(x[j+9],y[j+9]),xytext=(x[j-9],y[j-9]),
              arrowprops=dict(arrowstyle='-|>',shrinkA=0,shrinkB=0,color=p,lw=1.2,mutation_scale=12))
    labels={'690':'87.38°','684':'50.87°','720':'36.64°'}
    for k,(x,y)in points.items():
        tx,ty=offsets[k]
        ax.scatter([x],[y],zorder=6,s=20,fc='white',ec=INK,lw=.95)
        ax.annotate('#'+k+'\n'+labels[k],xy=(x,y),xytext=(tx,ty),fontsize=7.5,
             ha='center',va='center',color=INK,bbox=dict(fc='white',ec='none',alpha=.9,pad=.8),
             arrowprops=dict(arrowstyle='-',lw=.64,color=TONE,shrinkA=1,shrinkB=3))
    note(ax,*caption)
    for edge in ['top','right']:ax.spines[edge].set_visible(True)
def draw():
    files=[ROOT/x for x in ('triangle_690_geometry.json','triangle_690_events.csv','triangle_690_lines.csv','p8_triangle_plot.py')]
    init=snapshot(files)
    q=jread(files[0]);t=cread(files[2])
    fig,axes=plt.subplots(1,2,figsize=(7.25,4.25));fig.subplots_adjust(left=.09,right=.977,top=.899,bottom=.25,wspace=.265)
    frame(axes[0],t,('board_X_um','board_Y_um'),q['points_xy_um'],{'684':(-58,18),'690':(17,17),'720':(23,-73)},
         (-85,38),(-94,29),('a','Board frame, variable radius'))
    axes[0].set(xlabel='Board X relative to #690 (μm)',ylabel='Board Y relative to #690 (μm)')
    f=q['frames']['559_at_690']
    points={k:v[::-1]for k,v in f['events_xz_um'].items()}
    frame(axes[1],t,('z_559_at_690','x_559_at_690'),points,
         {'690':(-17,14),'684':(68,16),'720':(16,82)},(-36,87),(-27,96),('b','Local frame, launch on route 559'))
    axes[1].set(xlabel='Tangent z at #690 (μm)',ylabel='Transverse x at #690 (μm)')
    handles=[Line2D([],[],lw=2,color=p,label=f"{i}    {q['arcs'][str(i)]['spacing_um']:.3f} μm")for i,p in zip(TRI,[BLUE,TEAL,GOLD])]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.52,.072),ncol=3,title='Route and arc distance between crossings',title_fontsize=7.7,fontsize=7.9)
    fig.text(.52,.045,'Core width 7 μm.  Common radius 15 mm.  Arrows indicate layout direction.',ha='center',va='center',fontsize=7.5,color=TONE)
    name='P8_04_triangle_690'
    export(fig,name,init,'可变半径版最密三交叉群。左图以 690 号交叉为原点，平移原板坐标。右图以 559 路在此处的切向为纵向。色带为实际 7 μm 波导宽度，三条圆弧在同一层，箭头表示布线行进方向。',dict(origin_mm=q['origin_mm'],plot_driver=sha(Path(__file__))))
    info=jread(DEST/(name+'.json'))
    info.update(plot_script_sha=sha(Path(__file__)),helper_sha=sha(ROOT/'p8_render.py'))
    save(DEST/(name+'.json'),info)
    listings=[]
    for p in sorted(DEST.glob('P8*.json')):
        f=jread(p);listings.append(dict(name=f['name'],caption=f['caption'],plot_script_sha=f['plot_script_sha'],
             source_hashes=f['sources'],products=f['products'],frozen_tables=f.get('frozen_tables',{}),metadata=rooted(p)))
    table(DEST/'figure_index.csv',listings)
if __name__=='__main__':draw()

