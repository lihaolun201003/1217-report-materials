"""Shared publication style for the 1024-channel figures. All units explicit."""
from common import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Patch
from matplotlib.colors import LinearSegmentedColormap,ListedColormap,BoundaryNorm,Normalize
from matplotlib.ticker import MaxNLocator,FuncFormatter,FixedLocator
from matplotlib.collections import LineCollection,PolyCollection
import matplotlib.patheffects as patheffects
import gzip
FIG=ROOT/'13_figures'
NUM=ROOT/'05_numerical_convergence'
NR=ROOT/'03_real_geometry_simulations'
ME=ROOT/'06_physical_mechanism'
SCANS=ROOT/'04_parameter_sweep'
FIT=ROOT/'07_loss_model_fitting'
BE=ROOT/'09_board_evaluation'
XT=ROOT/'10_crosstalk_validation'
MILP=ROOT/'11_loss_aware_milp'
ROB=ROOT/'12_robustness'
INK='#132F46'; MUTED='#465F72'; SUB='#466276'; LITE='#D9E4EB'; GRID='#E7EEF3'
BLUE='#17689D'; DEEP='#0C4B77'; TEAL='#007D73'; ORANGE='#C15922'; RED='#AD3439'; PURPLE='#7557A1'; PALE='#F2F7F9'; GOLD='#AB7727'
SEQ=LinearSegmentedColormap.from_list('delay',['#F1F7F5','#BDE6DC','#60C2AE','#228E91','#176394','#153551'])
DIV=LinearSegmentedColormap.from_list('signed',['#954122','#DD895D','#F9F8F3','#4BB9B4','#075575'])
ORD=['G4','variable_radius','G5','G6','G7','Z8204','Z2993','Z2188','Z2177','Z2170','Z2015','Z1778']
def lab(s):
    if s=='variable_radius':return '可变半径'
    return s[1:] if s.startswith('Z') else s
def init():
    names=['Microsoft YaHei','Noto Sans CJK SC','Source Han Sans SC','SimHei']
    for n in names:
        try:
            fm.findfont(n,fallback_to_default=False);break
        except ValueError:pass
    else:raise ValueError('Install Microsoft YaHei or Noto Sans CJK SC')
    mpl.rcParams.update({'font.family':['DejaVu Sans',n],'font.size':10,
        'font.weight':'regular','figure.dpi':110,'savefig.dpi':240,'pdf.fonttype':42,
        'pdf.compression':8,'axes.unicode_minus':True,'axes.grid':True,
        'grid.color':GRID,'grid.linewidth':.75,'axes.axisbelow':True,'axes.spines.right':False,
        'axes.spines.top':False,'axes.edgecolor':LITE,'axes.linewidth':.9,
        'axes.labelcolor':MUTED,'axes.labelsize':10,'axes.titleweight':'bold','axes.titlecolor':INK,
        'axes.titlelocation':'left','axes.titlesize':12,'xtick.labelsize':9.4,
        'ytick.labelsize':9.4,'xtick.color':MUTED,'ytick.color':MUTED,
        'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.7,'ytick.major.width':.7,
        'legend.frameon':False,'legend.fontsize':9.6,'legend.borderpad':.3,'legend.handlelength':1.7,
        'lines.solid_capstyle':'round','lines.solid_joinstyle':'round',
        'text.color':INK,'mathtext.fontset':'dejavusans','hatch.linewidth':.7})
init()

def seg(fig,x0,x1,y,c=LITE,lw=.9):
    fig.add_artist(Line2D([x0,x1],[y,y],color=c,lw=lw,transform=fig.transFigure))
def head(num,category,title,subtitle='',size=(12.6,7.1)):
    fig=plt.figure(figsize=size,facecolor='white')
    top=1-.36/size[1]
    fig.text(.047,top,f'{num:02d}   /   {category}',fontsize=10.3,fontweight='bold',color=TEAL,va='center')
    fig.text(.953,top,'1024 通道三维光波导    /    1310 nm',fontsize=9.5,color=MUTED,va='center',ha='right')
    fig.text(.046,1-.80/size[1],title,fontsize=20.5,weight='bold',va='center',color=INK)
    if subtitle:fig.text(.047,1-1.205/size[1],subtitle,fontsize=10.9,va='center',color=SUB)
    seg(fig,.047,.953,1-1.47/size[1])
    return fig
def note(fig,s):
    h=fig.get_figheight()
    seg(fig,.047,.953,.565/h)
    fig.text(.047,.31/h,s,fontsize=9.35,color=MUTED,va='center')
def label(ax,s,x=0,y=1.045,**kwargs):
    ax.text(x,y,s,va='bottom',ha='left',transform=ax.transAxes,**{'fontsize':11.6,'color':INK,'weight':'bold',**kwargs})
def halo(txt,amount=3):
    txt.set_path_effects([patheffects.withStroke(linewidth=amount,foreground='white')])
    return txt
def plain(ax):
    ax.set_axis_off()
def textrows(ax,labels,values,cols=None,step=.175,top=.9):
    cols=cols or [INK]*len(values)
    for j,(s,v,c) in enumerate(zip(labels,values,cols)):
        ax.text(0,top-step*j,s,color=MUTED,ha='left',va='center',fontsize=10.1,transform=ax.transAxes)
        ax.text(1,top-step*j,v,color=c,ha='right',va='center',fontsize=11.5,weight='bold',transform=ax.transAxes)
        ax.plot([0,1],[top-step*(j+.5)]*2,lw=.7,c=GRID,transform=ax.transAxes)
    plain(ax)
def writerows(name,rows):
    (FIG/'data').mkdir(parents=True,exist_ok=True)
    p=FIG/'data'/(name+'.csv')
    cwrite(p,rows)
    if p.stat().st_size>600000:
        with p.with_suffix('.csv.gz').open('wb') as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0) as z:z.write(p.read_bytes())
        p.unlink()
def save(fig,name,footer,rows=None):
    note(fig,footer)
    FIG.mkdir(exist_ok=True,parents=True)
    if rows is not None:writerows(name,rows)
    # Any out-of-page text is an error, including unintended tick overflows.
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer(); canvas=fig.bbox
    for text in fig.findobj(mpl.text.Text):
        if not text.get_visible() or not text.get_text() or (text.axes is not None and not text.axes.get_visible()):continue
        if text.get_clip_on():continue
        box=text.get_window_extent(renderer)
        if box.width<1:continue
        if box.x0<-.5 or box.x1>canvas.width+.5 or box.y0<-.5 or box.y1>canvas.height+.5:
            raise ValueError((name,text.get_text(),list(box.extents),canvas.width,canvas.height))
    small=S/'previews';small.mkdir(parents=True,exist_ok=True)
    fig.savefig(small/(name+'.png'),dpi=91,facecolor='white')
    fig.savefig(FIG/(name+'.png'),dpi=260,facecolor='white',metadata={'Software':'Matplotlib'})
    fig.savefig(FIG/(name+'.pdf'),dpi=280,facecolor='white',metadata={'CreationDate':None,'ModDate':None,'Title':fig.texts[2].get_text()})
    print(name,flush=True);plt.close(fig)

