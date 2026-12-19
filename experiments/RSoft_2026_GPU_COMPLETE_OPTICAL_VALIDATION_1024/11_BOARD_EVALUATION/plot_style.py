"""Quantitative publication figures. Data only, with editable vector text and a PNG proof."""
from board_base import *
os.environ['MPLCONFIGDIR']=str(Path.cwd()/'.mpl')
import matplotlib as mpl
mpl.use('Agg')
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.3,'axes.titlesize':8.1,'axes.labelsize':7.3,
    'xtick.labelsize':6.65,'ytick.labelsize':6.65,'legend.fontsize':6.7,'lines.linewidth':1.15,
    'axes.linewidth':.62,'axes.spines.top':False,'axes.spines.right':False,'axes.titlelocation':'left',
    'axes.labelpad':3.2,'axes.titlepad':7.0,'xtick.direction':'out','ytick.direction':'out','axes.unicode_minus':True,
    'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.7,'ytick.major.size':2.7,
    'xtick.major.pad':2.7,'ytick.major.pad':2.6,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
    'legend.frameon':False,'legend.borderpad':.1,'legend.handlelength':1.45,'legend.handletextpad':.48,
    'mathtext.fontset':'dejavusans','pdf.compression':7})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize,LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
import numpy as np
INK='#14314a';TEAL='#00796c';BLUE='#2762a2';GOLD='#da7b26';RED='#b43843';GRID='#dbe2e8';LIGHT='#eaf1f5';MUTE='#516675'
COLORS={'Z1778':INK,'O2':RED,'O3':TEAL,'O6':BLUE,'Z2177':GOLD,'R4':'#654c9e','O1':'#787873','Z2188':'#748796','Z8204':'#465b77'}
def grid(ax,via='both'):
    ax.set_axisbelow(True);ax.grid(True,axis=via,linewidth=.4,color=GRID)
def mark(ax,i,name):
    ax.set_title(f'({i})  '+name,fontweight='bold',color=INK,loc='left')
def dbmat(x):
    with np.errstate(invalid='ignore',divide='ignore'):return 10*np.log10(x)
def display(t):
    return {'variable_radius':'V radius','Z1778':'Z1778 / O0'}.get(t,t)
def fmt(x,p=2):return f'{x:.{p}f}'.replace('-','−')
def keyfig(text=None):
    return dict(color=MUTE,fontsize=6.4,ha='left',va='bottom')
def save(fig,stem,caption,ledger,files):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    W,H=fig.canvas.get_width_height();outside=[]
    for txt in fig.findobj(mpl.text.Text):
        if not txt.get_visible() or not txt.get_text() or txt.get_transform() is None:continue
        if hasattr(txt,'axes') and txt.axes is not None and txt.axes.get_visible()==False:continue
        box=txt.get_window_extent(renderer)
        if box.width<1 or box.height<1:continue
        if box.x0<-2 or box.x1>W+2 or box.y0<-2 or box.y1>H+2:
            outside.append((txt.get_text(),[round(a,1) for a in box.bounds]))
    if outside:print('label boundary check',stem,outside[:8],flush=True)
    for ext,res in [('pdf',600),('png',600),('preview.png',160)]:
        path=Path(stem+'.'+ext)
        fig.savefig(path,dpi=res,facecolor='white',metadata={'Creator':'Scientific figures from audited board data','CreationDate':None} if ext=='pdf' else None)
    plt.close(fig)
    ledger.append(dict(figure=stem,vector=stem+'.pdf',raster=stem+'.png',
       proof=stem+'.preview.png',raster_dpi=600,pdf_sha256=sha(stem+'.pdf'),png_sha256=sha(stem+'.png'),
       caption=caption,data=[source_name(p) for p in dict.fromkeys(files)],label_boundary_check=outside))
    print('saved',stem,flush=True)
