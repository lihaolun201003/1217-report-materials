"""Plot measured or explicitly labeled model data. Input snapshots travel with each plate."""
from pathlib import Path
import sys,io,datetime,shutil
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,ScalarFormatter,MaxNLocator,FuncFormatter
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib import gridspec
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':.72,'axes.labelsize':8.5,'axes.titlesize':9,'axes.titlepad':7,'axes.titleweight':'bold',
 'legend.fontsize':7.25,'legend.frameon':False,'legend.handlelength':1.55,'legend.handletextpad':.48,'legend.borderaxespad':.32,
 'xtick.labelsize':7.5,'ytick.labelsize':7.5,'xtick.major.size':3,'ytick.major.size':3,'xtick.direction':'out','ytick.direction':'out',
 'axes.labelcolor':'#162632','axes.edgecolor':'#324756','text.color':'#152532','xtick.color':'#243848','ytick.color':'#243848','mathtext.fontset':'dejavusans',
 'lines.linewidth':1.38,'lines.markersize':4,'lines.markeredgewidth':.9,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'rsoft2026','savefig.facecolor':'white'})
D=Path(__file__).resolve().parent;F1=next(R.glob('01_*'));F2=next(R.glob('02_*'));F3=next(R.glob('03_*'));F4=next(R.glob('04_*'));F5=next(R.glob('05_*'))
b,o,g,k,m,y,slate,red='#12649C','#C35218','#028379','#243444','#83559A','#BD8010','#566C7C','#B03940'
palette=[b,o,g,m,k,y]
def get(directory,name):return read(directory/(name+'.csv'))
def fmt(x):return float(x) if x not in ('',None) else np.nan
def v(rows,col):return np.array([fmt(a[col]) for a in rows])
def pick(rows,sort=None,**tests):
 q=[a for a in rows if all((a[z]==str(t) if isinstance(t,(str,bool)) else fmt(a[z])==t) for z,t in tests.items())]
 if sort:q.sort(key=lambda a:fmt(a[sort]))
 return q
def axis(ax,title,xlabel,ylabel,grid='y'):
 ax.set_title(title,loc='left');ax.set_xlabel(xlabel);ax.set_ylabel(ylabel)
 ax.spines[['right','top']].set_visible(False)
 ax.set_axisbelow(True)
 if grid:ax.grid(axis=grid,c='#D8E2E6',lw=.55)
 ax.tick_params(which='minor',length=1.7)
def logticks(ax,ticks):
 ax.set_xscale('log');ax.set_xticks(ticks,labels=[f'{x:g}' for x in ticks]);ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
def notes(ax,str_,x=.03,y=.95,**kw):
 ax.text(x,y,str_,transform=ax.transAxes,fontsize=7.2,va='top',**kw)
def pair(size=(6.92,2.85),ratios=None):
 fig,axs=plt.subplots(1,2,figsize=size,gridspec_kw={'width_ratios':ratios or [1,1]},layout='constrained')
 fig.get_layout_engine().set(w_pad=.055,h_pad=.052,wspace=.04)
 return fig,*axs
def rid(q):return json.dumps(q,sort_keys=True,ensure_ascii=False,separators=(',',':'))
def datafiles(key):return D/'sources'/key
def prepare(key,data,script):
 index=D/'metadata'/(key+'.json')
 tmp=datafiles(key);tmp.mkdir(exist_ok=True,parents=True)
 source=dict(code=sha(Path(script)),library=sha(Path(__file__)),observations=hashlib.sha256(rid(data).encode()).hexdigest())
 if index.exists():
  old=load(index)
  if source==old['hashes'] and all((D/f).exists() and sha(D/f)==h for f,h in old['files'].items()):
   print('unchanged',key);return
 for label,dataset in data.items():
  if dataset:table(tmp/(label+'.csv'),dataset)
 return dict(key=key,script=Path(script).name,hashes=source)
def publish(fig,header,subject,scope,inputs):
 name=header['key']
 fig.canvas.draw()
 for fmt_,dpi,tag in [('pdf',600,''),('svg',600,''),('png',600,''),('png',155,'preview/')]:
  f=D/tag/(name+'.'+fmt_)
  opts={'CreationDate':None,'ModDate':None} if fmt_=='pdf' else {'Date':None} if fmt_=='svg' else {}
  atomic(f,lambda tmp:fig.savefig(tmp,dpi=dpi,format=fmt_,bbox_inches='tight',pad_inches=.045,metadata=opts))
 plt.close(fig)
 assets=[D/(name+'.'+ext) for ext in ('pdf','png','svg')]+sorted(datafiles(name).glob('*'))
 hashes={q.relative_to(D).as_posix():sha(q) for q in assets if q.is_file() and q.suffix in ('.png','.pdf','.svg','.csv','.npz')}
 save(D/'metadata'/(name+'.json'),dict(header,files=hashes,subject=subject,scope=scope,inputs=inputs,at=time.strftime('%Y-%m-%dT%H:%M:%S')))
 print(name,subject,len(hashes))
def catalog():
 data=[load(f) for f in sorted((D/'metadata').glob('*.json'))]
 if data:
  table(D/'figure_catalog.csv',[dict(key=a['key'],script=a['script'],subject=a['subject'],scope=a['scope'],source=a['inputs'],file=f,sha256=h,at=a['at']) for a in data for f,h in a['files'].items()])
 doc=['# 论文图件与原始观测','',
 '正文图均在图旁标明口径。PDF 为矢量文字和曲线，PNG 为 600 dpi，SVG 可编辑。sources 保存作图输入切片，metadata 给出脚本、源数据及输出哈希。角度和反射结果随控制组完成更新。下载或引用时应同时保存相应版本的 CSV 和图注。','']
 for x in data:
  n=x['key'];sn=x['script'];doc+=['## '+n.replace('_',' ')+'　'+x['subject'],'',x['scope'],'',
   f'[PDF]({n}.pdf) · [PNG]({n}.png) · [SVG]({n}.svg) · [作图数据](sources/{n}) · [绘图脚本]({sn}) · [哈希](metadata/{n}.json)','',
   '数据位置为 '+x['inputs']+'。','']
 doc+=['## 专题附图','','以下专题另行保存脚本和数据，文件名与板号沿用各自目录。','']
 for directory in ['05_*','06_*','07_*','09_*','11_*']:
  root=next(R.glob(directory))
  if (root/'board_figures.csv').is_file():
   for board in read(root/'board_figures.csv'):
    doc+=['- ['+board['figure'].replace('_',' ')+'](../'+board['vector']+')　'+board['caption_zh']+' [源数据](../'+board['sources']+')']
  for f in sorted(root.rglob('*.pdf')):
   if 'jobs' in f.parts or 'raw' in f.parts:continue
   doc+=['- ['+f.stem.replace('_',' ')+'](../'+f.relative_to(R).as_posix().replace(' ','%20')+')']
  for f in sorted(root.glob('*figure*.csv')):doc+=['- [索引 '+f.stem+'](../'+f.relative_to(R).as_posix()+')']
 atomic(D/'FIGURE_INDEX.md',lambda f:f.write_text('\n'.join(doc)+'\n',encoding='utf-8'))

