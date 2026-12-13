"""Set the print edition and write its Markdown counterpart using identical rows."""
from brief_layout import *
from collections import Counter,defaultdict
from statistics import mean,median
from urllib.parse import quote
plt_names={}
def plate(n):
    if n not in plt_names:
        k=list(FIG.glob(f'{n:02d}_*.pdf'))
        assert len(k)==1,k
        plt_names[n]=k[0].relative_to(ROOT).as_posix()
    return plt_names[n]
def table(f):
    f=ROOT/f
    openit=gzip.open if f.suffix=='.gz' else open
    with openit(f,'rt',encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def obj(k):return json.loads((ROOT/k).read_text(encoding='utf-8-sig'))
def idx(path,*keys):
    rows=table(path)
    v={tuple(t[k] for k in keys) if len(keys)>1 else t[keys[0]]:t for t in rows}
    assert len(v)==len(rows),path
    return v
def n(x,d=4,sign=False):
    v=float(x)
    assert math.isfinite(v)
    s=(f'{v:+.{d}f}' if sign else f'{v:.{d}f}')
    if s.startswith('-') and float(s)==0:s=s[1:]
    return s.replace('-','−')
def delta(x,d=4):return n(x,d,True)
def pct(a,b=1,d=1):
    return n(100*float(a)/float(b),d)+'%'
def pair(r,field,d=5):return n(r[field],d)
def fmt_sum(v):return f'{int(v):,}'
def md(text):return str(text).replace('|','\\|').replace('\n',' ')
def agg(rows,f):return mean(float(r[f]) for r in rows)
def bucket(rows,key):
    g=defaultdict(list)
    for r in rows:g[r[key]].append(r)
    return g
def which(s):
    return {'variable_radius':'可变半径'}.get(s,s)
class Book(Edition):
    def __init__(self,name='report',draft=False):
        super().__init__(name)
        self.draft=draft;self.markup=[];self.chapters=[];self.rows=[]
    def title(self,chapter,title,subtitle='',key=None):
        self.markup.extend([f'## {title}',''])
        self.chapters.append(dict(page=self.pg+1,chapter=chapter,title=title))
        if subtitle:self.markup.extend([subtitle,''])
        super().title(chapter,title,subtitle,key)
    def section(self,title,space=7):
        self.markup.extend([f'### {title}',''])
        super().section(title,space)
    def paragraph(self,txt,*args,**kwargs):
        self.markup.extend([txt,''])
        super().paragraph(txt,*args,**kwargs)
    def stripe(self,txt):
        self.markup.extend(['**'+txt+'**',''])
        super().stripe(txt)
    def table(self,widths,values,head=1,emph=(),left=(0,),pt=9.6,height=23.,after=11.,notes=None):
        for j,row in enumerate(values):
            if j==1:self.markup.append('|'+'|'.join(('---' if i in left else '---:') for i in range(len(widths)))+'|')
            self.markup.append('| '+' | '.join(md(t) for t in row)+' |')
        self.markup.append('')
        super().table(widths,values,head,emph,left,pt,height,after,notes)
    def sources(self,links,y=768):
        self.rows.append([self.pg,round(y-17-self.y,2)])
        if not self.draft:
            paths=[(title,plate(link) if type(link)==int else link) for title,link in links]
            for title,p in paths:assert (ROOT/p).is_file(),p
            self.markup.extend(['可核对'+'、'.join(f'[{t}]({quote(p,safe="/_.-")})' for t,p in paths)+'。',''])
        if self.y>y-17:print('page overflow',self.pg,self.y,flush=True)
        super().sources(links,y)
    def save(self):
        print('page gaps pt',self.rows)
        super().save()
        if self.draft:return
        front=['# 1024 通道三维光波导的零交叉布线、损耗预测与光学优化','',
            '[图文报告与图集](15_final_report/RESEARCH_BRIEF.pdf) · [离线交互式逐路查看器](15_final_report/route-viewer.html) · [主要结果](FINAL_RESULTS_TABLE.md) · [复现说明](REPRODUCE.md)','']
        (ROOT/'FINAL_REPORT.md').write_text('\n'.join(front+self.markup)+'\n',encoding='utf-8',newline='\n')
GEO='01_geometry_extraction'
NAT='03_real_geometry_simulations'
SWP='04_parameter_sweep'
NUM='05_numerical_convergence'
MECH='06_physical_mechanism'
FIT='07_loss_model_fitting'
BO='09_board_evaluation'
X='10_crosstalk_validation'
MIP='11_loss_aware_milp'
ROB='12_robustness'
def geometry(c):
    boards=idx(GEO+'/input_boards.csv','board')
    geo=obj(GEO+'/centerlines.json')
    occ=bucket(table(GEO+'/occurrences.csv'),'board')
    witness=obj('evidence/audit/geometry.json')
    total=sum(int(r['lifts']) for r in [boards['Z1778']])
    unique=Counter(k['kind'] for k in geo.values())
    assert unique==dict(through_ramp=115,long_ramp=29,skew_turn=29,traditional=11)
    assert len(occ['Z1778'])==17==len({r['route_id'] for r in occ['Z1778']})
    assert len(boards)==31 and witness['instances']==317 and witness['candidates']==9427 and total==1778
    c.title('几何基线','1778 次升降里有多少处弯中升降','沿中心线逐段重建，分别统计逻辑操作、空间组合件、通道和内部圆弧。')
    c.stripe('Z1778 的 17 个空间组合件分布在 17 条通道上。其中 11 条在转向时改变高度，合计含 12 段倾斜圆弧。其余 6 件属于水平转角为零的长坡特例。')
    c.section('同一计数规则下的零交叉方案')
    body=[['方案','普通升降','倾斜双弧','长坡','穿弯长坡','弯中升降路线','倾斜弧']]
    for tag in ['Z8204','Z2993','Z2188','Z2177','Z2170','Z2015','Z1778']:
        r=boards[tag]
        keys=['transition','skew_turn','long_ramp','through_ramp','simultaneous_routes','inclined_arcs']
        assert sum(int(r[k]) for k in keys[:4])==int(r['lifts'])
        body.append([tag,*[str(r[k]) for k in keys]])
    c.table([72,76,72,56,76,98,64],body,pt=9.5,height=22,emph=[7],after=8,
       notes='方案名中 Z 后的数字为逻辑升降总数，等于四类升降之和。最右两列单独描述转向与高度变化同时发生的范围。')
    c.section('两处不能简化为垂直双圆弧的实例')
    stats=[geo[i]['stats'] for i in ('9d53944a25b629bbaaf6','0693711f4af8acc4113c')]
    a=[['位置','弧长 / mm','净高度 / μm','平面转角','最大坡度','弧段数']]
    for text,v in zip(['Z2177 第 637 路','Z1778 第 741 路'],stats):
        a.append([text,n(v['length_mm'],3),delta(v['dz_um'],0),n(v['theta_xy_abs_deg'],3)+'°',pct(v['max_abs_slope'],1,2),v['n_arcs']])
    c.table([118,89,90,77,77,58],a,pt=9.4,height=23)
    c.paragraph('第 637 路的两个倾斜圆弧共完成 450 μm 上升。第 741 路跨 5 段圆弧连续下降，其中斜圆弧本身承担约 40.75 μm 的垂向行程。同一编号在不同方案中的路径可能不同。',after=5)
    c.section('从完整路径还原局部试件')
    c.paragraph('审计 31 个整板输入中的 317 次组合件使用记录，并核对候选库中出现的几何。精确识别出倾斜转弯 29 种、长坡 29 种、穿弯长坡 115 种。另从 Z2188 按同端点、同切向提取 11 个传统对照，共形成 184 个局部试件。',after=5)
    c.paragraph('独立程序从弧长和两轴有符号曲率反算位置与标架。重建的最大坐标偏差低于 0.000001 μm。这个量检验序列化和解析几何的一致性，实际加工精度仍需测量。',after=3)
    c.sources([('整板清单',GEO+'/input_boards.csv'),('几何复核','evidence/audit/geometry.json'),('图 01 倾斜双弧',1),('图 02 穿弯长坡',2),('图 03 传统对照',3)])
def solvers(c):
    tests=idx(NUM+'/excitation_tests.csv','style')
    assert abs(float(tests['odd']['monitor0'])-.9963838)<1e-6
    assert float(tests['dict_odd']['monitor1'])>.99999
    assert float(tests['dict']['monitor0'])>.99999
    c.title('原生光学实验','一个结构只在入口注入一次光场','采用与历史工程一致的材料和端口定义，先复查模式入射，再读取各段损耗。')
    c.stripe('比较基准是相同数值设置、相同监视位置的直波导。参考段与被测段长度配对，弯曲辐射、模式转换和接头处的场失配均随整件一起求解。')
    c.section('材料与坐标')
    c.paragraph('波长 1310 nm，方芯 7 × 7 μm，芯区折射率 1.5065，包层 1.5000。芯区和背景均不加吸收。名义传播衰减在预算中按真实三维弧长另计，每毫米 0.005 dB。')
    c.paragraph('对大转角使用沿弧长平行移动的 Bishop 标架。每段圆弧以指向圆心的两个横向曲率分量进入弱导等效折射率梯度，直线段曲率为零。入口到出口使用同一复场，接头处不重置模式。另以笛卡尔双圆弧与非共面弧段核对几何映射。')
    c.section('实验组和分工')
    c.table([50,179,279],[['组','结构','对照目的'],
        ['A','等长直波导','确定参考、模式拍长和监视面漂移'],
        ['B','平面圆弧及连续圆弧块','核查半径、弧角和前后弯的影响'],
        ['C','垂直双圆弧','验证层高、网格与真实笛卡尔截面'],
        ['D','升降、转弯、再升降','建立与新结构同位姿的传统走法'],
        ['E','倾斜双圆弧','在两个圆弧上同时改变高度与方向'],
        ['F','穿弯长坡','研究连续坡段与斜圆弧之间的模式交换']],left=(0,1,2),pt=9.5,height=22.7,after=9)
    c.paragraph('BeamPROP 负责三维传播。FemSIM 用于矢量本征模式和近邻劈裂分析。FullWAVE 用于有限长度的平面交叉，检验网格、偏振及端口定义。全板结果均不宣称为厘米级全矢量时域直接求解。')
    c.section('历史激励为何需要重做')
    c.paragraph('在本机命令行版本中，仅修改 launch_field 块内的文件，换成奇模仍得到 0.99638 的基模初始投影。改用全局文件激励后，基模输入和奇模反例的对应投影均超过 0.99999。两套记录分别存档，旧入口结果仅用于复核偏差。')
    c.note('实际解析的宽角选项和边界也经过对照。部分标签曾指向默认算法，报告按求解器实际行为分类。标量模型未包含全部矢量、反射和加工散射。')
    c.sources([('原生设置','02_native_rsoft_models/README.md'),('激励试验',NUM+'/excitation_tests.csv'),('收敛规则',NUM+'/README.md'),('图 04 实际场',4),('图 05 模态功率',5)])
def preview():
    b=Book('chapter_check',True)
    geometry(b);solvers(b)
    b.save()
if __name__=='__main__':preview()

