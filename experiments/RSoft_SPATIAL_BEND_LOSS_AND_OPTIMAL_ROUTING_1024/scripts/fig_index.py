"""Figure inventory, metadata, original plotted data, replay recipes."""
from pathlib import Path
import hashlib,sys,json,gzip,csv,os
SCRIPT=Path(__file__).resolve().parent
R=SCRIPT.parent
F=R/'13_figures'
CAPTIONS=[
 '第 637 路的倾斜双圆弧','第 741 路的穿弯长坡','第 637 路原位替换','出口与沿程复场分布','基模和奇模功率交换',
 '按净升降高度比较','按水平转角比较','空间半径敏感性','高度与转角联合响应','同件网格加密',
 '真实结构留出验证','端口损耗热力图','逐路分布与累计比例','历史板均值及尾部','整板预算构成',
 '层间近邻与串扰掩码','最差通道整路复核','升降次数与损耗前沿','几何与光学方案比较','第 117 路相位敏感性',
 '原位换型的几何约束','转角扫描中的模式干涉','单端面偏移代价','模型适用域与误差','接收导离开窗口的影响',
 '交叉角与直通损耗','相邻交叉的联合传播','参考波数和直段相位','局部位置偏差与净距','第 699 路连续交叉',
 '奇模尾场和空白底噪','双芯矢量超模','次数效应与高度构成','升降高度和奇模相位','改变弯曲面方向',
 '反曲率中点和模式奇偶性','两侧预留长度的影响','近邻相互作用全程积分','互换交叉入射端口','第 897 路的偏振轴差',
 '出口后继续传播 6 mm','长直段相位误差与整板均值','峰值改善的适用范围','加工扰动和情景覆盖率','第 118 路的网格分歧','关键通道的损耗取舍','接收余段的空白背景','保持最低峰值的代价','32 个情景的最低收益']
GROUPS=[
    ('geometry',[1,2,3]),('fields',[4,5]),('scan',[6,7,8,9]),('validation',[10,11,24]),
    ('boards',[12,13,14,15,17]),('mechanism',[16,20]),('optimal',[18,19]),('sites',[21]),
    ('extensions --modes --registration',[22,23]),('boundaries',[25]),('crossing',[26]),
    ('interactions',[27]),('reference',[28]),('local_risk',[29]),('pairphase',[30]),('tail',[31]),
    ('vector',[32]),('vertical',[33]),('biarc',[34]),('planes',[35]),('midplane',[36]),
    ('footprint',[37]),('exposure',[38]),('reversal',[39]),('axis',[40]),('escape',[41]),('phase_pressure',[42]),('scenarios',[43,44]),('interpret',[45,46]),('receivers',[47]),('triple',[48]),('robust',[49])]
assert sorted(i for _,g in GROUPS for i in g)==list(range(1,len(CAPTIONS)+1))
def command(stem):
    k,*flags=stem.split()
    return ['scripts/fig_'+k+'.py',*flags]
def norm(f):return f.relative_to(R).as_posix()
def check(n):
    import pymupdf as pm
    from PIL import Image
    import numpy as np
    record=[]
    full=n is None
    plots=[]
    for i,d in enumerate(CAPTIONS,1):
        which,=[stem for stem,g in GROUPS if i in g]
        s=command(which)
        pdf=list(F.glob(f'{i:02}_*.pdf'))
        if not full and (i not in n or not pdf):continue
        assert len(pdf)==1,i
        p=pdf[0];a=p.with_suffix('.png');csvs=list((F/'data').glob(p.stem+'.csv*'))
        assert len(csvs)==1 and (SCRIPT.parent/s[0]).is_file(),[csvs,s]
        b=csvs[0]
        op=gzip.open if b.suffix=='.gz' else open
        with op(b,'rt',newline='',encoding='utf-8-sig') as fd:
            r=csv.reader(fd);cols=next(r)
            assert len(cols)==len(set(cols))
            count=0
            for x in r:count+=1;assert len(x)==len(cols)
            assert count>0
        with pm.open(p) as doc:
            assert len(doc)==1
            page=doc[0];title=doc.metadata['title']
            assert title and page.rect.width>page.rect.height
            assert chr(0xfffd) not in page.get_text()
            ratio=page.rect.width/page.rect.height
            scene=page.get_pixmap(matrix=pm.Matrix(.64,.64),alpha=False)
            a0=Image.frombytes('RGB',(scene.width,scene.height),scene.samples)
            u=np.array(a0,dtype=float)
            assert u.std()>10
        with Image.open(a) as im:
            assert im.width>=2300 and abs(im.width/im.height-ratio)<.002
            ref=im.convert('RGB').resize((a0.width,a0.height),Image.Resampling.LANCZOS)
            gap=float(np.mean(abs(np.array(ref).astype(float)-u)))
            assert gap<10.,(a.name,gap)
            t=dict(number=i,caption=d,title=title,vector=norm(p),image=norm(a),source=norm(b),rows=count,
                replay='python '+' '.join(s),width_px=im.width,height_px=im.height,reduced_rgb_mae=round(gap,4))
            for k in ['vector','image','source']:
                t[k+'_sha256']=hashlib.sha256((R/t[k]).read_bytes()).hexdigest()
            record.append(t)
            plots.append((i,d,ref.copy()))
    print(len(record),'figures, max reduced MAE',max(r['reduced_rgb_mae'] for r in record),flush=True)
    if full:
        assert len(record)==len(CAPTIONS)
        assert len(list(F.glob('*.pdf')))==len(CAPTIONS)==len(list(F.glob('*.png')))
        with (F/'index.csv').open('w',newline='',encoding='utf-8-sig') as f:
            w=csv.DictWriter(f,fieldnames=list(record[0]));w.writeheader();w.writerows(record)
        desc=['# 图件与配套数据','','每张图均提供 PDF、PNG、实际绘图数据和独立入口。点击图名打开矢量版，列名和单位见各图数据与同名脚本。磁盘上的复场与矩阵另保存在对应实验目录，有效性掩码随原始结果保存。','',
          '[文件摘要与像素检查](index.csv) · [合订报告与图集](../15_final_report/RESEARCH_BRIEF.pdf) · [复现顺序](../REPRODUCE.md)','',
          '| 编号 | 矢量图 | 位图 | 绘图数据 | 生成脚本 |','|---|---|---|---|---|']
        for a in record:
            def rel(k):return Path(a[k]).relative_to('13_figures').as_posix()
            sc=a['replay'].split()[1]
            desc.append(f"| {a['number']:02} | [{a['caption']}]({rel('vector')}) | [PNG]({rel('image')}) | [{a['rows']:,} 行]({rel('source')}) | [{Path(sc).name}](../{sc}) |")
        desc+=['','在实验根目录执行以下绘图入口。先生成对应实验的表格和复场，再执行脚本。单张图的具体命令也可在索引的 '+chr(96)+'replay'+chr(96)+' 列查到。','','~~~powershell']
        desc+=['python '+' '.join(command(k)) for k,g in GROUPS]
        desc+=['python scripts/fig_index.py','~~~','']
        (F/'README.md').write_text('\n'.join(desc),encoding='utf8',newline='\n')
    tmp=Path(os.environ.get('SP3D',Path.home()/'sp3d_1212'))/'tmp'/'plates'
    tmp.mkdir(parents=True,exist_ok=True)
    for i in range(0,len(plots),6):
        w=610;h=360
        page=Image.new('RGB',(w*2,h*3),'#dfe7eb')
        for j,(_,__,p) in enumerate(plots[i:i+6]):
            p.thumbnail((w-6,h-6),Image.Resampling.LANCZOS)
            page.paste(p,(w*(j%2)+(w-p.width)//2,h*(j//2)+(h-p.height)//2))
        page.save(tmp/f'sheet_{i//6+1}.png')
if __name__=='__main__':
    check(set(map(int,sys.argv[1:])) if sys.argv[1:] else None)
