"""Single figure and data ledger for the 11 board comparison. Verify every figure source against original manifest."""
from board_base import *
def resolve(s):
    key,rel=s.split('/',1)
    return {'V3':V,'PROJ':PROJ,'RAW':RAWOLD,'EXP':EXP}[key]/rel
def showfile(p):
    return p.relative_to(NEW).as_posix() if p.is_relative_to(NEW)else source_name(p)
def run(directories):
    figs=[];inputs=[];sources=[Path(__file__),HERE/'board_base.py']
    for folder in directories:
        d=JOB/folder;j=jread(d/'task.json');assert j['state']=='COMPLETED'
        f=d/'figures.csv'if (d/'figures.csv').exists()else d/'figures.json'
        data=cread(f) if f.suffix=='.csv' else jread(f)
        src={r['path']:r['sha256']for r in cread(d/'sources.csv')}
        sources.extend([d/'task.json',d/'sources.csv',f])
        for r in data:
            name=r['figure'];summary={}
            for key in ['vector','raster','proof']:
                p=d/r[key];assert p.is_file()and p.stat().st_size>1000
                h=sha(p)
                if key!='proof':assert h==r['pdf_sha256'if key=='vector'else'png_sha256']
                if p.name in j['outputs']:assert h==j['outputs'][p.name]
                summary[key]=showfile(p);summary[key+'_sha256']=h
            raw=json.loads(r['data'])if isinstance(r['data'],str)else r['data']
            outside=json.loads(r['label_boundary_check'])if isinstance(r['label_boundary_check'],str)else r['label_boundary_check']
            assert len(outside)==0,(name,outside)
            items=[(resolve(v),'data')for v in raw]
            for v in {'B5_741_spatial':['B5_points.csv','B5_field_data.npz'],
                      'B6_O2_vector_section':['B6_power_balance.csv','B6_field_data.npz'],
                      'B8_pressure_atlas':['atlas_keys.csv'],'B9_near_histories':['odd_counts.csv','receiver_differences.csv'],
                      'B11_native_mixed_field':['field_checks.csv']}.get(name,[]):
                items.append((d/v,'plotted_checks'))
            script=(d/j['cmd'][2]).resolve()
            items.extend([(script,'main_script'),(HERE/'plot_style.py','style'),(d/'sources.csv','manifest'),(d/'task.json','task')])
            for p,role in items:
                key=source_name(p);h=sha(p)
                if key in src:assert src[key]==h,(p,src[key],h)
                if p.parent==d and p.name in j['outputs']:assert j['outputs'][p.name]==h
                inputs.append(dict(figure=name,role=role,path=showfile(p),bytes=p.stat().st_size,sha256=h,
                 input_manifest_match=key in src,output_manifest_match=p.parent==d and p.name in j['outputs']))
            k=int(name.split('_')[0][1:])
            mode=('Green radial stress 0.5 um plus separate straight SEM' if k==1 else 'Green radial stress 0.5 um' if k in [2,3,4]
                  else 'scalar isolated field' if k==5 else 'vector section transfer' if k==6
                  else 'SEM radial stress 1.0 um' if k in [7,8] else 'SEM near-only stress 1.0 um' if k==9
                  else 'angular scalar integral' if k==10 else 'native local section'if k==11 else 'see caption')
            figs.append(dict(figure=name,job=j['id'],**summary,dpi=600,script=showfile(script),model=mode,
                input_tables=json.dumps([showfile(p)for p,role in items if p.suffix in ('.csv','.gz') and role in ('data','plotted_checks')]),
                sources=showfile(d/'sources.csv'),caption_zh=r['caption'],absolute_valid=False))
    assert len(figs)==len({r['figure']for r in figs})
    for path,data in [('board_figures.csv',figs),('board_figure_data.csv',inputs)]:
        cwrite(path,data);cwrite(HERE/path,data);assert sha(path)==sha(HERE/path)
    cwrite('sources.csv',manifest(sources))
    jwrite('checks.json',dict(figures=len(figs),input_files=len(inputs),pdf_and_png_verified=True,outside_labels=0,
       paths='relative to experiment root, or explicit PROJ/RAW/EXP/V3 roots in board_base.py',absolute_valid=False))
if __name__=='__main__':run(sys.argv[1:])
