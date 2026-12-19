"""Read immutable receipts and emit domain-scoped results. No solver is invoked."""
from p8_common import *
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[env]='1'
import numpy as np
from p8_fft_tables import fft_tables
from p8_additivity import additivity
from p8_route_checks import route_checks
def finite(x):return x is not None and math.isfinite(x)
def delta(x,y):return x-y if finite(x) and finite(y) else None
def db(x,y=1.):return 10.*math.log10(x/y) if finite(x) and finite(y) and x>0 and y>0 else None
def inside(x,limit):return finite(x) and abs(x)<=limit
def source(x):return (ROOT/x).relative_to(ROOT.parent).as_posix()
def evidence_rows(name):
    return [r for r in rows(ROOT/name)] if (ROOT/name).exists() else []
def level(df,label):
    t=df.get(label);return t if isinstance(t,(int,float)) and math.isfinite(t) else None
def checks(m):
    return bool(m['launch_ok'] and m['input_guided']>.997 and m.get('primary_max_excess_power',0)<1e-4 and m.get('primary_ref_max_excess_power',0)<1e-4)
class Records:
    def __init__(self):
        self.jobs={}
        for f in sorted(ROOT.glob('*.queue.jsonl')):
            for l in f.read_text(encoding='utf-8-sig').splitlines():
                if not l.strip():continue
                spec=json.loads(l);id=spec['id'];assert id.startswith('p8_') and id not in self.jobs
                self.jobs[id]=spec
        self.done={};self.quality={};self.result=[]
        for k,v in self.jobs.items():
            d=ROOT.parent/v['cwd'];receipt=d/'task.json'
            if not receipt.exists():continue
            r=jread(receipt)
            if r['state']!='COMPLETED':continue
            assert r['id']==k and int(r['rc'])==0
            self.done[k]=r
            self.result.append(dict(id=k,task=source(d.relative_to(ROOT)/'task.json'),command=v['cmd'],lane=v['lane'],job_dir=v['cwd'],receipt_sha=sha(receipt),
                 input_hashes=r['inputs'],output_hashes=r['outputs'],exit_status=r['rc']))
        table('verified_receipts.csv',self.result)
    def load(self,d,fn):
        id='p8_'+d
        if id not in self.done:return None
        p=JOBS/d/fn
        raw=p.read_bytes();assert sha(raw)==self.done[id]['outputs'][fn],(p,'output digest')
        return json.loads(raw.decode('utf-8-sig'))
    def quality_group(self,name,status,table_name,note,include_dependencies=True):
        id='p8_'+name
        assert id in self.done
        ids=[id]+([k for k in self.jobs[id].get('deps',[]) if self.jobs[k]['lane']=='cpu'] if include_dependencies else [])
        for k in ids:
            assert k in self.done,k
            self.quality[k]=dict(id=k,status=status,evidence=source(table_name),reason=note)
    def write(self):
        table('p8.science.csv',sorted(self.quality.values(),key=lambda v:v['id']),fields=['id','status','evidence','reason'])
        return dict(registered=len(self.jobs),solver_and_compute_completed=len(self.done),evidence_indexed=len(self.quality),
                    awaiting_reduction=sorted(set(self.done)-set(self.quality)),science_labels=Counter(v['status'] for v in self.quality.values()))
def migration(rec):
    out=[]
    for r in evidence_rows('migration_inputs.csv'):
        if asbool(r['pair']):continue
        suffix=r['job'][3:-1];pd='check_'+suffix
        q=rec.load(pd,'verification.json')
        if not q:continue
        v=q['new']
        x=dict(event=r['event'],alias=r['alias'],source=r['incident'],geometry=r['geometry'],grid=r['grid'],dx_um=r['dx'],dz_um=r['dz'],
           raw_migration_pass=q['migration_pass'],same_monitor_bytes=all(r['same_bytes'] for r in q['proof']),
           input_proof=source('migration_inputs.csv'),verification=source('jobs/'+pd+'/verification.json'))
        for k,t in q['version_change'].items():
            x['legacy_'+k]=q['legacy'][k];x['2026_'+k]=v[k];x['new_minus_old_'+k]=t
        for k in ('fund_span_db','guided_span_db','neighbor_fund_raw_db','neighbor_guided_raw_db','neighbor_guided_background_db'):
            x[k]=v.get(k)
        ok=checks(v) and all(inside(v[k+'_span_db'],.005) for k in ('fund','guided'))
        status='PARTIALLY_VALIDATED' if q['migration_pass'] and ok else 'UNCONVERGED'
        rec.quality_group(pd,status,'migration_2026.csv',
         '原始输入迁移复核。绝对方向功率未标定。' if ok else '迁移差异与端面敏感性分列，末段稳定性或发射检查未通过。')
        x['status']=status
        out.append(x)
    if out:table('migration_2026.csv',out)
    return out
def index_checks(rec):
    out=[]
    for k in ('G','V','J','Q'):
        name='ipf_'+k
        r=rec.load(name,'index.json')
        if not r:continue
        assert len(r)==8
        for row in r:
            out.append(dict(group=k,**row))
        rec.quality_group(name,'PARTIALLY_VALIDATED' if all(x['geometry_pass'] for x in r) else 'UNCONVERGED',
          'index_sections.csv','折射率截面几何验证。该项仅检查芯区中心、法向宽度和高度。')
    if out:table('index_sections.csv',out)
    return out
def xt_metrics(m,scope):
    xn=m.get('neighbor_'+scope);xb=m.get('ref_neighbor_'+scope)
    x=db(xn,m['input_guided']);b=db(xb,m['ref_input_guided'])
    # QR quantities in raw records were normalized to launched window power. Convert to input guided power.
    def guided_ratio(x,inc,window):
        if finite(x):return x+db(window,inc)
    qr=guided_ratio(m.get('neighbor_qr_'+scope+'_db'),m['input_guided'],m['input_total'])
    qb=guided_ratio(m.get('neighbor_qr_floor_'+scope+'_db'),m['ref_input_guided'],m['ref_input_total'])
    observed=[v for v in [b,qb] if finite(v)];floor=max(observed) if len(observed)==2 else None
    margin=delta(x,floor);variation=m.get('neighbor_'+scope+'_span_db')
    diff=delta(x,qr)
    above=finite(margin) and margin>=10. and finite(qr) and qr>=floor+10.
    good=bool(m.get('secondary_known') and checks(m) and above and inside(diff,1.) and inside(variation,1.))
    return dict(scope=scope,detected_power=xn,launched_guided_power=m.get('input_guided'),relative_monitor_db=x,
       relative_qr_db=qr,blank_monitor_db=b,blank_qr_db=qb,blank_envelope_db=floor,minimum_signal_db=(floor+10.) if finite(floor) else None,
       raw_margin_db=margin,port_variation_db=variation,projection_disagreement_db=diff,local_signal_pass=good,
       provisional_scalar_db=x if good else None,local_signal_status='PARTIALLY_VALIDATED' if good else 'UNRESOLVED')
def native_single(rec):
    out=[];receivers=[];by={};xt={};grids=[];curvature=[];crossmigration=[]
    for r in evidence_rows('single_inputs.csv')+evidence_rows('single_fully_matched.csv')+evidence_rows('single_priorities.csv'):
        if r['pair']!='0':continue
        name='pair_'+r['id'][3:-1];q=rec.load(name,'paired.json')
        if not q:continue
        z=q['description'];m=q['values'];a=r['label'];v=r['variant']
        assert (a,v) not in by and z['variant']==v
        meta=dict(label=a,variant=v,board=z['board'],event=z['event'],aliases=z['aliases'],source=z['incident'],neighbor=z['neighbor'],
            signed_local_deg=z['local_angle_deg'],native_alignment=z['alignment'],receiver_orientation=z['reported_neighbor'],
            shape=z['shape'],tangent=z['tangent'],height_um=z['height_um'],launch_mode=z['mode'],dx_um=z['dx'],dz_um=z['dz'],
            span=z['span'],pade=z['pade'],boundary=z['boundary'],pml=z['pml_um'],offset_um=z['offset_um'],width_um=2*z['x_half_um'],
            solver_active=q['jobs'][1],solver_control=q['jobs'][0],evidence=source('jobs/'+name+'/paired.json'))
        stable=True
        for scope in ('fund','guided'):
            x=xt_metrics(m,scope);receivers.append({**meta,**x})
            xt[a,v,scope]=x
            stable&=inside(m.get(scope+'_span_db'),.005) and inside(m.get(scope+'_qr_disagreement_db'),.005)
        if not checks(m):status='UNCONVERGED';reason='入射导模或主通道功率收支异常。'
        elif not xt[a,v,'guided']['local_signal_pass'] and z['height_um']>0:
            status='UNRESOLVED';reason='错层投影的接收端信号未满足背景、复场投影或端面稳定性筛查。'
        elif not stable:
            status='UNCONVERGED';reason='局部插损随端面或复场投影变化超过 0.005 dB，保留为敏感性证据。'
        else:
            status='PARTIALLY_VALIDATED';reason='同几何对照和输出投影已复核。标量正向模型未闭合双向矢量端口。'
        rec.quality_group(name,status,'single_2026.csv',reason)
        result={**meta,**m,'status':status}
        out.append(result);by[a,v]=result
    for (a,v),r in by.items():
        base={'f':'m','x':'f','sf':'s','sx':'sf','p':'w','p5':'p','z50':'y50','z25':'y25','z10':'y10','y50w':'y50'}.get(v,'m')
        if base!=v and (a,base) in by:
            old=by[a,base]
            sensitivity=dict(label=a,board=r['board'],event=r['event'],source=r['source'],before=base,after=v,old=old['evidence'],new=r['evidence'])
            for s in ('fund','guided'):
                ld=delta(level(r,s+'_db'),level(old,s+'_db'))
                x=xt[a,v,s];z=xt[a,base,s]
                xd=delta(x['relative_monitor_db'],z['relative_monitor_db'])
                relative_ok=x['local_signal_pass'] and z['local_signal_pass'] and inside(xd,1.)
                il_ok=inside(ld,.005) and all(checks(w) and inside(w.get(s+'_span_db'),.005) and inside(w.get(s+'_qr_disagreement_db'),.005) for w in (r,old))
                sensitivity.update({s+'_il_change_db':ld,s+'_il_two_case_pass':il_ok,
                    s+'_receiver_change_db':xd,s+'_receiver_two_case_pass':relative_ok})
            grids.append(sensitivity)
        if v in ('m','f','x') and (a,'s'+('' if v=='m' else v)) in by:
            t=by[a,'s'+('' if v=='m' else v)]
            item=dict(label=a,board=r['board'],event=r['event'],aliases=r['aliases'],incident=r['source'],neighbor=r['neighbor'],grid=v,
                      curved_file=r['evidence'],tangent_file=t['evidence'])
            for s in ('fund','guided'):
                item.update({s+'_curved_db':r[s+'_db'],s+'_tangent_db':t[s+'_db'],
                    s+'_curve_minus_tangent_db':delta(r[s+'_db'],t[s+'_db']),
                    s+'_curve_span_db':r[s+'_span_db'],s+'_tangent_span_db':t[s+'_span_db']})
            curvature.append(item)
        if a in 'ac' and v in ('m','f','s'):
            q=rec.load('check_m'+str(r['event'])+'_'+v,'verification.json')
            if q:
                x=dict(label=a,event=r['event'],variant=v,observation='Legacy input including pade_form vs 2026 common deck with recomputed centerline and same nominal grid')
                for tag in ('fund_db','guided_db','window_db','neighbor_fund_raw_db','neighbor_guided_raw_db'):
                    x['delta_'+tag]=delta(r.get(tag),q['new'].get(tag))
                crossmigration.append(x)
    for name,data in [('single_2026',out),('receiver_screen',receivers),('single_sensitivities',grids),('curvature_effect',curvature),('migration_to_new_geometry',crossmigration)]:
        if data:table(name+'.csv',data)
    return out,receivers,grids,curvature
def multi_native(rec):
    output=[];by={};grid=[]
    for r in evidence_rows('cluster_m_inputs.csv')+evidence_rows('cluster_ladder_inputs.csv'):
        if r['job'][-1]!='0':continue
        code=r['job'][4:-1];name='measure_'+code
        q=rec.load(name,'contrast.json')
        if not q:continue
        h=q['summary'];tag=r['board'];v=r['variant']
        assert (tag,v) not in by
        summary={k:r[k] for k in ('board','route','events','neighbors','arclength_um','separation_um','nominal_separation_um','shift_um','extension_um',
            'dx','dz','pade','x_half_um','y_half_um','offset_um','reverse','physical','variant')}
        summary.update(**h,source=source('jobs/'+name+'/contrast.json'),raw=q['jobs'])
        for sc in ('fund','guided','window'):
            summary[sc+'_additive_db']=h['A_'+sc+'_db']+h['B_'+sc+'_db']
            check=h['AB_'+sc+'_db']-summary[sc+'_additive_db']
            assert abs(h[sc+'_interaction_db']-check)<1e-9
            summary[sc+'_max_port_span_db']=max(h[w+'_'+sc+'_span_db'] for w in ('A','B','AB'))
        ok=bool(h['launch_ok'] and h['primary_over_window_max']<1e-4 and
                all(summary[s+'_max_port_span_db']<=.005 and h[s+'_interaction_span_db']<=.005 and h['max_projection_disagreement_'+s+'_db']<=.005 for s in ('fund','guided')))
        summary['status']='PARTIALLY_VALIDATED' if ok else 'UNCONVERGED'
        rec.quality_group(name,summary['status'],'joint_699_native.csv','四组配对完成，继续以网格和边界对照检验。' if ok else '四组配对已完成。端口、发射或模式投影的单档筛查未通过。')
        by[tag,v]=summary;output.append(summary)
    for (tag,v),r in by.items():
        if v=='m' or (tag,'m') not in by:continue
        old=by[tag,'m'];row=dict(board=tag,events=r['events'],variant=v,delta_spacing_um=r['shift_um'],source=r['source'])
        for s in ('fund','guided','window'):
            for k in ('A_'+s+'_db','B_'+s+'_db','AB_'+s+'_db',s+'_interaction_db'):
                row['delta_'+k]=delta(r.get(k),old.get(k))
        grid.append(row)
    if output:table('joint_699_native.csv',output)
    if grid:table('joint_699_variants.csv',grid)
    return output
def phase5(rec):
    out=[]
    for tag in ('original','normal','global_original','global_normal'):
        name='k743_q_'+tag;q=rec.load(name,'comparison.json')
        if not q:continue
        from p8_743 import read_k
        incoming=[read_k(JOBS/t[3:]/'out.mon')[0][1]for t in q['arms']]
        passed=min(incoming)>.9995
        out.append(dict(scenario=tag,arms=q['arms'],launch_scope='global'if tag.startswith('global_')else'local',
                        incident_min=min(incoming),incident_max=max(incoming),incident_pass=passed,**q['results']))
        rec.quality_group(name,'PARTIALLY_VALIDATED' if passed else 'UNRESOLVED','phase5_K_743.csv','第 743 路联算，额外区分全局和局部发射声明及几何修正。')
    if out:table('phase5_K_743.csv',out)
    return out
def route699(rec):
    out=[];events=[]
    for r in evidence_rows('route699_plan.csv'):
        d=r['id'][3:];q=rec.load(d,'analysis.json')
        if not q:continue
        assert q['input_sha']==r['input_identity'] and q['steps']==int(r['steps'])
        assert q['straight_symmetry_error']<1.e-10
        path=JOBS/d/'events.csv'
        assert sha(path)==rec.done[r['id']]['outputs']['events.csv']
        items=cread(path);assert len(items)==int(r['event_count'])
        row={**r,**q['summary'],'reference_symmetry_error':q['straight_symmetry_error'],'runtime_s':q['elapsed_s'],'trace':source('jobs/'+d+'/history.csv.gz')}
        out.append(row)
        events.extend(dict(job=r['id'],board=r['board'],tier=r['tier'],**v) for v in items)
        rec.quality_group(d,'PARTIALLY_VALIDATED','route699_end_to_end.csv','全程保留复场，含同长直线及同路径去交叉臂对照。仅正向标量，独立评估网格与边界敏感性。')
    if out:table('route699_end_to_end.csv',out)
    if events:table('route699_local_and_continuous.csv',events)
    return out
def main():
    rec=Records()
    q=migration(rec);idx=index_checks(rec)
    direct,rx,threshold,curve=native_single(rec)
    cluster=multi_native(rec);k=phase5(rec)
    fft=fft_tables(rec);route=route699(rec)
    cross=additivity(rec,fft,cluster)
    checks699=route_checks(rec,route)
    from p8_summary import evaluate_p8,update
    outcomes=evaluate_p8()
    from p8_triangle_results import read as triangle_read
    triangle=triangle_read(rec)
    output=rec.write()
    summary=dict(utc=utc(),**output,**cross,**checks699,**outcomes,native_migration_pairs=len(q),native_index_sections=len(idx),
         single_pairs=len(direct),receiver_scopes=len(rx),two_case_comparisons=len(threshold),curvature_tangent_pairs=len(curve),
         native_joint_groups=len(cluster),phase5_743_groups=len(k),scalar_joint_groups=len(fft),continuous_route_cases=len(route),triangle=triangle,
         data_status='Numerical controls per observable only. No physical acceptance based on exit status. No unresolved signal has been entered as zero.')
    save('SUMMARY.json',summary)
    update(summary)
    print({k:v for k,v in summary.items() if k not in ('data_status','awaiting_reduction')},len(summary['awaiting_reduction']))
if __name__=='__main__':main()
