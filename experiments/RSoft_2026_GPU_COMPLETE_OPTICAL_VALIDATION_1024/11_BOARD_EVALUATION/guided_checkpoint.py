"""Matched launch intervention for native local mixed-field controls, before individual residual/fundamental runs."""
from board_base import *
from paired_control import ident,mainpath,paths,ROLES,read_monitor,verify
from control_post import mag,power,stat
import numpy as np
from numpy.linalg import norm
def submit(name,src,tier,flip):
    group=ident(src,tier);parts=['guided']+(['flip']if flip else[])
    deps=['board_'+group+'_setup',f'board_mix{src}_{tier}_summary']
    deps+=['board_'+group+'_'+part+'_'+role for part in parts for role in ROLES]
    return feed(name,[(name,'guided_checkpoint.py',[str(src),tier,str(int(flip))],
      ['checks.json','native.csv','normalization.csv','interference.csv','sweep.csv','fields.npz','sources.csv','catalog_items.json'],
      dict(lane='post',priority=9.06,ram=300,deps=deps))])
def run(src,tier,flip):
    work=JOB/(ident(src,tier)+'_setup');links=paths(src,tier);launch=mainpath(src,tier,'join')
    base=cread(launch/'evidence.csv')[0]
    guide=float(base['guided_launch']);win=float(base['window'])
    meta={r['component']:r for r in cread(work/'launches.csv')}
    rawdata=mainpath(src,tier,'summary')/'summary.csv'
    refs=cread(rawdata)[0]
    stamp=dict(board='Z1778',source=src,receiver=int(meta['raw']['dst']),grid=tier)
    files=[Path(__file__),HERE/'paired_control.py',HERE/'board_base.py',HERE/'control_post.py',work/'launches.csv',work/'checks.json',
       work/'task.json',launch/'evidence.csv',launch/'task.json',rawdata,rawdata.parent/'task.json']
    categories=['raw','guided']+(['flip']if flip else[])
    rows=[];checks=[];ph=[];sweep=[];z=None;fields={}
    for c in categories:
        record=meta[c]
        measured=float(record['power'])/float(meta['raw']['power'])
        assert abs(measured-float(record['window_fraction']))<1.e-10
        absolute=measured*win;assert abs(absolute-float(record['prefix_equivalent']))<1.e-10
        hashes=[];channels=[]
        for role in ROLES:
            reference=mainpath(src,tier,role)
            root=reference if c=='raw'else links[c,role]
            verify(root,['out.mon','out.fld'])
            assert sha(reference/'design.ind')==sha(root/'design.ind')
            h=sha(root/'incident.fld')
            if c!='raw':assert h==record['incident_sha']
            hashes.append(h)
            m=read_monitor(root/'out.mon',14)
            if z is None:z=m[:,0].copy()
            assert np.array_equal(m[:,0],z)
            conversion=absolute/(guide*m[0,2])
            v=np.sqrt(m[:,8:11]*conversion)*np.exp(1j*np.deg2rad(m[:,11:14]))
            assert max(abs(mag(v)-m[:,8:11].sum(axis=1)*conversion))<1.e-13
            key=c+'_'+role;fields[key]=v;channels.append(mag(v))
            checks.append(dict(**stamp,role=role,component=c,incident_sha=h,monitor_grid_samples=len(z),end_um=z[-1],prefix_guided_launch=guide,
                prefix_window_at_entry=win,kept_fraction=measured,component_entry_power=absolute,local_monitor_launch=m[0,2],multiplier=conversion,
                local_monitor_exit=m[-1,2],source_and_receiver_sum_exit=(m[-1,[1,3,4,8,9,10]]*conversion).sum(),absolute_valid=False))
            files.extend(root/f for f in ('design.ind','incident.fld','out.mon','out.fld','task.json'))
        assert len(set(hashes))==1
        status=stat(channels,z)
        if c=='raw':
            assert abs(status['active_db']-float(refs['active_endpoint_db']))<1.e-5
            assert abs(status['blank_db']-float(refs['blank_endpoint_db']))<1.e-5
        rows.append(dict(**stamp,component=c,entry_fraction=measured,entry_power_to_prefix=absolute/guide,**status,
            active_relative_component_db=db(channels[0][-1]*guide/absolute),blank_relative_component_db=db(channels[1][-1]*guide/absolute),
            observed_power_ratio_db=db(channels[0][-1]/channels[1][-1]),absolute_valid=False))
    for role in ROLES:
        raw=fields['raw_'+role];guided=fields['guided_'+role]
        choices=[('guided_and_remainder',guided,raw-guided)]
        if flip:choices.append(('fund_and_odd',.5*(guided+fields['flip_'+role]),.5*(guided-fields['flip_'+role])))
        for label,A,B in choices:
            a=A[-1];b=B[-1];product=np.vdot(a,b);incoherent=power(a)+power(b);fixed=power(a+b)
            dtheta=np.deg2rad(np.arange(361))
            curve=mag(a[None,:]+np.exp(1j*dtheta[:,None])*b[None,:])
            assert max(abs(curve-incoherent-2.*np.real(product*np.exp(1j*dtheta))))<1.e-12*incoherent
            ph.append(dict(**stamp,role=role,components=label,A_db=db(power(a)),B_db=db(power(b)),incoherent_db=db(incoherent),
                 combined_db=db(fixed),combined_minus_incoherent_db=db(fixed/incoherent),
                 cross_term=2.*product.real,relative_phase_deg=np.angle(product,deg=True),
                 attainable_phase_min_db=db(max(0.,incoherent-2.*abs(product))),attainable_phase_max_db=db(incoherent+2.*abs(product)),
                 component_B_direct=False,absolute_valid=False))
            for j,u in enumerate(curve):sweep.append(dict(**stamp,role=role,components=label,phase_delta_deg=j,terminal_power=u,terminal_db=db(u),absolute_valid=False))
            fields[label+'_'+role+'_A']=A;fields[label+'_'+role+'_B']=B
    np.savez_compressed('fields.npz',z_um=z,**fields)
    cwrite('native.csv',rows);cwrite('normalization.csv',checks);cwrite('interference.csv',ph);cwrite('sweep.csv',sweep)
    cwrite('sources.csv',manifest(files))
    info=[]
    for item in ('native.csv','normalization.csv','interference.csv','sweep.csv','fields.npz'):
        info.append(dict(board='Z1778',section='real_structure',kind='guided_intervention_'+item.split('.')[0],name=item,
           units='complex amplitude, linear power, um and dB',scope='local native branch power relative to original guided launch, with matched source-only blank',
           tier='partial_native_input_control',status='UNRESOLVED',
           notes='Only rows of native.csv represent direct interventions. Decomposed terms in interference.csv are inferred by intra-branch linearity. No active-minus-blank subtraction.'))
    jwrite('catalog_items.json',info)
    jwrite('checks.json',dict(**stamp,components=categories,native_branches=len(checks),last_station_um=z[-1],
        guided_minus_raw_active_db=rows[1]['active_db']-rows[0]['active_db'],guided_minus_raw_blank_db=rows[1]['blank_db']-rows[0]['blank_db'],
        reference='Native terminal monitor relative to prefix guided launch. Preserve branch-specific launch scaling and the fraction of the prefix window that was actually injected.',
        separation='Only within-branch fields are added or differenced for a conditional phase experiment. Raw paired-blank powers stay independent.',
        caveat='No independent fundamental or residual propagation used in this checkpoint. Single grid and finite local plane, not full receiver endpoint.',
        physical_status='UNRESOLVED',absolute_valid=False))
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],bool(int(sys.argv[3])))
