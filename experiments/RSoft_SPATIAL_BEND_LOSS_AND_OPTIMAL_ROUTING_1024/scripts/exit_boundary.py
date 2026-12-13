"""Open-boundary check at the branch leaving a two-guide BPM window.

Restart ONLY from the recorded full complex field of the earlier exact
prefix + common-section control. Same frequencies, transverse frame and
monitor coordinates. Never launch a fitted modal vector. A blank has the
same monitor, but no receiving core anywhere. Retain any contamination.
"""
from xt_turnpair import specimen,build,LEVELS,DEST
from xt_port1778 import geometry
from xt_native import execute_aux
from xt_calibrated import dB
from postbeam import *
import re
OUT=DEST/'branch_boundary'
def case(board,tier,on,bc,pad=None):
    h,dz,p0=LEVELS[tier]
    t=tier
    if pad is not None:
        t='pad'+str(pad);LEVELS[t]=(h,dz,pad)
    else:pad=p0
    # The adjacent pair follows the historical entrance-only control until
    # its terminal sampling point. The two guides then peel apart.
    a,=[r for r in cread(DEST/'incident'/'high_risk_controls.csv') if r['board']==board and r['tier']==tier]
    folder=S/a['active_path' if on else 'control_path']
    info=jread(folder/'execution.json')
    assert info['outputs']['out.fld']==sha(folder/'out.fld') and info['outputs']['out.mon']==sha(folder/'out.mon')
    x,y,f,start=read_field(folder/'out.fld')
    last=np.loadtxt(folder/'out.mon',skiprows=5)[-1]
    assert abs(start-last[0])<.01 and abs(x[1]-x[0]-h)<1e-8 and abs(y[1]-y[0]-h)<1e-8
    defining=geometry if board=='Z1778' else specimen
    design,m,_,_=build(t,on,defining)
    outer=re.fullmatch(r'edgePML(\d+)',bc)
    if outer:
        # Extend both smooth CAD tapers past the complete absorbing strip.
        # Keep the original interior window and the original handoff file.
        cells=int(outer[1]);width=round(h*cells,10)
        assert 10<=cells<=100
        key='expanded_'+str(t)+'_'+str(cells)
        LEVELS[key]=(h,dz,pad+width)
        wide,record,_,_=build(key,on,defining)
        coords=[b'boundary_min',b'boundary_max',b'boundary_min_y',b'boundary_max_y']
        for name in coords:
            rule=b'^'+name+b' = .+$'
            old=re.search(rule,design,re.M).group()
            wide,n=re.subn(rule,old,wide,flags=re.M);assert n==1
        k='left' if board=='Z2177' else 'right'
        design=wide.replace(b'bc_type = BC_STBC',f'bc_type = BC_STBC\nbc_type_{k} = BC_PML\npml_width_x = {width}'.encode())
        assert abs(record['length_um']-m['length_um'])<1e-9 and record['max_profile_error_um']<1.e-5
    assert m['board']==board and abs(start-m['peel_um'])<1.01*dz
    # No tilt or lateral shift of a full two-guide field. The tangent at
    # the sampled plane is the longitudinal axis of the local frame.
    raw=design.replace(b'launch_file = basis0.dat',b'launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    if not outer:raw=raw.replace(b'bc_type = BC_STBC',('bc_type = '+bc).encode())
    assert b'launch_file = incident.fld' in raw and raw.count(b'bc_type = ')==1
    return raw,dict(board=board,tier=tier,receiver=on,dx=m['dx'],dy=m['dy'],mesh=h,dz=dz,pad=pad,bc=bc,
                   incident_sha=info['outputs']['out.fld'],incident_path=(folder/'out.fld').relative_to(S).as_posix(),
                   incident_norm=float(np.sum(abs(f)**2)*h*h),initial_window=last[2],initial_source=last[1],
                   initial_receiver=last[8:11].sum(),start_um=start,peel_um=m['peel_um'],terminal_um=m['length_um'])
def single(board,tier,on,bc,pad=None,length=6000.,run=False):
    raw,m=case(board,tier,on,bc,pad)
    end=m['terminal_um'] if length is None else m['start_um']+length
    assert end<=m['terminal_um']
    label='exit_'+board+'_'+tier+'_'+('active' if on else 'blank')+'_'+bc+'_'+str(m['pad'])+'_'+('terminal' if length is None else str(round(length)))
    args=[f"monitor_step_size={m['dz']}",f"domain_min={m['start_um']:.10f}",f'domain_max={end:.10f}']
    m['end_um']=end;m['length_um']=end-m['start_um']
    root=OUT/board
    root.mkdir(parents=True,exist_ok=True)
    (root/(label+'.ind')).write_bytes(raw)
    if run:
        d,e=execute_aux(label,raw,m,args=args,label='bpm_logic',auxiliary={'incident.fld':S/m['incident_path']})
        assert e['success'],(label,e['rc'],d)
    else:
        c=[p for p in (S/'bpm_logic'/label).glob('*/attempt-*/execution.json') if (r:=jread(p))['data']==m and r['success'] and r['design_sha256']==sha(raw)]
        if not c:return
        d,e=c[-1].parent,jread(c[-1])
    for k in ('out.mon','out.fld','design.ind'):assert sha(d/k)==e['outputs'][k]
    assert sha(d/'incident.fld')==m['incident_sha']
    if bc.startswith('edgePML'):
        log=(d/'log.txt').read_text(errors='ignore')
        xy=[(int(a),int(b)) for a,b in re.findall(r'NX=(\d+),? NY=(\d+)',log)]
        assert len(xy)==2 and xy[1][0]-xy[0][0]==int(bc[7:]) and xy[1][1]==xy[0][1],(bc,xy,log[:160])
        print(utc(),label,'confirmed interior and padded grids',xy,flush=True)
    a=np.loadtxt(d/'out.mon',skiprows=5)
    assert a.shape[1]==11 and np.all(np.isfinite(a)) and np.all(np.diff(a[:,0])>0.)
    z=a[:,0]-a[0,0];total=z[-1]
    q=a[:,8:11].sum(1)
    rscale=m['initial_window']/a[0,2]
    y=q*rscale
    if min(m['initial_receiver'],y[0])<=0:raise ValueError((label,m['initial_receiver'],a[0].tolist()))
    relative=dB(y[0]/m['initial_receiver'])
    du=dB(a[0,1]*rscale/m['initial_source'])
    print(utc(),label,a[0,0],total,a[0,2],du,relative,dB(y[-1]),flush=True)
    assert abs(total-m['length_um'])<=m['dz']+.02 and abs(du)<.04 and abs(relative)<.2
    if length is not None and length<=50:
        x,w,f,zf=read_field(d/'out.fld')
        print('pilot',zf,'peak',np.max(np.abs(f)),d.relative_to(S),flush=True)
    endstat=project(d/'out.fld',m['dx'],m['dy'])
    sel=(z>800)&(z<5600)
    pulse=np.flatnonzero(sel)[np.argmax(y[sel])] if sel.any() else -1
    idx=np.unique(np.r_[np.arange(0,len(a),max(1,int(10./m['dz']))),pulse%len(a),len(a)-1])
    np.savez_compressed(root/(label+'.npz'),dz=z[idx],raw=a[idx],relative_power=y[idx],scale=rscale)
    extra=dict(initial_z=a[0,0],terminal_z=a[-1,0],scale_to_parent=rscale,
            restart_source_db=du,restart_receiver_db=relative,peak_z_after_um=z[pulse],peak_rx_db=dB(y[pulse]),
            end_db=dB(y[-1]),end_window_db=dB(a[-1,2]*rscale),end_oddY_db=dB(a[-1,10]*rscale),
            end_fld_db=dB(endstat['file_guided']*rscale),log_sha=sha(d/'out.mon'),
            result_sha=sha(d/'out.fld'),path=d.relative_to(S).as_posix(),absolute_pair=False)
    row=dict(key=label,**m,**extra);jwrite(root/(label+'.json'),row)
    return row

def run_all(a):
    cases=[]
    for b in a.boards:
        for t in a.tiers:
            for bc in a.bc:
                for on in [False,True]:
                    if a.pilot and on:continue
                    r=single(b,t,on,bc,a.pad,20. if a.pilot else None if a.terminal else a.length,a.run)
                    if r:cases.append(r)
                    if a.require:assert r
    return cases
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--boards',nargs='+',default=['Z2177'])
    p.add_argument('--tiers',nargs='+',default=['C'])
    p.add_argument('--bc',nargs='+',default=['BC_STBC'])
    p.add_argument('--length',type=float,default=6000.)
    p.add_argument('--pad',type=float)
    for k in ('run','pilot','terminal','require'):p.add_argument('--'+k,action='store_true')
    run_all(p.parse_args())

