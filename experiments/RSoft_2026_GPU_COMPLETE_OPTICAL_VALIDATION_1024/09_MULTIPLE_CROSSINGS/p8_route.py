"""Continuous scalar path experiment on complete route 699 (7 or 5 crossing events).
Fields are never reset on the routed links. Short local pairs are controls only.
The straight reference travels the exact same numerical length in the even-even sector.
"""
from p8_fft import *
from dataclasses import asdict
def loss(a,b):
    assert a>0 and b>0
    return -10*math.log10(float(a/b))
def raw_observe(f,E):
    modal=E@f.ravel()
    p=np.abs(modal)**2
    guided=float(p.sum());window=float(np.vdot(f,f).real)
    assert guided<=window+1e-8 and window<=1+8e-8 and p[0]>1e-10,(p,window)
    return dict(fund=float(p[0]),odd_x=float(p[1]),odd_y=float(p[2]),guided=guided,window=window,
        nonbasis=window-guided,absorbed=1.-window,coeff_real=modal.real.tolist(),coeff_imag=modal.imag.tolist())
def solve(inp):
    timer=time.perf_counter();base=load_base(inp);tier=inp['tier']
    if tier=='D':cfg=base.Config(.35,.375,28,10)
    elif tier=='MW':cfg=base.Config(.35,.75,35,12)
    elif tier=='F28':cfg=base.Config(.25,.5,28,10)
    else:cfg=base.LEVELS[tier]
    x,n2,basis,kin,cap,info=base.basis(cfg)
    B=basis.reshape(3,-1)
    m=len(x)//2;core=(abs(x)<3.5);assert abs(core.sum()*cfg.dx-7)<1.e-8
    seq=inp['geometry']['sequence'];assert uid(seq)==inp['geometry']['sequence_sha']
    length=sum(v[0] for v in seq)
    events=inp['geometry']['events'];board=inp['geometry']['board']
    assert board==inp['board'] and all(r['source']=='699' for r in events)
    nlambda=2*math.pi/cfg.wave;beta=nlambda*cfg.no
    # Exact launch vector and its even-even symmetry reduction.
    ref=np.ascontiguousarray(basis[0,m:,m:]*2).astype(np.complex128)
    full=basis[0:1].astype(np.complex128)
    def assemble(a):
        top=np.concatenate([a[:,::-1],a],axis=1)
        return np.concatenate([top[::-1],top],axis=0)*.5
    assert np.max(abs(assemble(ref)-full[0]))<1.e-11
    segment_events=defaultdict(list)
    for e in events:segment_events[int(e['primary_first'])].append(e)
    frames=[];comparisons=[];segments=[];total_steps=0;pos=-cfg.lead
    def record(index,at,kind='',event=None):
        arr=[raw_observe(full[j if len(full)>1 else 0],B) for j in range(2)]
        straight=raw_observe(assemble(ref),B)
        row=dict(station_um=at,segment=index,kind=kind,event=event,steps=total_steps)
        for key,z in zip(('blank','joint','straight'),[*arr,straight]):
            row.update({key+'_'+k:v for k,v in z.items()})
        for scope in ('fund','guided','window'):
            row['joint_vs_blank_'+scope+'_db']=loss(arr[1][scope],arr[0][scope])
            row['joint_vs_straight_'+scope+'_db']=loss(arr[1][scope],straight[scope])
            row['blank_vs_straight_'+scope+'_db']=loss(arr[0][scope],straight[scope])
        frames.append(row);return row
    record(-1,pos,'launch')
    referr=0.
    for sidx,(L,kx,ky) in enumerate([[cfg.lead,0.,0.],*seq,[cfg.lead,0.,0.]],-1):
        n=max(1,math.ceil(L/cfg.ds));h=L/n
        g=kx*x[None,:]+ky*x[:,None]
        pot=(nlambda**2*(n2*(1.-g)**2-cfg.no**2)+(kx**2+ky**2)*.25)/(2*beta)
        half=np.exp((1j*pot-cap)*(.5*h))
        free=np.exp(1j*kin*h)
        straight_half=np.exp((1j*nlambda**2*(n2[m:,m:]-cfg.no**2)/(2*beta)-cap[m:,m:])*(.5*h))
        straight_free=free[:m,:m]
        def ref_step(a):
            u=fft.dctn(a*straight_half,type=2,norm='ortho',overwrite_x=True,workers=1)
            u*=straight_free
            return fft.idctn(u,type=2,norm='ortho',overwrite_x=True,workers=1)*straight_half
        def step(arr,kick=None):
            arr*=half
            if kick is not None:arr[1,core,:]*=kick
            arr=fft.fft2(arr,overwrite_x=True,workers=1)
            arr*=free
            arr=fft.ifft2(arr,overwrite_x=True,workers=1)
            if kick is not None:arr[1,core,:]*=kick
            arr*=half
            return arr
        regions=[]
        for e in segment_events[sidx]:
            station=float(e['primary_before_um'])
            assert abs(pos+station-1000.*float(e['primary_station_mm']))<1.e-5
            assert abs(kx*1000.-float(e['k1_before']))<1e-12 and abs(ky)<1e-15
            theta=math.radians(float(e['folded_deg']))
            # Delimit the full support including the absorbing region. The support is verified below.
            radius=max(70.,(cfg.half+9.)/abs(math.sin(theta))+15.)
            lo=math.floor((station-radius)/h);hi=math.ceil((station+radius)/h)
            assert lo>0 and hi<n and (not regions or lo>regions[-1]['hi'])
            assert radius<min(float(e['other_before_um']),float(e['other_after_um']))
            mid=((np.arange(lo,hi)+.5)*h-station)[:,None]
            area=section(mid,x[None,:],kx,e,h,cfg.dx)
            assert max(np.max(area[:4]),np.max(area[-4:]))<1e-12,(e['event'],radius)
            phase=np.exp(1j*nlambda**2*(cfg.ni**2-cfg.no**2)*(1-kx*x[None,:])**2*(h/(4*beta))*area)
            regions.append(dict(lo=lo,hi=hi,phase=phase,event=int(e['event']),center=station,geometry=e))
        markers={v['lo']:v for v in regions};current=None;isolated=None
        beforepos=pos
        for ii in range(n):
            if ii in markers:
                assert current is None
                current=markers[ii]
                if len(full)==1:full=np.repeat(full,2,axis=0)
                isolated=np.repeat(basis[0:1],2,axis=0).astype(np.complex128)
                entrance=record(sidx,pos+ii*h,'before',current['event'])
            perturb=None
            if current is not None:
                perturb=current['phase'][ii-current['lo']]
                isolated=step(isolated,perturb)
            full=step(full,perturb)
            ref=ref_step(ref)
            if sidx==-1 and ii<8:
                error=float(np.max(abs(assemble(ref)-full[0])))
                assert error<1e-10,error
                referr=max(referr,error)
            total_steps+=1
            if current and ii+1==current['hi']:
                at=pos+(ii+1)*h
                exit=record(sidx,at,'after',current['event'])
                a,b=[raw_observe(v,B) for v in isolated]
                r=dict(segment=sidx,event=current['event'],neighbor=int(current['geometry']['neighbor']),
                   angle_deg=float(current['geometry']['folded_deg']),center_um=pos+current['center'],entrance_um=entrance['station_um'],exit_um=exit['station_um'],
                   local_blank=a,local_cross=b)
                for scope in ('fund','guided','window'):
                    k='joint_vs_blank_'+scope+'_db'
                    r[scope+'_local_db']=loss(b[scope],a[scope])
                    r[scope+'_observed_change_db']=exit[k]-entrance[k]
                    r[scope+'_delta_inside_region_db']=r[scope+'_observed_change_db']-r[scope+'_local_db']
                comparisons.append(r)
                current=None;isolated=None
            elif (ii+1)%max(1,round(75./h))==0 and ii<n-1:record(sidx,pos+(ii+1)*h,'sample')
            if total_steps%10000==0:
                save(Path.cwd()/'progress.json',dict(board=board,tier=tier,station_um=pos+(ii+1)*h,total_length_um=length,
                     steps=total_steps,elapsed_s=time.perf_counter()-timer,observed_events=len(comparisons),utc=utc()))
        assert current is None
        pos+=L
        last=record(sidx,pos,'route_end' if sidx==len(seq)-1 else 'segment_end')
        segments.append(dict(index=sidx,s0_um=beforepos,s1_um=pos,kx=kx,ky=ky,n=n,h=h,events=[p['event'] for p in regions]))
        print('complete segment',sidx,n,round(time.perf_counter()-timer,1),'s',last['joint_vs_blank_fund_db'],flush=True)
    assert len(comparisons)==len(events) and abs(pos-length-cfg.lead)<1e-6
    summary={}
    for scope in ('fund','guided','window'):
        measured=last['joint_vs_blank_'+scope+'_db']
        standalone=sum(v[scope+'_local_db'] for v in comparisons)
        changes=sum(v[scope+'_observed_change_db'] for v in comparisons)
        residual=measured-standalone
        assert abs(last['joint_vs_straight_'+scope+'_db']-measured-last['blank_vs_straight_'+scope+'_db'])<1e-10
        summary.update({scope+'_joint_vs_blank_db':measured,scope+'_isolated_sum_db':standalone,
            scope+'_joint_minus_sum_db':residual,scope+'_local_context_db':changes-standalone,scope+'_outside_events_db':measured-changes,
            scope+'_geometric_blank_db':last['blank_vs_straight_'+scope+'_db'],scope+'_routed_joint_db':last['joint_vs_straight_'+scope+'_db'],
            scope+'_exit_lead_variation_db':float(np.ptp([v['joint_vs_blank_'+scope+'_db'] for v in frames if v['station_um']>=length-1.e-6]))})
    summary['material_005db_per_cm_case_db']=length*5.e-6
    table(Path.cwd()/'history.csv.gz',frames)
    table(Path.cwd()/'events.csv',comparisons)
    np.savez_compressed('end_fields.npz',axis_um=x,blank=full[0],joint=full[1],straight=assemble(ref),basis=basis)
    save(Path.cwd()/'analysis.json',dict(input_sha=uid(inp),board=board,tier=tier,route=699,config=asdict(cfg),length_um=length,steps=total_steps,
      elapsed_s=time.perf_counter()-timer,straight_symmetry_error=referr,basis_information=info,segments=segments,summary=summary,exit=last,
      solver='independent 3D scalar forward split-step, physical centerline sequence with local event index perturbations, matched no-crossing and straight controls',
      limit='Longitudinal forward scalar approximation. Does not resolve reflected power, absolute vector coupling or omitted non-crossing proximity effects.',
      implementation_hash=sha(__file__),mask_hash=sha(ROOT/'p8_fft.py'),utc=utc()))
if __name__=='__main__':solve(jread(Path.cwd()/'input.json'))
