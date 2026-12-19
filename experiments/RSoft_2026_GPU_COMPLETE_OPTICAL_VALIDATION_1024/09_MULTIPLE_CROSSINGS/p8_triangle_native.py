"""Exact three-circular-arc deck generation and BeamPROP export contracts.
Each frame is the tangent at the first event along the chosen incident route.
Longitudinal extent of the near-normal side arm is clipped outside the lateral box.
"""
from p8_geometry import *
from p8_triangle_geometry import TRI
from p8_circle import polyarc
R=15000.
VARIANTS={'m':(.25,.35,90.,18.,84.),'f':(.175,.175,90.,18.,84.),'w':(.25,.35,106.,23.,84.),
          't':(.25,.175,90.,18.,84.),'l':(.25,.35,90.,18.,119.)}
def bounds(xc,zc,theta,lateral,z_min,z_max,margin=.75):
    # A circle parameterized by (Xc-R cos(theta), Zc+R sin(theta)).
    # The outer boundaries at each X correspond to radii R+-3.5 um.
    assert abs(theta)>radians(25.) and abs(theta)<radians(90.) and xc>lateral+8.
    sign=1 if theta>0 else -1
    ext=[zc+sign*math.sqrt(rad**2-(xc-x)**2)for x in (-lateral,lateral)for rad in (R-3.5,R+3.5)]
    z0=max(min(ext)-margin,z_min);z1=min(max(ext)+margin,z_max)
    assert z0<z1 and abs(z0-zc)<R and abs(z1-zc)<R
    return z0,z1
def portion(n,arm,active,z0,z1):
    assert z0<z1
    arm_shift=dict(arm,z0=arm['z0']-z0)
    text=segment(n,arm_shift,active,z1-z0)
    text=text.replace('begin.z = 0\n',f'begin.z = {z0:.12f}\n').replace(f'end.z = {z1-z0:.12f}\n',f'end.z = {z1:.12f}\n')
    return text
def describe(route,tag):
    src=ROOT/'triangle_690_geometry.json';data=jread(src)
    dx,dz,box,yhalf,lead=VARIANTS[tag]
    p=data['arcs'][str(route)];eid=[p['first'],p['last']];sides=[p['first_neighbor'],p['last_neighbor']]
    frame=data['frames'][str(route)+'_at_'+str(eid[0])]
    separation=p['spacing_um'];length=7.*math.ceil((separation+2*lead)/7.)
    assert abs(length/dz-round(length/dz))<1e-8
    loc=lambda n:frame['events_xz_um'][str(n)]
    event_z=[lead+loc(v)[1]for v in eid]
    roots=[route,*sides]
    main=axis(0.,lead,0.,1/R)
    assert abs(at(main,event_z[1])[2]-separation)<1e-6
    points={int(k):[v[0],lead+v[1]]for k,v in frame['events_xz_um'].items()}
    axes=[main];limits=[[0.,length]]
    for i,(xid,n)in enumerate(zip(eid,sides),2):
        xc,zc=frame['arc_centers_xz_um'][str(n)]
        x,z=loc(xid)
        theta=math.atan2(z-zc,xc-x)
        derived=events()['variable_radius',xid,route]
        phi=radians(float(derived['folded_deg']))+at(main,z+lead)[1]
        assert abs(phi-theta)<1e-12
        a=axis(x,z+lead,theta,1/R)
        zlo,zhi=bounds(xc,zc+lead,theta,box,0.,length)
        axes.append(a);limits.append([zlo,zhi])
        for end in (zlo,zhi):
            u,v,s=at(a,end)
            assert abs(v)<radians(90.) and abs(s)<min(float(derived[q])for q in ('other_before_um','other_after_um'))
            assert abs((u-xc)**2+(end-lead-zc)**2-R*R)<1.e-4
    corner=next(k for k in points if k not in eid)
    for k,pos in points.items():
        matches=[n for n,a,(zlo,zhi)in zip(roots,axes,limits)if zlo<=pos[1]<=zhi and abs(at(a,pos[1])[0]-pos[0])<1.e-6]
        assert len(matches)==2 and (route not in matches)==(k==corner)
    for z in (0.,length):
        for a,(lo,hi)in zip(axes[1:],limits[1:]):
            if lo<=z<=hi:assert abs(at(a,z)[0]-at(main,z)[0])>38.
    return dict(family='triangle',board='variable_radius',route=route,events=eid,neighbors=sides,
            variant=tag,separation_um=separation,z_length_um=length,event_z_um=event_z,
            lead_um=lead,third_corner=corner,points=points,side_distances_um={k:v['spacing_um']for k,v in data['arcs'].items()},
            axes=axes,limits=limits,frame=frame,dx=dx,dz=dz,pade=2,x_half_um=box,y_half_um=yhalf,
            boundary='BC_STBC',physical=True,source_geometry=src.name,source_geometry_sha=sha(src),
            model_limit='Scalar BeamPROP through port in each local tangent frame. No reflected modes or absolute secondary power.')
def design(m,live):
    base=deck(dict(m,axes=m['axes'][:1]),[],False)
    pieces=[portion(i,a,b,*lim)for i,(a,b,lim)in enumerate(zip(m['axes'][1:],live,m['limits'][1:]),2)]
    assert base.count('monitor 1\n')==1
    return base.replace('monitor 1\n','\n'.join(pieces)+'\nmonitor 1\n')
def corrected(m,live,tol=.002):
    base=deck(dict(m,axes=m['axes'][:1]),[],False)
    pieces=[];details=[];num=2
    for a,b,lim,n in zip(m['axes'][1:],live,m['limits'][1:],m['neighbors']):
        if abs(degrees(a['theta_rad']))>80.:
            xc,zc=m['frame']['arc_centers_xz_um'][str(n)]
            text,num,info=polyarc(num,xc,zc+m['lead_um'],*lim,active=b,tol_um=tol)
            info.update(route=n,kind='chorded_annulus')
        else:
            text=portion(num,a,b,*lim);info=dict(route=n,kind='ARC_FREE',first=num,last=num);num+=1
        pieces.append(text);details.append(info)
    assert base.count('monitor 1\n')==1
    body=base.replace('monitor 1\n','\n'.join(pieces)+'\nmonitor 1\n')
    if m['route']==744:assert body==design(m,live)
    return body,details
def inspect_replacement():
    jobs=[];rows0=[]
    for r in rows(ROOT/'triangle_690_index_inputs.csv'):
        n=int(r['route']);i=int(r['plane'])
        if n==744:continue
        m=describe(n,'m');active=[True,True]
        text,info=corrected(m,active)
        old=jread(ROOT.parent/r['cwd']/'experiment.json')
        assert old['source_geometry_sha']==m['source_geometry_sha']
        wd='tri_j'+str(n)+'_'+str(i)
        s=dict(**m,active=active,section=i,requested_z_um=float(r['z_um']),previous=r['id'],material=info)
        q=native(wd,text,orig_bases(),s,old['arguments'],15.945+len(jobs)*.00003,ram=120,index=True)
        jobs.append(q);rows0.append(dict(id=q['id'],cwd=q['cwd'],route=n,plane=i,z_um=r['z_um'],design_sha=sha(text.encode())))
    table('triangle_690_revised_inputs.csv',rows0)
    q=after('tri_index_final',['p8_triangle_index.py','--revised'],['analysis.json','profiles.csv.gz','gates.csv'],15.949,[q['id']for q in jobs],ram=155)
    jobs.append(q)
    if '--register-revised'in sys.argv:emit('13_triangle_index_revised',jobs)
    print('revised preflight',len(rows0))
def preflight():
    jobs=[];rows0=[]
    for n in TRI:
        m=describe(n,'m');active=[True,True]
        text=design(m,active)
        # Axis of each incident event, one displaced plane per incident event,
        # and the distant third vertex. All six directed crossings are checked.
        zvals=[]
        for z,a in zip(m['event_z_um'],m['axes'][1:]):
            d=2.5 if abs(degrees(a['theta_rad']))>80 else 13.
            zvals.extend([z-d,z,z+d])
        zvals.append(m['points'][m['third_corner']][1])
        for i,z in enumerate(zvals):
            args=COMMON+['index_profile=1',f'domain_min={z:.11f}',f'domain_max={z:.11f}',
              'slice_display_mode=DISPLAY_CONTOURMAPXY','grid_size=.05','grid_size_y=.1','boundary_min_y=-6','boundary_max_y=6']
            wd='tri_i'+str(n)+'_'+str(i)
            s=dict(**m,active=active,section=i,requested_z_um=z)
            q=native(wd,text,orig_bases(),s,args,15.943+len(jobs)*.00003,ram=98,index=True)
            jobs.append(q);rows0.append(dict(id=q['id'],cwd=q['cwd'],route=n,plane=i,z_um=z,design_sha=sha(text.encode())))
    table('triangle_690_index_inputs.csv',rows0)
    q=after('tri_index_read',['p8_triangle_index.py'],['analysis.json','profiles.csv.gz','gates.csv'],15.949,[q['id']for q in jobs],ram=155)
    jobs.append(q)
    if '--register-index'in sys.argv:
        assert (ROOT/'p8_triangle_index.py').is_file()
        emit('12_triangle_index',jobs)
    print('index preflight',len(rows0))
def trial():
    for n in TRI:
        m=describe(n,'m');text=design(m,[True,True])
        assert text.count('position_taper = TAPER_ARC')==3
        print(n,m['z_length_um'],m['event_z_um'],m['limits'],[degrees(a['theta_rad'])for a in m['axes']])
        for v in VARIANTS:describe(n,v)
if __name__=='__main__':
    if '--register-index'in sys.argv or '--index'in sys.argv:preflight()
    elif '--register-revised'in sys.argv:inspect_replacement()
    else:trial()

