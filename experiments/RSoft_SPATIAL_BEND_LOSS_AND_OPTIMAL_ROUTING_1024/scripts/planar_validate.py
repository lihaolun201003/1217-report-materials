"""Compare the full planar block solution to input-file BeamPROP controls.
Directly sampled R15 planes along one *identical* trajectory are diagnostics
at the arc exit. They have no separate output lead and are not used as exact
standalone runs. Each scalar block has its own matched 100 um output lead.
"""
from recipes import *
from postbeam import NR,CV,read_monitor,powers,db
from numerics import table
from collections import Counter,defaultdict

def family(row):
    if int(row['n_arcs'])>1:return 'multi_arc'
    return 'R15' if abs(float(row['r_min'])-15)<1.e-6 else 'var_R'

def prefix(probes,beam):
    ans={}
    for t in ['M','F','U']:
        b=beam.get(('prefix15',t))
        if not b:continue
        arc=read_monitor(S/b['path']);straight=read_monitor(S/b['ref_path'])
        assert arc[0,1]>.9999 and float(b['lead_um'])==100 and float(b['length_um'])==47124.
        assert np.array_equal(arc[:,0],straight[:len(arc),0])
        v=db(powers(arc),powers(straight[:len(arc)]))
        z=arc[:,0]
        for key,L in probes.items():
            assert L<=47.124+1.e-10
            at=L*1000.+100.
            j=np.searchsorted(z,at,side='right')-1
            assert -1.e-6<=at-z[j]<=float(b['dz_um'])+1.e-5
            data=ans.setdefault(key,dict(group_id=key,arc_mm=L))
            data.update({t+'_floor_z_um':z[j],t+'_residual_um':at-z[j]})
            for i,s in enumerate(api.SCOPES):
                data[t+'_'+s+'_db']=v[j,i];data[t+'_'+s+'_next_db']=v[j+1,i]
                data[t+'_'+s+'_neighbour_change_db']=abs(v[j+1,i]-v[j,i])
    return ans

def summary(checks):
    out=[]
    for group,sc in sorted({(a['family'],a['scope']) for a in checks}):
        data=[r for r in checks if r['family']==group and r['scope']==sc]
        for k in ['F_minus_M_db','F_minus_U_plane_db','F_minus_M_standalone_db','U_plane_minus_U_standalone_db','U_plane_minus_F_plane_db','U_neighbour_db','F_minus_U_scalar_db']:
            sub=[r for r in data if r.get(k)!=None]
            if not sub:continue
            w=np.array([r[k] for r in sub])
            out.append(dict(family=group,scope=sc,test=k,n=len(w),signed_mean_db=np.mean(w),rmse_db=np.mean(w*w)**.5,
                     median_abs_db=np.median(abs(w)),p95_abs_db=np.quantile(abs(w),.95),max_abs_db=max(abs(w)),worst_id=sub[abs(w).argmax()]['group_id'],
                     within_005=int(np.sum(abs(w)<=.005))))
    return out

def validate(strict=True,freeze=False):
    inp=cread(G/'planar_domains.csv');beam=table(NR/'beam_pairs.csv')
    field={(a['group_id'],a['tier']):a for a in cread(NR/'planar_blocks.csv')}
    extras=table(NR/'scalar_pairs.csv')
    probe={r['group_id']:float(r['total_length_mm']) for r in inp if family(r)=='R15'}
    assert len(probe)==11703
    for deg in [2,5,15,45,90]:probe['P'+str(deg)]=15.*math.radians(deg)
    plane=prefix(probe,beam)
    if strict:
        assert len(plane)==len(probe)
        assert sum(t=='isolated' for _,t in beam)==93
    if plane:cwrite(CV/'R15_measured_planes.csv',list(plane.values()))
    checks=[]
    for row in inp+[dict(group_id='P'+str(a),r_min=15,n_arcs=1,total_length_mm=15*math.radians(a)) for a in [2,5,15,45,90]]:
        k=row['group_id'];fam=family(row)
        b=plane.get(k,{})
        anchor=k[0]=='P'
        for s in api.SCOPES:
            col=s+'_db'
            ff=extras if anchor else field
            if (k,'F') not in ff or (k,'M') not in ff:
                if freeze:
                    assert not anchor and fam=='var_R' and (k,'M') in ff and (k,'F') not in ff and not b
                    y=float(ff[k,'M'][col]);assert math.isfinite(y) and y>0
                    checks.append(dict(group_id=k,scope=s,family=fam,anchor=False,arc_mm=row['total_length_mm'],
                          R_min_mm=row['r_min'],n_arcs=row['n_arcs'],scalar_M_db=y,scalar_F_db=None,F_minus_M_db=None))
                elif strict:raise ValueError('missing planar '+k)
                continue
            x,y=[float(ff[k,t][col]) for t in ['F','M']]
            # Optional scalar ultrafine runs have full diffraction, no parity shortcut.
            u=extras.get((k,'U'))
            if u and abs(float(u['length_um'])-float(row['total_length_mm'])*1000.)>1.e-5:raise ValueError(k)
            assert min(x,y)>-1.e-4 and max(x,y)<2. and math.isfinite(x+y)
            solo=beam.get((k,'M' if anchor else 'isolated'))
            a=dict(group_id=k,scope=s,family=fam,anchor=anchor,arc_mm=row['total_length_mm'],R_min_mm=row['r_min'],n_arcs=row['n_arcs'],
                   scalar_F_db=x,scalar_M_db=y,F_minus_M_db=x-y)
            if u:a.update(scalar_U_db=float(u[col]),F_minus_U_scalar_db=x-float(u[col]))
            if b:
                for t in ['M','F','U']:
                    if t+'_'+col in b:a['BPM_'+t+'_exit_db']=b[t+'_'+col]
                if 'U_'+col in b:
                    a.update(F_minus_U_plane_db=x-b['U_'+col],U_neighbour_db=b['U_'+s+'_neighbour_change_db'])
                    if 'F_'+col in b:a.update(U_plane_minus_F_plane_db=b['U_'+col]-b['F_'+col])
                    if anchor:
                        z=float(beam[k,'U'][col])
                        a.update(U_plane_minus_U_standalone_db=b['U_'+col]-z,BPM_U_isolated_db=z)
            if solo:
                assert float(solo['input_fund'])>.9999
                z=float(solo[col])
                a.update(BPM_M_isolated_db=z,F_minus_M_standalone_db=x-z,M_minus_M_standalone_db=y-z,
                         standalone_sha256=solo['monitor_sha256'])
            checks.append(a)
    if strict:assert len(checks)==(13414+5)*2
    scores=summary(checks)
    # Prefer finite-cell F. Lacking F use the recorded M and charge the upper stress in build_db.
    # Include every available signed contrast and the largest *observed*
    # calibration excursion per family. No claim of a guaranteed physical bound.
    widths={}
    for r in scores:
        f=r['family'];s=r['scope']
        if r['test'] in ('F_minus_M_standalone_db','U_plane_minus_U_standalone_db'):
            widths[f,s]=max(widths.get((f,s),0.),float(r['max_abs_db']))
    if freeze:
        assert len(plane)==len(probe) and len(checks)==(13414+5)*2
        assert sum(r['scalar_F_db'] is None for r in checks)==2*257
        for s in api.SCOPES:
            widths['var_R',s]=max(widths['R15',s],max(float(v['max_abs_db']) for v in scores
                               if v['family']=='var_R' and v['scope']==s and v['test']=='F_minus_M_db'))
    if strict or freeze:assert len(widths)==6
    for a in checks:
        f=a['family'];s=a['scope'];x=a['scalar_F_db']
        if (f,s) not in widths:continue
        if x is None:x=a['scalar_M_db']
        d=max([abs(a[k]) for k in ('F_minus_M_db','F_minus_U_plane_db','F_minus_M_standalone_db','U_neighbour_db','U_plane_minus_F_plane_db','F_minus_U_scalar_db') if a.get(k) is not None]+[widths[f,s],.0005])
        a.update(family_control_max_db=widths[f,s],local_halfwidth_db=d,lo_db=max(0.,x-d) if x>=0 else x-d,
           hi_db=x+d,status='unresolved' if x<=max(.00005,a.get('U_neighbour_db',0.)) else 'engineering_proxy')
    cwrite(CV/'planar_checks.csv',checks)
    cwrite(CV/'planar_summary.csv',scores)
    print('planar controls',len(checks),'widths',widths,'status',Counter(a.get('status') for a in checks))
    return checks
if __name__=='__main__':validate(not {'--partial','--freeze'}.intersection(sys.argv),'--freeze' in sys.argv)

