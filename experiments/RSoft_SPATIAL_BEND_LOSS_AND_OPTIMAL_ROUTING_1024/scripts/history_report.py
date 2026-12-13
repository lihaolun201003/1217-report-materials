"""Native continuous whole-route sampling, including adaptive discrepancy checks.

Report both the geometric boundaries and the closest actual monitor planes.
Longitudinal samples are native rows; no interpolation or modal re-launch.
"""
from postbeam import *
from spatial import derive,routes,BOARDS,unpack
from sem_analysis import read_level
from collections import defaultdict,Counter
H=ME/'whole'
B=ROOT/'02_native_rsoft_models'/'whole'
TIERS=['historyM','historyF','route','routeF']
def ordered(a):return np.asarray(a.tolist(),float)
def route_bundle(a,r,tag,hid,geo):
    raw=S/r['path'];ref=S/r['ref_path']
    m=read_monitor(raw);q=read_monitor(ref)
    assert sha(raw/'out.mon')==r['monitor_sha256'] and sha(raw/'out.fld')==r['field_sha256']
    rr=geo['parts']
    tr=derive(rr)
    assert uid(tr['sequence'])==uid(a['sequence'])
    unit=[(i,t['kind'],j,u['kind']) for i,t in enumerate(rr) for j,u in enumerate(unpack(t))]
    seq=np.array(a['sequence'])
    start=float(r['lead_um'])
    nominal=start+np.r_[0.,np.cumsum(seq[:,0])]
    idx=np.searchsorted(m[:,0],nominal)
    prev=np.clip(idx-1,0,len(m)-1)
    idx=np.where(abs(m[idx,0]-nominal)>abs(m[prev,0]-nominal),prev,idx)
    assert np.max(abs(m[idx,0]-nominal))<float(r['dz_um'])*.51+.01
    w=np.unique(np.r_[idx,np.arange(0,len(m),max(1,round(20/float(r['dz_um'])))),len(m)-1])
    j=np.searchsorted(q[:,0],m[w,0])
    assert np.array_equal(q[j,0],m[w,0])
    key=tag+'_'+str(hid)+'_'+r['tier']
    f=H/(key+'.npz')
    np.savez_compressed(f,stations_um=nominal,nearest_row=idx,row=w,monitor=m[w],straight=q[j],sequence=seq)
    B.mkdir(parents=True,exist_ok=True)
    (B/(key+'.ind')).write_bytes((raw/'design.ind').read_bytes())
    refname=r['tier']+'_A.ind'
    if (B/refname).exists():assert sha(B/refname)==sha(ref/'design.ind')
    (B/refname).write_bytes((ref/'design.ind').read_bytes())
    points=[]
    for p,ii in enumerate(idx):
        t=m[ii];v=q[np.searchsorted(q[:,0],t[0])]
        i,kind,k,role=unit[p-1] if p else (-1,'entrance',-1,'lead')
        points.append(dict(board=tag,route_id=hid,tier=r['tier'],node=p,preceding_part=i,kind=kind,primitive=k,role=role,
             centerline_mm=(nominal[p]-start)*.001,plane_um=t[0],location_error_um=t[0]-nominal[p],
             absolute_p0=t[1],absolute_x=t[3],absolute_y=t[4],guided=t[[1,3,4]].sum(),window=t[2],
             p0_referred_db=db(t[1],v[1]),guided_referred_db=db(t[[1,3,4]].sum(),v[[1,3,4]].sum()),
             window_referred_db=db(t[2],v[2])))
    return f,points
def collect(final):
    if final:
        from board import require_accepted
        require_accepted()
        rows=[r for r in cread(NR/'beam_pairs.csv') if r['tier'] in TIERS]
        assert len(rows)==11 and Counter(r['tier'] for r in rows)==Counter(historyM=7,historyF=2,routeF=2)
        v3={(r['board'],int(r['route_id']),r['scope']):r for r in cread(ROOT/'per_route_loss.csv') if r['board'] in ['Z1778','Z2177','Z2188']}
    else:
        rows,_=reduce(True,False,TIERS)
        v3={}
    H.mkdir(exist_ok=True,parents=True)
    items=[];nodes=[]
    selected=cread(ME/'history_selection.csv')
    for tag in sorted(set(r['id'][1:].split('_')[0] for r in rows)):
        geo=routes(BOARDS[tag])
        tests={t:{int(r['id']):r for r in read_level(t,tag)} for t in ['s28w','h28w']}
        for r in rows:
            board,i=r['id'][1:].split('_')
            if board!=tag:continue
            tier=r['tier'];rid=int(i)
            q=geo[rid-1]
            a=jread((S/r['path']).parent/'input.json')
            f,points=route_bundle(a,r,tag,rid,q)
            nodes+=points
            grid='F' if tier.endswith('F') else 'M'
            sel=next((z['selection'] for z in selected if int(z['route_id'])==rid and z['tier']==tier),'prespecified')
            for sc in ['fund','guided']:
                col=sc+'_db';prop=float(r['propagation_db']);nat=float(r[col]);value=nat+prop
                u=dict(board=tag,route_id=rid,tier=tier,grid=grid,selection=sel,scope=sc,
                   length_mm=float(r['length_um'])*.001,propagation_db=prop,native_isolated_full_route_db=nat,
                   native_with_propagation_db=value,field_reprojection_db=r['normalized_shape_'+sc+'_db'],
                   plane_span_db=r['monitor_shift_'+sc+'_db'],launch=r['input_fund'],window_db=r['window_db'],
                   exit_odd_power=float(r['end_oddX'])+float(r['end_oddY']),peak_odd_power=r['peak_odd'],
                   monitor=r['monitor_sha256'],field=r['field_sha256'],raw=r['path'],straight=r['ref_path'],
                   straight_sha256=sha(S/r['ref_path']/'out.mon'),sample=f.name,sample_sha256=sha(f))
                for k,v in tests.items():
                    row=v[rid];assert row['route_hash']==uid(q)
                    u[k+'_with_propagation_db']=float(row[col])+prop
                    u[k+'_minus_BP_db']=float(row[col])-nat
                if final:
                    t=v3[tag,rid,sc]
                    assert t['route_hash']==uid(q)
                    assert abs(float(t['propagation_db'])-prop)<1.e-8
                    u.update(v3_isolated_db=float(t['total_db']),BP_minus_sum_db=value-float(t['total_db']),
                         BP_minus_like_grid_db=(value-float(t['same_'+grid+'_total_db'])) if t['same_'+grid+'_total_db'] else None,
                         inside_pressure=float(t['lo_db'])<=value<=float(t['hi_db']))
                items.append(u)
    agg=[]
    for sc in ['fund','guided']:
        for group in ['prespecified','adaptive','all']:
            for grid in ['M','F']:
                g=[r for r in items if r['scope']==sc and (group=='all' or (r['selection']=='prespecified')==(group=='prespecified')) and r['grid']==grid]
                if not g:continue
                for key in ['s28w_minus_BP_db','h28w_minus_BP_db']+(['BP_minus_sum_db','BP_minus_like_grid_db'] if final else []):
                    valid=[r for r in g if r.get(key) is not None]
                    if not valid:continue
                    err=np.array([r[key] for r in valid])
                    worst=valid[int(np.argmax(abs(err)))]
                    agg.append(dict(group=group,scope=sc,grid=grid,contrast=key,n=len(valid),mean_db=err.mean(),mae_db=mean(abs(err)),
                                max_abs_db=max(abs(err)),worst_board=worst['board'],worst_route=worst['route_id'],
                                n_over_005=int(np.sum(abs(err)>.005))))
    for r in items:
        if r['grid']=='M':continue
        comparable=[x for x in items if x['scope']==r['scope'] and x['board']==r['board'] and x['route_id']==r['route_id'] and x['grid']=='M']
        if not comparable:continue
        v,=comparable
        delta=r['native_with_propagation_db']-v['native_with_propagation_db']
        r['F_minus_M_db']=v['F_minus_M_db']=delta
    if items:
        cwrite(H/'native_whole.csv',items);cwrite(H/'boundaries.csv',nodes);cwrite(H/'checks.csv',agg)
    print(len(items),'charges',len(nodes),'nodes')
    for r in items:
        if r['scope']=='fund':print(r['board'],r['route_id'],r['tier'],r['native_with_propagation_db'],r.get('BP_minus_sum_db'))
if __name__=='__main__':collect('--final' in sys.argv)

