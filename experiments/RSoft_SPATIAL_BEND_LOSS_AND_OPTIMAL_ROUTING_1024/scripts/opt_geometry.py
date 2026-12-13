"""Reconstruct the selected board from the 24 archives, then check *all* pairs.
No master solver or optical estimator is used for geometry acceptance.
"""
from common import *
from geometry_replay import length
from spatial import routes
from collections import Counter
sys.path.insert(0,str(Z/'master'))
import solve
from solve import g
MILP=ROOT/'11_loss_aware_milp'
FROZEN='2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624'
def materialize(tags,verify=False,compact=False):
    source=Z/'result'
    p=jread(source/'proof.json')
    assert sha(source/'routes_ramp.json')==p['board_sha256']==FROZEN
    baseline=routes(source/'routes_ramp.json')
    ref=routes(g.BASEFILE)
    decisions={tag:jread(MILP/tag/'solution.json') for tag in tags}
    by={}
    for tag,a in decisions.items():
        assert a['proof_sha256']==sha(source/'proof.json') and a['source_sha256']==sha(MILP/'candidate_costs.csv')
        assert len(a['selected_indices'])==1024 and a['spec']['tag']==tag
        for i,k in enumerate(a['selected_indices']):
            assert type(k)==int and 0<=k<len(p['domains'][i])
            by[i,k]=None
    for n,m in enumerate(p['inputs']):
        f=source/m['directory']/m['file']
        assert sha(f)==m['board_sha256']
        rr=routes(f)
        for (i,k),r in by.items():
            w=p['domains'][i][k]
            if n not in w['sources']:continue
            assert uid(rr[i])==w['sha256'] and (r is None or r==rr[i])
            by[i,k]=rr[i]
    assert all(by.values())
    for tag,item in decisions.items():
        folder=MILP/tag
        ids=item['selected_indices']
        out=[by[i,k] for i,k in enumerate(ids)]
        path=folder/'routes_ramp.json'
        if tag=='O0':
            assert ids==p['selected_indices'] and out==baseline and sha(path)==FROZEN
        ephemeral=compact and tag.startswith(('P','Q','H')) and tag not in ('H1778','P1779','Q1779')
        if ephemeral:path=S/'tmp'/('geocheck_'+tag+'.json')
        if (not verify or ephemeral) and tag!='O0':
            kind='through_ramp_board_v1' if any(t['kind']=='through_ramp' for r in out for t in r['parts']) else 'inclined_biarc_and_long_ramp_v1'
            path.write_text(json.dumps(dict(schema=kind,units='mm',routes=out),allow_nan=False,separators=(',',':')),encoding='utf-8',newline='\n')
        rr=routes(path)
        assert rr==out
        spans=[];stats=[]
        for i,r in enumerate(rr):
            ps=list(solve.expand(r))
            profile=solve.profile(r,ps,ref[i])
            arc_sum=math.fsum(length(t) for t in r['parts'])
            assert abs(profile['length_mm']-arc_sum)<1.e-6
            assert profile['lifts']==p['domains'][i][ids[i]]['lifts']
            stats.append(dict(**profile,variant=ids[i],route_hash=uid(r),baseline_variant=p['selected_indices'][i],
                            changed=r!=baseline[i],chord_length_mm=arc_sum))
            spans+=ps
        clear=g.clearance(spans)
        assert clear['pass_'] and clear['violations']==0,clear
        levels={x.lo/2000 for x in spans if x.lo==x.hi}
        assert levels==g.LEVELS and len(levels)==20
        angle_min=min(x.arc.radius for x in spans if x.arc.center is not None)
        assert angle_min>=15-1e-7
        summ=item['statistics']
        report=dict(board=tag,board_sha256=sha(path),proof_sha256=sha(source/'proof.json'),
                solution_sha256=sha(folder/'solution.json'),baseline_sha256=FROZEN,experimental_geometry_pass=True,
                input_boards=len(p['inputs']),unique_variants=p['unique_routes'],routes=len(rr),port_poses=2*len(rr),
                levels_mm=sorted(levels),distinct_levels=len(levels),min_3d_radius_mm=angle_min,
                same_plane_crossings=0,clearance=clear,changed_routes=sum(a['changed'] for a in stats),
                max_position_error_mm=max(v['max_position_error_mm'] for v in stats),
                max_unit_tangent_error=max(v['max_unit_tangent_error'] for v in stats),
                max_chord_length_error_mm=max(abs(v['chord_length_mm']-v['length_mm']) for v in stats),
                through_ramps=sum(t['kind']=='through_ramp' for r in rr for t in r['parts']),
                **{k:sum(v[k] for v in stats) for k in ['lifts','length_mm','skew_lifts','long_ramps','total_abs_dz_mm','turnbacks']})
        assert report['lifts']==summ['lifts'] and report['changed_routes']==summ['changed']
        assert report['lifts']>=1778
        if verify:
            assert jread(folder/'validation.json')==json.loads(json.dumps(report))
        else:
            if not ephemeral:cwrite(folder/'geometry.csv',stats)
            jwrite(folder/'validation.json',report)
        print(tag,'accepted',report['lifts'],report['changed_routes'],'routes changed',len(spans),'spans',
              'radius',angle_min,'error',report['max_position_error_mm'],report['max_unit_tangent_error'],'sha256',sha(path),flush=True)
if __name__=='__main__':
    materialize([s for s in sys.argv[1:] if not s.startswith('--')],'--verify' in sys.argv,'--compact' in sys.argv)
