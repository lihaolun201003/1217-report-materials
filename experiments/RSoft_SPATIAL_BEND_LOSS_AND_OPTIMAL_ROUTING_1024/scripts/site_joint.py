"""Place all same-family, individually clear trials at once on each board.
Report full independent route and clearance tests, including self checks.
Do not change the frozen candidate library, costs or its optimization problem.
"""
from real_alternatives import *
import gzip
def place():
    db=jread(ALT/'site_geometry.json')
    base={s['route_id']:s for s in jread(g.BASEFILE)['routes']}
    table=[]
    for tag in ['Z1778','Z2177']:
        group=[v for v in db.values() if v['metadata']['board']==tag and v['metadata']['clearance_pass']]
        assert len(group)==2
        board=routes(BOARDS[tag]);patch=[]
        for v in group:
            q=v['metadata'];i=q['route_id'];k=q['part']
            r=board[i-1];t=r['parts'];assert key(t[k])==q['source_id']
            change=dict(r,parts=t[:k]+v['body']+t[k+1:])
            patch.append(dict(route_id=i,id=q['id'],original_sha=uid(r),new_sha=uid(change),route=change))
            board[i-1]=change
        spans=[];rep=[]
        for r in board:
            parts=list(expand(r));spans.extend(parts)
            rep.append(solve.profile(r,parts,base[r['route_id']]))
        arm=g.clearance(spans)
        levels={v.lo/2000 for v in spans if v.lo==v.hi}
        assert levels==g.LEVELS
        result=dict(source=tag,source_sha=sha(BOARDS[tag]),patch=patch,modified_sha=uid(board),
                    included_in_milp=False,clearance=arm,levels=sorted(levels),summary=rep)
        jwrite(ALT/(tag+'_joint_insertions.json'),result,None)
        row=dict(board=tag,pair=[x['route_id'] for x in patch],n_channels=len(rep),levels=len(levels),lifts=sum(x['lifts'] for x in rep),
            max_position_mm=max(x['max_position_error_mm'] for x in rep),
            max_tangent=max(x['max_unit_tangent_error'] for x in rep),clearance=arm['pass_'],violations=arm['violations'],
            unresolved=arm['unresolved'],included_in_milp=False)
        table.append(row)
        print(row,flush=True)
        del board,spans
    cwrite(ALT/'combined_geometry.csv',table)
def compare():
    checks=cread(ALT/'combined_geometry.csv')
    obs=cread(ALT/'site_contrasts.csv');table=[]
    for v in checks:
        tags=set(json.loads(v['pair']))
        for level,view in sorted(set((q['level'],q['view']) for q in obs)):
            for scope in ['fund','guided']:
                r=[q for q in obs if q['level']==level and q['view']==view and q['scope']==scope and q['board']==v['board'] and int(q['route_id']) in tags and q['clearance_pass']=='True']
                assert len(r)==2
                total=sum(float(q['delta_including_prop_db']) for q in r)
                table.append(dict(board=v['board'],scope=scope,model=level,view=view,ids=[q['id'] for q in r],delta_sum_db=total,
                             shift_in_1024_channel_mean_db=total/1024 if v['clearance']=='True' else None,
                             geometry_passed=v['clearance']=='True',coupling_omitted=True,in_frozen_library=False))
    cwrite(ALT/'combined_shift.csv',table)
if __name__=='__main__':
    if '--geometry' in sys.argv:place()
    if '--analyze' in sys.argv:compare()
