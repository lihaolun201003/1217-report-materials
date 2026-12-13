"""Recalculate a subset without access to any cached eigenfactors.
Numerical identity to a second execution is not a validation against nature.
"""
from common import *
from screen_pair import screen,TIERS
from scipy.linalg import expm
from sweep import SW
from modal_proxy import OUT
def verify_pose(data):
    p=data['pose']
    t0=np.array(p['t_in'])
    B=np.eye(4);B[:3,:3]=np.column_stack([np.cross([0,0,1],t0),[0,0,1],t0])
    for l,x,y in data['sequence_um_inv_um']:
        C=np.array([[0.,0.,x,0.],[0.,0.,y,0.],[-x,-y,0.,1.],[0.,0.,0.,0.]])
        B=B@expm(l*C)
    return math.dist(B[:3,3]/1000,p['end_mm']),math.dist(B[:3,2],p['t_out'])
def main():
    pts=[(5,450,15),(30,250,15),(60,450,50),(90,-50,15)]
    unseen=(37.25,-275,22.5)
    rows=jread(SW/'initial.json')
    responses={(r['id'],r['tier']):r for r in cread(OUT/'s24w_response.csv')}
    keys={(r['theta'],r['height'],r['R'],r['family']):i for i,r in rows.items()
          if r['family']=='E' or (r['run_mm']==2 and r['peak_to_through_angle_ratio']==4)}
    # Some E arms receive a different stub when the paired F specification changes.
    keys={k:next(i for i,r in rows.items() if (r['theta'],r['height'],r['R'],r['family'])==k and
                rows[i[:-1]+'F']['run_mm']==2 and rows[i[:-1]+'F']['peak_to_through_angle_ratio']==4)
          for k in keys if k[:3] in pts}
    assert not any((r['theta'],r['height'],r['R'])==unseen for r in [*rows.values(),*jread(SW/'adaptive.json').values()])
    checks=[]
    for pt in pts+[unseen]:
        case=screen(*pt)
        assert not case['catalog_eligible']
        for family,d in case['predictions'].items():
            pos,tan=verify_pose(d)
            assert pos<1.e-8 and tan<1.e-8
            for cal in TIERS:
                v=d['by_calibration'][cal]
                r=dict(**case['query'],family=family,calibration=cal,position_error_mm=pos,tangent_error=tan,**v)
                if pt!=unseen:
                    i=keys[pt+(family,)]
                    ref=responses[i,cal]
                    dev=max(abs(v[name]-float(ref[name])) for name in v)
                    assert dev<1.e-7,(pt,family,dev)
                    r.update(id=i,record_id=ref['record_id'],max_replay_error_db=dev)
                checks.append(r)
        if pt==unseen:jwrite(OUT/'screen_example.json',case)
        print(pt,case['F_minus_E_db']['M']['fund_db'],flush=True)
    for pt in [(4.99,450,15),(90.1,250,15),(45,451,25),(30,-49,15),(30,250,14.99),
               (30,250,51),(float('nan'),250,15),(True,250,15),(30,0,15)]:
        r=screen(*pt)
        assert r['status']=='out_of_domain' and r['predictions'] is None
    cwrite(OUT/'screen_replay.csv',checks)
    print(len(checks),max(r.get('max_replay_error_db',-1) for r in checks),max(r['position_error_mm'] for r in checks))
if __name__=='__main__':main()

