"""Full-length matched quartet. A,B,AB and blank traverse the same physical board arc."""
from p8_measure import *
from p8_index import read_field
from p8_geometry import at
import numpy as np
def projected(folder,axis,row,allow_end_delta=.01):
    from scipy.interpolate import RegularGridInterpolator
    x,y,E,z=read_field(folder/'out.fld')
    assert abs(row[0]-z)<allow_end_delta,(z,row[0])
    dx=x[1]-x[0];dy=y[1]-y[0];area=dx*dy
    cx,t,_=at(axis,z);cy=axis['y']
    # Resample published normalized modes onto the output lab plane, then use weighted QR.
    xx,yy=np.meshgrid(x-cx,y-cy)
    def one_basis(i):
        u,v,b,_=read_field(folder/f'basis{i}.dat')
        return RegularGridInterpolator((v,u),b,bounds_error=False,fill_value=0)((yy,xx)).ravel()
    W=np.stack([one_basis(i) for i in range(3)],axis=1)*math.sqrt(area)
    gram=W.T.conj()@W
    assert min(np.linalg.eigvalsh(gram))>.85
    Q,R=np.linalg.qr(W,mode='reduced');Q*=np.sign(np.diag(R))
    assert np.max(abs(Q.T.conj()@Q-np.eye(3)))<1e-10
    win=float(np.vdot(E,E).real*area)
    result=[]
    for n in (1.5,1.50325,1.5065):
        corrected=E*np.exp(-2j*np.pi*n/1.31*math.sin(t)*xx)
        a=Q.T.conj()@corrected.ravel()*math.sqrt(area)
        p=abs(a)**2
        assert sum(p)<win+1e-7
        result.append(dict(reference_index=n,z_um=z,center_x_um=cx,center_y_um=cy,tilt_deg=math.degrees(t),window=win,
           p0=float(p[0]),odd_x=float(p[1]),odd_y=float(p[2]),guided=float(sum(p)),gram_max_error=float(np.max(abs(gram-np.eye(3)))),
           relative_odd_x_rad=float(np.angle(a[1]*a[0].conj())) if min(p[0],p[1])>1e-10 else None,
           fundamental_phase_rad=float(np.angle(a[0])) if p[0]>1e-10 else None,
           fundamental_monitor_disagreement_db=db(float(p[0])/win,row[1]/row[2]),
           guided_monitor_disagreement_db=db(float(sum(p))/win,(row[1]+row[3]+row[4])/row[2])))
    return result
def run(prefix):
    names=[prefix+str(i) for i in range(4)]
    jobs=[readnew(k) for k in names]
    arms=['blank','A','B','AB'];series=[j[0] for j in jobs]
    control=jobs[0][1]
    assert [j[1]['active'] for j in jobs]==[[False,False],[True,False],[False,True],[True,True]]
    for rows,s,t in jobs:
        assert all(v==s[k] for k,v in control.items() if k not in ('inputs','command_digest','active'))
        assert abs(rows[-1][0]-s['z_length_um'])<=s['dz']+.01
    response={name:contrast(v,series[0]) for name,v in zip(arms[1:],series[1:])}
    projections={a:projected(JOBS/k,control['axes'][0],r[-1]) for a,k,r in zip(arms,names,series)}
    trace=[]
    for point in zip(*series):
        z=point[0][0]
        values=[case_values(r) for r in point]
        rec=dict(z_um=z)
        for arm,x in zip(arms,values):
            for k,v in x.items():rec[arm+'_'+k]=v
        for scope in ['fund','guided','window']:
            a,b,c=[-db(x[scope],values[0][scope]) for x in values[1:]]
            rec[scope+'_excess_A_db']=a;rec[scope+'_excess_B_db']=b;rec[scope+'_excess_AB_db']=c
            rec[scope+'_interaction_db']=c-a-b
        trace.append(rec)
    table(Path.cwd()/'trace.csv.gz',trace)
    report={};z_end=trace[-1]['z_um']
    for scope in ('fund','guided','window'):
        delta=[r[scope+'_interaction_db'] for r in trace if r['z_um']>=z_end-10.-1e-7]
        report.update({scope+'_interaction_db':delta[-1],scope+'_interaction_span_db':max(delta)-min(delta),
             scope+'_interaction_min_db':min(delta),scope+'_interaction_max_db':max(delta)})
    for k,v in response.items():
        report.update({k+'_'+scope+'_db':v[scope+'_db'] for scope in ('fund','guided','window')})
        report.update({k+'_'+scope+'_span_db':v[scope+'_span_db'] for scope in ('fund','guided','window')})
    report['launch_ok']=all(v['launch_ok'] for v in response.values())
    report['native_primary_fund_min']=min(r[0][1] for r in series)
    report['window_max']=max(y[2] for r in series for y in r)
    report['primary_over_window_max']=max(y[1]+y[3]+y[4]-y[2] for r in series for y in r)
    report['max_projection_disagreement_fund_db']=max(abs(v[1]['fundamental_monitor_disagreement_db']) for v in projections.values())
    report['max_projection_disagreement_guided_db']=max(abs(v[1]['guided_monitor_disagreement_db']) for v in projections.values())
    for sc in ('p0','guided'):
        vals=[]
        for ix in range(3):
            b,a1,a2,ab=[projections[v][ix][sc] for v in arms]
            vals.append(-db(ab*b,a1*a2))
        report['projection_'+sc+'_interaction_db']=vals[1]
        report['projection_'+sc+'_bracket_span_db']=max(vals)-min(vals)
    save(Path.cwd()/'contrast.json',dict(group=prefix,jobs=names,board=control['board'],events=control['events'],variant=control['variant'],
          summary=report,endpoint=response,field_checks=projections,source_sha256=sha(__file__)))
    print(prefix,report)
if __name__=='__main__':run(sys.argv[1])

