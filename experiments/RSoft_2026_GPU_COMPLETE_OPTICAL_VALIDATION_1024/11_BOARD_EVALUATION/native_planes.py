"""Reproject raw exit fields on finite and extended receiving templates. Normalize to the actual local incident power."""
from board_base import *
from paired_control import read_field,read_monitor,BFILES,BASIS,verify
from terminal_setup import bases
from flux_fields import Full,MODE,SEM,table,norm
from native_projection import qpow,basis_files,sample,readset
from local_faces import GE
import numpy as np,time
ROOT=NEW/'05_REAL_3D_PROXIMITY'
def case(value):
    kind,tag,i,k,label=value.split('_')
    source=int(i);receiver={530:666,312:324,741:713}[source];folders=[];deps=[]
    for side in ('live','blank'):
        if kind=='direct':
            base=f'mix{source}_{k}_{side}';folder=JOB/base;name='board_'+base
        elif kind=='probe':
            base=f'bpm_test_{source}_{k}_{side}';folder=ROOT/'exposure_checks'/base;name='exp_'+base
        else:
            base=f'{tag}_{k}_{label}';stage='run_pair'if side=='live'else'run_blank'
            folder=ROOT/'arc741'/base/stage;name=f'turn741_{base}_{stage}'
        folders.append(folder);deps.append(name)
    return dict(key=f'{tag}_{source}_{receiver}',board=tag,source=source,receiver=receiver,tier=k,launch=label,kind=kind),folders,deps
def task(name,labels):
    deps=['board_local_face_state','board_local_face_F']
    for c in labels:deps+=case(c)[2]
    return (name,'native_planes.py',list(labels),['checks.json','raw.csv','projection.csv','paired.csv','fields.npz','sources.csv','catalog_items.json'],
       dict(lane='post',ram=446,priority=9.014,deps=deps,timeout=9000))
def submit():
    jobs=[]
    for src in (312,530):
        jobs.append(task(f'native_face_{src}_Y',[f'probe_Z1778_{src}_{k}_oddY'for k in ('C','M','F','pad')]))
        jobs.append(task(f'native_face_{src}_prefix',[f'direct_Z1778_{src}_{k}_prefix'for k in ('C','M')]))
    for tag in ('O2','Z1778'):
        jobs.append(task(f'native_face_741_{tag}_F0',[f'turn_{tag}_741_{k}_fund'for k in ('C','M')]))
        jobs.append(task(f'native_face_741_{tag}_prefix',[f'turn_{tag}_741_C_prefix']))
    return jobs
def work(values):
    data=table(GE/'fields.npz');F=Full(table(MODE));short=basis_files()
    files=[Path(__file__),HERE/'board_base.py',HERE/'paired_control.py',HERE/'native_projection.py',HERE/'terminal_setup.py',
       HERE/'mixed530.py',HERE/'flux_fields.py',MODE,SEM/'spectral.py',GE/'task.json',GE/'fields.npz',GE/'cuts.csv',*(BASIS/f for f in BFILES)]
    raw=[];out=[];fields={};pairs=[];clock=time.monotonic()
    for value in values:
        r,folders,deps=case(value);header=r['key']+'_'
        p={k:data[header+k]for k in ('P','Q','U','V','s','t')};assert norm(p['P'])<1.e-8
        L=p['s'][-1]-p['s'][0]
        latest={};size=None
        for side,folder in zip(('live','blank'),folders):
            task0=verify(folder,['out.mon','out.fld'])
            assert task0['id']in deps
            files.extend(folder/f for f in ('task.json','out.mon','out.fld','design.ind'))
            m=read_monitor(folder/'out.mon',11 if r['kind']=='probe'else 14)
            x,y,u,z=read_field(folder/'out.fld');assert abs(z-L)<.05 and abs(m[-1,0]-L)<.05
            h=x[1]-x[0];assert abs(h-(y[1]-y[0]))<1.e-7
            power=qpow(u)*h*h;window=m[-1,2]/m[0,2];coeff=np.sqrt(window/power)
            u=u.ravel()*coeff;monitor=m[-1,8:11]/m[0,2];total=float(sum(monitor))
            if side=='live':
                size=len(x),len(y),h
                S,R,T,A,g=bases(F,x,y,p,-1,h)
                X,Y=np.meshgrid(x-p['Q'][-1,0],y-p['Q'][-1,1])
                V=p['V'][-1];tilt=X.ravel()*V[0,2]+Y.ravel()*V[1,2]
                H=sample(short,X,Y)*np.exp(1j*(2.*np.pi*1.5/1.31)*tilt[None,:])
                W,g0=readset(H,h)
                orient=R.conj()@W.T*h*h;diag=np.diag(orient);assert min(abs(diag))>.90,(value,diag)
                W=W*(diag.conj()/abs(diag))[:,None]
                E=W.conj()@S.T*h*h;D,g1=readset(W-E.conj()@S,h)
                assert norm(D.conj()@S.T*h*h)<1.e-8
            else:assert size==(len(x),len(y),h)
            cs=S.conj()@u*h*h
            raw.append(dict(**r,side=side,task=task0['id'],x_um=h,length_um=L,sampled_field_power=power,monitor_window=window,
              factor_to_local=coeff,raw_db=db(total),raw_fund_db=db(monitor[0]),raw_oddX_db=db(monitor[1]),raw_oddY_db=db(monitor[2]),
              end_source_sem_power=qpow(cs),minimum_template_diagonal=min(abs(diag)),absolute_valid=False))
            for label,B,C,M in [('extended',R,T,A),('file_square',W,D,E)]:
                cr=B.conj()@u*h*h;clean=C.conj()@u*h*h;leak=M@cs;G=cr-leak
                pat=value+'_'+side+'_'+label+'_'
                for name,v in [('source',cs),('receive',cr),('deflated',clean),('leakage',leak),('overlap',M)]:fields[pat+name]=v
                entry=dict(**r,side=side,readout=label,task=task0['id'],x_um=h,aperture_gap_um=norm(p['Q'][-1]),raw_db=db(total),
                   reprojected_db=db(qpow(cr)),source_only_db=db(qpow(leak)),deflated_db=db(qpow(clean)),
                   reprojected_minus_native_db=db(qpow(cr)/total),deflation_shift_db=db(qpow(clean)/qpow(cr)),
                   fraction_amplitude_attributable=norm(leak)/norm(cr),overlap_norm=norm(M,2),source_projection_power=qpow(cs),
                   residual_projected_power=qpow(G),orthogonal_unassigned_power=window-qpow(cs)-qpow(clean),absolute_valid=False)
                latest[side,label]=entry;out.append(entry)
        for label in ('extended','file_square'):
            a=latest['live',label];b=latest['blank',label]
            pairs.append(dict(**r,readout=label,raw_on_db=a['raw_db'],raw_blank_db=b['raw_db'],raw_level_difference_db=a['raw_db']-b['raw_db'],
               reprojected_on_db=a['reprojected_db'],reprojected_blank_db=b['reprojected_db'],
               reprojected_level_difference_db=a['reprojected_db']-b['reprojected_db'],
               deflated_on_db=a['deflated_db'],deflated_blank_db=b['deflated_db'],deflated_level_difference_db=a['deflated_db']-b['deflated_db'],
               deflation_on_shift_db=a['deflation_shift_db'],deflation_blank_shift_db=b['deflation_shift_db'],absolute_valid=False))
        del S,R,T,W,D,H
        print(value,round(time.monotonic()-clock,2),[(r['readout'],r['raw_on_db'],r['deflation_on_shift_db'])for r in pairs[-2:]],flush=True)
    cwrite('raw.csv',raw);cwrite('projection.csv',out);cwrite('paired.csv',pairs);cwrite('sources.csv',manifest(files))
    np.savez_compressed('fields.npz',**fields)
    jwrite('checks.json',dict(experiments=len(values),native_fields=len(raw),matched_pairs=len(pairs),
      reference='The local window at the entrance has unit power in each branch. Each measured .fld sample is normalized to the corresponding measured final aperture power before projection.',
      method='The finite proxy uses the saved monitor basis, unrotated square and nominal 1.5 tilt phase. The alternative uses extended oblique SEM fields. Both are compared raw and orthogonalized to the same three isolated emitter modes.',
      limit='The orthogonalized estimates are independent reanalyses. They do not change the original monitor readings or constitute a blank subtraction. No propagation loss or suffix added.',
      absolute_valid=False))
    jwrite('catalog_items.json',[dict(board=raw[0]['board'],section='real_structure',kind=f"test_face_{raw[0]['source']}_{raw[0]['launch']}_"+f.split('.')[0],
       name=f,units='normalized power, dB, complex amplitude',scope='Reprojection of matched raw local native fields with two receiving apertures.',
       tier='native_field_with_scalar_projection',status='PARTIALLY_VALIDATED',notes='Measured monitor values and offline projections are separate. Deflation is a sensitivity check.')
       for f in ['raw.csv','projection.csv','paired.csv','fields.npz']])
if __name__=='__main__':work(sys.argv[1:])
