"""Match local contacts, conventional monitor templates and extended receive-plane estimates at a fixed denominator."""
from board_base import *
import numpy as np
from collections import defaultdict
def job():
    return ('aperture_summary','aperture_review.py',[],['checks.json','summary.csv','profiles.csv','sources.csv','catalog_items.json'],
       dict(lane='post',ram=260,priority=8.92,deps=['board_local_face_C','board_local_face_M','board_local_face_F','board_aperture_C','board_aperture_M']))
def key(r):return r['key'],r['plane']
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'local_faces.py',HERE/'aperture_modes.py'];rows=[];profiles=[]
    cuts={};samples={}
    for k in ('C','M','F'):
        src=JOB/f'local_face_{k}';files.extend(src/q for q in ('faces.csv','operators.npz','task.json','checks.json'))
        cuts[k]={key(r):r for r in cread(src/'faces.csv')};assert len(cuts[k])==48
    for k in ('C','M'):
        src=JOB/f'aperture_{k}';files.extend(src/q for q in ('aperture.csv','amplitude.npz','task.json','calibration.csv','checks.json'))
        samples[k]={(key(r),r['method']):r for r in cread(src/'aperture.csv')};assert len(samples[k])==336
    for z,x in cuts['F'].items():
        info={k:x[k]for k in ('key','board','source','receiver','priority','plane','terminal','source_um','receiver_um','power_path_mm','gap_on_cut_um',
              'input_power','input_odd_fraction','inside_native_segment','absolute_valid')}
        val={k:float(r[z]['guided_leak_db'])for k,r in cuts.items()}
        row=dict(**info,extended_C_db=val['C'],extended_M_db=val['M'],extended_F_db=val['F'],
           C_minus_M_db=val['C']-val['M'],M_minus_F_db=val['M']-val['F'],extended_post_db=x['post_guided_leak_db'],
           extended_operator_db=x['max_leak_db'],gram_deviation=x['gram_deviation'])
        errors=[]
        for method in ('sem_24','sem_32','sem_40','sem_48','sem_56','file_beta','file_n15'):
            u=samples['C'][z,method];v=samples['M'][z,method]
            M=float(v['guided_leak_db']);C=float(u['guided_leak_db']);errors.append(abs(C-M))
            profiles.append(dict(**info,aperture_half_um=v['aperture_half_um'],method=method,local_025_db=M,local_050_db=C,
                grid_delta_db=M-C,post_025_db=v['post_guided_leak_db'],extended_F_db=val['F'],finite_minus_extended_db=M-val['F'],
                norm=v['overlap_norm'],fundamental_column_db=v['fundamental_column_db'],oddY_column_db=v['oddY_column_db'],
                passes_grid_shift=abs(M-C)<=1.,measured_monitor=False))
            row[method+'_db']=M;row[method+'_change_db']=M-val['F'];row[method+'_grid_delta_db']=M-C
        row.update(max_short_grid_change_db=max(errors),max_extended_grid_change_db=max(abs(row['M_minus_F_db']),abs(row['C_minus_M_db'])),
          file_and_extended_grid_shifts_within_1db=abs(row['file_n15_grid_delta_db'])<=1. and abs(row['M_minus_F_db'])<=1.)
        rows.append(row)
    cwrite('summary.csv',rows);cwrite('profiles.csv',profiles);cwrite('sources.csv',manifest(files))
    exit0=[r for r in rows if r['plane']=='exit']
    diag=dict(cases=len(exit0),planes=len(rows),methods=len(profiles),max_MF_extended_db=max(abs(r['M_minus_F_db'])for r in rows),
      max_CM_extended_db=max(abs(r['C_minus_M_db'])for r in rows),largest_finite_grid_change=max(r['max_short_grid_change_db']for r in rows),
      short_exit_grid_above_1db=sum(abs(r['file_n15_grid_delta_db'])>1. for r in exit0),
      unreliable_finite_entries=sum(not r['passes_grid_shift']for r in profiles),absolute_valid=False)
    jwrite('checks.json',dict(**diag,
       interpretation='Window sensitivity at the same physical cut. Before applying any receiver suffix, project the isolated source field onto an oblique receiving template.',
       controls='SEM radii vary at fixed beta phase. The saved RSoft square is held at 24 um and tested with either the physical beta or nominal cladding phase.',
       warning='A large aperture effect can be numerical or physical. Each finite sample records its own grid test. The procedure never observes native off-axis power directly.'))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='finite_aperture_'+p.split('.')[0],name=p,units='um, angle, dB',
      scope='16 real directions, 48 cross sections with isolated source and either extended or finite receiver templates.',
      tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='Per-sample resolution shifts are retained. No threshold replaces raw native evidence.')
      for p in ('summary.csv','profiles.csv')])
    print(diag,flush=True)
if __name__=='__main__':main()
