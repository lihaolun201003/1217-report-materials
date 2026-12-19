"""Exhibit the exact launch denominator and suffix for the matched intervention prior to any native readout."""
from contact476 import *
def job():
    return ('contact476_values','contact476_values.py',[],['profiles.csv','checkpoints.csv','injection.csv','sources.csv','checks.json','catalog_items.json'],
      dict(lane='post',priority=8.7,ram=220,deps=[f'board_contact476_history_{n}'for n in (24,28,32)]+[f'board_contact476_{k}_setup'for k in ('C','M')]))
def main():
    info=jread(GE/'pair.json');actual=table(GE/'geometry.npz');control=table(GE/'straight.npz')
    files=[Path(__file__),HERE/'contact476.py',HERE/'contact476_setup.py',HERE/'board_base.py',GE/'geometry.npz',GE/'straight.npz',GE/'pair.json',
          GE/'joins.csv',GE/'profile.csv',GE/'selection.csv',GE/'task.json']
    events=cread(GE/'joins.csv');z=actual['z'];ids=[np.argmin(abs(z-float(r['z_um'])))for r in events]
    ids.insert(-1,int(ANCHOR));names=[r['event']for r in events];names.insert(-1,'closest')
    rows=[];points=[];inputs=[];states={}
    for n in [24,28,32]:
        p=JOB/f'contact476_history_{n}';files.extend(p/f for f in ('task.json','states.npz','checkpoints.csv'))
        u=states[n]=table(p/'states.npz')
        assert np.array_equal(u['s_um'],actual['s'])and np.array_equal(u['t_um'],actual['t'])
        f=u['incident'];R=u['receiver_suffix'];power=norm(f,axis=1)**2
        fraction=norm(f[:,1:],axis=1)**2/power
        collection=norm(R,axis=1)**2
        for i in range(len(z)):
            r=dict(board='Z1778',source=476,receiver=455,level=n,z_um=z[i],source_um=actual['s'][i],receiver_um=actual['t'][i],
                gap_um=actual['gap'][i],straight_gap_um=control['gap'][i],receiver_world_z_um=actual['y_world'][i,2],
                straight_world_z_um=control['y_world'][i,2],source_world_z_um=actual['x_world'][i,2],F_power=abs(f[i,0])**2,
                X_power=abs(f[i,1])**2,Y_power=abs(f[i,2])**2,guided_power=power[i],odd_fraction=fraction[i],
                suffix_F=collection[i,0],suffix_X=collection[i,1],suffix_Y=collection[i,2],
                launch_phase_X_deg=np.angle(f[i,1]*f[i,0].conj(),deg=True),launch_phase_Y_deg=np.angle(f[i,2]*f[i,0].conj(),deg=True),
                absolute_valid=False)
            rows.append(r)
            if i in ids:points.append(dict(event=names[ids.index(i)],**r))
    for k in ('C','M'):
        root=path(k,'setup');m=jread(root/'meta.json');u=table(root/'launch.npz');g=u['input_state'];h=m['grid_um']
        files.extend(root/f for f in ('task.json','meta.json','incident.fld','launch.npz'))
        f=states[28]['incident'][0];assert norm(g-f)<1.e-11
        sampled=norm(u['initial_field'])**2*h*h;odd=norm(g[1:])**2;power=norm(g)**2
        assert abs(sampled-power)<1.e-8 and abs(m['odd_fraction']-odd/power)<1.e-10
        for tag in ('live','blank','straight','straight_blank'):
            p=path(k,tag)/'incident.fld';files.append(p)
            assert sha(p)==m['incident_sha']
            inputs.append(dict(board='Z1778',source=476,receiver=455,tier=k,branch=tag,incident_sha=m['incident_sha'],
               real_geometry=not tag.startswith('straight'),passive_material='blank'not in tag,level=28,source_start_um=actual['s'][0],
               power_before_prefix=1.,three_mode_power=power,retained_odd_power=odd,odd_fraction_of_guided=odd/power,reopened_sample_power=sampled,
               launch_has_suffix=False,launch_has_residual=False,launch_is_measured=False,absolute_valid=False))
    cwrite('profiles.csv',rows);cwrite('checkpoints.csv',points);cwrite('injection.csv',inputs)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(samples=len(rows),tiers=['C','M'],launch_model='Isolated h28w propagation to the true source entry. F,X,Y guided projections only.',
       denominator='Odd power divided by F+X+Y power at 139.216382 mm. No suffix in either quantity. The input is neither a hardware measurement nor the complete field.',
       files='Hash equality for all four launches within each mesh. Coefficients agree between both meshes although sampling differs.',
       readout='Column norms squared of the isolated receiver suffix describe the guided fraction for unit F,X,Y at that station. No attenuation or input mixture included.',
       absolute_valid=False))
    jwrite('catalog_items.json',[dict(board='Z1778',section='real_structure',kind='vertical_role_'+n.split('.')[0],name=n,
      units='um, degrees and linear power',scope='Real source prefix ratios, normalized launch intervention and independent receiving suffix.',
      tier='isolated_modal_history',status='PARTIALLY_VALIDATED',notes='Each collection curve is an independent unit-mode calculation, not transfer into the real neighbor.')
      for n in ('profiles.csv','injection.csv','checkpoints.csv')])
    print(inputs[0],flush=True)
if __name__=='__main__':main()
