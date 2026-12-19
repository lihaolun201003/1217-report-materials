"""Optional Cartesian domain checks for the signed 450 µm transition."""
from bpm_plan import *
from restore_native import parity_cfg
def make():
    manifest=[];tests=[]
    index={r['name']:r for r in cread(P/'45_cartesian450_index.csv') if r['tier']=='LAB125'}
    for j,(tier,pad,bc,pml) in enumerate([
        ('LAB125wide',30,'BC_STBC',0),('LAB125ftbc',24,'BC_FTBC',0),
        ('LAB125pml5',24,'BC_PML',5.),('LAB125pml75',24,'BC_PML',7.5)]):
        for i,name in enumerate(['V450_plus_A','V450_plus_D','V450_minus_D']):
            info=index[name];as_ref=name.endswith('_A')
            path=R/info['cwd']/'design.ind'
            assert sha(path)==info['design_sha256']
            prev=path.read_text(encoding='ascii');doc=prev
            direction='minus' if 'minus' in name else 'plus'
            sign=-1 if direction=='minus' else 1
            settings=dict(boundary_min=min(0,sign*450 if not as_ref else 0)-pad,
                 boundary_max=max(0,sign*450 if not as_ref else 0)+pad,boundary_min_y=-pad,boundary_max_y=pad,bc_type=bc)
            for k,v in settings.items():
                doc,hits=re.subn('(?m)^'+k+r' = [^\n]+$',k+' = '+str(v),doc)
                assert hits==1
            if pml:
                doc=doc.replace('bc_type = BC_PML',f'bc_type = BC_PML\npml_width_x = {pml}\npml_width_y = {pml}')
            assert doc.split('segment 1',1)[1]==prev.split('segment 1',1)[1]
            cfg=parity_cfg(dict(height_um=sign*450,shape='straight' if as_ref else 'bend',study='O2_450',bc=bc),doc)
            if pml:cfg.update(pml_width_x=pml,pml_width_y=pml)
            assert cfg['dx']==.125 and cfg['pad']==pad and cfg['dz']==1
            raw=dict(design=doc,args=['monitor_step_size=1.0'],expected=['out.mon','out.fld'],settings=cfg)
            item=normal_case(P,'vertical',name,tier,[],61+j*2+i*.013,as_ref=as_ref,
                refid=None if as_ref else ref,raw=raw,ram=160 if as_ref else 390,details=dict(
                    source_sha256=sha(path),source=str(path),direction=direction,study='Cartesian aperture and boundary'))
            item.update(group='cartesian450',limit=2,timeout=108000)
            if as_ref:ref=item['id']
            tests.append(dict(job=item['id'],paired_original=info['id'],tier=tier,half_margin_um=pad,bc=bc,pml_width_um=pml,
                              unchanged_geometry=True,unchanged_monitors=True))
            manifest.append(item)
    cwrite(P/'cartesian_boundary_design.csv',tests)
    assert len(manifest)==12
    archive_panel(P,'62_signed_boundary',manifest)
    f=P/'62_signed_boundary.pending.jsonl'
    if f.is_file() and '--activate' in sys.argv:f.replace(P/'62_signed_boundary.queue.jsonl')
if __name__=='__main__':make()
