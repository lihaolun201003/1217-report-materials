"""Independent XZ width/edge checks on published index maps.

Use the same geometric strip on each projection, away from the other guide
and domain boundary. No internal staggered material tensor is inferred.
"""
from p1h_yaw import *
CACHE=Y/'material/width_cache'
def axis_stats(x):
    return dict(cuts=len(x),low_um=np.min(x),p05_um=np.quantile(x,.05),median_um=np.median(x),
        p95_um=np.quantile(x,.95),high_um=np.max(x),range_um=np.ptp(x))
def widths(r,y,path):
    assert sha(path)==r['ipf_sha']
    h=float(r['h'])
    with path.open(encoding='ascii')as f:
        f.readline();f.readline()
        x,z=[np.linspace(float(l[1]),float(l[2]),int(l[0]))for l in (f.readline().split(),f.readline().split())]
        n2=np.loadtxt(f)
    assert n2.shape==(len(x),len(z)) and np.isfinite(n2).all()
    cx,cz=[float(r['requested_'+k+'_fraction'])*h for k in ('x','z')]
    interp_extent=[abs(q-v)<=18.-h/2+1.e-7 for q,v in ((x,cx),(z,cz))]
    axes=np.array([abs(x[1]-x[0]),abs(z[1]-z[0])])
    assert np.max(abs(axes-h))<2.e-6
    # Test the complete padding against the outermost domain node. Do not
    # equate it with continuation of an oblique analytic material strip.
    keep=[np.flatnonzero(abs(q-v)<=18.+1.e-6)for q,v in ((x,cx),(z,cz))]
    lower,upper=[x0[0]for x0 in keep],[x0[-1]for x0 in keep]
    ii,jj=[np.clip(np.arange(len(a)),u,v)for a,u,v in zip((x,z),lower,upper)]
    pad_error=abs(n2-n2[ii[:,None],jj[None,:]])
    pad=(abs(x[:,None]-cx)>18.+1.e-6)|(abs(z[None,:]-cz)>18.+1.e-6)
    denom=1.5065**2-2.25
    contrast=(n2-2.25)/denom
    integral=(n2-2.25)/(round(1.5065**2,5)-2.25)
    inside=interp_extent[0][:,None]&interp_extent[1][None,:]
    angles=[float(r['yaw_deg'])]+([float(r['yaw_deg'])+float(r['angle'])]if r['role']=='pair'else[])
    normals=[np.array([math.cos(math.radians(phi)),-math.sin(math.radians(phi))])for phi in angles]
    s=[n[0]*x[:,None]+n[1]*z[None,:]for n in normals]
    occ=np.min(abs(np.array(s)),axis=0)<3.5
    binary_error=abs(occ-contrast)
    near_fill_error=abs(np.minimum(abs(contrast),abs(1-contrast)))
    # Small differences near oblique edges are expected from quantization.
    # |F-mask|>0.998 conservatively identifies nearly inverted cells.
    edge=dict(x_left=x[lower[0]],x_right=x[upper[0]],z_left=z[lower[1]],z_right=z[upper[1]],
        extension_checked=int(pad.sum()),extension_diff_cells=int(np.count_nonzero(pad_error)),
        extension_max_n2_delta=np.max(pad_error),constant_edge_extension=bool(np.max(pad_error)<1.e-10),
        gross_analytic_flip_pad=int(np.sum((binary_error>.998)&pad)),
        gross_analytic_flip_domain=int(np.sum((binary_error>.998)&~pad)),gross_flip_interior=int(np.sum((binary_error>.998)&inside)),
        interior_fractional_cells=int(np.sum((near_fill_error>float(r['rounding_limit']))&inside)),
        interior_export_um2=float(np.sum(contrast[inside])*np.prod(axes)),
        interior_binary_um2=float(np.sum(occ[inside])*np.prod(axes)),
        left_margin_um=x[lower[0]]-cx+18.,right_margin_um=18.-x[upper[0]]+cx)
    results=[]
    for i,(phi,normal,distance)in enumerate(zip(angles,normals,s)):
        # Integrate along the principal Cartesian axis and project the cell
        # pitches onto the guide normal. Keep complete cuts only.
        axis=int(abs(normal[1])>abs(normal[0])+1.e-10)
        ds=axes[axis]*abs(normal[axis])
        eligible=inside.copy()
        for j,dist in enumerate(s):
            if j!=i:eligible&=abs(dist)>3.5+1.25*h
        window=abs(distance)<=4.4+1.e-9
        enough=(np.min(distance,axis=axis)<-4.4)&(np.max(distance,axis=axis)>4.4)
        valid=enough&np.all(~window|eligible,axis=axis)
        assert np.any(valid),r['id']
        width,physical,step=[np.sum(v*window,axis=axis)[valid]*ds for v in (integral,contrast,occ)]
        assert np.min(width)>0
        results.append(dict(id=r['id'],physical_identity=y['material_identity'],index_map=r['ipf_sha'],
           role=r['role'],h=h,angle=float(r['angle']),yaw_deg=float(r['yaw_deg']),kind=r['kind'],arm=i+1,
           angle_in_lab_deg=phi,integrate_on='xz'[axis],normal_pitch=ds,nominal_um=7.,
           **axis_stats(width),signed_nominal_bias_um=np.median(width)-7.,peak_abs_nominal_bias_um=np.max(abs(width-7.)),
           physical_contrast_median_um=np.median(physical),binary_median_um=np.median(step),
           centered_mask_max_abs_delta_um=np.max(abs(width-step)),**edge))
    return results
def extract(r,y,refresh=False):
    path=ROOT/y['index_dir']/'out.ipf'
    assert r['id']==y['index_task'] and r['role']==y['role'] and float(r['h'])==float(y['h'])
    assert float(y['yaw_deg'])==float(r['yaw_deg'])
    if r['role']=='pair':assert float(y['angle'])==float(r['angle'])
    ident=dict(id=r['id'],summary=uid(dict(r)),key=y['material_identity'],ipf=r['ipf_sha'],code=sha(Path(__file__)))
    f=CACHE/(r['id']+'.json')
    if not refresh and f.is_file():
        k=jread(f)
        if k.get('source')==ident:return k['widths']
    samples=widths(r,y,path)
    save(f,dict(source=ident,widths=samples));return samples
def check():
    ids={v['index_task']:v for v in rows(Y/'material_references_348.csv')}
    obs=[*rows(Y/'zero_index_replay.csv')]
    for f in (Y/'material/read').glob('*/measurements.csv'):
        if (f.parent/'task.json').exists() and jread(f.parent/'task.json')['state']=='COMPLETED':obs.extend(rows(f))
    tab=[x for r in obs if r['id']in ids for x in extract(r,ids[r['id']],True)]
    output(Y/'checked_widths.csv',tab)
    print('Index and material checks',len(tab),'arms',len({x['id']for x in tab}),'grids')
    for r in tab:
        print(r['id'],r['arm'],round(r['median_um'],6),round(r['range_um'],6),r['constant_edge_extension'],r['gross_flip_interior'])
if __name__=='__main__':check()

