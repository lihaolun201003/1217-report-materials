"""Annular slab approximated by linearly tapered RSoft segments.

Frames have circle center to the right of the observed near branch. z can be
absolute or local as long as xc, zc and the longitudinal bounds share the frame.
"""
from math import sqrt,ceil,hypot
def edges(xc,zc,z,radius=15000.,width=7.):
    h=width*.5
    return (xc-sqrt((radius+h)**2-(z-zc)**2),xc-sqrt((radius-h)**2-(z-zc)**2))
def polyarc(first,xc,zc,zmin,zmax,active=True,y=0.,radius=15000.,width=7.,tol_um=.002):
    """Return (ASCII block, next segment number, error diagnostics).

    zmin/zmax delimit the active run, including margin outside the x box.
    These are not the source and output planes unless the branch spans both.
    tol_um bounds the x-coordinate error, tighter than the normal tolerance.
    """
    assert first>=1 and width>0 and zmin<zmax and 0<tol_um<1
    assert max(abs(zmin-zc),abs(zmax-zc))<radius-width/2
    records=[]
    def chord(a,b):
        q=max(abs(a-zc),abs(b-zc))
        curvature=max(u*u/((u*u-q*q)**1.5)for u in (radius-width/2,radius+width/2))
        err=(b-a)**2*curvature/8.
        if err>tol_um:
            h=(a+b)*.5;chord(a,h);chord(h,b);return
        p0,p1=[edges(xc,zc,z,radius,width)for z in (a,b)]
        assert all(t[1]>t[0]for t in (p0,p1))
        mid=edges(xc,zc,(a+b)/2,radius,width)
        measured=max(abs(.5*(p0[k]+p1[k])-mid[k])for k in (0,1))
        assert measured<err+1.e-8
        records.append((a,b,p0,p1,err,measured))
    chord(float(zmin),float(zmax))
    lines=[]
    for i,(a,b,p0,p1,err,xerr)in enumerate(records,first):
        lines.append('segment '+str(i))
        for prefix,z,(u,v)in (('begin',a,p0),('end',b,p1)):
            for k,value in [('x',(u+v)*.5),('y',y),('z',z),('width',v-u)]:
                lines.append(f'\t{prefix}.{k} = {value:.12f}')
        if not active:lines.append('\tprofile_type = PROF_INACTIVE')
        lines+=['end segment','']
    info=dict(first=first,last=first+len(records)-1,count=len(records),xc=xc,zc=zc,radius=radius,
      nominal_width=width,z_min=zmin,z_max=zmax,tolerance_um=tol_um,peak_x_error_bound_um=max(v[4]for v in records),
      peak_midpoint_x_error_um=max(v[5]for v in records),min_dz_um=min(v[1]-v[0]for v in records),max_dz_um=max(v[1]-v[0]for v in records))
    return '\n'.join(lines),first+len(records),info

