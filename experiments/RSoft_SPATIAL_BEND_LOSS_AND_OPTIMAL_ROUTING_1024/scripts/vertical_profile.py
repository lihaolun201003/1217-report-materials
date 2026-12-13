"""Measure lab TAPER_ARC projected and normal widths from BeamPROP index maps."""
from lab import *
from xyz_check import polynomial
from beam import block
import re
R=15000.
HERE=CV/'vertical_sections'
def jog(h):return math.sqrt(R*h-.25*h*h)
def cross(h,f):
    s=jog(h)
    z=100+s*f
    g=s*(f if f<=1 else 2-f)
    x=R-math.sqrt(R**2-g**2)
    c=math.sqrt(1-(g/R)**2)
    return z,(x if f<=1 else h-x),c
def width(h,comp):
    # comp=True is the deliberately over-corrected negative control.
    # The native ARC_FREE deck already measures width normal to the path.
    base=(DECKS/f'{h}_bend.ind').read_text()
    if not comp:return base.encode(),0.
    defs=[];err=0.
    s=jog(h)
    a=np.linspace(0.,s,1501)
    for i in [1,2]:
        w=7./np.sqrt(1.-((a if i==1 else s-a)/R)**2)
        expr,d=polynomial(a,w);err=max(err,d)
        defs.append(block('user_taper '+str(i),dict(type='UF_EXPRESSION',expression=expr,xpoints=4097)))
        token='segment '+str(i+1)+'\n'
        old='\n'+token
        assert base.count(old)==1
        base=base.replace(old,old+f'\tbegin.width = {w[0]:.12f}\n\tend.width = {w[-1]:.12f}\n\twidth_taper = TAPER_USER_{i}\n')
    base=base.replace('\nsegment 1\n','\n'+'\n'.join(defs)+'\nsegment 1\n')
    HERE.mkdir(parents=True,exist_ok=True)
    (HERE/f'V{h}_normal.ind').write_text(base,encoding='ascii',newline='\n')
    return base.encode(),err
def inspect(h,f,comp,run):
    raw,err=width(h,comp)
    z,X,ca=cross(h,f)
    q=.05;w=7.5
    opts=['index_profile=1',f'domain_min={z:.11f}',f'domain_max={z:.11f}','slice_display_mode=DISPLAY_CONTOURMAPXY',
           f'grid_size={q}',f'grid_size_y={q}',f'boundary_min={X-w:.11f}',f'boundary_max={X+w:.11f}',
           f'boundary_min_y={-w}',f'boundary_max_y={w}']
    name='V'+str(h)+'_'+str(f)+'_'+('normal' if comp else 'original')
    desc=dict(height=h,fraction=f,normal=comp,z=z,dx=q)
    if run:
        d,m=execute_aux(name,raw,desc,args=opts,label='vertical_index',expected=['out.ipf'])
    else:
        files=[p for p in (S/'vertical_index'/name).glob('*/attempt-*/execution.json') if jread(p)['design_sha256']==sha(raw) and jread(p)['success'] and jread(p)['args'][-len(opts):]==opts]
        if not files:return
        d=files[-1].parent;m=jread(files[-1])
    assert m['success'] and sha(d/'out.ipf')==m['outputs']['out.ipf'],(d,m['errors'])
    x,y,a,zd=read_field(d/'out.ipf')
    x1,y1=np.meshgrid(x,y)
    ex=(x[-1]-x[0])/(len(x)-1);ey=(y[-1]-y[0])/(len(y)-1)
    u=(a-1.5)/.0065
    cx=(x1*u).sum()/u.sum();cy=(y1*u).sum()/u.sum()
    prx=np.median(u[abs(y)<2].sum(1))*ex
    pry=np.median(u[:,abs(x-X)<2].sum(0))*ey
    xq=7./ca
    data=dict(id='V'+str(h),**desc,z_saved=zd,angle_deg=math.degrees(math.acos(ca)),max_taper_fit_um=err,
       variant='added_secant_negative_control' if comp else 'original_arc',nominal_in_db=not comp,
       expected_x_um=X,observed_x_um=cx,observed_y_um=cy,center_error_um=math.hypot(cx-X,cy),
       projected_width_um=prx,projected_height_um=pry,required_projected_width_um=xq,
       normal_width_um=ca*prx,normal_deficit_um=7-ca*prx,area_um2=u.sum()*ex*ey,index_sha256=sha(d/'out.ipf'),
       deck_sha256=sha(raw),local=d.relative_to(S).as_posix())
    print(name,round(cx-X,8),'width/normal',round(prx,6),round(ca*prx,6),'expected',round(xq,6),flush=True)
    assert data['center_error_um']<.01 and abs(pry-7)<.002 and abs(zd-z)<.1,data
    return data

def main(a):
    rows=[]
    for h in a.heights:
        for comp in [False,True]:
            for f in [.97,.5,1.03,1.5] if h in (50,450,700) else [.97,1.03]:
                r=inspect(h,f,comp,a.run)
                if r:
                    rows.append(r)
                    cwrite(HERE/'index.csv',rows)
                elif a.final:raise AssertionError((h,comp,f))
    if a.final:
        for r in rows:
            # "normal" is a historical flag meaning explicit secant applied.
            target=r['required_projected_width_um'] if r['normal'] else 7.
            assert abs(r['normal_width_um']-target)<.002,r
        print(len(rows),'slices')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--heights',nargs='+',type=int,default=[450,50,700,100,150,200,250,300,350,400])
    p.add_argument('--run',action='store_true');p.add_argument('--final',action='store_true')
    main(p.parse_args())

