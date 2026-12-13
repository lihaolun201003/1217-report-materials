"""Use the .ind key from the Save Settings / Advanced Options toggle.
Keep result validity separate from a post-compute failed process exit."""
from fem_validation import check
from xt_native import *

def calc(name='double',dx=0.,dy=0.,h=.35,pad=21.,n=6,tol=None,m=None,order=1,reserve=.45,extra=None,win=False):
    if m is None:m=n
    cores=1 if dx==dy==0 else 2
    data=dict(dx=dx,dy=dy,grid=h,pad=pad,cores=cores,vector=2,nev=n,output=m,order=order,tol=tol,double=True,reserve_GiB=reserve)
    guide=fullvector(dx,dy,h,pad,cores).decode().replace('fem_nev = 8',f'fem_nev = {n}').replace('fem_nev_output = 8',f'fem_nev_output = {m}')
    opt=dict(fem_float=0)
    if tol is not None:opt['neff_tol']=tol
    if order!=1:opt['fem_order']=order
    opt.update(extra or {})
    deck=(attrs(opt)+'\n'+guide).encode()
    expected=['out.nef']+[f'out_{pol}.m{i:02d}' for i in range(m) for pol in ('ex','ey')]
    if win:
        from fem_cli import launch_control
        return launch_control(False,dict(name=name,settings=data,solver=FEM.name,solver_sha256=sha(FEM),design_sha256=sha(deck),expected=expected),deck)
    d,r=execute_aux(name,deck,data,exe=FEM,expected=expected,label='fem_precision')
    print(d.relative_to(S).as_posix(),r['rc'],r['rss_max'],r['errors'][:1],flush=True)
    if (d/'out.nef').exists():
        print((d/'out.nef').read_text().strip(),flush=True)
        try:print('verified',check(d)['verified_fields'],flush=True)
        except Exception as e:print('check',repr(e),flush=True)
    return d,r

if __name__=='__main__':
    if '--pilot' in sys.argv:
        calc()
        calc('double_tight',tol=1e-11)

    if '--pairs' in sys.argv or '--win' in sys.argv:
        win='--win' in sys.argv
        dx,dy=map(float,cases()['178_391']['path'][0][:2]);assert abs(dy-50.)<1e-10
        for name,off,sep,h,pad,reserve in [
            ('178_C',dx,50.,.35,21.,.50),('axial_C',0.,50.,.35,21.,.50),
            ('positive_C',0.,27.,.35,21.,.48),('178_W',dx,50.,.35,28.,.63),
            ('178_M',dx,50.,.25,24.,.92),('axial_M',0.,50.,.25,24.,.86),
            ('178_MW',dx,50.,.25,28.,1.05)]:
            calc(name,off,sep,h,pad,n=12,tol=1e-11,reserve=reserve,win=win)

