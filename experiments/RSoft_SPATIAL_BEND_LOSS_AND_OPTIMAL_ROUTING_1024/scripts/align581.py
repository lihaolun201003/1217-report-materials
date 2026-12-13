"""Launch readback on the actual displaced and tilted input section."""
from curve581 import *
def form(raw,how='auto'):
    if how=='old':return raw
    g=re.search(rb'segment 1\s+begin.x = ([-.\d]+)',raw)
    a=re.search(rb'arc_iangle = ([-.\d]+)',raw)
    x=float(g[1]);phi=float(a[1]) if a else 0.
    y=b'launch_align_file = 1\n'+raw
    if how=='auto':return y
    if how=='manual':return (f'launch_position = {x:.14g}\nlaunch_angle = {phi:.14g}\n'.encode()+y)
    if how=='center':
        def shift(s):
            return s[1]+('%.12f'%(float(s[2])-x)).encode()
        return re.sub(rb'((?:begin|end)\.x = )([-.\d]+)',shift,raw)
    raise ValueError(how)
def test():
    res=[]
    for how,tilt in [('auto',True),('old',True),('manual',True),('center',True),('auto',False)]:
        raw,L=design('a',True,True,.25,.35,tilt,26)
        code=form(raw,how)
        d,m=execute_aux('e581_port_'+how,code,dict(how=how,tilt=tilt),args=['domain_max=1.4','monitor_step_size=.35'],label='bpm_align')
        assert m['success']
        t=read_monitor(d)
        assert t[-1,0]<2 and t[0,0]==0
        res.append(dict(how=how,tilt=tilt,input0=t[0,1],input1=t[0,3],total=t[0,2],end=t[-1,1],launch_ok=t[0,1]>.9995,
            design_sha=sha(d/'design.ind'),monitor_sha=sha(d/'out.mon'),path=d.relative_to(S).as_posix()))
        cwrite(OUT/'alignment_gate.csv',res)
        print(how,tilt,*t[0,1:4],flush=True)
if __name__=='__main__':test()

