"""Power balance at the internal polarization-sensitive station on 897 F."""
from symmetry import *
TARGET='1047088e67868a073437'
SEG=HC/'traces'
def traces(final=False):
    SEG.mkdir(exist_ok=True,parents=True)
    rows=[];out=[]
    for tier in ('M','U'):
        native=[]
        for pol in ['X','Y']:
            t='semi'+pol+('U' if tier=='U' else '')
            label=BASE if tier=='M' else LAB
            a=read_case(TARGET,t,label)
            if a is None:break
            d,ref,metric,cfg=a
            mr=read_monitor(ref);m=read_monitor(d);rr=mr[np.searchsorted(mr[:,0],m[:,0])]
            assert np.array_equal(m[:,0],rr[:,0])
            native.append((m,rr,d,ref,get(TARGET,t,label)['a']['sequence']))
        if len(native)<2:
            if final:raise ValueError(tier)
            continue
        (x,u,dx,drx,seq),(y,v,dy,dry,seq2)=native
        assert seq==seq2 and np.array_equal(x[:,0],y[:,0])
        station=x[:,0];bounds=100+np.cumsum([0]+[w[0] for w in seq])
        lx=db(powers(x),powers(u));ly=db(powers(y),powers(v));diff=ly-lx
        # Same simultaneous incident power. Raw modal balance is linear.
        inc=np.array([x[0,1],y[0,1],x[0,2],y[0,2]])
        assert max(abs(inc-1))<1e-6
        fund=y[:,1]-x[:,1];ox=y[:,3]-x[:,3];oy=y[:,4]-x[:,4]
        win=y[:,2]-x[:,2];guide=powers(y)[:,1]-powers(x)[:,1]
        assert max(abs(fund+ox+oy-guide))<1.e-12
        i=np.argmax(abs(diff[:,0]));seg=np.searchsorted(bounds,station[i],side='right')-1
        f=SEG/(tier+'_897.npz')
        np.savez_compressed(f,semiX=x,refX=u,semiY=y,refY=v,matched_loss_delta=diff,bounds=bounds,sequence=seq)
        for key,j in [('internal_peak',i),('output',len(x)-1)]:
            rows.append(dict(tier=tier,at=key,station_um=station[j],arc_station_um=station[j]-100.,fund_db=diff[j,0],guided_db=diff[j,1],
                  window_db=diff[j,2],delta_P0=fund[j],delta_Px=ox[j],delta_Py=oy[j],delta_Pg=guide[j],delta_Pwin=win[j],
                  X_P0=x[j,1],Y_P0=y[j,1],X_Py=x[j,4],Y_Py=y[j,4],odd_cancel_ratio=-(oy[j]+ox[j])/fund[j] if abs(fund[j])>1.e-9 else None,
                  segment_1based=seg+1 if key=='internal_peak' else 'lead',segment_start_um=bounds[seg] if key=='internal_peak' else bounds[-1],
                  source_sha256=sha(f),data_file=f.name,monitor_X=sha(dx/'out.mon'),monitor_Y=sha(dy/'out.mon'),
                  ref_X=sha(drx/'out.mon'),ref_Y=sha(dry/'out.mon')))
            print(key,tier,station[j],np.round(diff[j],7),np.round([fund[j],ox[j],oy[j],guide[j],win[j]],7))
        for j in sorted(set(range(0,len(x),int(4/(station[1]-station[0]))))|{i,len(x)-1}):
            out.append(dict(tier=tier,z_um=station[j],s_mm=(station[j]-100.)/1000.,fund_mdB=diff[j,0]*1.e3,guided_mdB=diff[j,1]*1.e3,
                P0_y_minus_x=fund[j],Podd_y_minus_x=ox[j]+oy[j],Pguided_y_minus_x=guide[j],Pwindow_y_minus_x=win[j],row_1based=j+1))
    if rows:
        cwrite(SEG/'balance.csv',rows);cwrite(SEG/'profile.csv',out)
    if final:assert len(rows)==4
if __name__=='__main__':traces('--final' in sys.argv)
