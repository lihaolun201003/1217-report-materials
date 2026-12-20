"""Restricted robustness checks. No new device survey. All differences use the
same source index and the same destination index. An angle is not a route."""
from sources import *
import board
import bridge
def ingress_699(near):
    """Use the measured modal weights at the last recorded entrance to event 542.
    Conditional passive local inequality only. Unmeasured field outside window,
    interactions between cuts, and all downstream propagation are outside scope."""
    t=src('mode699',"board='G4' AND event=542 AND plane='before' AND path='joint'")
    assert len(t)>0
    w=near['near_beam_pairs'].set_index('label').loc['G4_542_F']
    v=board.readstage('g4_event_terms','source=699 AND event=542').iloc[0]
    require(v.receiver==16 and bool(w.local_screen),'G4 entrance identity')
    out=[]
    for a in t.itertuples():
        odd=a.odd_x_power+a.odd_y_power
        require(abs(a.fund_power+odd-a.guided_power)<1e-6 and abs(a.window_power-a.guided_power-a.residual_window_power)<1e-6,'window')
        for k,p in [('BeamPROP',w.terminal_power),('split_step',v.p_local)]:
            for kind,other in [('guided',odd),('window',odd+max(0.,a.residual_window_power))]:
                e=a.fund_power*p
                lo=max(np.sqrt(e)-np.sqrt(other),0.)**2
                hi=min(a.fund_power+other,(np.sqrt(e)+np.sqrt(other))**2)
                out.append(dict(board='G4',source=699,receiver=16,event=542,level=a.tier,entry=a.station_um,
                    before_event_um=v.station_um-a.station_um,operator=k,uncertain=kind,P0=a.fund_power,Podd=odd,other=other,
                    local_unit_fund_db=db(p),scaled_fund_db=db(e),passive_min_db=db(lo),passive_max_db=db(hi)))
    return pd.DataFrame(out)
def o2_changes():
    x=board.readstage('board_change_by_receiver',"method='sem_1'").set_index('receiver')
    with np.load(DBDIR/'Z1778.npz') as a,np.load(DBDIR/'O2.npz') as b:
        A,B=a['sem_1pct_power'],b['sem_1pct_power'];m=a['sem_mask']
        require(np.array_equal(m,b['sem_mask']) and np.array_equal(m,board.OFF),'common pressure coverage')
        H=a['same_no_counter_mask']
        require(np.array_equal(H,b['same_no_counter_mask']) and np.array_equal(H,m & (a['counter_count']==0)&(b['counter_count']==0)),'counter footprint')
        D=np.where(m,B-A,0.)
        prior=np.sum(A,axis=0,where=m);after=np.sum(B,axis=0,where=m)
        old=np.sum(A,axis=0,where=H);new=np.sum(B,axis=0,where=H)
        up=np.argmax(D,axis=0);down=np.argmin(D,axis=0)
        i=np.arange(len(A))
        KA=a['counter_count'];KB=b['counter_count'];LA=a['coprop_count'];LB=b['coprop_count']
        j=B.copy();j[~m]=-np.inf;lead=j.argmax(axis=0)
        p=A.copy();p[~m]=-np.inf;initial=p.argmax(axis=0)
        vv=dba(after)-dba(prior)
        require(np.max(abs(x.sort_index().change_db.to_numpy()-vv))<1.e-8,'paired delta')
        return pd.DataFrame(dict(receiver=i+1,old_db=dba(prior),new_db=dba(after),change_db=vv,
            old_source=initial+1,new_source=lead+1,prior_pair_db=dba(A[initial,i]),new_pair_db=dba(B[lead,i]),
            new_share=B[lead,i]/after,new_counter=KB[lead,i],new_co=LB[lead,i],
            largest_increment_source=np.where(D[up,i]>0,up+1,np.nan),linear_increment=D[up,i],
            increment_counter=KB[up,i],increment_co=LB[up,i],largest_decrement_source=np.where(D[down,i]<0,down+1,np.nan),linear_decrement=D[down,i],
            decrement_counter=KA[down,i],decrement_co=LA[down,i],noncounter_before_db=dba(old),noncounter_after_db=dba(new),
            noncounter_difference_db=dba(new)-dba(old)))
def board_rollup():
    t=board.readstage('g4_event_terms')
    c=board.readstage('g4_projected')
    v=board.readstage('board_summary')
    records=[]
    def add(k,value,u,scope):records.append(dict(metric=k,value=value,unit=u,scope=scope))
    add('strong_share',t[t.model=='split_step'].p_local.sum()/t.p_local.sum(),'ratio','G4 modeled crossing power only')
    add('strong_events',t[t.model=='split_step'].event.nunique(),'count','G4 distinct events')
    add('p3_count',(t.original_branch=='P3').sum(),'count','G4 directions aligned')
    add('p4_count',(t.original_branch=='P4').sum(),'count','G4 directions opposite')
    add('repeated_pairs',sum(t.groupby(['source','receiver']).size()>1),'count','G4 ordered pairs with more than one crossing')
    add('max_mesh_db',c.grid_delta_db.abs().max(),'dB','G4 strong local scalar')
    add('min_margin_db',c.min_margin_both.min(),'dB','G4 strong local scalar')
    add('checked_geometry_count',c.shape_id.nunique(),'count','G4 strong modal geometry')
    add('two_inputs_share_743',t[(t.receiver==743)&(t.source.isin([591,723]))].p_local.sum()/t[t.receiver==743].p_local.sum(),'ratio','G4 crossing only')
    h=src('cluster',"board='O2' and level='h28w'")
    add('cluster_count',len(h),'count','O2 multiple local couplers')
    add('max_cluster_difference',h.all_multi_minus_pair_db.abs().max(),'dB','O2 h28w model only')
    add('cluster_max_n',h.n_neighbours.max(),'count','O2 model only')
    for k in ['G4','Z2177','Z1778','O2']:
        row=v[(v.board==k)&(v.method=='combined')].iloc[0]
        if row.complete:
            add(k+'_max_percent',100.*float(lin(row.max_rx_db)),'%','conditional combined power')
    return pd.DataFrame(records)
def examine(cross,near):
    book={}
    straight=bridge.result(book)
    cases=cross['cross_results']
    out=[]
    for v in straight[straight.tier=='F'].itertuples():
        coarse=straight[(straight.tier=='M')&(straight.shape_id==v.shape_id)].iloc[0]
        same=cases[cases.selected & (cases.angle==v.angle) & (cases['mode']=='all') & (cases.port=='P3')]
        for r in same.itertuples():
            out.append(dict(angle=v.angle,model='split_step',prediction_db=v.xt_db,model_grid_change_db=abs(v.xt_db-coarse.xt_db),fullwave_key=r.key,
                     h=r.h,read_db=r.center_db,fw_minus_prediction_db=r.center_db-v.xt_db,comparison='separation and launch windows differ'))
    return dict(check_g4_history=ingress_699(near),check_o2_changes=o2_changes(),check_board_notes=board_rollup(),
         check_straight=straight,check_straight_delta=pd.DataFrame(out),check_files=source_rows(book))

