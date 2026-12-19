"""RSoft 2026 extension set for P5/6. Generates independent input decks only.
Use --activate to expose the generated files to the common dispatcher.
"""
from bpm_plan import *
from restore_native import parity_cfg
import re

def enabled_index():
    for root in [P,B]:
        for q in sorted(root.glob('*.queue.jsonl')):
            if q.name.startswith(('43_','44_','45_','46_')):continue
            f=q.with_name(q.name.replace('.queue.jsonl','_index.csv'))
            if f.exists():yield from cread(f)
def activate(root,stem,spcs):
    archive_panel(root,stem,spcs)
    f=root/(stem+'.pending.jsonl')
    if '--activate' in sys.argv and f.exists():
        f.replace(root/(stem+'.queue.jsonl'))
def configure():
    ix=list(enabled_index())
    old={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')+cread(NR/'supplement/monitor_pairs.csv')}
    cases={(a['name'],a['tier']) for a in ix if a['is_reference']=='False' and a['category']!='threads'}
    digests={a['design_sha256']:a['id'] for a in ix if a['is_reference']=='False'}
    rulers=defaultdict(list)
    for a in ix:
        if a['is_reference']=='True' and a['category']=='ruler':
            rulers[a['tier']].append((float(a['z_length_um']),a['id']))
    for t in rulers:rulers[t].sort()
    # Both refractive-index linearizations yield exactly the same straight-guide deck.
    assert frame('A',[[35030,0,0]],'law149',True)['design']==frame('A',[[35030,0,0]],'law151',True)['design']
    rulers['law151']=rulers['law149']
    sets=defaultdict(list);aliases=[]
    def add(root,group,n,t,seq,pri,stem='43_focus',extra=None,allow_old=False):
        if (n,t) in cases:return
        if (n,t) in old and not allow_old:return
        txt=frame(n,seq,t)
        deck=digest(txt['design'])
        if deck in digests:
            aliases.append(dict(name=n,tier=t,covered_by=digests[deck],design_sha256=deck));return
        L=txt['settings']['length_um']
        ref=next((k for z,k in rulers[t] if z+1e-8>=L),None)
        if not ref:raise KeyError((n,t,L,rulers[t]))
        extra=extra or {}
        if (n,t) in old:
            extra.update(source_2020_sha=old[n,t]['monitor_sha256'],reason='same-grid 2026 check on critical structure')
        spec=normal_case(root,group,n,t,seq,pri,refid=ref,details=extra,raw=txt)
        sets[root,stem].append(spec);cases.add((n,t));digests[deck]=spec['id']
    def ruler(t,L,pri):
        lead=CC[t].get('lead',100)
        item=normal_case(P,'ruler','extension',t,[[L-2*lead,0,0]],pri,as_ref=True)
        sets[P,'43_focus'].append(item)
        rulers[t].append((L,item['id']))
    ruler('pml',32200,25.6)
    ruler('adi',32200,28.6)
    ruler('direct22',5500,33.85)
    ruler('tbc',32200,31.2)
    db=jread(G/'centerlines.json')
    seq=lambda h:sj.vertical(450) if h=='V450' else db[h]['sequence']
    main=[('V450',0),(h209,1),(h421,2)]
    for h,i in main:
        base=seq(h);L=sum(t[0] for t in base)
        # R fixes the U pitch at the F window, F26 fixes F pitch at the U window.
        # Thus R-F, U-F26, and Z-Zstep isolate dx. R-U and F-F26 isolate width.
        for t,pri in [('M',18.7),('F',22.9),('U',23.3),('R',22.2),('F26',23.2),('Zstep',25.2),
            ('dz025',31.3),('wide',32.5),('ftbc',30.1),('pml',25.8),('pml5',27.25),('pml75',27.3),('pmlWide',27.6),
            ('tbc',31.4),('ports',33.25),('lead50',36.2),('shift',32.35),('semiX',30.6),('semiY',30.65),
            ('adi22',31.65),('adi',31.7),('law149',36.35),('law151',36.4)]:
            add(P,'device',h,t,base,pri+i*.07,allow_old=t in ('M','F','U','R','wide','semiX','semiY','adi'))
        if h=='V450':
            add(P,'device',h,'direct22',base,33.9)
        if h in (h209,h421):
            for t in ('X','Z'):add(P,'device',h,t,base,24.6 if h==h209 else 26.2,allow_old=t=='X' and h==h421)
        # Backward transport with e1'=e1,e2'=-e2,T'=-T in the local, transported basis.
        # For a reversed path T'(s)=-T(L-s), so dT'/ds=(dT/ds)(L-s).
        # Adjacent strips are traversed in reverse with ky sign changed.
        trans={'back':[[l,x,-y] for l,x,y in reversed(base)],
            'rot90':[[l,-y,x] for l,x,y in base],'my':[[l,x,-y] for l,x,y in base],
            'mx':[[l,-x,y] for l,x,y in base]}
        for label,sequence in trans.items():
            if np.array_equal(np.asarray(sequence),np.asarray(base)):continue
            add(P,'axis',label+'_'+h,'M',sequence,28.75+i*.055,extra=dict(transform=label,nominal=h,sequence_original=uid(base),length_um=L))
        if h!='V450':
            add(P,'axis','back_'+h,'F',trans['back'],37.1+i*.055,extra=dict(transform='back',nominal=h,sequence_original=uid(base),length_um=L))
    prev=cread(V/'numerical_convergence.csv')
    for h in dict.fromkeys(a['id'] for a in prev if a['priority']=='True' and a['status']!='converged_tested_grids'):
        if h==h209:continue
        a=seq(h)
        for t in ('X','Z'):
            add(P,'device',h,t,a,41.05+sum(x[0] for x in a)/5000,stem='44_strengthen')
        # One control at the F window and U pitch isolates sign of the largest observed grid transition.
        for t in ('R','F26'):
            if sum(x[0] for x in a)+200<=35800:
                add(P,'device',h,t,a,37.6+sum(x[0] for x in a)/5000,stem='44_strengthen')
    # Two historical F-arm-only U anchors get paired controls and version checks.
    sw={**jread(SW/'initial.json'),**jread(SW/'adaptive.json')}
    for pair in ('sa73f055f7914','s63149b2a8702'):
        for tag in 'EF':
            n=pair+tag;x=sw[n]
            add(B,'sweep',n,'U',x['sequence'],28.8 if tag=='E' else 31.8,stem='43_checks',
               extra=dict(pair=pair,family=tag,source_sha256=uid(x)),allow_old=True)
    # Z1778 and O0 route files are exact byte aliases. Do not duplicate the same path / grid.
    groups=[]
    for board,rid,t,pri in [
        ('Z1778',118,'M',22.5),('Z1778',118,'U',33.8),
        ('Z2177',637,'F',32.1),('Z2177',897,'F',32.2),('Z2188',697,'F',32.3),
        ('O2',610,'F',27.7),('O1',610,'F',29.8),('O0',610,'F',30.7),
        ('O2',610,'U',38.7),('O1',610,'U',38.8)]:
        f=sp.BOARDS[board] if board.startswith('Z') else O/board/'routes_ramp.json'
        path=sp.routes(f)[rid-1]
        a,m=from_geom(board,rid,path,f,sha(f))
        if board=='O0':m['alias']='Z1778'
        add(B,'whole',f'{board}_{rid}',t,a,pri,stem='43_checks',extra=m)
    for (root,stem),spcs in sets.items():
        activate(root,stem,spcs)
    if aliases:cwrite(P/'43_design_aliases.csv',aliases)
    print('exact aliases',aliases)
def cartesian():
    # Recover the exact signs and boundary snapping of each original CAD geometry.
    # No slice exports on added controls, to bound output size.
    specs=[]
    for tier,dx,dz,pri in [('LAB',.0875,1.,26.1),('LAB125',.125,1.,37.4),('LAB125F',.125,.5,53.25),('LAB0875F',.0875,.5,65.1)]:
        refs={}
        for sign in [1,-1]:
            label='plus' if sign==1 else 'minus'
            for isref in [True,False]:
                suffix='straight' if isref else 'bend'
                f=LAB/('450_'+suffix+'.ind') if sign==1 else CV/'symmetry'/('VerticalNegative_450_'+suffix+'.ind')
                text=f.read_text(encoding='ascii')
                text=text.replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
                def symbol(s,v):
                    return re.subn(r'(?m)^'+s+r' = [^\n]+$',s+' = '+str(v),text)
                change={'step_size':dz}
                if dx!=.0875:
                    lo=0 if isref else min(0,450*sign)
                    hi=0 if isref else max(0,450*sign)
                    change.update(grid_size=dx,grid_size_y=dx,boundary_min=lo-24,boundary_max=hi+24,boundary_min_y=-24,boundary_max_y=24)
                for s,v in change.items():
                    text,n=symbol(s,v)
                    assert n==1
                cfg=parity_cfg(dict(height_um=450*sign,shape=suffix,study='O2_450'),text)
                assert abs(cfg['dx']-dx)<1e-9 and math.isclose(cfg['dz'],dz)
                if isref and sign==-1 and text==refs['plus'][0]:
                    refs[label]=refs['plus']
                    continue
                raw=dict(design=text,args=['monitor_step_size='+str(dz)],expected=['out.mon','out.fld'],settings=cfg)
                item=normal_case(P,'vertical','V450_'+label+'_'+('A' if isref else 'D'),tier,[],
                    pri + (.05 if not isref else 0) + (.01 if sign==-1 else 0),as_ref=isref,
                    refid=None if isref else refs[label][1],raw=raw,ram=140 if isref else (485 if dx<.1 else 295),
                    details=dict(source_sha256=sha(f),source=str(f),direction=label,study='O2 signed Cartesian parity and refinement'))
                if isref:refs[label]=(text,item['id'])
                else:item.update(group='cartesian450',limit=2,timeout=108000)
                specs.append(item)
    activate(P,'45_cartesian450',specs)
if __name__=='__main__':
    configure();cartesian()
