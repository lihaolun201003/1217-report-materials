"""Package real paired native inputs and exact text monitor rows.

Building requires the local raw data. Verification and materialization use only
the checked-out repository and Python. No simulator executable is packaged.
"""
from common import *
import argparse,zipfile,gzip,io,re
from itertools import islice
from functools import lru_cache
from collections import Counter
NR=ROOT/'03_real_geometry_simulations'
OUT=ROOT/'02_native_rsoft_models'/'paired'
NAMES=['basis0.dat','basis1.dat','basis2.dat']
def digest_basis():return {name:sha(BASIS/name) for name in NAMES}

def endpoints(path,index=None):
    # Grab native rows, including any optical phase columns. Check fixed-width
    # positioning against the actual monitor step and row number downstream.
    with (S/path/'out.mon').open('rb') as f:
        head=[f.readline() for _ in range(5)]
        assert b'TOTAL_POWER' in head[2] and head[2].count(b'FILE_POWER')==3
        base=f.tell();first=f.readline()
        assert float(first.split()[0])==0.
        if index is None:
            f.seek(0,2);end=f.tell()
            f.seek(max(base,end-1024));last=f.read().rstrip().splitlines()[-1]
        else:
            f.seek(base+index*len(first))
            last=f.readline()
            valid=False
            try:valid=len(last.split())==len(first.split()) and float(last.split()[0])>0
            except (ValueError,IndexError):pass
            # Ensure the candidate is the requested zero-based row. This also
            # handles a wider exponent field or a different newline encoding.
            if valid:
                f.seek(base)
                block=f.read(index*len(first))
                valid=block.endswith(b'\n') and block.count(b'\n')==index
            if not valid:
                f.seek(base); last=next(islice(f,index,None))
    result=[v.decode('ascii').strip() for v in (first,last)]
    assert all(len(e.split()) in (5,8) for e in result)
    return result

def encode(r):
    lab='folder' in r
    name,t=r['id'],'lab' if lab else r['tier']
    source,control=[r[k] for k in (['folder','ref_folder'] if lab else ['path','ref_path'])]
    pos=None if lab else int(r['ref_row'])
    a,b=endpoints(source);p,q=endpoints(control,pos)
    x,y=[float(k.split()[0]) for k in (b,q)]
    assert (x==float(r['z_um']) and y==float(r['ref_z_um'])) if lab else x==y==float(r['z_end_um']),(name,t,x,y)
    return dict(id=name,tier=t,source=source,control=control,straight_row=pos,incident=a,exit=b,ref_incident=p,ref_observed=q)

def bank(partial=False):
    dest=S/'partial/decks' if partial else OUT
    dest.mkdir(exist_ok=True,parents=True)
    pairs=cread(NR/'beam_pairs.csv')+cread(NR/'vertical_laboratory.csv')
    settings=digest_basis();rows=[];decks={};inputs={}
    if not partial:
        assert sum('folder' in x for x in pairs)==10
        release=jread(ROOT/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0/release.json')
        assert release['sources']['03_real_geometry_simulations/beam_pairs.csv']==sha(NR/'beam_pairs.csv')
        assert sum(r.get('tier')=='F' for r in pairs)==95 and len(pairs)==619
    for j,r in enumerate(pairs):
        if partial and j>=24 and 'folder' not in r:continue
        row=encode(r)
        rows.append(row)
        for k in ('source','control'):
            key=row[k]
            if key in inputs:continue
            where=S/key
            m=jread(where/'execution.json')
            raw=(where/'design.ind').read_bytes()
            sha0=sha(raw)
            assert m['design_sha256']==sha0 and sha0==m['outputs']['design.ind'] and m['basis_sha256']==settings
            assert m['rc']==0 and not m['errors'] and m['exe'].lower()=='bsimw32.exe'
            assert m['args'][:5]==['-hide','design.ind','prefix=out','wait=0','num_threads=1']
            assert all(re.fullmatch('monitor_step_size=[0-9.]+',s) or s=='slice_output_individual=OUTPUT_AMP_PHASE_3D' for s in m['args'][5:])
            assert not re.search(rb'[\\:]|https?://|(?i:password|token|license)',raw)
            assert b'launch_type = LAUNCH_FILE' in raw and b'launch_field ' not in raw
            assert raw==decks.setdefault(sha0,raw)
            field=next((z for z in ['out.fld','out_ex.fld','out_ey.fld'] if z in m['outputs']),None)
            assert field
            inputs[key]=dict(path=key,role=k,design_sha256=sha0,args=m['args'],solver_sha256=m['solver_sha256'],
                        monitor_sha256=m['outputs']['out.mon'],field=field,field_sha256=m['outputs'][field])
        d=inputs[row['source']]
        assert d['field_sha256']==r['field_sha256'] and d['monitor_sha256']==r.get('monitor_sha256',r.get('mon_sha256'))
        if j%200==0:print(utc(),'record',j,'of',len(pairs),flush=True)
    p=dest/'decks.zip'
    with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for key,raw in sorted(decks.items()):
            info=zipfile.ZipInfo(key+'.ind',date_time=(1980,1,1,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED;info.create_system=0
            z.writestr(info,raw)
    cwrite(dest/'runs.csv',inputs.values())
    from ledger import compressed
    cols=list(rows[0])
    compressed(dest/'endpoints.csv.gz',cols,([r[k] for k in cols] for r in rows))
    jwrite(dest/'contents.json',dict(matched=len(rows),runs=len(inputs),unique_decks=len(decks),
             source='BeamPROP raw project, exact incident and exit rows. Last control row on lab decks, otherwise matched index.',
             basis=settings,sha256={p.name:sha(p) for p in [dest/n for n in ['decks.zip','runs.csv','endpoints.csv.gz']]}))
    return verify(dest)

def read(dest=OUT):
    info=jread(dest/'contents.json')
    for k,h in info['sha256'].items():assert sha(dest/k)==h
    assert info['basis']==digest_basis()
    decks={x['path']:x for x in cread(dest/'runs.csv')}
    with zipfile.ZipFile(dest/'decks.zip','r') as f:
        for name in f.namelist():assert name==sha(f.read(name))+'.ind'
        assert set(f.namelist())=={r['design_sha256']+'.ind' for r in decks.values()}
        assert len(f.namelist())==info['unique_decks']
    with gzip.open(dest/'endpoints.csv.gz','rt',encoding='utf-8-sig') as f:data=list(csv.DictReader(f))
    assert len(data)==info['matched'] and len(decks)==info['runs']
    assert len({(r['id'],r['tier']) for r in data})==len(data)
    return info,decks,data

def verify(dest=OUT):
    info,decks,rows=read(dest)
    cases={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    cases.update({(r['id'],'lab'):r for r in cread(NR/'vertical_laboratory.csv')})
    if dest==OUT:assert len(rows)==len(cases)
    worst=0.;input_min=1.
    def v(line):
        a=np.array(list(map(float,line.split())))
        assert np.isfinite(a).all() and min(a[1:5])>=0
        return np.array([a[0],a[1],a[1]+a[3]+a[4],a[2]])
    for r in rows:
        t=r['tier'];name=r['id']
        leg=cases[name,t]
        a,b,c,d=map(lambda k:v(r[k]),['incident','exit','ref_incident','ref_observed'])
        assert a[0]==c[0]==0 and min(c[1],a[1])>.9999
        input_min=min(input_min,c[1],a[1])
        if t!='lab':assert d[0]==b[0] and int(r['straight_row'])==int(leg['ref_row'])
        y=b[1:]/d[1:]
        if t=='lab':y=y*c[1:]/a[1:]
        discrepancy=max(abs(-10*np.log10(y)-[float(leg[s+'_db']) for s in ['fund','guided','window']]))
        assert discrepancy<1.e-9,(name,t,discrepancy)
        worst=max(worst,discrepancy)
        assert decks[r['source']]['monitor_sha256']==leg.get('monitor_sha256',leg.get('mon_sha256'))
        assert decks[r['source']]['field_sha256']==leg['field_sha256']
        assert decks[r['control']]['role']=='control'
    result=dict(records=len(rows),max_error_db=worst,minimum_launch=input_min,runs=info['runs'],decks=info['unique_decks'])
    print(result)
    return result
def extract(name,tier,dest):
    info,decks,rows=read()
    row,=[r for r in rows if (r['id'],r['tier'])==(name,tier)]
    dest.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(OUT/'decks.zip','r') as z:
        for k in ['source','control']:
            record=decks[row[k]]
            d=dest/k;d.mkdir()
            deck=z.read(record['design_sha256']+'.ind')
            (d/'design.ind').write_bytes(deck)
            for basis in NAMES:shutil.copyfile(BASIS/basis,d/basis)
            jwrite(d/'record.json',record)
            print(k,'bsimw32.exe',*json.loads(record['args']))
    jwrite(dest/'observed.json',row)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--build',action='store_true');p.add_argument('--partial',action='store_true')
    p.add_argument('--extract');p.add_argument('--tier');p.add_argument('--dest',type=Path)
    a=p.parse_args()
    if a.build:bank(a.partial)
    elif a.extract:extract(a.extract,a.tier,a.dest)
    else:verify()

