"""Optional future evidence must be a file-backed record.
No supplemental records are necessary to reproduce the research snapshot.
Nothing from the historical publisher can force a pass or a fail."""
from paths_xt import *
def read_proofs(name,book):
    p=WORK/name
    if not p.is_file():return []
    data=json.loads(tracked(p,book))
    require(isinstance(data,list),'evidence list')
    results=[]
    for item in data:
        require(set(item)=={'path','sha256'} and re.fullmatch('[0-9a-f]{64}',item['sha256']),'linked proof')
        path=resolve(item['path'])
        record=json.loads(tracked(path,book,item['sha256']))
        require(isinstance(record.get('measurements'),dict) and record['measurements'],'input files for evidence')
        for f,h in record['measurements'].items():
            require(re.fullmatch('[0-9a-f]{64}',h),'digest')
            if f in book:require(book[f]['sha256']==h,'evidence digest')
            else:tracked(resolve(f),book,h)
        require(isinstance(record.get('derived'),dict) and record.get('procedure'),'documented calculation')
        results.append((rel(path),record['derived']))
    return results
def terminals(book):
    out=[]
    for path,item in read_proofs('additional_evidence.json',book):
        require(item.get('layer') in ['native','model'] and 'board' in item,'evidence layer')
        require(item.get('origin') is None and item.get('accepted') is None,'no inherited acceptance')
        out.append(dict(item,origin=path))
    return out
def controls(book):
    out={}
    for path,r in read_proofs('crossing_controls.json',book):
        k='|'.join([r['key'],r['port'],r['mode']])
        require(k not in out,'one independent control record per cell')
        out[k]=r['controls']
    return out

