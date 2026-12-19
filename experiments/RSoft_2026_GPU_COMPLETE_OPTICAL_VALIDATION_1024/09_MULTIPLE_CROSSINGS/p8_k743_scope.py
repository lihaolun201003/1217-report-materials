"""Second K743 quartet pair preserving geometry and replacing only the local launch scope."""
from p8_common import *
def plan():
    original={j['id']:j for j in map(json.loads,(ROOT/'06_k743.queue.jsonl').read_text().splitlines())}
    jobs=[];records=[]
    for family in ('original','normal'):
        members=[]
        for n in range(4):
            if family=='normal'and n==0:
                members.append('p8_k743_global_original0');continue
            parent='p8_k743_'+family+str(n);source=ROOT.parent/original[parent]['cwd']
            design=(source/'design.ind').read_bytes();old=jread(source/'experiment.json')
            assert sha(design)==old['inputs']['design.ind']
            block=b'launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = LAUNCH_FILE\n\tlaunch_file = basis0.dat\nend launch_field\n'
            assert design.count(block)==1
            updated=b'launch_pathway = 1\nlaunch_type = LAUNCH_FILE\nlaunch_file = basis0.dat\n'+design.replace(block,b'')
            meta={k:v for k,v in old.items()if k not in ('arguments','command_digest','engine','inputs')}
            meta.update(raw_local_role=parent,source_declaration='global_only',old_deck_sha256=sha(design))
            files={p.name:p for p in source.glob('basis*.dat')};assert len(files)==3
            tag='k743_global_'+family+str(n)
            task=native(tag,updated,files,meta,old['arguments'],23.70+(family=='normal')*1.15+n*.01,ram=200,deps=original[parent]['deps'])
            task.update(group='p8_k743_global',limit=2,profile='home',native_threads=1)
            members.append(task['id']);jobs.append(task)
            records.append(dict(id=task['id'],local_variant=parent,old_sha256=sha(design),global_sha256=sha(updated),
                    role=meta['case'],branch_width=family,changed='launch block moved to global scope'))
        jobs.append(after('k743_q_global_'+family,['p8_743.py','reduce',*members],['comparison.json','trace.csv.gz'],19.10,members,ram=140))
    table('phase5_K_743_launch_controls.csv',records)
    emit('10_k743_global',jobs)
if __name__=='__main__':plan()
