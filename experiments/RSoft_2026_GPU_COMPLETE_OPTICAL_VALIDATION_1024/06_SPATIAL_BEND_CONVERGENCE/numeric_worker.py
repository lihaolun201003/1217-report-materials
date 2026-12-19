"""In-place queue entry point. The worker versions and authorization are immutable."""
import json,runpy,sys
from pathlib import Path
from prepare_migration import P,sha
sys.dont_write_bytecode=True
def main():
    d=Path.cwd();assert d.is_relative_to(P/'numeric')
    source=P/'quarter/revision_1/numeric_worker.py'
    registration=P/'quarter/revision_2/release.json'
    gate=json.loads(registration.read_text(encoding='utf8'))
    assert sha(source)==gate['v1_sha'] and sha(Path(__file__))==gate['dispatcher_sha']
    selection=gate['jobs'].get(d.name)
    if not selection:
        runpy.run_path(str(source),run_name='__main__')
        return
    assert sha(P/'numeric_worker_v2.py')==gate['v2_sha']
    from numeric_worker_v2 import execute
    execute(selection,d,gate,sha(registration))
if __name__=='__main__':main()
