"""Probe the release utility's metadata on the small official field state."""
import json
import msvcrt
import subprocess
import shutil
from pathlib import Path

import queue_g as q

ROOT=q.ROOT


def main():
    jobs=sorted((ROOT/"native/official_raw_power1").glob("*/*/result.json"))
    state=next((j.parent/"out.fst" for j in reversed(jobs)
                if json.loads(j.read_text())["success"] and (j.parent/"out.fst").is_file()), None)
    metadata=dict(covered_raw_nodes=False, covered_component_timestamps=False, commands=[])
    target=ROOT/"state_probe"/"relative_paths"
    target.mkdir(parents=True,exist_ok=True)
    if state is None:
        metadata["reason"]="Successful official raw-power run did not produce an out.fst."
        q.save(ROOT/"state_probe.json",metadata)
        return
    launcher=q.INSTALL/"bin/fwmodekit.exe"
    metadata.update(source=state.relative_to(ROOT).as_posix(),source_sha256=q.sha(state),
                    release_utility_sha256=q.sha(launcher))
    design=state.parent/"design.ind"
    shutil.copyfile(state,target/"out.fst")
    shutil.copyfile(design,target/"design.ind")
    specs=[("analyze",["-a","out.fst","design.ind"])]
    specs.extend((c,["-q","-s","-z","2","--prefix",c,c,"out.fst","design.ind"])
                 for c in ("ey","hx"))
    with (q.PHASE/".phase5_queue.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        if q.processes():
            raise RuntimeError("Solver queue occupied")
        for tag,args in specs:
            output=target/f"{tag}.log"
            with output.open("wb") as log:
                try:
                    ran=subprocess.run([str(launcher),*args],cwd=target,stdout=log,
                                       stderr=subprocess.STDOUT,timeout=16,
                                       creationflags=subprocess.CREATE_NO_WINDOW)
                    code=ran.returncode
                except subprocess.TimeoutExpired:
                    code=None
            metadata["commands"].append(dict(args=args,returncode=code,
                                             log=output.relative_to(ROOT).as_posix()))
    metadata["exports"]={x.name:dict(bytes=x.stat().st_size,sha256=q.sha(x),
        first_lines=x.read_text(errors="replace").splitlines()[:5])
        for x in target.iterdir() if x.is_file() and x.name not in {"out.fst","design.ind"}}
    q.save(ROOT/"state_probe.json",metadata)


if __name__=="__main__":
    main()



