"""Assemble the six production board selections in their stated order."""
import shutil
from screen import SCHEMES,OUT,L,sha
import json
import os

def assemble():
    dest=L/"board_proximity_events.csv"
    tmp=dest.with_suffix(".assembling")
    with tmp.open("wb") as f:
        for index,name in enumerate(SCHEMES):
            path=OUT/(name+".csv")
            record=json.loads((OUT/(name+".json")).read_text())
            if sha(path)!=record["events_sha256"]:raise ValueError(path)
            with path.open("rb") as source:
                head=source.readline()
                if index==0:
                    header=head
                    f.write(header)
                elif head!=header:raise ValueError("inconsistent schema")
                shutil.copyfileobj(source,f)
    os.replace(tmp,dest)
    return sha(dest)

if __name__=="__main__":print(assemble())

