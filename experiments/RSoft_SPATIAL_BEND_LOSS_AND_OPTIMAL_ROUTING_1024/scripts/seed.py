"""Short exact-file checks before the full corrected campaign."""
from native_controls import *
from field import vertical
from postbeam import compare
def plan():
    return [j for t in ['M','C','F','U'] for j in [
        job('A_seed',vertical(50),t,ref=True,kind='reference'),
        job('V50',vertical(50),t,kind='anchor')]]
if __name__=='__main__':
    a=plan()
    serial(a,'beam_seed',slot=11,solver_cap=10)
    for s,b in zip(a[::2],a[1::2]):
        if not complete(b) or not complete(s):continue
        q=compare(complete(b),complete(s),100,b['settings']['length_um'],b['settings']['dz'])
        print(b['tier'],q['input_fund'],q['fund_db'],q['guided_db'],flush=True)

