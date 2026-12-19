"""Additional one-factor checks after the initial gain window changed by over one dB."""
from board_base import *
import counter_decks
def submit_extended(batch,jobs):
    for label,script,args,expected,res in jobs:
        assert res['group']=='femsim_oh' and res['limit']==1
        res['priority']=18
    return feed(batch,jobs)
if __name__=='__main__':
    extra=[('ML',387,.25,35.,2340),('FW',387,.20,28.,2710),('FL',387,.20,35.,3550)]
    counter_decks.feed=submit_extended
    counter_decks.build('counter_extended',extra)
    print(feed('extended_odd_post',[
       ('apply_oh_'+name,'fem_sections.py',['oh_'+name],['checks.json','sections.csv','hybrid.csv','modes.csv','operators.npz','diagnostics.csv'],
        dict(priority=9.3,lane='post',ram=610,deps=['board_oh_'+name,'board_reverse'])) for name,*_ in extra]))
