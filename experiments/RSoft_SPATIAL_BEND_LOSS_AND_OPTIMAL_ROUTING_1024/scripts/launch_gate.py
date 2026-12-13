"""Audit the actually launched transverse field, not just the requested .ind."""
from xt_native import execute_aux
from postbeam import *
from beam import make
import re

def encoding(raw,style):
    raw=raw.decode()
    start=raw.index('launch_field 1\n')
    top,body=raw[:start],raw[start:]
    g=re.search('launch_field 1\\n([\\s\\S]*?)end launch_field',body)
    launch=g[1]
    if 'odd' in style:launch=launch.replace('basis0.dat','basis1.dat')
    if 'free' in style:launch=launch.replace('launch_pathway = 1','launch_pathway = 0')
    if 'auto' in style:launch+='\tlaunch_file_auto = 0\n'
    if 'basic' in style:launch=launch.replace('LAUNCH_FILE','LAUNCH_WGMODE').replace('\tlaunch_file = basis0.dat\n','')
    if 'gauss' in style:launch='\tlaunch_pathway = 0\n\tlaunch_type = LAUNCH_GAUSSIAN\n\tlaunch_width = 2\n\tlaunch_height = 2\n'
    body=body.replace(g[1],launch,1)
    if 'dict' in style or 'both' in style:
        top=launch.replace('\t','')+'\n'+top
        if 'dict' in style:body=body[body.index('end launch_field')+len('end launch_field'):]
    commands=[]
    if 'cmd' in style:
        commands=[s.strip().replace(' = ','=') for s in launch.splitlines() if s.strip()]
    return (top+body).encode(),commands

def test():
    data=[];seq=[[20.,0.,0.]]
    for style in ['standard','odd','basic','gauss','dict','dict_odd','both','free','free_auto','cmd','cmd_odd','dict_free_auto']:
        mat,args=encoding(make(seq,lead=0,slice_step=10),style)
        d,r=execute_aux(style,mat,dict(style=style),args=[*args,'slice_output_individual=OUTPUT_AMP_PHASE_3D','monitor_step_size=.5'],
                   expected=['out.mon','out.000'],label='launch_verify')
        if r['success']:
            a=read_monitor(d)
            o=project(d/'out.000')
            entry=dict(style=style,monitor0=a[0,1],monitor1=a[0,3],monitor2=a[0,4],field0=o['file_fund']/o['file_window'],
                    field1=o['file_oddX']/o['file_window'],field2=o['file_oddY']/o['file_window'],sha=sha(d/'out.000'))
            data.append(entry)
            print(style,entry['field0'],entry['field1'],entry['monitor0'],entry['sha'][:10],flush=True)
        else:print(style,'failed',r['errors'][:2],flush=True)
        cwrite(CV/'excitation_tests.csv',data)
if __name__=='__main__':test()

