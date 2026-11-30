"""Configure native FullWAVE overlap and flux monitor planes."""
import math
from crossing import fdtd_cross
from convergence_runs import symbols


def fdtd_design(a,g,pad,ypad,pml,stop,distances,pair,modal,separate,incident_modes=False):
    source=fdtd_cross(a,g,pad,pair)
    source=source.split(b"time_monitor ",1)[0].rstrip()
    source=symbols(source,{"boundary_min_y":-ypad,"boundary_max_y":ypad,
                          "fdtd_pml_width_x":pml,"fdtd_pml_width_y":pml,"fdtd_pml_width_z":pml,
                          "fdtd_stop_time":stop,"fdtd_monitor_time":.262})
    a_r=math.radians(a)
    u,v=math.sin(a_r),math.cos(a_r)
    blocks=[]
    start=3 if pair else 2
    for distance in distances:
        for name,(x,z,phi) in {
            "through":(0,distance,0),"cross_plus":(u*distance,v*distance,a),
            "cross_minus":(-u*distance,-v*distance,a+180),"reflect":(0,-distance,180),
            "input":(0,-distance,0),
        }.items():
            masks=(1024,128) if separate else (1152,)
            for mask in masks:
                i=start+len(blocks)
                blocks.append(f"time_monitor {i}\n\tprofile_type = PROF_INACTIVE\n\ttype = TIMEMON_EXTENDED\n"
                              f"\ttimeaverage = 2\n\tmonitoroutputmask = {mask}\n\tphi = {phi:.10f}\n"
                              f"\tbegin.x = {x:.10f}\n\tbegin.y = 0\n\tbegin.z = {z:.10f}\n"
                              "\tbegin.width = 16\n\tbegin.height = 16\nend time_monitor")
    if modal:
        distance=distances[len(distances)//2]
        positions=[(0,distance,0),(u*distance,v*distance,a),(-u*distance,-v*distance,a+180)]
        if incident_modes:
            positions.extend(((0,-distance,0),(0,-distance,180)))
        for x,z,phi in positions:
            for index in range(6):
                i=start+len(blocks)
                blocks.append(f"time_monitor {i}\n\tprofile_type = PROF_INACTIVE\n\ttype = TIMEMON_EXTENDED\n"
                              f"\ttimeaverage = 2\n\tmonitoroutputmask = 1024\n\tphi = {phi:.10f}\n"
                              f"\toverlap_type = 1\n\tmonitor_file = mode_ey.m{index:02d}\n"
                              f"\tbegin.x = {x:.10f}\n\tbegin.y = 0\n\tbegin.z = {z:.10f}\n"
                              "\tbegin.width = 16\n\tbegin.height = 16\nend time_monitor")
    return source+b"\n\n"+"\n\n".join(blocks).encode("ascii")+b"\n"

