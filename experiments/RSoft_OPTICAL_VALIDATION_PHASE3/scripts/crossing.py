"""RSoft geometry templates for bounded local crossings."""
import math
from run_rsoft import base, bpm_design, render, segment


def bpm_cross(angle, grid, step, pad, present, vertical_gap, wide=False):
    extent = 26
    length = 2*extent/math.tan(math.radians(angle))
    design = bpm_design(grid, step, pad, length=length, project=True)
    head = design.decode("ascii")
    if wide:
        head = head.replace("pade_order = 1", "pade_order = 2\npade_form = PADE_DIRECT")
        head = head.replace("pade_order_denominator = 0", "pade_order_denominator = 2")
    if vertical_gap:
        height = vertical_gap+pad
        head = head.replace(f"boundary_max_y = {pad}", f"boundary_max_y = {height}")
    head = head.replace(f"boundary_min = {-pad}", f"boundary_min = {-extent-pad}")
    head = head.replace(f"boundary_max = {pad}", f"boundary_max = {extent+pad}")
    profile = "PROF_STEPINDEX" if present else "PROF_INACTIVE"
    guide = segment(2,-extent,0,extent,length,f"\tprofile_type = {profile}\n")
    if vertical_gap:
        guide = guide.replace("begin.y = 0",f"begin.y = {vertical_gap}").replace(
            "end.y = 0",f"end.y = {vertical_gap}")
    blocks = [guide, "pathway 2\n\t2\nend pathway"]
    for j in range(3):
        blocks.append(f"monitor {8+j}\n\tpathway = 2\n\tmonitor_type = MONITOR_FILE_POWER\n"
                      f"\tmonitor_file = basis{j}.dat\n\tmonitor_tilt = 1\nend monitor")
    return (head + "\n".join(blocks) + "\n").encode("ascii")


def fdtd_cross(angle, grid, pad, present):
    a = math.radians(angle)
    ux, uz = math.sin(a), math.cos(a)
    r = pad-6
    settings = base("ST_FULLWAVE",grid,-pad,pad,14)
    settings.update(step_size=grid, domain_min=-pad, domain_max=pad,
                    fdtd_stop_time_auto=0, fdtd_stop_time=9*pad,
                    fdtd_time_step_auto=1, fdtd_monitor_time_auto=0, fdtd_monitor_time=0.3275,
                    fdtd_optimize_warned=1, fdtd_stop_auto=0, polarization=1)
    blocks = [segment(1,0,-pad-3,0,pad+3,"\textended = 1\n")]
    if present:
        ext = (pad+3)/max(ux,uz)
        blocks.append(segment(2,-ext*ux,-ext*uz,ext*ux,ext*uz,
                              "\textended = 1\n\tposition_taper = TAPER_LINEAR\n"))
    blocks += ["pathway 1\n\t1\nend pathway",
               "launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = LAUNCH_WGMODE\n"
               f"\tlaunch_position_z = {-pad+4}\nend launch_field"]
    for i,(x,z,phi) in enumerate(((0,r,0),(r*ux,r*uz,angle),
                                  (-r*ux,-r*uz,angle+180),(0,-r,180)),3 if present else 2):
        blocks.append(f"time_monitor {i}\n\tprofile_type = PROF_INACTIVE\n"
                      "\ttype = TIMEMON_EXTENDED\n\ttimeaverage = 2\n"
                      f"\tmonitoroutputmask = 1152\n\tphi = {phi}\n"
                      f"\tbegin.x = {x:.10f}\n\tbegin.y = 0\n\tbegin.z = {z:.10f}\n"
                      "\tbegin.width = 18\n\tbegin.height = 18\nend time_monitor")
    return render(settings, blocks)
