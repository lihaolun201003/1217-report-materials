"""Join native 5 degree 10 um BeamPROP matched projections after the native queue closes.
Monitors 8/9/10 are projections on the tilted second-guide fundamental and two odd modes.
"""
from collections import defaultdict
import hashlib,json,math
import run_complex as m
def main():
    from pathlib import Path
    groups=defaultdict(dict)
    for f in (m.L/'fem').glob('bpm*_runs/*/*/case.json'):
        c=json.loads(f.read_text());q=f.parent
        if c.get('separation_y_um')!=10 or c.get('XY_angle_deg')!=5:continue
        if not (q/'result.json').exists():continue
        res=json.loads((q/'result.json').read_text())
        if res.get('status')!='completed':continue
        out=(q/'out.mon').read_text().splitlines()
        assert 'FILE_POWER' in out[2] and out[1].split()[-3:]==['2','2','2']
        start=[float(t) for t in out[5].split()]
        end=[float(t) for t in out[-1].split()]
        assert len(end)==11 and start[2]>0 and abs(end[0]-c['propagation_length_um'])<=c['step_um']+1e-6
        key=c['propagation_length_um'],c['grid_um'],c['step_um']
        groups[key][bool(c['present'])]=dict(q=q,values=end,initial=start,sha=hashlib.sha256((q/'out.mon').read_bytes()).hexdigest())
    native={(float(r['length_um']),float(r['grid_um']),float(r['step_um'])):r for r in m.read_csv(m.L/'fem/beam_coupling.csv')}
    tab=m.read_csv(m.L/'vertical_crossing_coupling.csv')
    tab=[r for r in tab if r['case']!='native_5deg_h10_594um']
    candidate=next(r for r in tab if r['case']=='cross_h10_a5_x0')
    scenarios=defaultdict(list)
    for (ll,h,step),pair in sorted(groups.items()):
        assert set(pair)=={False,True},(ll,h,step)
        yes,no=pair[True],pair[False]
        yp,npow=yes['values'],no['values'];yi,ni=yes['initial'],no['initial']
        nr=native[ll,h,step]
        assert math.isclose(float(nr['pair_cross0']),yp[8]) and math.isclose(float(nr['control_cross0']),npow[8])
        scenarios[ll].append(dict(relative_cross0_to_control_through=float(nr['relative_cross0_power']),relative_virtual0_to_control_through=float(nr['relative_control0']),relative_cross3_to_control_through=float(nr['relative_cross3_power']),length_um=ll,dx_um=h,dy_um=h,dz_um=step,port_station_um=yp[0],pair_abs_x00=yp[8],control_abs_x00=npow[8],
            pair_00=yp[8]/yi[2],control_00=npow[8]/ni[2],pair_odd_x=yp[9]/yi[2],pair_odd_y=yp[10]/yi[2],control_odd_x=npow[9]/ni[2],control_odd_y=npow[10]/ni[2],
            initial_total_pair=yi[2],initial_total_control=ni[2],end_total_pair=yp[2],end_total_control=npow[2],
            power_pair_over_control_db=10*math.log10((yp[8]/yi[2])/(npow[8]/ni[2])),
            pair_monitor=str((yes['q']/'out.mon').relative_to(m.L)),control_monitor=str((no['q']/'out.mon').relative_to(m.L)),
            pair_sha256=yes['sha'],control_sha256=no['sha']))
    for ll,obs in scenarios.items():
        best=min(obs,key=lambda r:(r['dx_um'],r['dz_um']))
        vals=[r['pair_00'] for r in obs]
        if ll==500:
            candidate.update(matched_native_500um_pair=best['pair_00'],matched_native_500um_virtual=best['control_00'],
                matched_native_minus_scalar_db=10*math.log10(best['pair_00']/float(candidate['power_pair_00'])),
                matched_native_relative_to_control_through=best['relative_cross0_to_control_through'],matched_native_monitor=best['pair_monitor'],matched_native_source='complex/native_projection_controls.csv')
        else:
            assert abs(ll-594.36271974359)<.00001
            assert len(obs)>=4
            spread=10*math.log10(max(vals)/min(vals))
            margin=min(r['power_pair_over_control_db'] for r in obs)
            good=spread<=3 and margin>=10
            tab.append(dict(case='native_5deg_h10_594um',geometry='nominal diagnostic',structure='line_line',record_type='native matched BeamPROP finite projected crossing',
                evidence='B' if good else 'D',absolute_directional_power_grade='E',v2_release=False,
                center_distance_um=10,constant_vertical_axis_gap_um=3,physical_z_parameter_um=10,angle_parameter_deg=5,lateral_offset_um=0,
                input_mode='archived normalized scalar basis0',output_port='tilted B guide fundamental',propagation_length_um=ll,
                relative_00_to_matched_control_through=best['relative_cross0_to_control_through'],relative_control_00_to_matched_control_through=best['relative_virtual0_to_control_through'],source_matched_reference='fem/beam_coupling.csv',port_station_um=best['port_station_um'],wavelength_um=1.31,core_size_um='7 x 7',n_core=1.5065,n_clad=1.5,power_pair_00=best['pair_00'],power_control_00=best['control_00'],
                power_pair_odd_x=best['pair_odd_x'],power_pair_odd_y=best['pair_odd_y'],power_control_odd_x=best['control_odd_x'],power_control_odd_y=best['control_odd_y'],
                p_00_engineering_candidate=best['pair_00'] if good else None,p_00_numerical_sensitivity_low=min(vals) if good else None,p_00_numerical_sensitivity_high=max(vals) if good else None,
                grid_step_padding_change_db=spread,min_pair_over_control_db=margin,source_fine=best['pair_monitor'],matched_single_arm_monitor=best['control_monitor'],
                validity='RSoft BeamPROP 2020.03, scalar forward basis0 fraction relative to launch-window total. Fixed 23 um padding; grid and step comparisons. Independent 500 um geometry checked separately.'))
    assert 500. in scenarios and len(scenarios)==2
    m.write_csv(m.HERE/'native_projection_controls.csv',[v for obs in scenarios.values() for v in obs])
    m.write_csv(m.L/'vertical_crossing_coupling.csv',tab)
    print([(ell,len(q),min(r['pair_00'] for r in q),max(r['pair_00'] for r in q)) for ell,q in scenarios.items()]);print(candidate.get('matched_native_minus_scalar_db'))
if __name__=='__main__':main()
