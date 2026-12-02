"""Add the three-guide actual transition experiment produced by the L5 solver."""
import json
import run_complex as m
def main():
    p=m.L/'multi/transition_three_summary.json';d=json.loads(p.read_text(encoding='utf-8-sig'))
    rows=[r for r in m.read_csv(m.L/'transition_neighbour_coupling.csv') if r['case'] not in ('three_or_more_guides_adjacent_to_rise','512_E4_498_278_280_three_core')]
    modes=d['port_power_matrix']
    rows.append(dict(case='512_E4_498_278_280_three_core',geometry='actual 512_E4 498/5:0 and 278/2:2 and 280/2:2',structure='multi_neighbour_rise',evidence=d['evidence'],record_type='three core and three matched controls from actual common finite geometric interval',
        propagation_length_um=d['length_um'],input_mode='498 forward scalar fundamental',output_port='278 (port1); 280 (port2)',
        power_pair_00=modes[1][0],power_control_00=modes[1][3],power_second_output_00=modes[2][0],power_second_control_00=modes[2][3],
        port1_498_and278_only=modes[1][1],port1_498_and280_only=modes[1][2],port2_498_and278_only=modes[2][1],port2_498_and280_only=modes[2][2],
        grid_step_padding_change_db=abs(d['coarse_fine_three_core_shift_db'][0]),second_port_grid_step_padding_change_db=abs(d['coarse_fine_three_core_shift_db'][1]),
        source_coarse=d['files'][0],source_fine=d['files'][1],wavelength_um=1.31,core_size_um='7 x 7',n_core=1.5065,n_clad=1.5,absolute_directional_power_grade='E',v2_release=False,
        validity=d['scope']))
    m.write_csv(m.L/'transition_neighbour_coupling.csv',rows)
if __name__=='__main__':main()
