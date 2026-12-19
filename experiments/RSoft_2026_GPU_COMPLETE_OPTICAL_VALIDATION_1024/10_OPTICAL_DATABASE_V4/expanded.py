"""Small and medium evidence tables attached to the native, scalar and engineering layers.
The raw fields, channel matrices and history remain at their original artifact addresses.
"""
def manifest(P):
 def entries(group,folder,name,kind,scope,files):
  for item in files.split():
   parts=item.split('=');key=parts[-1] if len(parts)>1 else parts[0].split('/')[-1]
   yield name+key,group,P[folder]/(parts[0]+'.csv'),kind,scope
 yield from entries(10,1,'timing_','comparison','Elapsed native run to validated monitor, including initialization and drain. Width and co-load are part of the result.',
   'waves scaling speedup size_waves size_scaling observed_native_occupancy')
 yield from entries(10,2,'norm_','native_2026','Signed electromagnetic flux, explicit source definition and scalar monitor calibration. Acceptance is conditional per measurement.',
   'power_calibration symmetry_calibration six_face_closure calibration_gates analytic_fiber_control offset_planes')
 yield from entries(10,2,'planewave_','comparison','Periodic plane-wave null and Fresnel controls, not a bound on a guided mode port.',
   'fresnel_summary fresnel_phasors')
 yield from entries(8,2,'six_','native_2026','Poynting-orthogonalized finite-aperture basis and independent least-squares decomposition. Relative straight-guide transfer only.',
   'vector_operators vector_independent vector_checks vector_runs vector_phases')
 yield from entries(6,3,'ports_','native_2026','Full vector file drives and directional readouts. Compare matching grids, launch and material only. Complex values are diagnostic until source, basis and background pass.',
   'directional_controls directional_floors observed_incident S_blocks S_fundamental_complex S_reciprocity tilted_controls')
 yield from entries(6,3,'quarter_','comparison','X,Y mirror reduction for perpendicular straight centered structures. Valid only for selected mirror eigenfields.',
   'quarter_summary=summary quarter_comparison=comparison quarter_planes=planes')
 yield from entries(7,4,'parallel_','native_2026','Local vector and propagation tests. The scalar receiver and the full-vector aperture have different bases and sensitivity.',
   'fdtd_fields fdtd_projection_tests parallel_individual continuous_controls')
 yield from entries(7,4,'angle_','independent','Lossless scalar weak-coupling Born integral for rotated isolated channels. Finite slab is not a scattering measurement.',
   'skew/survey/infinite skew/survey/phase_envelopes skew/survey/parallel_check skew/pilot2/parallel_limit skew/pilot2/fourier_convergence skew/pilot2/skew_limits')
 yield from entries(9,4,'bare_','scenario','O2 straight-neighbour subdomain, opposite choices of finite volume. Retain unresolved entries and endpoint terms.',
   'skew/bare_O2/geometry skew/bare_O2/operators skew/bare_O2/summary')
 yield from entries(9,5,'physical_','comparison','Conditional measured local field and source at documented terminal. No extrapolation beyond the observed pair.',
   'open_ports exit_evidence source_decomposition branch_method_delta arc741_slices')
 yield from entries(3,6,'structure_','comparison','Input inventory and unfiltered sensitivity. Use the signed direction and the applicable reference before comparing grids.',
   'spatial_catalog axis_checks vector_controls single_factor_controls model_coverage_120 process_coverage focus_route_evidence planar_recovery')
 yield from entries(9,7,'route_','comparison','Single physical channel only. The full route endpoints differ from a local operator. Keep launch, geometry and grid tags.',
   'route_catalog priority_geometry section_evolution sweep_coverage_186 route_migration')
 yield from entries(8,7,'terminal_','independent','Measured incident state and held-out terminal prediction. Isolated guide modes and finite numerical window.',
   'terminal_models/32/closure terminal_models/32/overlaps terminal_models/32/predictions terminal_models/32/modal_response')
 yield from entries(5,8,'angle7_','comparison','Port definitions, version migration and launch-position controls. Do not merge incompatible sources.',
   'launch_revision role_index p1h_launch_arrival p1h_launch_z_effect p1h_launch_z_pairs p1h_global_pairs p1h_H_global_checks p1h_negative_control p1h_adjacent_mesh')
 yield from entries(5,9,'multiple_','comparison','Actual site geometry or explicitly isolated controls. Local segment and multi-event propagation are separate.',
   'joint_699_model_comparison midpoint_interference route699_additivity route699_convergence route699_mode_evolution curvature_effect fft_input_phase_sensitivity')
 yield from entries(9,11,'spatial_','independent','Finite-slab basis, signed transformations and direct spatial overlaps. Absolute output leakage cannot be inferred from the bare volume alone.',
   'jobs/bare_angles/straight jobs/signed_gauge/bare_aligned jobs/real_slab_F/results jobs/real_slab_F/reversal')
 yield from entries(10,0,'audit_','provenance','History records include negative tests, role duplicates and skipped original measurements.',
   'source/angle_revision_818 source/angle_plans_752')
 yield from entries(7,4,'array_','scenario','Straight identical cores, block-diagonal scalar model. Effective index offsets refer to the guided phase. Unit power per source. No manufacturing or absolute claim.',
   'array_model/detuning array_model/array_transfer=transfer array_model/array_modes=modes array_model/array_edges=edges array_model/receivers array_model/simultaneous')
 yield from entries(10,4,'array_','independent','Matrix exponential versus exact chain and two-site amplitudes, not a device calibration.',
   'array_model/chain_checks array_model/two_site_checks')
 yield from entries(10,2,'source_','comparison','Sheet launch model at normal incidence. Original six grids and prospective tests separated. Guided results are diagnostic only.',
   'sheet_validation sheet_tests sheet_preregistered sheet_waveguide')
 yield from entries(5,3,'crossing_','independent','Born union first order and phase-only sensitivity, not physical truth. Numerical agreement does not address higher orders.',
   'crossborn/pilot/core=born_pilot crossborn/pilot/dispersion=born_phase crossborn/pilot/error=born_error crossborn/forecast=born_forecast')
 yield from entries(6,3,'site_','registered','High-frequency and high-loss events. Tangent geometry does not replace the actual curved event.',
   'site_angle_controls')
 yield from entries(8,7,'poses_','comparison','Real measured states and modal superpositions are distinct, check basis and reference planes.',
   'modal_pose/history/range modal_pose/history/stations modal_pose/history/nearest modal_pose/extrema modal_pose/decisions modal_pose/summary terminal_models/factorial terminal_models/historical_errors reference_audit/pairs=reference_comparison')
 yield from entries(3,6,'kbar_','comparison','Fixed versus variable propagation constant and one-factor checks. Negative controls cannot identify a reference shift.',
   'kbar/anchored_comparison kbar/cross_solver kbar/negative_controls kbar/replacements kbar/measurements')
 yield from entries(5,9,'route699_','independent','Full longitudinal forward scalar replay with and without the secondary arms.',
   'route699_end_to_end=continuous')
 yield from entries(9,11,'panel_','independent','Finite arc volumes and transfer diagnostics. Retain surface and curvature terms. No absolute output admission.',
   'jobs/curved_summary_01/summary=curvature jobs/trace_summary_01/board=trace_board jobs/trace_summary_01/contrasts=trace_contrasts jobs/curve_review_01/summary=review_summary')
 for group,folder,name,kind,scope,files in [
  (6,3,'tangent_','independent','Local scalar Born estimates. Unresolved and unconverged values remain marked, no real end-to-end assignment.','crossborn/survey/angle_counts crossborn/survey/angles crossborn/survey/event_tangents crossborn/survey/width_phase crossborn/survey/sensitivity'),
  (10,1,'timing_','comparison','Size sweep, selected cohorts, compare only completed matched groups','size_speedup'),
  (8,2,'six_','native_2026','Absolute scale relative to specified input parameter only','vector_nominal'),
  (9,5,'cuda_','independent','Full-field complex128 CPU/GPU arithmetic cross-check or subsequent independent domain extension','cuda_arithmetic cuda_pairs cuda_stations')]:
  for row in entries(group,folder,name,kind,scope,files):
   if row[2].exists():yield row
