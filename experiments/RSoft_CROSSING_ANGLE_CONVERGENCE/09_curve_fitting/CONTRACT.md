# P6 engineering model contract

The P6 outputs are scoped to the 7 µm square, 1310 nm straight crossing with fundamental launch. Angles are in degrees. Loss and crosstalk are power-ratio dB.

- `engineering_model.json` has `schema_version` and `segments`. Segment keys include `segment_id`, `solver`, `mode_scope` (`fundamental`, `guided_3mode_bpm`, `guided_6mode_fullwave`), `angle_min_deg`, `angle_max_deg`, `model_type`, `parameters`, `numerical_sensitivity_db`, `status`, `source`, `geometry_type` (`straight_crossing`), and `grid_um`.
- `model_api.py` evaluates a specified segment with Python's standard library and returns evidence metadata. Specify the solver if querying an angle covered by both. No extrapolation. Angles below 5° have an observations file only.
- `engineering_predictions.csv` columns include `segment_id,solver,mode_scope,angle_deg,predicted_db,model_type,status,numerical_sensitivity_db`. These are model outputs, including evaluations at native angles.
- `native_observations.csv` has `angle_deg,solver,mode_scope,grid_um,value_db,series,use,source,source_sha256,case_id`, with one row per scope. Fit and control series remain separately identified.
- `model_metrics.csv` and `model_residuals.csv` record native-angle validation; `mesh_correction_validation.csv` records the independent-angle test.
- `xt_lookup.csv` has `angle_deg,solver,grid_um,mode_scope,direction,candidate_db,conditional_threshold_db,status,source`. Values are configuration-specific candidates at sampled angles. Empty values are unknown; conditional thresholds are separate from candidate values.

The two primary solver series meet at 40°. A single solver-independent continuous 5–90° curve requires additional cross-solver evidence. Treat both solver segments as candidate engineering inputs. The BeamPROP scalar three-mode and FullWAVE vector six-mode series have separate scope identifiers.
