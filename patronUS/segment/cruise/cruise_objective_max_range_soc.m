function obj = cruise_objective_max_range_soc(traj, models, params) %#ok<INUSD>
% Maximum range of the cruise segment for a given battery charge: SOC
% from SOC0 to SOC_f with the Shepherd battery, or the same charge as an
% energy budget E(tf) with the ideal one (both fixed by the boundary
% conditions of cruise_segment_config, tf free): minimise -x(tf),
% non-dimensionalised by params.ocp.x_ref.

obj = -traj.x(end)/params.ocp.x_ref;

end
