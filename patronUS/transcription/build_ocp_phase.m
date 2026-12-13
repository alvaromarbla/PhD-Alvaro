function ph = build_ocp_phase(opti, seg, method)
%BUILD_OCP_PHASE One phase of a direct-collocation OCP inside a (shared) Opti.
%   Same steps as the segment optimisers (define_ocp_variables ->
%   build_continuous_model -> transcribe_ocp -> objective + control-rate
%   regulariser), so a phase built here is the same NLP block as the
%   standalone segment. Several phases can share one Opti (multiphase).
%   The phase keeps its own dynamics, path constraints, bounds and
%   objective: nothing here is shared between phases.
%
%   seg fields:
%     params, bounds, models       segment configuration (e.g. vtol_config)
%     dynamics_fcn, constraint_fcn, objective_fcn   from patronus_registry
%     skip_path_start (optional)   see transcribe_ocp
%     extra_ceq (optional)         @(vars) -> column of extra equalities
%                                  (e.g. control derivatives at the ends)
%   ph fields: vars, model, ocp, obj_phys, obj_reg, ceq_extra

if ~isfield(seg, 'skip_path_start'), seg.skip_path_start = false; end

ph.vars  = define_ocp_variables(opti, seg.bounds, seg.params.ocp.N, method);
ph.model = build_continuous_model(seg.dynamics_fcn, seg.constraint_fcn, ph.vars, seg.models, seg.params, seg.bounds);
ph.ocp   = transcribe_ocp(ph.vars, ph.model, method, seg.bounds, struct('skip_path_start', seg.skip_path_start));

ph.obj_phys = seg.objective_fcn(ph.ocp.traj, seg.models, seg.params);
ph.obj_reg  = control_rate_penalty(ph.vars, seg.params.ocp.reg_weight);

ph.ceq_extra = casadi.MX(0, 1);
if isfield(seg, 'extra_ceq') && ~isempty(seg.extra_ceq)
    ph.ceq_extra = seg.extra_ceq(ph.vars);
end

end
