function out = run_ocp_segment(seg, transcription, registry)
%RUN_OCP_SEGMENT In-segment pipeline of the segment optimisers, as a function.
%   select_initial_guess (+ check_ocp_guess) -> per transcription stage:
%   build_ocp_phase (define_ocp_variables, build_continuous_model,
%   transcribe_ocp, objective + regulariser) -> IPOPT -> unpack_ocp_solution,
%   warm-starting the next stage. Same steps and solver options as
%   main_vtolto_optimizer / main_transition_optimizer / main_cruise_optimizer,
%   used by main_mission_optimizer to solve each segment of the chain.
%
%   seg: see build_ocp_phase, plus
%     guess_fcn         initial guess factory (patronus_registry)
%     name              label for the printout
%   transcription: string array of stage names (e.g. ["trapezoidal", "hermite_simpson"])
%   out: results, activity, solve_ok, guess, stats, hist, vars, model, ocp,
%        n_ineq, n_eq, fval_phys, fval_reg, ends (numeric control
%        derivatives at both ends, control_end_derivatives)

import casadi.*

fprintf('\n################ %s ################\n', seg.name);

[guess, ~] = select_initial_guess(seg.guess_fcn, seg.params.ocp.tf_sweep, seg.objective_fcn, ...
                                  seg.dynamics_fcn, seg.constraint_fcn, seg.bounds, seg.models, seg.params);
out.guess  = guess;
warm_start = guess;

for stage = 1:numel(transcription)

    method = registry.transcription(char(transcription(stage)));
    fprintf('\n=== %s, stage %d/%d: %s ===\n', seg.name, stage, numel(transcription), transcription(stage));

    opti = Opti();
    ph = build_ocp_phase(opti, seg, method);
    if ~isempty(warm_start)
        set_ocp_initial_guess(opti, ph.vars, warm_start);
    end

    obj_fun = ph.obj_phys + ph.obj_reg;
    opti.minimize(obj_fun);

    c   = ph.ocp.c;
    ceq = [ph.ocp.ceq; ph.ceq_extra];
    g_all  = [c; ceq];
    n_ineq = ph.ocp.n_ineq;
    n_eq   = ph.ocp.n_eq + size(ph.ceq_extra, 1);

    con_ineq = (c   <= 0);
    con_eq   = (ceq == 0);
    opti.subject_to(con_ineq);
    opti.subject_to(con_eq);

    hist = IterHistory();
    opti.callback(@(i) hist.record(opti.debug.value(ph.vars.w), opti.debug.value(g_all)));

    opts = struct();
    opts.ipopt.max_iter = 3000;
    opts.ipopt.tol = 1e-8;
    opti.solver('ipopt', opts);

    solve_ok = true;
    try
        sol_obj   = opti.solve();
        value_fcn = @(e) sol_obj.value(e);
    catch e
        solve_ok = false;
        fprintf('Optimization failed or hit limits. Extracting last debug values.\n');
        fprintf('  Reason: %s\n', e.message);
        value_fcn = @(e) opti.debug.value(e);
    end

    results = unpack_ocp_solution(value_fcn, ph.vars, ph.model);
    out.fval_phys = full(value_fcn(ph.obj_phys));
    out.fval_reg  = full(value_fcn(ph.obj_reg));
    fprintf('\n%s stage %d objective: %.6f (physical %.6f + regulariser %.6f)\n', seg.name, stage, ...
            out.fval_phys + out.fval_reg, out.fval_phys, out.fval_reg);

    activity = report_constraint_activity(value_fcn, opti, ph.vars, ph.model, ph.ocp, con_ineq, seg.bounds, results);

    if ~solve_ok
        warning('%s: stage %d (%s) did not converge, later stages skipped.', seg.name, stage, transcription(stage));
        break
    end
    warm_start = results;
end

out.results  = results;
out.activity = activity;
out.solve_ok = solve_ok;
out.stats    = opti.stats();
out.hist     = hist;
out.vars     = ph.vars;
out.model    = ph.model;
out.ocp      = ph.ocp;
out.n_ineq   = n_ineq;
out.n_eq     = n_eq;
out.ends     = numeric_ends(ph.vars, value_fcn);

end

function ends = numeric_ends(vars, value_fcn)
% Needs three control points (not available on a single trapezoidal
% interval, e.g. the trimmed cruise): empty otherwise
ends = [];
if size(control_sequence(vars), 2) < 3, return; end
for side = {'start', 'end'}
    d = control_end_derivatives(vars, side{1});
    ends.(side{1}).u   = full(value_fcn(d.u));
    ends.(side{1}).du  = full(value_fcn(d.du));
    ends.(side{1}).d2u = full(value_fcn(d.d2u));
end
end
