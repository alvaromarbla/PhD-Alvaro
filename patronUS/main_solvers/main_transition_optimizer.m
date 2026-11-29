%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%% PATRONUS %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Performance Analysis, Trajectory Routing
% and Optimized Navigation for Unmanned Systems

%% Main Hover-to-Cruise Transition Segment Optimizer
% By: Alvaro Martinez Blanco (2026)
% Second segment of the VTOL take-off -> transition -> cruise pipeline:
% from the trimmed hover at the end of the take-off to trimmed level
% flight at the cruise entry speed, at the same altitude.
% Direct collocation: the continuous OCP is transcribed on N intervals
% (transcription/) and the resulting NLP is solved with IPOPT.
% Boundary conditions and segment parameters: config/transition_config.m

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all
%% User version input

versions.AC_version    = "2Wings"; % Aicraft Version: 2Wings
versions.CL_version    = 'analytical'; % CL model to use ("analytical, dummy")
versions.CD_version    = 'analytical'; % CD model to use ("analytical, dummy")
versions.CM_version    = 'analytical'; % CM model to use ("analytical, dummy")

versions.CT_version    = 'analytical'; % CT model to use
versions.CP_version    = 'analytical'; % CP model to use
versions.CH_version    = 'zeros'; % CH model to use

% Battery model: ' ' (ideal energy store, state E) or 'Shepherd' (adds the
% state of charge SOC, voltage sag and battery power/cut-off limits)
versions.Batt_version = 'Shepherd'; % Battery model to use

% Versions for dynamics (same 3-DOF model as the take-off)
% To choose among: "Transition_2Wings"
versions.dynamics = "Transition_2Wings";

% Versions for (path) constraints (same propulsive/battery limits as the take-off)
% To choose among: "Transition_2Wings"
versions.constraints = "Transition_2Wings";

% Versions for objective
% To choose among: "min_jerk_transition" (+ w_time*tf, params.ocp.w_time),
% "min_energy_vtol", "min_time_vtol", "min_soc_vtol" (Shepherd only)
versions.objective = "min_jerk_transition";

% Versions for initial guess (of the first stage)
% To choose among: "config" (guess in transition_config), "flat_transition_2Wings" (differential flatness)
versions.initial_guess = "flat_transition_2Wings";

% Versions for transcription. Stages solved in sequence, each one
% warm-started with the solution of the previous one.
% To choose among: "trapezoidal", "hermite_simpson"
versions.transcription = ["trapezoidal", "hermite_simpson"];

%% Import Casadi

import casadi.*

%% Initialize configuration & Generate Models

% Standalone: start altitude and SOC from params.tr / params.batt. To chain
% it after the take-off, pass the end of that segment, e.g.
%   link = struct('h0', results_vto.h(end), 'SOC0', results_vto.SOC(end));
link = struct();
[params, bounds, models] = transition_config(versions, link);

%% Load Registry and Configuration

registry = patronus_registry();

validate_config(versions,registry);

constraint_fcn = registry.constraints(char(versions.constraints));
objective_fcn  = registry.objective(char(versions.objective));
dynamics_fcn   = registry.dynamics(char(versions.dynamics));
guess_fcn      = registry.initial_guess(char(versions.initial_guess));

%% Initial guess of the first stage ([] -> guess in transition_config)

% Built for each tf in params.ocp.tf_sweep; the feasible one (bounds, path
% constraints, dynamics, trim at both ends) with the lowest objective is kept
[guess, guess_sweep] = select_initial_guess(guess_fcn, params.ocp.tf_sweep, objective_fcn, ...
                                            dynamics_fcn, constraint_fcn, bounds, models, params);
warm_start = guess;

%% Transcription stages

for stage = 1:numel(versions.transcription)

    method = registry.transcription(char(versions.transcription(stage)));
    fprintf('\n=== Stage %d/%d: %s ===\n', stage, numel(versions.transcription), versions.transcription(stage));

    opti = Opti();

    %% Define Decision Variables

    vars = define_ocp_variables(opti, bounds, params.ocp.N, method);

    if ~isempty(warm_start)
        set_ocp_initial_guess(opti, vars, warm_start);
    end

    %% Continuous model: dynamics + path constraints as one CasADi Function

    model = build_continuous_model(dynamics_fcn, constraint_fcn, vars, models, params, bounds);

    %% Transcription: continuous -> discrete (defects, path constraints, boundary and trim conditions)

    ocp = transcribe_ocp(vars, model, method, bounds);

    %% Call Objective Function

    % Physical objective + control-rate regulariser (params.ocp.reg_weight, 0 = off)
    obj_phys = objective_fcn(ocp.traj, models, params);
    obj_reg  = control_rate_penalty(vars, params.ocp.reg_weight);
    obj_fun  = obj_phys + obj_reg;
    opti.minimize(obj_fun);

    %% Call Constraints

    c   = ocp.c;
    ceq = ocp.ceq;

    g_all = [c; ceq];   % keep this handle
    n_ineq = ocp.n_ineq;
    n_eq   = ocp.n_eq;

    con_ineq = (c   <= 0);
    con_eq   = (ceq == 0);
    opti.subject_to(con_ineq);
    opti.subject_to(con_eq);

    hist = IterHistory();
    opti.callback(@(i) hist.record(opti.debug.value(vars.w), opti.debug.value(g_all)));

    %% Configure solver (IPOPT)

    opts.ipopt.max_iter = 3000;
    opts.ipopt.tol = 1e-8; % ConstraintTolerance
    opti.solver('ipopt', opts);

    %% Run

    solve_ok = true; % Status flag

    try
        sol_obj    = opti.solve();
        fval       = sol_obj.value(obj_fun);
        value_fcn  = @(e) sol_obj.value(e);
    catch e
        solve_ok = false;
        fprintf('Optimization failed or hit limits. Extracting last debug values.\n');
        fprintf('  Reason: %s\n', e.message);
        sol_obj = [];
        fval    = opti.debug.value(obj_fun);
        value_fcn = @(e) opti.debug.value(e);
    end

    % Trajectory at the nodes, by name (also on a failed solve, for inspection)
    results = unpack_ocp_solution(value_fcn, vars, model);

    fval_phys = full(value_fcn(obj_phys));
    fval_reg  = full(value_fcn(obj_reg));
    fprintf('\nStage %d objective: %.6f (physical %.6f + regulariser %.6f)\n', stage, fval, fval_phys, fval_reg);

    % Multipliers and slack of the inequality constraints and bounds
    activity = report_constraint_activity(value_fcn, opti, vars, model, ocp, con_ineq, bounds, results);

    if ~solve_ok
        warning('Stage %d (%s) did not converge: later stages skipped.', stage, versions.transcription(stage));
        break
    end
    warm_start = results;

end

%% Transition summary (last stage)

fprintf('\nTransition: tf = %.2f s, x(tf) = %.1f m, h in [%.1f, %.1f] m, final tilt %.1f/%.1f deg\n', ...
    results.tf, results.x(end), min(results.h), max(results.h), ...
    rad2deg(results.epsilon1(end)), rad2deg(results.epsilon2(end)));
if isfield(results, 'SOC')
    fprintf('  SOC %.4f -> %.4f, energy %.1f Wh\n', results.SOC(1), results.SOC(end), results.E(end)/3600);
else
    fprintf('  Energy %.1f Wh\n', results.E(end)/3600);
end
jx = diff(results.xdot.vx)./diff(results.t);
jh = diff(results.xdot.vh)./diff(results.t);
fprintf('  Peak |jerk| %.2f m/s^3, peak |a| %.2f m/s^2\n', max(hypot(jx, jh)), ...
    max(hypot(results.xdot.vx, results.xdot.vh)));
% Only theta_f is imposed: with theta fixed the trim still has one free
% direction (the tilt/rps split), so the end may differ from the
% minimum-power cruise trim
if isfield(params.tr, 'trim_f')
    tr = params.tr.trim_f;
    fprintf('  End vs cruise trim: theta %.2f/%.2f deg, epsilon1 %.1f/%.1f deg, epsilon2 %.1f/%.1f deg, P_bus %.0f/%.0f W\n', ...
        rad2deg(results.theta(end)), rad2deg(tr.theta), rad2deg(results.epsilon1(end)), rad2deg(tr.epsilon1), ...
        rad2deg(results.epsilon2(end)), rad2deg(tr.epsilon2), results.dbg.P_bus(end), tr.P_bus);
end

%% Post-processing (last stage)

if solve_ok
    % Generic post-processing on the flight history (same functions as the take-off and cruise)
    fh = flight_history(results, params, 'transition');
    plot_trajectory_results(fh, params) % Images/transition_results.pdf
    % Trajectory on the CT/CP maps and CL/CD polars; hover nodes drawn hollow
    hover = hypot(results.vx, results.vh) < params.V_eps;
    plot_model_maps(results.dbg, models, 'transition_model_maps', results.t, hover)
    plot_battery_results(fh, params) % Shepherd battery only
    plot_constraint_activity(activity, [], 'transition_constraint_activity') % Multipliers and limits per node
    if params.post.animate
        animate_trajectory(fh, params) % Images/transition_animation.mp4
    end
else
    warning('Skipping post-processing: no converged solution.');
end

% IPOPT Diagnosis (last stage)

stats = opti.stats();
viol  = computeConstraintViolation(hist.g_hist, n_ineq, n_eq);
slack = ocp_bound_slack(hist.X_hist, vars, bounds);

plotConvergenceMetrics(stats, viol, slack);
