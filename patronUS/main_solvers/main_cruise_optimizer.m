%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%% PATRONUS %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Performance Analysis, Trajectory Routing
% and Optimized Navigation for Unmanned Systems

%% Main Cruise Segment Optimizer
% By: Alvaro Martinez Blanco (2026)
% Third segment of the VTOL take-off -> transition -> cruise pipeline:
% maximum-range level flight at h0, from trimmed flight at the cruise
% entry speed until the battery reaches SOC_f (tf free).
% Same 3-DOF dynamics, path constraints and direct-collocation pipeline as
% the take-off and the transition (transcription/), solved with IPOPT.
% Boundary conditions and segment parameters: config/cruise_segment_config.m
% The legacy single-point (steady trim) NLP is main_cruise_steady.m.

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

% Battery model: ' ' (ideal energy store: the cruise ends at an energy
% budget, E(tf) = (SOC0 - SOC_f)*E_batt) or 'Shepherd' (ends at SOC_f)
versions.Batt_version = 'Shepherd'; % Battery model to use

% Versions for dynamics (same 3-DOF model as the take-off and transition)
% To choose among: "Cruise_2Wings"
versions.dynamics = "Cruise_2Wings";

% Versions for (path) constraints (same propulsive/battery limits as the take-off)
% To choose among: "Cruise_2Wings"
versions.constraints = "Cruise_2Wings";

% Versions for objective
% To choose among: "max_range_soc" (max x(tf) for the charge SOC0 -> SOC_f)
versions.objective = "max_range_soc";

% Versions for initial guess (of the first stage)
% To choose among: "trim_cruise_2Wings" (level-flight trim at V0 held constant), "config"
versions.initial_guess = "trim_cruise_2Wings";

% Versions for transcription. Stages solved in sequence, each one
% warm-started with the solution of the previous one.
% To choose among: "trapezoidal", "hermite_simpson"
versions.transcription = ["trapezoidal", "hermite_simpson"];

%% Import Casadi

import casadi.*

%% Initialize configuration & Generate Models

% Standalone: start altitude, speed and SOC from params.cr / params.batt.
% To chain it after the transition, pass the end of that segment, e.g.
%   link = struct('h0', results_tr.h(end), 'V0', results_tr.vx(end), ...
%                 'theta0', results_tr.theta(end), 'SOC0', results_tr.SOC(end));
link = struct();
[params, bounds, models] = cruise_segment_config(versions, link);

%% Load Registry and Configuration

registry = patronus_registry();

validate_config(versions,registry);

constraint_fcn = registry.constraints(char(versions.constraints));
objective_fcn  = registry.objective(char(versions.objective));
dynamics_fcn   = registry.dynamics(char(versions.dynamics));
guess_fcn      = registry.initial_guess(char(versions.initial_guess));

%% Initial guess of the first stage ([] -> guess in cruise_segment_config)

% Trim guess: tf comes from the discharge at the trim power (tf_sweep = NaN);
% the check reports its feasibility (bounds, path constraints, dynamics, trim)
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

%% Cruise summary (last stage), against the trim guess held constant

fprintf('\nCruise: range %.2f km in %.1f min, h in [%.1f, %.1f] m\n', ...
    results.x(end)/1e3, results.tf/60, min(results.h), max(results.h));
if ~isempty(guess)
    fprintf('  Trim at %.1f m/s held: %.2f km in %.1f min (optimal %+.2f %%)\n', ...
        guess.vx(1), guess.x(end)/1e3, guess.tf/60, 100*(results.x(end)/guess.x(end) - 1));
end
fprintf('  vx: %.2f -> %.2f m/s   theta: %.2f -> %.2f deg   P_bus: %.0f -> %.0f W\n', ...
    results.vx(1), results.vx(end), rad2deg(results.theta(1)), rad2deg(results.theta(end)), ...
    results.dbg.P_bus(1), results.dbg.P_bus(end));
if isfield(results, 'SOC')
    fprintf('  SOC %.3f -> %.3f   U: %.1f -> %.1f V   I: %.1f -> %.1f A   energy %.0f Wh\n', ...
        results.SOC(1), results.SOC(end), results.dbg.U_batt(1), results.dbg.U_batt(end), ...
        results.dbg.I_batt(1), results.dbg.I_batt(end), results.E(end)/3600);
else
    fprintf('  Energy %.0f Wh\n', results.E(end)/3600);
end

%% Post-processing (last stage)

if solve_ok
    % Generic post-processing on the flight history (same functions as the take-off and transition)
    fh = flight_history(results, params, 'cruise');
    plot_trajectory_results(fh, params) % Images/cruise_results.pdf
    plot_model_maps(results.dbg, models, 'cruise_model_maps', results.t) % Trajectory on the CT/CP maps and CL/CD polars
    plot_battery_results(fh, params) % Images/cruise_battery.pdf, Shepherd battery only
    plot_constraint_activity(activity, [], 'cruise_constraint_activity') % Multipliers and limits per node
    if params.post.animate
        animate_trajectory(fh, params) % Images/cruise_animation.mp4
    end
else
    warning('Skipping post-processing: no converged solution.');
end

% IPOPT Diagnosis (last stage)

stats = opti.stats();
viol  = computeConstraintViolation(hist.g_hist, n_ineq, n_eq);
slack = ocp_bound_slack(hist.X_hist, vars, bounds);

plotConvergenceMetrics(stats, viol, slack);
