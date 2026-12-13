%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%% PATRONUS %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Performance Analysis, Trajectory Routing
% and Optimized Navigation for Unmanned Systems

%% Main Multiphase Mission Optimizer
% By: Alvaro Martinez Blanco (2026)
%
% Mission (config/mission_config.m):
%   S1  VTOL take-off to h_climb          min SOC drop + control-rate regulariser
%   S2  hover hold, t_hover               not optimised (controls held, RK4)
%   S3  hover-to-cruise transition        min jerk (+ time term), ends at V*
%   S4  cruise until SOC_f                max range
% V* is the speed that maximises the range of S4.
%
% Each segment keeps its own config, dynamics, path constraints (e.g.
% trimmed level flight only in S4), bounds and objective, from
% patronus_registry, exactly as in the standalone optimisers. The
% multiphase layer only adds the junctions:
%   states    continuous (x, h, velocities, attitude, E, SOC in mission terms)
%   controls  u, du/dt, d2u/dt2 continuous (C2), so the accelerations and
%             jerks of the states are continuous too. Through the hover
%             hold (constant controls) this means du/dt = d2u/dt2 = 0 at
%             the end of S1 and at the start of S3.
%
% Solution in two steps, both with the in-segment pipeline
% (select_initial_guess -> define_ocp_variables -> build_continuous_model
% -> transcribe_ocp -> IPOPT -> unpack_ocp_solution):
%   1. Chain: S1 -> S2 (simulated) -> S4 standalone (free speed: V*,
%      theta*) -> S3 (to V*, theta*) -> S4 (from the end of S3). Each
%      segment is solved with its own objective; the hand-over is fixed.
%   2. Joint NLP: S1, S3 and S4 as phases of one Opti (S2 as the RK4 map
%      between S1 and S3), linkage constraints at the junctions,
%      J = sum w_k J_k, warm-started from the chain; S3 still ends at V*.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all
%% User version input (aircraft and models: shared by all segments)

versions.AC_version    = "2Wings";
versions.CL_version    = 'analytical';
versions.CD_version    = 'analytical';
versions.CM_version    = 'analytical';
versions.CT_version    = 'analytical';
versions.CP_version    = 'analytical';
versions.CH_version    = 'zeros';
versions.Batt_version  = 'Shepherd';     % The mission ends at SOC_f

% Cruise (S4) model:
%   true:  time-dependent cruise OCP with the Shepherd battery (SOC history,
%          voltage sag, N = 40 nodes over ~20 min): the slow part of the run
%   false: trimmed cruise at one operating point, ideal battery of the same
%          pack (energy of the same charge, (SOC0 - SOC_f)*E_batt). V* from
%          the cruise segment solved as a trim (same path constraints and
%          objective, one interval); in the mission the trimmed end of S3
%          is that operating point, held until the energy is drawn, and
%          the cruise objective is evaluated on it. Fast, but the range
%          ignores the voltage sag (a Shepherd check is printed)
cruise_time_dependent = true;

% Per-segment formulation (keys of patronus_registry)
seg_versions.S1 = struct('dynamics', "VTOL_2Wings",       'constraints', "VTOL_2Wings", ...
                         'objective', "min_soc_vtol",       'initial_guess', "flat_2Wings");
seg_versions.S3 = struct('dynamics', "Transition_2Wings", 'constraints', "Transition_2Wings", ...
                         'objective', "min_jerk_transition", 'initial_guess', "flat_transition_2Wings");
seg_versions.S4 = struct('dynamics', "Cruise_2Wings",     'constraints', "Cruise_2Wings", ...
                         'objective', "max_range_soc",      'initial_guess', "trim_cruise_2Wings");

%% Import Casadi

import casadi.*

%% Mission and registry

mission  = mission_config();
registry = patronus_registry();
for s = fieldnames(seg_versions)'
    v = seg_versions.(s{1});
    v.transcription = [mission.chain_transcription, mission.polish_transcription, mission.vstar_transcription];
    validate_config(v, registry);
end

s4_mode = 'time-dependent, Shepherd';
if ~cruise_time_dependent, s4_mode = 'trimmed, ideal battery'; end

%% ====================== 1. Chain ======================

%% S1: VTOL take-off
% Ends in a trimmed hover (dxf = 0 in vtol_config) with du/dt = d2u/dt2 = 0,
% so it joins the constant controls of the hover hold C2

[p1, b1, models] = vtol_config(versions, struct('h_to', mission.h_climb));
seg1 = make_segment('S1 VTOL take-off', seg_versions.S1, p1, b1, models, registry);
seg1.extra_ceq = @(v) hold_ceq(v, 'end');
out1 = run_ocp_segment(seg1, mission.chain_transcription, registry);
assert_ok(out1);

%% S2: hover hold (not optimised)

[x1f, u1f] = end_point(out1.results, out1.vars);
res2 = hover_hold_results(out1.model, out1.vars.state_names, out1.vars.control_names, ...
                          x1f, u1f, mission.t_hover, mission.M_hover_post);

%% S4 standalone: max-range speed V* (and pitch theta*) from the end of S2
% Free entry speed and pitch; the trim of S4 holds them along the cruise

[p4s, b4s] = cruise_segment_config(versions, struct('h0', res2.h(end), 'SOC0', res2.SOC(end), ...
                                                    'SOC_f', mission.SOC_f, 'time_dependent', cruise_time_dependent));
seg4s = make_segment('S4 standalone (max-range speed)', seg_versions.S4, p4s, b4s, models, registry);
out4s = run_ocp_segment(seg4s, mission.vstar_transcription, registry);
assert_ok(out4s);
V_star     = out4s.results.vx(1);
theta_star = out4s.results.theta(1);
fprintf('\nMax-range cruise speed V* = %.3f m/s, theta* = %.3f deg\n', V_star, rad2deg(theta_star));

%% S3: transition from the hover hold to trimmed flight at V*
% Starts from the end of S2 (x, h, E, SOC) in a trimmed hover (dx0 = 0),
% joins the hover hold C2 (du/dt = d2u/dt2 = 0 at t = 0) and ends trimmed
% at V*, theta* with du/dt = d2u/dt2 = 0 (the cruise holds its controls)

[p3, b3] = transition_config(versions, struct('h0', res2.h(end), 'SOC0', res2.SOC(end), ...
                                              'x0', res2.x(end), 'E0', res2.E(end), ...
                                              'V_f', V_star, 'theta_f', theta_star));
seg3 = make_segment('S3 transition', seg_versions.S3, p3, b3, models, registry);
seg3.extra_ceq = @(v) [hold_ceq(v, 'start'); hold_ceq(v, 'end')];
out3 = run_ocp_segment(seg3, mission.chain_transcription, registry);
assert_ok(out3);

%% S4: max-range cruise from the end of S3 until SOC_f

[x3f, u3f] = end_point(out3.results, out3.vars);
r3 = out3.results;
if cruise_time_dependent
    % Time-dependent OCP. All states and the controls of the first node
    % are those of the end of S3 (so its path constraints there, already
    % met by S3, are not repeated)
    [p4, b4] = cruise_segment_config(versions, struct('h0', r3.h(end), 'V0', r3.vx(end), 'theta0', r3.theta(end), ...
                                                      'SOC0', r3.SOC(end), 'x0', r3.x(end), 'E0', r3.E(end), ...
                                                      'SOC_f', mission.SOC_f));
    seg4 = make_segment(sprintf('S4 cruise (%s)', s4_mode), seg_versions.S4, p4, b4, models, registry);
    seg4.skip_path_start = true;
    seg4.extra_ceq = @(v) start_match_ceq(v, u3f, out3.ends.end);
    out4 = run_ocp_segment(seg4, mission.chain_transcription, registry);
    assert_ok(out4);
    res4 = out4.results;  act4 = out4.activity;  J4_chain = out4.fval_phys;
else
    % Trimmed cruise: the end of S3 is already a trimmed level-flight point
    % at V* (same path constraints, Fx = Fh = M = 0 through dxf), so it is
    % the cruise operating point; it is held, with the ideal battery,
    % until the energy of the charge left is drawn (trim_cruise_duration).
    % No transcription: the cruise objective is evaluated on that point
    p4 = p4s;
    [T4, V4] = trim_cruise_duration(out3.model.F, x3f, u3f, out3.vars.state_names, mission.SOC_f, p4.E_batt);
    res4 = trim_cruise_results(r3, b4s, seg4s, models, p4, T4);
    act4 = [];
    J4_chain = seg4s.objective_fcn(struct('x', [0, V4*T4]), models, p4);
    fprintf('\nS4 trimmed cruise: %.2f m/s held for %.1f min, %.2f km\n', V4, T4/60, V4*T4/1e3);
end

chain = struct('S1', out1.results, 'S2', res2, 'S3', out3.results, 'S4', res4);
act   = struct('S1', out1.activity, 'S3', out3.activity);
if ~isempty(act4), act.S4 = act4; end
continuity_report(chain, mission, 'Chain');

%% ====================== 2. Joint NLP ======================

polish_ok = false;
if mission.polish
    fprintf('\n################ Joint NLP (S1 + S2 + S3 + S4) ################\n');
    method = registry.transcription(char(mission.polish_transcription));

    % Phase definitions: same segments, with the hand-over values replaced
    % by linkage constraints (boundary values that came from the previous
    % segment are freed; the next phase's first-node path constraints and
    % the start trim dx0 of S3 are implied by the linkage, as in the chain)
    seg1p = seg1;                                   % Unchanged (S1 start, end trim, end hold)
    seg3p = seg3;
    seg3p.bounds = free_start(seg3.bounds);
    seg3p.bounds.states.theta.xf = NaN;             % Pitch at the junction with S4: free (S4 picks it)
    seg3p.skip_path_start = true;
    if cruise_time_dependent
        seg3p.extra_ceq = @(v) hold_ceq(v, 'start');  % End: matched to S4 (link_phases)
    else
        seg3p.extra_ceq = @(v) [hold_ceq(v, 'start'); hold_ceq(v, 'end')]; % Ends into the held cruise trim
    end

    opti = Opti();
    P1 = build_ocp_phase(opti, seg1p, method);
    P3 = build_ocp_phase(opti, seg3p, method);
    set_ocp_initial_guess(opti, P1.vars, out1.results);
    set_ocp_initial_guess(opti, P3.vars, out3.results);

    % S2 as the RK4 map from the end of S1 to the start of S3
    Xh  = hover_hold_3GDL(P1.model.F, P1.vars.X(:,end), P1.vars.U(:,end), mission.t_hover, mission.M_hover);
    L13 = link_phases(P1.vars, P3.vars, Xh(:,end), struct('derivatives', false)); % du, d2u = 0 on both sides (extras)

    if cruise_time_dependent
        seg4p = seg4;
        seg4p.bounds = free_start(seg4.bounds);
        seg4p.extra_ceq = [];
        P4 = build_ocp_phase(opti, seg4p, method);
        set_ocp_initial_guess(opti, P4.vars, res4);
        L34 = link_phases(P3.vars, P4.vars, [], struct('derivatives', true));
        J4  = P4.obj_phys;  R4 = P4.obj_reg;
        c4  = P4.ocp.c;  ceq4 = P4.ocp.ceq;  w4 = P4.vars.w;
    else
        % Trimmed cruise: objective on the operating point at the end of S3
        [T4s, V4s] = trim_cruise_duration(P3.model.F, P3.vars.X(:,end), P3.vars.U(:,end), P3.vars.state_names, ...
                                          mission.SOC_f, p4.E_batt);
        J4  = seg4s.objective_fcn(struct('x', [0, V4s*T4s]), models, p4);
        R4  = 0;  L34 = MX(0, 1);
        c4  = MX(0, 1);  ceq4 = MX(0, 1);  w4 = MX(0, 1);
    end

    w = mission.w;
    obj_phys = w.S1*P1.obj_phys + w.S3*P3.obj_phys + w.S4*J4;
    obj_reg  = P1.obj_reg + P3.obj_reg + R4;
    opti.minimize(obj_phys + obj_reg);

    con1 = (P1.ocp.c <= 0);  con3 = (P3.ocp.c <= 0);
    opti.subject_to(con1); opti.subject_to(con3);
    if cruise_time_dependent
        con4 = (c4 <= 0);
        opti.subject_to(con4);
    end
    ceq = [P1.ocp.ceq; P1.ceq_extra; P3.ocp.ceq; P3.ceq_extra; ceq4; L13; L34];
    opti.subject_to(ceq == 0);

    c_all  = [P1.ocp.c; P3.ocp.c; c4];
    g_all  = [c_all; ceq];
    n_ineq = size(c_all, 1);
    n_eq   = size(ceq, 1);
    w_all  = [P1.vars.w; P3.vars.w; w4];
    hist = IterHistory();
    opti.callback(@(i) hist.record(opti.debug.value(w_all), opti.debug.value(g_all)));

    opts = struct();
    opts.ipopt.max_iter = 3000;
    opts.ipopt.tol = 1e-8;
    opti.solver('ipopt', opts);

    try
        sol_obj   = opti.solve();
        value_fcn = @(e) sol_obj.value(e);
        polish_ok = true;
    catch e
        fprintf('Joint NLP failed or hit limits: %s\n', e.message);
        value_fcn = @(e) opti.debug.value(e);
    end

    J = cellfun(@(e) full(value_fcn(e)), {P1.obj_phys, P3.obj_phys, J4, obj_reg});
    fprintf('\nJoint objective: S1 %.5f, S3 %.5f, S4 %.5f, regularisers %.2e\n', J);
    fprintf('Chain objective: S1 %.5f, S3 %.5f, S4 %.5f\n', out1.fval_phys, out3.fval_phys, J4_chain);

    joint.S1 = unpack_ocp_solution(value_fcn, P1.vars, P1.model);
    joint.S3 = unpack_ocp_solution(value_fcn, P3.vars, P3.model);
    if cruise_time_dependent
        joint.S4 = unpack_ocp_solution(value_fcn, P4.vars, P4.model);
    else
        joint.S4 = trim_cruise_results(joint.S3, b4s, seg4s, models, p4, full(value_fcn(T4s)));
    end
    [x1f, u1f] = end_point(joint.S1, P1.vars);
    joint.S2 = hover_hold_results(P1.model, P1.vars.state_names, P1.vars.control_names, ...
                                  x1f, u1f, mission.t_hover, mission.M_hover_post);

    act_joint.S1 = report_constraint_activity(value_fcn, opti, P1.vars, P1.model, P1.ocp, con1, seg1p.bounds, joint.S1);
    act_joint.S3 = report_constraint_activity(value_fcn, opti, P3.vars, P3.model, P3.ocp, con3, seg3p.bounds, joint.S3);
    if cruise_time_dependent
        act_joint.S4 = report_constraint_activity(value_fcn, opti, P4.vars, P4.model, P4.ocp, con4, seg4p.bounds, joint.S4);
    end

    continuity_report(joint, mission, 'Joint NLP');

    % IPOPT diagnosis: violation over all rows. Bound slack of the two
    % manoeuvring phases only (S1, S3), whose bounds shape the solution;
    % the S4 trim sits well inside its bounds. Of those, the
    % mission.slack_vars variables that end closest to their bounds
    stats = opti.stats();
    viol  = computeConstraintViolation(hist.g_hist, n_ineq, n_eq);
    n1 = numel(P1.vars.w); n3 = numel(P3.vars.w);
    slack = merge_slack(struct( ...
        'S1', ocp_bound_slack(hist.X_hist(1:n1, :),      P1.vars, seg1p.bounds), ...
        'S3', ocp_bound_slack(hist.X_hist(n1+(1:n3), :), P3.vars, seg3p.bounds)));
    plotConvergenceMetrics(stats, viol, slack, mission.slack_vars);
end

if polish_ok
    sol = joint;  activity = act_joint;  source = 'joint NLP';
else
    if mission.polish, warning('Joint NLP did not converge: post-processing the chain solution.'); end
    sol = chain;  activity = act;  source = 'chain';
end

%% Mission summary

seg_names = {'S1', 'S2', 'S3', 'S4'};
seg_title = {'VTOL take-off', 'Hover hold', 'Transition', 'Cruise'};
t0 = cumsum([0, sol.S1.tf, sol.S2.tf, sol.S3.tf]);
fprintf('\n=============== Mission (%s; cruise %s) ===============\n', source, s4_mode);
fprintf('  %-4s %-14s %10s %10s %10s %8s %8s %10s\n', 'seg', '', 't0 [s]', 'dt [s]', 'dx [m]', 'SOC0', 'SOCf', 'E [Wh]');
for k = 1:4
    r = sol.(seg_names{k});
    fprintf('  %-4s %-14s %10.2f %10.2f %10.1f %8.4f %8.4f %10.2f\n', seg_names{k}, seg_title{k}, t0(k), r.tf, ...
            r.x(end) - r.x(1), r.SOC(1), r.SOC(end), (r.E(end) - r.E(1))/3600);
end
fprintf('  Total: %.2f km in %.1f min, SOC %.3f -> %.3f, %.0f Wh; cruise at %.2f m/s\n', ...
        sol.S4.x(end)/1e3, sol.S4.t(end)/60 + t0(4)/60, sol.S1.SOC(1), sol.S4.SOC(end), sol.S4.E(end)/3600, sol.S4.vx(1));
if ~cruise_time_dependent
    % Shepherd check of the trimmed cruise: the same trim power discharged
    % from the SOC at the start of S4 down to SOC_f with the real pack
    r = sol.S4;
    t_sh = shepherd_discharge_time(r.dbg.P_bus(end), r.SOC(1), mission.SOC_f, p4.batt);
    fprintf(['  Shepherd check of the trimmed cruise (P_bus = %.0f W held): %.1f min, %.2f km ' ...
             '(ideal battery: %.1f min, %.2f km, %+.1f %%)\n'], r.dbg.P_bus(end), t_sh/60, r.vx(end)*t_sh/1e3, ...
            r.tf/60, (r.x(end) - r.x(1))/1e3, 100*((r.x(end) - r.x(1))/(r.vx(end)*t_sh) - 1));
end

%% Post-processing per segment
% S1, S3 (manoeuvres): results, model maps, battery, constraint activity.
% S2 (hover hold, constant controls): one operating point, printed only.
% S4 (trimmed cruise, one operating point): model maps (design point) and,
% for the time-dependent cruise, battery (the only long-term time dependence).

params_k = {p1, p1, p3, p4};
fh = cell(1, 4);
for k = 1:4
    fh{k} = flight_history(sol.(seg_names{k}), params_k{k}, ['mission_' seg_names{k}]);
end

for k = [1 3]
    r  = sol.(seg_names{k});
    nm = ['mission_' seg_names{k}];
    plot_trajectory_results(fh{k}, params_k{k});                  % Images/mission_Sk_results.pdf
    hover = hypot(r.vx, r.vh) < p1.V_eps;
    plot_model_maps(r.dbg, models, [nm '_model_maps'], r.t, hover);
    plot_battery_results(fh{k}, params_k{k});                     % Images/mission_Sk_battery.pdf
    if isfield(activity, seg_names{k})
        plot_constraint_activity(activity.(seg_names{k}), mission.activity_rows, [nm '_constraint_activity']);
    end
end

r = sol.S2;
fprintf('\nS2 hover hold: epsilon1/2 = %.2f/%.2f deg, n1/2 = %.2f/%.2f rps, P_bus = %.0f W, I = %.1f A, U = %.1f V, SOC %.4f -> %.4f\n', ...
        rad2deg(r.epsilon1(1)), rad2deg(r.epsilon2(1)), r.n1(1), r.n2(1), r.dbg.P_bus(1), ...
        r.dbg.I_batt(1), r.dbg.U_batt(1), r.SOC(1), r.SOC(end));

r = sol.S4;
plot_model_maps(r.dbg, models, 'mission_S4_model_maps', r.t);     % Cruise design point on the maps
if cruise_time_dependent
    plot_battery_results(fh{4}, p4);                              % Images/mission_S4_battery.pdf
end

%% Whole mission (S1-S3 zoomed in on a broken axis, with the battery), and
%% S1-S3 (time in seconds) with their animation

fh_mission = concat_flight_history(fh, t0, 'mission', seg_names);
plot_mission_results(fh_mission, p1, [], struct('battery', true)); % Images/mission_results.pdf

fh_123 = concat_flight_history(fh(1:3), t0(1:3), 'mission_S1_S3', seg_names(1:3));
plot_mission_results(fh_123, p1);                                 % Images/mission_S1_S3_results.pdf
if mission.animate
    animate_trajectory(fh_123, p1);                               % Images/mission_S1_S3_animation.mp4
end

%% ====================== Local functions ======================

function seg = make_segment(name, v, params, bounds, models, registry)
% Segment of the chain with its own dynamics, path constraints, objective
% and initial guess. The cruise range is measured from the start of the
% segment, so in the joint NLP the S4 objective does not reward the
% distance flown in S1-S3
seg.name   = name;
seg.params = params;
seg.bounds = bounds;
seg.models = models;
seg.dynamics_fcn   = registry.dynamics(char(v.dynamics));
seg.constraint_fcn = registry.constraints(char(v.constraints));
seg.objective_fcn  = registry.objective(char(v.objective));
seg.guess_fcn      = registry.initial_guess(char(v.initial_guess));
if v.objective == "max_range_soc"
    obj = seg.objective_fcn;
    seg.objective_fcn = @(traj, m, p) obj(segment_range(traj), m, p);
end
end

function traj = segment_range(traj)
traj.x = traj.x - traj.x(1);
end

function ceq = hold_ceq(vars, side)
% du/dt = d2u/dt2 = 0 at one end: C2 junction with a constant-control arc
d = control_end_derivatives(vars, side);
ceq = [d.du./d.scale; d.d2u./d.scale];
end

function ceq = start_match_ceq(vars, u_prev, ends_prev)
% Controls and their first two derivatives at t = 0 equal to the end of
% the previous segment (numeric), C2 junction in the chain
d = control_end_derivatives(vars, 'start');
ceq = [(d.u - u_prev(:))./d.scale; (d.du - ends_prev.du)./d.scale; (d.d2u - ends_prev.d2u)./d.scale];
end

function [T, V, P] = trim_cruise_duration(F3, x3, u3, names3, SOC_f, E_batt)
% Trimmed cruise held at the end of S3 (numeric or CasADi): bus power P
% (the model's dE/dt there), speed V and the time T to draw the energy of
% the charge left, (SOC(end of S3) - SOC_f)*E_batt, with the ideal battery
xd = F3(x3, u3);
if isnumeric(x3), xd = full(xd); end
P = xd(find(strcmp(names3, 'E')));
V = x3(find(strcmp(names3, 'vx')));
T = (x3(find(strcmp(names3, 'SOC'))) - SOC_f)*E_batt/P;
end

function res = trim_cruise_results(r3, b4, seg4, models, p4, T)
% Trimmed cruise as a results struct (layout of unpack_ocp_solution): the
% end of S3 held for T. In the trim every state is constant except
% x = x0 + V*t and E = E0 + P_bus*t (ideal battery), so it is written in
% closed form (integrating it would let the residual accelerations of the
% unresolved short-period dynamics grow over the ~minute steps); the
% cruise model gives the derivatives and outputs at each point, and SOC is
% reconstructed from the energy drawn
sn = fieldnames(b4.states);  cn = fieldnames(b4.controls);
v.state_names = sn;  v.control_names = cn;  v.nx = numel(sn);  v.nu = numel(cn);
model4 = build_continuous_model(seg4.dynamics_fcn, seg4.constraint_fcn, v, models, p4, b4);
x0 = cellfun(@(n) r3.(n)(end), sn);
u0 = cellfun(@(n) r3.(n)(end), cn);
xd = full(model4.F(x0, u0));

M = 11;
t = linspace(0, T, M);
X = repmat(x0, 1, M);
X(strcmp(sn, 'x'), :) = x0(strcmp(sn, 'x')) + x0(strcmp(sn, 'vx'))*t;
X(strcmp(sn, 'E'), :) = x0(strcmp(sn, 'E')) + xd(strcmp(sn, 'E'))*t;
U = repmat(u0, 1, M);

res.tf = T;
res.t  = t;
for i = 1:numel(sn), res.(sn{i}) = X(i,:); end
for i = 1:numel(cn), res.(cn{i}) = U(i,:); end
F_pts = model4.F.map(M);
[xdot, c, ceq, dbg] = F_pts(X, U);
xdot = full(xdot);  dbg = full(dbg);
for i = 1:numel(sn), res.xdot.(sn{i}) = xdot(i,:); end
for k = 1:numel(model4.dbg_names), res.dbg.(model4.dbg_names{k}) = dbg(k,:); end
res.c_path   = full(c);
res.ceq_path = full(ceq);
res = add_ideal_soc(res, r3.SOC(end), p4.E_batt);
end

function res = add_ideal_soc(res, SOC0, E_batt)
% SOC of the trimmed cruise with the ideal battery: charge drawn = energy
% drawn/E_batt, from the SOC at the start of the segment. Battery current
% and voltage are not modelled (NaN in the plots)
res.SOC = SOC0 - (res.E - res.E(1))/E_batt;
end

function t = shepherd_discharge_time(P_bus, SOC0, SOC_f, batt)
% Time to discharge the Shepherd pack from SOC0 to SOC_f at constant bus
% power (1 s explicit steps, last step interpolated onto SOC_f)
dt = 1; SOC = SOC0; t = 0;
while SOC > SOC_f
    op = battery_shepherd(P_bus, SOC, batt);
    if op.disc < 0
        warning('main_mission_optimizer:shepherd', 'The pack cannot deliver %.0f W below SOC = %.3f.', P_bus, SOC);
        return
    end
    SOC_next = SOC - op.I/batt.Q*dt;
    if SOC_next <= SOC_f
        t = t + dt*(SOC - SOC_f)/(SOC - SOC_next);
        return
    end
    SOC = SOC_next; t = t + dt;
end
end

function bounds = free_start(bounds)
% Initial values and initial-derivative (trim) conditions freed: in the
% joint NLP they are set by the linkage with the previous phase
for f = fieldnames(bounds.states)'
    bounds.states.(f{1}).x0 = NaN;
    if isfield(bounds.states.(f{1}), 'dx0')
        bounds.states.(f{1}) = rmfield(bounds.states.(f{1}), 'dx0');
    end
end
end

function [x, u] = end_point(res, vars)
% Last node of a results struct as columns ordered like vars
x = cellfun(@(n) res.(n)(end), vars.state_names);
u = cellfun(@(n) res.(n)(end), vars.control_names);
end

function assert_ok(out)
if ~out.solve_ok
    error('main_mission_optimizer:chain', 'A segment of the chain did not converge: see the IPOPT log above.');
end
end

function slack = merge_slack(s)
% Bound slack of every phase in one struct (S1_x, S3_vx, ...)
slack = struct();
for p = fieldnames(s)'
    for f = fieldnames(s.(p{1}))'
        slack.([p{1} '_' f{1}]) = s.(p{1}).(f{1});
    end
end
end

function continuity_report(sol, mission, label)
% Jumps at the junctions S1/S2, S2/S3, S3/S4: states (relative to their
% magnitude), accelerations xdot, controls and their first two time
% derivatives (one-sided differences on the node histories; the hover
% hold has constant controls)
names = {'S1', 'S2', 'S3', 'S4'};
st = {'x', 'h', 'vx', 'vh', 'theta', 'q', 'E', 'SOC'};
ct = {'epsilon1', 'epsilon2', 'n1', 'n2'};
fprintf('\nContinuity at the junctions (%s): max |jump|\n', label);
fprintf('  %-8s %11s %11s %11s %11s %11s\n', 'junction', 'states', 'xdot', 'u', 'du/dt', 'd2u/dt2');
for k = 1:3
    A = sol.(names{k}); B = sol.(names{k+1});
    ds = max(cellfun(@(n) abs(B.(n)(1) - A.(n)(end))/max(1, abs(A.(n)(end))), st));
    da = max(cellfun(@(n) abs(B.xdot.(n)(1) - A.xdot.(n)(end)), {'vx', 'vh', 'q'}));
    [ua, dua, d2ua] = cellfun(@(n) end_derivs(A, n, 'end'),   ct);
    [ub, dub, d2ub] = cellfun(@(n) end_derivs(B, n, 'start'), ct);
    fprintf('  %-8s %11.2e %11.2e %11.2e %11.2e %11.2e\n', [names{k} '/' names{k+1}], ds, da, ...
            max(abs(ub - ua)), max(abs(dub - dua)), max(abs(d2ub - d2ua)));
end
fprintf('  (states relative; xdot of vx, vh [m/s^2] and q [rad/s^2]; controls in rad and rps)\n');
fprintf('  Mission ends at SOC = %.4f (target %.2f)\n', sol.S4.SOC(end), mission.SOC_f);
end

function [u, du, d2u] = end_derivs(r, name, side)
% Controls in time order (nodes and Hermite-Simpson midpoints)
t = r.t; v = r.(name);
if isfield(r, 'mid')
    [t, o] = sort([t, r.t_mid]); v = [v, r.mid.(name)]; v = v(o);
end
if strcmp(side, 'end'), t = -fliplr(t); v = fliplr(v); end
dt = t(2) - t(1);
u = v(1);
if numel(v) < 3                             % Trimmed cruise (one interval): no derivative
    du = NaN; d2u = NaN;
    return
end
du = (-3*v(1) + 4*v(2) - v(3))/(2*dt);
d2u = (v(1) - 2*v(2) + v(3))/dt^2;
if strcmp(side, 'end'), du = -du; end
end
