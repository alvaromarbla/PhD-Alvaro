function [params, bounds, models] = transition_config(versions, link)
% Hover-to-cruise transition segment configuration (2Wings).
% The aircraft (mass, geometry, propellers, atmosphere, battery), models and
% actuators (tilt/rps ranges and rate limits) are inherited from
% vtol_config, so the VTOL take-off and the transition share one definition
% of the vehicle; only the segment parameters, the trajectory bounds and
% the boundary conditions are set here.
%
% Segment: starts in a trimmed hover at h0 (end of the VTOL take-off) and
% ends in trimmed level flight at V_f, at the same altitude h_f:
%   t = 0:  x = 0, vx = vh = 0, theta = q = 0, accelerations zero
%           (dx0 = 0 on vx, vh, q: trimmed hover, which forces
%           epsilon1 = epsilon2 = 90 deg and sets n1, n2)
%   t = tf: vx = V_f, vh = 0, h = h_f, theta = theta_f, q = 0,
%           accelerations zero (dxf = 0 on vx, vh, q -> trimmed cruise),
%           with theta_f the pitch of the minimum-power level-flight trim
%           at V_f (trim_level_flight_3GDL) by default
%   x(tf) and tf free; h >= 0 (ground) along the way.
%
% link (optional): conditions handed over by the previous segment, for the
% VTOL take-off -> transition -> cruise pipeline. Fields (all optional):
%   h0   [m]  altitude at the start (end of the take-off)
%   SOC0 [-]  state of charge at the start (Shepherd battery)
%   theta_f [rad] pitch at the end (e.g. from the cruise segment's trim)
%   V_f  [m/s] speed at the end (e.g. the max-range speed of the cruise)
%   x0   [m]  horizontal position at the start (mission coordinates)
%   E0   [J]  energy already consumed at the start (mission total)
% Without it the standalone values of params.tr are used. In a multiphase
% formulation these become linkage constraints between the phases.

import casadi.*

if nargin < 2, link = struct(); end

if versions.AC_version ~= "2Wings"
    error('transition_config:AC', 'The transition is only modelled for the 2Wings aircraft.');
end

[params, bounds_vto, models] = vtol_config(versions);

%% Phase-specific parameters

params.phase = 'transition';
params.tr = struct();
params.tr.h0      = 30;                        % [m] Altitude at the start (end of the take-off, H)
params.tr.h_f     = params.tr.h0;              % [m] Altitude at the end (same as the start)
params.tr.V_f     = 22;                        % [m/s] Horizontal speed at the end (cruise entry)
params.tr.theta_f = 'cruise_trim';            % Pitch at the end: 'cruise_trim' (minimum-power level-flight
                                               % trim at V_f, trim_level_flight_3GDL), a value [rad], or NaN (free)
params.tr.dh_max  = 20;                        % [m] Max climb above the start altitude during the transition

if isfield(link, 'h0'), params.tr.h0 = link.h0; params.tr.h_f = link.h0; end
if isfield(link, 'theta_f'), params.tr.theta_f = link.theta_f; end
if isfield(link, 'V_f'), params.tr.V_f = link.V_f; end
x0 = 0; if isfield(link, 'x0'), x0 = link.x0; end
E0 = 0; if isfield(link, 'E0'), E0 = link.E0; end
SOC0 = params.batt.SOC0;
if isfield(link, 'SOC0'), SOC0 = link.SOC0; end

% Battery (ideal or Shepherd pack, params.batt), aerodynamic regularisation
% at hover (params.V_eps) and post-processing: as in vtol_config

%% Transcription

params.ocp.N          = 50;                    % Number of collocation intervals
params.ocp.tf_ref     = 10;                    % [s] Reference time (objective scaling)
params.ocp.reg_weight = 1e-3;                  % [-] Control-rate regulariser (control_rate_penalty), 0 = off

% Minimum-jerk objective (transition_objective_min_jerk):
%   J = 1/tf_ref*int((jx^2 + jh^2)/jerk_ref^2 + w_ang*(dqdot/dt)^2/ang_jerk_ref^2) dt + w_time*tf/tf_ref
% The jerk integral alone decreases with tf (~ dV^2/tf^3): with tf free it
% would stretch the transition up to bounds.time.tf.max, so a time term
% (w_time > 0) is needed to get a finite duration.
params.ocp.jerk_ref     = params.g;            % [m/s^3] Linear jerk scale (1 g per second)
params.ocp.ang_jerk_ref = 1;                   % [rad/s^3] Angular jerk scale
params.ocp.w_ang        = 1;                   % [-] Weight of the pitch jerk
params.ocp.w_time       = 0.1;                 % [-] Weight of the duration (0 = pure jerk, tf -> tf_max)

% Flat initial guess: built for each tf in the sweep, the feasible one
% with the lowest objective feeds the first stage
params.ocp.tf_sweep      = [8 12 16 20];       % [s]
params.ocp.guess_dyn_tol = 0.05;               % [-] Max relative dynamics residual of a feasible guess

tf_init = 12;                                  % [s]

%% States
% x0/xf boundary conditions (NaN = free), dx0/dxf derivative conditions at
% the start/end (trim), init: scalar or [start end] guess
% vx >= 0: no backwards flight (alpha in vtolto_forces_3GDL assumes u_b >= 0)
% h >= 0: the aircraft must not touch the ground

V_f  = params.tr.V_f;
h0   = params.tr.h0;
h_f  = params.tr.h_f;
x_max = 4*V_f*60;                              % [m] Generous: x(tf) is free

theta_lim = deg2rad(20);

% Final pitch from the cruise trim: same force model and limits as the
% segment, so the end state is an exact equilibrium of its dynamics.
% params.tr.trim_f keeps the whole trim (tilts, rps, power) for reference
% and, in a multiphase problem, as the start of the cruise segment
if ischar(params.tr.theta_f) || isstring(params.tr.theta_f)
    bounds_trim.states.theta = struct('min', -theta_lim, 'max', theta_lim);
    bounds_trim.controls     = bounds_vto.controls;
    params.tr.trim_f  = trim_level_flight_3GDL(V_f, bounds_trim, models, params);
    params.tr.theta_f = params.tr.trim_f.theta;
    fprintf('Cruise trim at %g m/s: theta = %.2f deg, epsilon1/2 = %.1f/%.1f deg, n1/2 = %.1f/%.1f rps, P_bus = %.0f W\n', ...
        V_f, rad2deg(params.tr.trim_f.theta), rad2deg(params.tr.trim_f.epsilon1), rad2deg(params.tr.trim_f.epsilon2), ...
        params.tr.trim_f.n1, params.tr.trim_f.n2, params.tr.trim_f.P_bus);
end
theta_init = params.tr.theta_f;
if isnan(theta_init), theta_init = 0; end

bounds.states.x     = struct('min', 0,            'max', x0 + x_max,           'x0', x0, 'xf', NaN,                'init', x0 + [0 V_f*tf_init/2]);
bounds.states.h     = struct('min', 0,            'max', h0 + params.tr.dh_max, 'x0', h0, 'xf', h_f,                'init', h0);
bounds.states.vx    = struct('min', 0,            'max', 1.4*V_f,              'x0', 0,  'xf', V_f,                'init', [0 V_f], 'dx0', 0, 'dxf', 0);
bounds.states.vh    = struct('min', -5,           'max', 5,                    'x0', 0,  'xf', 0,                  'init', 0,       'dx0', 0, 'dxf', 0);
bounds.states.theta = struct('min', -theta_lim,   'max', theta_lim,            'x0', 0,  'xf', params.tr.theta_f,  'init', [0 theta_init]);
bounds.states.q     = struct('min', -0.6,         'max', 0.6,                  'x0', 0,  'xf', 0,                  'init', 0,       'dx0', 0, 'dxf', 0); % Rad/s
bounds.states.E     = struct('min', 0,            'max', params.E_batt,        'x0', E0, 'xf', NaN,                'init', E0 + [0 0.01*params.E_batt]); % Consumed energy (from E0)
if strcmp(params.batt.model, 'Shepherd')
    bounds.states.SOC = struct('min', 0.05, 'max', 1, 'x0', SOC0, 'xf', NaN, 'init', [SOC0 SOC0 - 0.02]); % State of charge
end

%% Controls
% Ranges and rate limits as in the take-off.
% The rotors start vertical without imposing epsilon1 = epsilon2 = 90 deg:
% the hover trim at t = 0 (vx = vh = theta = 0 and dx0 = 0 on vx, vh, q)
% already forces it, as Fx = 0 and M = 0 only hold together with both
% tilts at 90 deg when xw ~= xtw (CH = 0). Imposing it as well makes the
% constraint phi = alpha + epsilon <= 90 deg active at t = 0 with no free
% variable left (degenerate), and IPOPT reports a local infeasibility.

bounds.controls = bounds_vto.controls;
bounds.controls.epsilon1.init = [deg2rad(90) deg2rad(10)];
bounds.controls.epsilon2.init = [deg2rad(90) deg2rad(10)];

%% Final time

bounds.time.tf = struct('min', 2, 'max', 60, 'init', tf_init);

end
