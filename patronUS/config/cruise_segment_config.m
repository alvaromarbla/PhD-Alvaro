function [params, bounds, models] = cruise_segment_config(versions, link)
% Cruise segment configuration (2Wings), time-history OCP.
% Third segment of the VTOL take-off -> transition -> cruise pipeline, with
% the same 3-DOF model, path constraints, actuators and transcription as
% the other two: aircraft, models and actuators (tilt/rps ranges and rate
% limits) are inherited from vtol_config, only the segment parameters, the
% trajectory bounds and the boundary conditions are set here.
%
% Why a time history: with the Shepherd battery the current needed for a
% given power grows as SOC drops, so the range for a given charge is no
% longer eta*E*V/P of one steady point. The cruise is flown from SOC0 down
% to SOC_f with tf free, maximising the range x(tf).
%
% Segment: trimmed level flight at h0 at every node:
%   path (cruise_path_constraints_3GDL): Fx = Fh = M = 0 at every node
%   t = 0:  x = 0, h = h0, vh = 0 (gamma = 0), q = 0
%   end:    SOC = SOC_f (Shepherd) or E = (SOC0 - SOC_f)*E_batt (ideal)
% With zero accelerations the defects carry vh = 0, q = 0, h = h0, a
% constant theta and a constant vx through the whole segment, so no
% condition is imposed at t = tf on them (it would duplicate those
% equalities). vx is free (V0 = NaN): one cruise speed, picked by the
% optimiser for maximum range; x(tf) and tf free.
% The initial guess flies at V_guess.
%
% link (optional): conditions handed over by the previous segment (the
% transition), for the multiphase pipeline. Fields (all optional):
%   h0     [m]   altitude at the start (= end of the transition)
%   V0     [m/s] speed at the start (NaN: free entry speed)
%   theta0 [rad] pitch at the start (NaN: free)
%   SOC0   [-]   state of charge at the start (Shepherd battery)
%   SOC_f  [-]   state of charge at the end (end of the mission)
%   x0     [m]   horizontal position at the start (mission coordinates)
%   E0     [J]   energy already consumed at the start (mission total)
%   time_dependent [true/false] (default true). false: trimmed cruise at
%          one operating point. Same aircraft (with the Shepherd pack,
%          its mass and nominal energy E_batt), but the battery is an
%          ideal energy store: the cruise ends at the energy of the same
%          charge, E(tf) - E0 = (SOC0 - SOC_f)*E_batt, with no SOC state,
%          on a single interval (N = 1). Same path constraints (trim at
%          the nodes) and objective, so it is the steady max-range trim
%          (max V/P_bus): much faster, but blind to the voltage sag.
% Without it the standalone values of params.cr are used. In a multiphase
% formulation these become linkage constraints between the phases.

import casadi.*

if nargin < 2, link = struct(); end

if versions.AC_version ~= "2Wings"
    error('cruise_segment_config:AC', 'The cruise OCP is only modelled for the 2Wings aircraft.');
end

[params, bounds_vto, models] = vtol_config(versions);

%% Phase-specific parameters

params.phase = 'cruise';
params.cr = struct();
params.cr.h0     = 30;                         % [m] Cruise altitude (end of the take-off and transition, H)
params.cr.V0     = NaN;                        % [m/s] Speed at the start (e.g. transition V_f = 22), NaN = free
params.cr.V_guess = 22;                        % [m/s] Speed of the trim initial guess (cruise_trim_guess_3GDL)
params.cr.theta0 = NaN;                        % [rad] Pitch at the start, NaN = free
params.cr.SOC_f  = 0.3;                        % [-] End of cruise: 10 % descent, transition and landing + 20 % safety reserve
params.cr.dh_max = 5;                          % [m] Altitude bounds around h0 (inactive: the trim keeps h = h0)

if isfield(link, 'h0'),     params.cr.h0     = link.h0;     end
if isfield(link, 'V0'),     params.cr.V0     = link.V0;     end
if isfield(link, 'theta0'), params.cr.theta0 = link.theta0; end
SOC0 = params.batt.SOC0;
if isfield(link, 'SOC0'), SOC0 = link.SOC0; end
params.cr.SOC0 = SOC0;
if isfield(link, 'SOC_f'), params.cr.SOC_f = link.SOC_f; end
x0 = 0; if isfield(link, 'x0'), x0 = link.x0; end
E0 = 0; if isfield(link, 'E0'), E0 = link.E0; end
params.cr.time_dependent = true;
if isfield(link, 'time_dependent'), params.cr.time_dependent = link.time_dependent; end
if ~params.cr.time_dependent
    params.batt.model = 'ideal';               % Keeps the pack's mass, E_batt and data (params.batt)
end

% Battery (ideal or Shepherd pack, params.batt), aerodynamic regularisation
% at hover (params.V_eps) and post-processing: as in vtol_config

%% Transcription
% One node every ~1.5 min: the cruise is near-trimmed, the short-period
% dynamics are not resolved (they are in the transition). The
% control-rate regulariser keeps the controls from zig-zagging between
% nodes, which the coarse grid would otherwise allow.

params.ocp.N          = 40;                    % Number of collocation intervals
if ~params.cr.time_dependent
    params.ocp.N      = 1;                     % Trim: one operating point, one interval
end
params.ocp.tf_ref     = 3600;                  % [s] Reference time
params.ocp.reg_weight = 1e-3;                  % [-] Control-rate regulariser (control_rate_penalty), 0 = off
params.ocp.x_ref      = 100e3;                 % [m] Range scaling of the objective (cruise_objective_max_range_soc)

% Trim initial guess (cruise_trim_guess_3GDL): tf follows from discharging
% the battery at the trim power, so there is nothing to sweep (NaN)
params.ocp.tf_sweep      = NaN;
params.ocp.guess_dyn_tol = 0.05;               % [-] Max relative dynamics residual of a feasible guess

params.post.animate = false;                   % Animation of forces/moments along the cruise (Images/cruise_animation.mp4, ~2.5 min to render)

%% States
% x0/xf boundary conditions (NaN = free), dx0/dxf derivative conditions at
% the start/end (trim), init: scalar or [start end] guess (overwritten by
% the trim guess)
% vx >= 0: no backwards flight (alpha in vtolto_forces_3GDL assumes u_b >= 0)

h0 = params.cr.h0;
V0 = params.cr.V0;
V_init = V0;
if isnan(V_init), V_init = params.cr.V_guess; end
theta_lim = deg2rad(20);
tf_init   = 3600;                              % [s]

if strcmp(params.batt.model, 'Shepherd')
    E_f = NaN;                                 % End fixed by SOC
else
    E_f = E0 + (SOC0 - params.cr.SOC_f)*params.E_batt; % Ideal battery: energy budget of the same charge
end

bounds.states.x     = struct('min', 0,          'max', x0 + 300e3,          'x0', x0,               'xf', NaN, 'init', x0 + [0 V_init*tf_init]);
bounds.states.h     = struct('min', h0 - params.cr.dh_max, 'max', h0 + params.cr.dh_max, 'x0', h0, 'xf', NaN, 'init', h0);
bounds.states.vx    = struct('min', 10,         'max', 40,                  'x0', V0,               'xf', NaN, 'init', V_init);
bounds.states.vh    = struct('min', -2,         'max', 2,                   'x0', 0,                'xf', NaN, 'init', 0);
bounds.states.theta = struct('min', -theta_lim, 'max', theta_lim,           'x0', params.cr.theta0, 'xf', NaN, 'init', 0);
bounds.states.q     = struct('min', -0.6,       'max', 0.6,                 'x0', 0,                'xf', NaN, 'init', 0); % Rad/s
bounds.states.E     = struct('min', 0,          'max', params.E_batt,       'x0', E0,               'xf', E_f, 'init', E0 + [0 0.7*params.E_batt]); % Consumed energy (from E0)
if strcmp(params.batt.model, 'Shepherd')
    bounds.states.SOC = struct('min', 0.05, 'max', 1, 'x0', SOC0, 'xf', params.cr.SOC_f, 'init', [SOC0 params.cr.SOC_f]); % State of charge
end

%% Controls
% Ranges and rate limits as in the take-off and transition

bounds.controls = bounds_vto.controls;

%% Final time
% scale: tf/scale is the decision variable (the cruise lasts ~1 h)

bounds.time.tf = struct('min', 60, 'max', 6*3600, 'init', tf_init, 'scale', 3600);

end
