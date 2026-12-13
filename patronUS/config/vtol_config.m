function [params, bounds, models] = vtol_config(versions, link)
% VTOL take-off segment configuration.
% Aircraft data (mass, geometry, propellers, atmosphere) and models are taken
% from cruise_config so both segments share one aircraft definition; only
% the segment parameters and the trajectory bounds are defined here.
%
% link (optional): mission-level overrides (main_mission_optimizer). Fields:
%   h_to [m] climb height of the take-off

import casadi.*

if nargin < 2, link = struct(); end

if versions.AC_version == "2Wings"

    [params, ~, models] = cruise_config(versions);

    % Phase-specific parameters
    params.phase = 'vtolto';
    params.h_to  = 30;                             % [m] Take-off target altitude
    params.x_TO  = 2;                            % [m] Max horizontal displacement at the end of the take-off
    params.V_eps = 0.5;                            % [m/s] Airspeed regularisation at hover
    if isfield(link, 'h_to'), params.h_to = link.h_to; end

    % Battery (ideal or Shepherd pack, params.batt): set by battery_config
    % inside cruise_config, with versions.Batt_version

    % Transcription
    params.ocp        = struct();
    params.ocp.N      = 40;                       % Number of collocation intervals
    params.ocp.tf_ref = 10;                        % [s] Reference time (min-time objective scaling)
    params.ocp.reg_weight = 1e-3;                  % [-] Control-rate regulariser (control_rate_penalty), 0 = off

    % Post-processing
    params.post.animate = true;                    % Animation of forces/moments along the trajectory (Images/vtolto_animation.mp4)

    % Flat initial guess: built for each tf in the sweep, the feasible one
    % with the lowest objective feeds the first stage
    params.ocp.tf_sweep      = [5 10 15];          % [s]
    params.ocp.guess_dyn_tol = 0.05;               % [-] Max relative dynamics residual of a feasible guess

    tf_init = 15;                                  % [s]

    % States: x0/xf are the boundary conditions (NaN = free)
    % Optional xf_min/xf_max: inequality on the final state
    % Optional dxf: final derivative (dxf = 0 on vx, vh, q: trimmed hover at tf,
    % forces and pitching moment balanced, not just zero velocity)
    % init: scalar (constant guess) or [start end] (linear guess)
    % x, vx >= 0: no backwards flight (alpha in vtolto_forces_3GDL assumes u_b >= 0)
    bounds.states.x     = struct('min', 0,            'max', 200,             'x0', 0, 'xf', NaN,         'init', 0, 'xf_max', params.x_TO);
    bounds.states.h     = struct('min', 0,            'max', 1.2*params.h_to,  'x0', 0, 'xf', params.h_to, 'init', [0 params.h_to]);
    bounds.states.vx    = struct('min', 0,         'max', 30,               'x0', 0, 'xf', 0,           'init', 0, 'dxf', 0);
    bounds.states.vh    = struct('min', -5,           'max', 10,               'x0', 0, 'xf', 0,           'init', params.h_to/tf_init, 'dxf', 0);
    bounds.states.theta = struct('min', deg2rad(-20), 'max', deg2rad(20),      'x0', 0, 'xf', 0,           'init', 0);
    bounds.states.q     = struct('min', -0.6,         'max', 0.6,              'x0', 0, 'xf', 0,           'init', 0, 'dxf', 0); % Rad/s
    bounds.states.E     = struct('min', 0,            'max', params.E_batt,    'x0', 0, 'xf', NaN,         'init', [0 0.01*params.E_batt]); % Consumed energy
    if strcmp(params.batt.model, 'Shepherd')
        SOC0 = params.batt.SOC0;
        bounds.states.SOC = struct('min', 0.05, 'max', 1, 'x0', SOC0, 'xf', NaN, 'init', [SOC0 SOC0 - 0.02]); % State of charge
    end

    % Controls
    % Optional rate_max: actuator rate limit |du/dt| <= rate_max (control_rate_constraints)
    % PLACEHOLDERS, to check with the servo and motor datasheets
    rate_tilt = deg2rad(45);                       % [rad/s] Tilt servo slew rate
    rate_rps  = 50;                                % [rps/s] Motor spin-up/down rate
    bounds.controls.epsilon1 = struct('min', deg2rad(0), 'max', deg2rad(110),      'init', deg2rad(90), 'rate_max', rate_tilt);
    bounds.controls.epsilon2 = struct('min', deg2rad(0), 'max', deg2rad(110),      'init', deg2rad(90), 'rate_max', rate_tilt);
    bounds.controls.n1       = struct('min', 10,         'max', params.prop.max_rps, 'init', 50,         'rate_max', rate_rps);
    bounds.controls.n2       = struct('min', 10,         'max', params.prop.max_rps, 'init', 50,         'rate_max', rate_rps);
    % bounds.controls.deltae = struct('min', deg2rad(-20), 'max', deg2rad(20), 'init', 0); % Not in the tail model yet

    % Final time
    bounds.time.tf = struct('min', 2, 'max', 60, 'init', tf_init);

else
    warning('AC version unknown')

end
