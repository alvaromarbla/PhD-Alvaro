function guess = cruise_trim_guess_3GDL(bounds, models, params, tf)
% Initial guess of the cruise segment: steady level flight held constant.
%   x(t) = V0*t, h = h0, vx = V0, vh = 0, theta = theta_trim, q = 0
% with the controls of the minimum-power level-flight trim at V0
% (trim_level_flight_3GDL, same force model and path constraints as the
% segment), so the guess is an exact equilibrium of the dynamics and meets
% the trim conditions at both ends (dx0 = dxf = 0).
% The battery is discharged at the constant trim bus power P_bus:
%   Shepherd: SOC from SOC(0) down to SOC_f (explicit integration, 1 s
%             step), which gives tf, the range and the energy drawn
%   ideal:    tf = E(tf)/P_bus, with the energy budget E(tf) of the config
% tf (optional, NaN = from the discharge above): duration of the guess,
% for select_initial_guess; the discharge is then cut or extended to it.
% guess has the layout of unpack_ocp_solution (t, tf, <state>, <control>).

S = bounds.states;

V0 = S.vx.x0;
if isnan(V0), V0 = mean(S.vx.init); end

trim = trim_level_flight_3GDL(V0, bounds, models, params);
if ~trim.ok
    warning('cruise_trim_guess_3GDL:trim', 'No level-flight trim at %g m/s: the guess is not an equilibrium.', V0);
end
P_bus = trim.P_bus;

%% Duration and battery discharge at constant power

shepherd = strcmp(params.batt.model, 'Shepherd');
if nargin < 4 || isnan(tf)
    if shepherd
        tf = discharge_time(P_bus, S.SOC.x0, S.SOC.xf, params.batt, bounds.time.tf.max);
    else
        tf = (S.E.xf - S.E.x0)/P_bus;          % Energy budget from E(0) (mission-cumulative E)
    end
end

n_pts = 201;
t = linspace(0, tf, n_pts);

if shepherd
    % Fine explicit integration, resampled on the guess grid
    dt = 1;                                            % [s]
    t_fine = [0:dt:tf, tf];
    SOC = zeros(size(t_fine));
    SOC(1) = S.SOC.x0;
    for k = 1:numel(t_fine)-1
        op = battery_shepherd(P_bus, SOC(k), params.batt);
        SOC(k+1) = SOC(k) - op.I/params.batt.Q*(t_fine(k+1) - t_fine(k));
    end
    [t_fine, iu] = unique(t_fine);
    guess.SOC = interp1(t_fine, SOC(iu), t);
end

%% Output

guess.t  = t;
guess.tf = tf;

guess.x     = S.x.x0 + V0*t;
guess.h     = S.h.x0*ones(1, n_pts);
guess.vx    = V0*ones(1, n_pts);
guess.vh    = zeros(1, n_pts);
guess.theta = trim.theta*ones(1, n_pts);
guess.q     = zeros(1, n_pts);
guess.E     = S.E.x0 + P_bus*t;

names = fieldnames(bounds.controls);
for i = 1:numel(names)
    guess.(names{i}) = trim.(names{i})*ones(1, n_pts);
end

guess.trim = trim;                                     % Steady point held (summary)

fprintf('Cruise trim guess at %g m/s: theta = %.2f deg, epsilon1/2 = %.1f/%.1f deg, n1/2 = %.1f/%.1f rps, P_bus = %.0f W, tf = %.1f min, range %.1f km\n', ...
    V0, rad2deg(trim.theta), rad2deg(trim.epsilon1), rad2deg(trim.epsilon2), trim.n1, trim.n2, P_bus, tf/60, guess.x(end)/1e3);

end

function tf = discharge_time(P_bus, SOC0, SOC_f, batt, t_max)
% Time to discharge from SOC0 to SOC_f at constant bus power (1 s steps,
% last step interpolated onto SOC_f); stops where the pack can no longer
% deliver P_bus or at t_max
dt  = 1;                                               % [s]
SOC = SOC0;
tf  = 0;
while SOC > SOC_f && tf < t_max
    op = battery_shepherd(P_bus, SOC, batt);
    if op.disc < 0
        warning('cruise_trim_guess_3GDL:power', 'The pack cannot deliver %.0f W below SOC = %.3f.', P_bus, SOC);
        return
    end
    SOC_next = SOC - op.I/batt.Q*dt;
    if SOC_next <= SOC_f
        tf = tf + dt*(SOC - SOC_f)/(SOC - SOC_next);
        return
    end
    SOC = SOC_next;
    tf  = tf + dt;
end
end
