function guess = transition_flat_guess_3GDL(bounds, models, params, tf)
% Initial guess for the hover-to-cruise transition by differential flatness.
% Flat outputs (quintic splines, flat_output_spline) meeting the boundary
% conditions of transition_config with zero accelerations at both ends
% (trimmed hover -> trimmed cruise):
%   x(t):     x(0) = 0, vx(0) = 0  ->  vx(tf) = V_f. x(tf) is free in the OCP;
%             x(tf) = V_f*tf/2 makes vx(t) the smooth step 3tau^2 - 2tau^3,
%             the minimum-jerk speed profile, with no overshoot
%   h(t):     h0 -> h_f, zero vertical speed at both ends
%   theta(t): 0 -> theta_f (0 if it is free), zero rate at both ends
% The controls come from flat_inversion_3GDL. tf is the guess duration
% (default bounds.time.tf.init; select_initial_guess sweeps it).

S = bounds.states;

if nargin < 4
    tf = bounds.time.tf.init;
end
t = linspace(0, tf, 101);

V_f     = S.vx.xf;
theta_f = S.theta.xf;
if isnan(theta_f), theta_f = 0; end

xs  = flat_output_spline(t, tf, [S.x.x0,     S.vx.x0, 0], [S.x.x0 + V_f*tf/2, V_f, 0]);
hs  = flat_output_spline(t, tf, [S.h.x0,     S.vh.x0, 0], [S.h.xf,   S.vh.xf, 0]);
ths = flat_output_spline(t, tf, [S.theta.x0, S.q.x0,  0], [theta_f,  S.q.xf,  0]);

guess = flat_inversion_3GDL(t, xs, hs, ths, bounds, models, params);

end
