function trim = trim_level_flight_3GDL(V, bounds, models, params)
% Minimum-power trim of the 2Wings aircraft in level flight at speed V.
% Same force model (vtolto_forces_3GDL) and path constraints
% (vtolto_path_constraints_3GDL) as the trajectory segments, so the trim
% is an exact equilibrium of their dynamics: it is the cruise entry state
% of the transition (transition_config) and, in a multiphase problem, the
% point where the transition hands over to the cruise.
% Solves, with vx = V, vh = 0, q = 0:
%   min  P1 + P2   s.t.  Fx = Fh = M = 0,  path constraints c <= 0,
%   theta, epsilon1/2, n1/n2 within bounds.states.theta / bounds.controls
% V = 0 gives the hover trim. trim: theta, epsilon1, epsilon2, n1, n2,
% alpha, P (shaft power, both groups), P_bus, ok (IPOPT converged).

import casadi.*

C = bounds.controls;
S = bounds.states.theta;

opti = Opti();
theta = opti.variable();
e1 = opti.variable();  e2 = opti.variable();
n1 = opti.variable();  n2 = opti.variable();

Z = struct('x', 0, 'h', 0, 'vx', V, 'vh', 0, 'theta', theta, 'q', 0, ...
           'epsilon1', e1, 'epsilon2', e2, 'n1', n1, 'n2', n2);
if strcmp(params.batt.model, 'Shepherd')
    Z.SOC = params.batt.SOC0;              % Battery limits checked at the initial charge
end

F = vtolto_forces_3GDL(Z, models, params);
c = vtolto_path_constraints_3GDL(Z, models, params, bounds);

opti.subject_to([F.Fx; F.Fh; F.M]/(params.mass*params.g) == 0);
opti.subject_to(c <= 0);
opti.subject_to(S.min <= theta <= S.max);
opti.subject_to(C.epsilon1.min <= e1 <= C.epsilon1.max);
opti.subject_to(C.epsilon2.min <= e2 <= C.epsilon2.max);
opti.subject_to(C.n1.min <= n1 <= C.n1.max);
opti.subject_to(C.n2.min <= n2 <= C.n2.max);

P = F.P1 + F.P2;
opti.minimize(P/1e3);

% Start near the hover tilt at low speed, part-tilted otherwise
e_init = pi/2 - min(V/30, 1)*pi/4;
opti.set_initial(theta, 0);
opti.set_initial(e1, e_init);  opti.set_initial(e2, e_init);
opti.set_initial(n1, 50);      opti.set_initial(n2, 50);

opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'tol', 1e-10));
try
    sol = opti.solve();
    value = @(e) full(sol.value(e));
    trim.ok = true;
catch
    value = @(e) full(opti.debug.value(e));
    trim.ok = false;
    warning('trim_level_flight_3GDL:failed', 'No level-flight trim found at V = %g m/s.', V);
end

trim.V        = V;
trim.theta    = value(theta);
trim.epsilon1 = value(e1);
trim.epsilon2 = value(e2);
trim.n1       = value(n1);
trim.n2       = value(n2);
trim.alpha    = value(F.alpha);
trim.P        = value(P);
trim.P_bus    = trim.P/params.prop.eff;

end
