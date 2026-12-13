function d = control_end_derivatives(vars, side)
%CONTROL_END_DERIVATIVES Controls and their first two time derivatives at one end of a phase.
%   d.u, d.du, d.d2u: nu x 1 symbolic columns (physical units: u, du/dt,
%   d2u/dt2) at side = 'start' (t = 0) or 'end' (t = tf), from one-sided
%   finite differences on the control sequence (nodes, and midpoints when
%   the method has them, see control_sequence), with step dt = dtau*tf:
%     du/dt   = (-3u0 + 4u1 - u2)/(2dt)   (second order)
%     d2u/dt2 = (u0 - 2u1 + u2)/dt^2      (first order)
%   mirrored at the end. Used for C2 continuity of the controls at the
%   junctions of a multiphase problem: imposing du/dt = d2u/dt2 = 0 makes
%   the last (first) three control points equal, i.e. the controls join a
%   constant-control arc (hover hold) with zero rate and acceleration.
%   d.scale holds vars.u_scale to normalise the residuals.

[seq, tau] = control_sequence(vars);
seq = diag(vars.u_scale)*seq;              % Physical units
dt  = (tau(2) - tau(1))*vars.tf;

switch side
    case 'start'
        a = seq(:,1); b = seq(:,2); c = seq(:,3);
        d.du = (-3*a + 4*b - c)/(2*dt);
    case 'end'
        n = size(seq, 2);
        a = seq(:,n); b = seq(:,n-1); c = seq(:,n-2);
        d.du = (3*a - 4*b + c)/(2*dt);
    otherwise
        error('control_end_derivatives:side', 'side must be ''start'' or ''end''.');
end
d.u     = a;
d.d2u   = (a - 2*b + c)/dt^2;
d.scale = vars.u_scale(:);

end
