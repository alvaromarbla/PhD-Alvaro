function [c, ceq, dbg] = cruise_path_constraints_3GDL(Z, models, params, bounds)
% Path constraints of the cruise segment: trimmed level flight at every
% collocation node (and midpoint), on top of the propulsive and battery
% limits of the take-off (vtolto_path_constraints_3GDL):
%     Fx = Fh = M = 0          zero accelerations (normalised by m*g)
% With vh(0) = q(0) = 0 (cruise_segment_config) the collocation defects
% then carry vh = 0 (gamma = 0, constant h), q = 0 (constant theta) and a
% constant vx through the whole segment: the speed is one free value that
% the optimiser picks, and only the battery state changes along the
% cruise. vh and q are not constrained here as well, since with zero
% accelerations their defects already fix them (duplicated equalities
% would make the constraint Jacobian rank-deficient).

[c, ceq, dbg] = vtolto_path_constraints_3GDL(Z, models, params, bounds);

F  = vtolto_forces_3GDL(Z, models, params);
mg = params.mass*params.g;
ceq = [ceq;
       F.Fx/mg;
       F.Fh/mg;
       F.M/mg];

end
