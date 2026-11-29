function obj_fun = transition_objective_min_jerk(traj, models, params)
% Minimum jerk of the hover-to-cruise transition (smooth transition).
%   J = 1/tf_ref * int_0^tf [ (jx^2 + jh^2)/jerk_ref^2
%                             + w_ang*(d^3 theta/dt^3)^2/ang_jerk_ref^2 ] dt
%       + w_time*tf/tf_ref
% jx = d(ax)/dt, jh = d(ah)/dt are the inertial linear jerks and
% d^3theta/dt^3 = d(qdot)/dt the pitch jerk. The accelerations are the model
% derivatives f(x,u) at the nodes (traj.xdot, from transcribe_ocp), so the
% jerk is their finite difference between nodes and the integral is
% sum(diff(a)^2)/dt: the jerk is not a state, it comes from the controls.
% The time term keeps tf finite: the jerk integral alone scales as ~1/tf^3
% and would push tf to its upper bound (see transition_config).
% traj may also be an initial guess with the same layout and an xdot field
% (transition_flat_guess_3GDL), so select_initial_guess can rank guesses.

if ~isfield(traj, 'xdot')
    error('transition_objective_min_jerk:xdot', 'The trajectory has no xdot field (accelerations).');
end

o  = params.ocp;
dt = traj.t(2) - traj.t(1);             % Uniform grid (symbolic tf/N in the NLP)

% Increments of the accelerations between nodes (indexing and inner
% products work on both CasADi MX rows and numeric guesses)
dax = traj.xdot.vx(2:end) - traj.xdot.vx(1:end-1);
dah = traj.xdot.vh(2:end) - traj.xdot.vh(1:end-1);
daq = traj.xdot.q(2:end)  - traj.xdot.q(1:end-1);

J_lin = (dax*dax' + dah*dah')/dt/o.jerk_ref^2;
J_ang = (daq*daq')/dt/o.ang_jerk_ref^2;

obj_fun = (J_lin + o.w_ang*J_ang)/o.tf_ref + o.w_time*traj.tf/o.tf_ref;

end
