function ocp = transcribe_ocp(vars, model, method, bounds, opts)
%TRANSCRIBE_OCP Transcribe the continuous OCP into constraints on the discrete variables.
%   On the uniform grid t_k = tau_k*tf, h = tf/N, it builds:
%     - collocation defects with method.defects (trapezoidal, Hermite-Simpson, ...)
%     - path constraints of the segment at every node, and at the interval
%       midpoints (x_m, u_m) of schemes that have them (Hermite-Simpson):
%       otherwise the free midpoint controls can violate binding limits
%       between nodes
%     - boundary conditions x(0) = x0, x(tf) = xf from bounds.states (NaN = free)
%       and, if present, xf_min <= x(tf) <= xf_max
%     - terminal derivative conditions dx/dt(tf) = dxf, if present: with
%       dxf = 0 on velocities and rates the final state is an equilibrium
%       (trimmed), not just a point where the velocity crosses zero
%     - periodic conditions x(tf) = x(0), if periodic is true: the state
%       is free at both ends but equal (e.g. the cruise speed, so the
%       segment gets no free kinetic energy from its end points)
%     - initial derivative conditions dx/dt(0) = dx0, if present: a segment
%       that starts from an equilibrium (e.g. the transition from a trimmed
%       hover) starts with zero accelerations, not just zero velocity
%     - actuator rate limits |du/dt| <= rate_max on controls that set
%       rate_max (control_rate_constraints)
%   Defects and boundary conditions are divided by vars.x_scale so all
%   states weigh alike in IPOPT. Output follows the cruise convention:
%     ocp.c <= 0,  ocp.ceq == 0  with ceq = [defects; path ceq; boundary]
%   ocp.traj holds the symbolic node histories by name (plus t, tf) and is
%   what the objective functions receive.
%
%   opts (optional):
%     skip_path_start  true: no path constraints at the first node. For a
%                      phase of a multiphase problem whose first node is
%                      linked (states and controls) to the last node of the
%                      previous phase, where that phase already imposes them:
%                      repeating them gives duplicated (degenerate) active
%                      constraints, e.g. phi = 90 deg at the hover trim.
%                      ocp.path_nodes lists the nodes that carry them.

import casadi.*

if nargin < 5, opts = struct(); end

N = vars.N;
h = vars.tf/N;

%% Continuous model at the nodes

F_nodes = model.F.map(N+1);
[Fk, c_path, ceq_path] = F_nodes(vars.X, vars.U);

path_nodes = 1:N+1;
if isfield(opts, 'skip_path_start') && opts.skip_path_start
    path_nodes = 2:N+1;
end
c_path   = c_path(:, path_nodes);
ceq_path = ceq_path(:, path_nodes);
ocp.path_nodes = path_nodes;

%% Collocation defects

[defects, Xm] = method.defects(model.F, vars, Fk, h);
defects = defects ./ repmat(vars.x_scale, 1, N);

%% Path constraints at the midpoints

c_mid   = MX(0, 1);
ceq_mid = MX(0, 1);
if ~isempty(Xm)
    F_mid = model.F.map(N);
    [~, c_m, ceq_m] = F_mid(Xm, vars.Um);
    c_mid   = c_m(:);
    ceq_mid = ceq_m(:);
end

%% Boundary conditions

bc      = {};
bc_ineq = {};
bc_ineq_names = {};
for i = 1:vars.nx
    name = vars.state_names{i};
    cfg  = bounds.states.(name);
    if ~isnan(cfg.x0)
        bc{end+1, 1} = (vars.X(i,1)   - cfg.x0)/vars.x_scale(i); %#ok<AGROW>
    end
    if ~isnan(cfg.xf)
        bc{end+1, 1} = (vars.X(i,end) - cfg.xf)/vars.x_scale(i); %#ok<AGROW>
    end
    if isfield(cfg, 'xf_max')
        bc_ineq{end+1, 1} = (vars.X(i,end) - cfg.xf_max)/vars.x_scale(i); %#ok<AGROW>
        bc_ineq_names{end+1} = sprintf('%s(tf) <= %g', name, cfg.xf_max); %#ok<AGROW>
    end
    if isfield(cfg, 'xf_min')
        bc_ineq{end+1, 1} = (cfg.xf_min - vars.X(i,end))/vars.x_scale(i); %#ok<AGROW>
        bc_ineq_names{end+1} = sprintf('%s(tf) >= %g', name, cfg.xf_min); %#ok<AGROW>
    end
    if isfield(cfg, 'dxf') && ~isnan(cfg.dxf)
        bc{end+1, 1} = (Fk(i,end) - cfg.dxf)/vars.x_scale(i); %#ok<AGROW>
    end
    if isfield(cfg, 'dx0') && ~isnan(cfg.dx0)
        bc{end+1, 1} = (Fk(i,1) - cfg.dx0)/vars.x_scale(i); %#ok<AGROW>
    end
    if isfield(cfg, 'periodic') && cfg.periodic
        bc{end+1, 1} = (vars.X(i,end) - vars.X(i,1))/vars.x_scale(i); %#ok<AGROW>
    end
end
bc      = vertcat(bc{:});
bc_ineq = vertcat(bc_ineq{:});

%% Actuator rate limits

[rate_c, ocp.rate_rows] = control_rate_constraints(vars, bounds);

%% NLP constraints

% Midpoint rows go last, so the node rows keep the layout that
% report_constraint_activity reads
ocp.c   = [c_path(:); bc_ineq; rate_c; c_mid];
ocp.ceq = [defects(:); ceq_path(:); bc; ceq_mid];

ocp.n_defects = vars.nx*N;
ocp.n_path_c  = model.n_c*numel(path_nodes);
ocp.n_path_eq = model.n_ceq*numel(path_nodes);
ocp.n_bc      = size(bc, 1);
ocp.n_bc_ineq = size(bc_ineq, 1);
ocp.bc_ineq       = bc_ineq;       % For report_constraint_activity
ocp.bc_ineq_names = bc_ineq_names;
ocp.n_rate    = size(rate_c, 1);
ocp.n_path_c_mid  = size(c_mid, 1);
ocp.n_path_eq_mid = size(ceq_mid, 1);
ocp.n_ineq    = ocp.n_path_c + ocp.n_bc_ineq + ocp.n_rate + ocp.n_path_c_mid;
ocp.n_eq      = ocp.n_defects + ocp.n_path_eq + ocp.n_bc + ocp.n_path_eq_mid;

%% Symbolic trajectory by name (for objectives)

ocp.traj.tf = vars.tf;
ocp.traj.t  = vars.tau*vars.tf;
for i = 1:vars.nx
    ocp.traj.(vars.state_names{i}) = vars.X(i,:);
end
for i = 1:vars.nu
    ocp.traj.(vars.control_names{i}) = vars.U(i,:);
end
% State derivatives at the nodes (model f(x,u)), for objectives on the
% accelerations (e.g. minimum jerk of the transition)
for i = 1:vars.nx
    ocp.traj.xdot.(vars.state_names{i}) = Fk(i,:);
end

end
