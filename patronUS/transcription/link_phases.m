function [ceq, names] = link_phases(varsA, varsB, xA_end, opts)
%LINK_PHASES Linkage equalities between the end of phase A and the start of phase B.
%   Multiphase continuity (each phase keeps its own dynamics, path
%   constraints and objective; only the junction is constrained here):
%     states    X_B(:,1) = xA_end, by name. xA_end is X_A(:,end), or its
%               image through a non-optimised arc in between (e.g. the
%               hover hold, hover_hold_3GDL)
%     controls  u_B(0) = u_A(tf), and, for C2 continuity,
%               du/dt and d2u/dt2 equal on both sides (control_end_derivatives)
%   With x and u continuous the accelerations xdot = f(x,u) are continuous
%   (same model on both sides); with du/dt also continuous the jerks are,
%   so the states are C2 at the junction and the controls C2.
%   opts.derivatives (default true): impose the du/dt and d2u/dt2 matching.
%   Residuals are normalised by the state/control scales of phase B.
%   names labels each block for the continuity report.

if nargin < 3 || isempty(xA_end), xA_end = varsA.X(:,end); end
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'derivatives'), opts.derivatives = true; end

%% States, by name

ia = cellfun(@(n) find(strcmp(varsA.state_names, n)), varsB.state_names);
ceq = (varsB.X(:,1) - xA_end(ia)) ./ varsB.x_scale(:);
names = {'states'};

%% Controls, by name

ja = cellfun(@(n) find(strcmp(varsA.control_names, n)), varsB.control_names);
s  = varsB.u_scale(:);
uA = diag(varsA.u_scale)*varsA.Un(:,end);   % Last control point (also on one interval)
uB = diag(varsB.u_scale)*varsB.Un(:,1);

ceq = [ceq; (uB - uA(ja))./s];
names{end+1} = 'u';
if opts.derivatives
    % Needs three control points on each side (control_end_derivatives)
    dA = control_end_derivatives(varsA, 'end');
    dB = control_end_derivatives(varsB, 'start');
    ceq = [ceq; (dB.du - dA.du(ja))./s; (dB.d2u - dA.d2u(ja))./s];
    names = [names, {'du/dt', 'd2u/dt2'}];
end

end
