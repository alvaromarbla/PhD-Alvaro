function res = hover_hold_results(model, state_names, control_names, x0, u0, T, M)
%HOVER_HOLD_RESULTS Hover hold (S2) as a results struct (layout of unpack_ocp_solution).
%   Propagates the hover from x0 with the controls held at u0 for T seconds
%   (hover_hold_3GDL, M RK4 steps) and evaluates the continuous model at
%   the M+1 points, so flight_history and the plotting functions treat it
%   like any optimised segment. x0, u0: numeric columns ordered as
%   state_names / control_names (those of the take-off).

[X, t] = hover_hold_3GDL(model.F, x0(:), u0(:), T, M);
U = repmat(u0(:), 1, M+1);

res.tf = T;
res.t  = t;
for i = 1:numel(state_names)
    res.(state_names{i}) = X(i,:);
end
for i = 1:numel(control_names)
    res.(control_names{i}) = U(i,:);
end

F_pts = model.F.map(M+1);
[xdot, c, ceq, dbg] = F_pts(X, U);
xdot = full(xdot);
dbg  = full(dbg);
for i = 1:numel(state_names)
    res.xdot.(state_names{i}) = xdot(i,:);
end
for k = 1:numel(model.dbg_names)
    res.dbg.(model.dbg_names{k}) = dbg(k,:);
end
res.c_path   = full(c);
res.ceq_path = full(ceq);

end
