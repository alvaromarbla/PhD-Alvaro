function [X, t] = hover_hold_3GDL(F, x0, u0, T, M)
%HOVER_HOLD_3GDL Hover hold (mission segment S2): constant controls for a time T.
%   Not optimised: the controls are held at u0 (the trimmed hover at the end
%   of the take-off) and the state is propagated with the same continuous
%   model as the other segments (model.F of build_continuous_model) by RK4
%   with M steps. From a trimmed hover the mechanical states stay constant
%   (zero accelerations), so only the battery states change: E grows with
%   the constant bus power and SOC follows the Shepherd current.
%   Works on numeric values (chain, post-processing) and on CasADi MX
%   (inside the multiphase NLP, where it maps the end of the take-off to
%   the start of the transition).
%   X: nx x (M+1) states at t = linspace(0, T, M+1).

numeric = isnumeric(x0);
if numeric
    Fe = @(x, u) full(F(x, u));
else
    Fe = @(x, u) F(x, u);
end

h = T/M;
t = linspace(0, T, M+1);
x = x0;
X = x0;
for k = 1:M
    k1 = Fe(x,            u0);
    k2 = Fe(x + h/2*k1,   u0);
    k3 = Fe(x + h/2*k2,   u0);
    k4 = Fe(x + h*k3,     u0);
    x  = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
    X  = [X, x]; %#ok<AGROW>
end

end
