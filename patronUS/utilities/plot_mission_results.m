function plot_mission_results(fh, params, name, opts)
% Results page of a multiphase mission (fh from concat_flight_history):
% path, velocities, attitude, tilt angles, rotor speeds and power, each
% phase marked at its junctions.
% name: output PDF in Images/ (default [fh.segment '_results'])
% opts:
%   battery  (false) add the battery panels (bus power against the power
%            the pack can deliver, SOC and energy drawn, current and
%            terminal voltage), so one page covers the mission and its battery
%   zoom     (auto) broken time and x axes: the phases before the last one
%            take the left zoom_w of the axis (s, m) and the last one the
%            rest (min, km). Auto: on when the last phase lasts more than
%            10 times all the others together (a cruise after a take-off,
%            hover and transition of a few seconds)
%   zoom_w   (0.4) fraction of the axis given to the zoomed phases

if nargin < 3 || isempty(name), name = [fh.segment '_results']; end
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'battery'), opts.battery = false; end
if ~isfield(opts, 'zoom_w'),  opts.zoom_w  = 0.4;  end
n_ph = numel(fh.phase_labels);
t_b  = fh.phase_t0(end);                       % Start of the last phase
if ~isfield(opts, 'zoom')
    opts.zoom = n_ph > 1 && (fh.phase_tf(end) - t_b) > 10*(t_b - fh.phase_t0(1));
end

%% Axes: plain, or broken at the start of the last phase

if opts.zoom
    i_b = find(fh.phase == n_ph, 1) - 1;       % Junction node
    T = broken_axis(fh.t(1), t_b, fh.t(end), opts.zoom_w, 's', 60, 'min', '$t$');
    X = broken_axis(min(fh.x), fh.x(i_b), max(fh.x), opts.zoom_w, 'm', 1e3, 'km', '$x$');
else
    T = plain_axis(fh.t, 120, 60, 's', 'min', '$t$');
    X = plain_axis(fh.x - min(fh.x), 2e3, 1e3, 'm', 'km', '$x$');
    X.f = @(x) (x - min(fh.x))/X.div;
end
t = T.f(fh.t);

col = lines(n_ph);
n_rows = 3 + opts.battery;
fig = figure('Name', ['Mission: ' name], 'Position', [100 100 1100 270*n_rows]);

%% Path

ax = subplot(n_rows,2,1); hold on; grid on;
for k = 1:n_ph
    i = phase_idx(fh, k);
    plot(X.f(fh.x(i)), fh.h(i), '-', 'Color', col(k,:), 'LineWidth', 1.8);
end
style_axis(ax, X);
ylabel('$h$ [m]'); title('Trajectory');
legend(fh.phase_labels, 'Location', 'best');
ylim(ax, [min(fh.h) - 2, max(fh.h) + 5]);

%% Velocities

ax = subplot(n_rows,2,2); hold on; grid on;
plot(t, fh.vx, 'LineWidth', 1.5); plot(t, fh.vh, 'LineWidth', 1.5); plot(t, fh.V, 'k--', 'LineWidth', 1.5);
finish_time_axis(ax, T, fh);
ylabel('[m/s]'); title('Velocities'); legend('$v_x$', '$v_h$', '$V$', 'Location', 'best');

%% Attitude

ax = subplot(n_rows,2,3); hold on; grid on;
plot(t, rad2deg(fh.theta), 'LineWidth', 1.5); plot(t, rad2deg(fh.alpha), 'LineWidth', 1.5); plot(t, rad2deg(fh.gamma), 'LineWidth', 1.5);
finish_time_axis(ax, T, fh);
ylabel('[deg]'); title('Attitude'); legend('$\theta$', '$\alpha$', '$\gamma$', 'Location', 'best');

%% Tilt angles

ax = subplot(n_rows,2,4); hold on; grid on;
plot(t, rad2deg(fh.epsilon1), 'LineWidth', 1.5); plot(t, rad2deg(fh.epsilon2), 'LineWidth', 1.5);
finish_time_axis(ax, T, fh);
ylabel('[deg]'); title('Tilt angles'); legend('$\epsilon_1$', '$\epsilon_2$', 'Location', 'best');

%% Propeller speed

ax = subplot(n_rows,2,5); hold on; grid on;
plot(t, fh.n1, 'LineWidth', 1.5); plot(t, fh.n2, 'LineWidth', 1.5);
yline(params.prop.max_rps, 'r--');
finish_time_axis(ax, T, fh);
ylabel('[rps]'); title('Propeller speed'); legend('$n_1$', '$n_2$', 'Location', 'best');

shepherd = ~all(isnan(fh.SOC));

if ~opts.battery || ~shepherd
    %% Power and energy (one panel)
    ax = subplot(n_rows,2,6); hold on; grid on;
    yyaxis left;  plot(t, fh.P_bus/1e3, 'LineWidth', 1.5); ylabel('$P_{bus}$ [kW]');
    yyaxis right; plot(t, 100*fh.E/params.E_batt, 'LineWidth', 1.5); ylabel('[\%]');
    names = {'$P_{bus}$', '$E/E_{batt}$'};
    if shepherd
        plot(t, 100*fh.SOC, '--', 'LineWidth', 1.5); names{end+1} = '$SOC$';
    end
    yyaxis left; finish_time_axis(ax, T, fh);
    title('Power and energy'); legend(names, 'Location', 'best');
else
    b = params.batt;
    U_oc = b.E0 + b.A*exp(-b.B*(1 - fh.SOC));

    %% Bus power against the power the pack can deliver
    ax = subplot(n_rows,2,6); hold on; grid on;
    plot(t, fh.P_bus/1e3, 'LineWidth', 1.5);
    plot(t, U_oc.^2./(4*(b.R + b.K./fh.SOC))/1e3, 'r--', 'LineWidth', 1.2);
    finish_time_axis(ax, T, fh);
    ylabel('[kW]'); title('Bus power'); legend('$P_{bus}$', 'max deliverable', 'Location', 'best');

    %% State of charge and energy drawn
    ax = subplot(n_rows,2,7); hold on; grid on;
    plot(t, 100*fh.SOC, 'LineWidth', 1.5);
    plot(t, 100*fh.E/params.E_batt, '--', 'LineWidth', 1.5);
    finish_time_axis(ax, T, fh);
    ylabel('[\%]'); title('State of charge and energy drawn');
    legend('$SOC$', '$E/E_{batt}$', 'Location', 'best');

    %% Current and terminal voltage
    ax = subplot(n_rows,2,8); hold on; grid on;
    yyaxis left;  plot(t, fh.I_batt, 'LineWidth', 1.5); ylabel('$I$ [A]');
    yyaxis right; plot(t, fh.U_batt, 'LineWidth', 1.5); plot(t, U_oc, ':', 'LineWidth', 1.2);
    yline(b.V_cut, 'r--'); ylabel('$U$ [V]');
    yyaxis left; finish_time_axis(ax, T, fh);
    title('Battery current and voltage'); legend('$I$', '$U$', '$U_{oc}$', 'cut-off', 'Location', 'best');
end

%% Export

picturewidth = 50;
hw_ratio = 0.25*n_rows;
set(findall(fig,'-property','FontSize'),'FontSize',16)
set(findall(fig,'-property','Interpreter'),'Interpreter','latex')
set(findall(fig,'-property','TickLabelInterpreter'),'TickLabelInterpreter','latex')
set(fig,'Units','centimeters','Position',[3 3 picturewidth hw_ratio*picturewidth])
pos = get(fig,'Position');
set(fig,'PaperPositionMode','Auto','PaperUnits','centimeters','PaperSize',[pos(3), pos(4)])
targetFolder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Images');
if ~isfolder(targetFolder), mkdir(targetFolder); end
print(fig, fullfile(targetFolder, name),'-dpdf','-vector','-fillpage')

end

%% Axes

function A = broken_axis(v0, vb, v1, w, unit_l, div_r, unit_r, sym)
% Piecewise-linear axis: [v0, vb] -> [0, w] in unit_l, [vb, v1] -> [w, 1]
% in unit_r (values divided by div_r). Ticks chosen on each side
A.f = @(v) (v <= vb).*(w*(v - v0)/(vb - v0)) + (v > vb).*(w + (1 - w)*(v - vb)/(v1 - vb));
tl = nice_ticks(0, vb - v0, 4);
tr = nice_ticks(vb/div_r, v1/div_r, 5)*div_r;
tr = tr(A.f(tr) - w > 0.08);                   % Keep clear of the break
A.ticks  = [A.f(v0 + tl), A.f(tr)];
A.labels = [arrayfun(@(v) sprintf('%g', v), tl, 'UniformOutput', false), ...
            arrayfun(@(v) sprintf('%g', v/div_r), tr, 'UniformOutput', false)];
A.lim    = [0 1];
A.brk    = w;
A.label  = sprintf('%s [%s] $\\,\\vert\\,$ [%s]', sym, unit_l, unit_r);
end

function A = plain_axis(v, long, div_long, unit, unit_long, sym)
% Ordinary axis, in the long unit when the values exceed long
A.div = 1; u = unit;
if v(end) > long, A.div = div_long; u = unit_long; end
A.f = @(x) x/A.div;
A.ticks = []; A.labels = {}; A.lim = []; A.brk = [];
A.label = sprintf('%s [%s]', sym, u);
end

function style_axis(ax, A)
if ~isempty(A.ticks)
    set(ax, 'XTick', A.ticks, 'XTickLabel', A.labels);
    xlim(ax, A.lim);
end
if ~isempty(A.brk)
    xline(ax, A.brk, '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 2.5, 'HandleVisibility', 'off');
end
xlabel(ax, A.label);
end

function finish_time_axis(ax, T, fh)
style_axis(ax, T);
mark_phases(ax, fh, T);
end

function t = nice_ticks(a, b, n)
% About n ticks on [a, b] with a 1-2-5 step
step = (b - a)/n;
p = 10^floor(log10(step));
m = [1 2 5 10];
step = p*m(find(m*p >= step, 1));
t = (ceil(a/step):floor(b/step))*step;
end

%% Phases

function i = phase_idx(fh, k)
% Nodes of phase k, plus the junction node before it so the lines join
i = find(fh.phase == k);
if i(1) > 1, i = [i(1)-1, i]; end
end

function mark_phases(ax, fh, T)
% Dotted line at every junction, with the phase label at the top (only
% for phases wide enough on the axis to hold it)
yl = ylim(ax);
xl = T.f([fh.phase_t0(1), fh.phase_tf(end)]);
for k = 1:numel(fh.phase_labels)
    a = T.f(fh.phase_t0(k)); b = T.f(fh.phase_tf(k));
    if k > 1 && ~(~isempty(T.brk) && abs(a - T.brk) < 1e-9)
        xline(ax, a, 'k:', 'HandleVisibility', 'off');
    end
    if b - a < 0.04*(xl(2) - xl(1)), continue; end
    text(ax, 0.5*(a + b), yl(2), fh.phase_labels{k}, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 10);
end
end
