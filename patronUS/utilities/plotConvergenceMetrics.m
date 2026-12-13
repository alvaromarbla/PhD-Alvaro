function plotConvergenceMetrics(stats, viol, slack, max_vars)
% IPOPT convergence: infeasibility, constraint violation and bound slack.
% max_vars (optional): bound-slack panel limited to the max_vars variables
% that end closest to their bounds (smallest final normalised slack), the
% ones that shape the solution; default all. Variables that never leave
% their bound (normalised slack < 1e-3 at every iteration) are skipped:
% their bound sits next to a boundary condition (e.g. x >= 0 one node
% after x(0) = 0), so they say nothing about the solve.
    if nargin < 4, max_vars = Inf; end
    iterations = 0:(numel(stats.iterations.inf_pr)-1);

    ipoptMetFig = figure('Name','Constraint Violation & Slack','Position',[100 100 1100 800]);

    % Panel 1: IPOPT's own infeasibility metrics
    subplot(3,1,1); hold on; grid on;
    semilogy(iterations, max(stats.iterations.inf_pr, eps), 'b-', 'LineWidth', 2);
    semilogy(iterations, max(stats.iterations.inf_du, eps), 'r-', 'LineWidth', 2);
    yline(1e-9, 'k--'); % your opts.ipopt.tol
    title('IPOPT Reported Infeasibility'); ylabel('Infeasibility (log)');
    legend('inf\_pr (primal)','inf\_du (dual)','tol','Location','best');
    set(gca, 'YScale', 'log');   % hold on before semilogy keeps a linear axis

    % Panel 2: your hand-computed constraint violation
    subplot(3,1,2); hold on; grid on;
    semilogy(iterations, max(viol.ineq_max, eps), 'm-', 'LineWidth', 1.8);
    semilogy(iterations, max(viol.eq_max, eps), 'c-', 'LineWidth', 1.8);
    title('Constraint Violation (per type)'); ylabel('Violation (log)');
    legend('max ineq violation','max eq violation','Location','best');
    set(gca, 'YScale', 'log');

    % Panel 3: bound slack, normalized, per variable
    subplot(3,1,3); hold on; grid on;
    fields = fieldnames(slack);
    if numel(fields) > max_vars
        moved = cellfun(@(f) max(slack.(f).normalized) >= 1e-3, fields);
        if any(moved), fields = fields(moved); end
        final = cellfun(@(f) slack.(f).normalized(end), fields);
        [~, order] = sort(final);
        fields = fields(order(1:min(end, max_vars)));
    end
    colors = lines(numel(fields));
    for k = 1:numel(fields)
        semilogy(iterations, max(slack.(fields{k}).normalized, eps), ...
                 'Color', colors(k,:), 'LineWidth', 1.5);
    end
    if isfinite(max_vars)
        title(sprintf('Normalized Bound Slack (0 = at bound), %d variables closest to their bounds', numel(fields)));
    else
        title('Normalized Bound Slack (0 = at bound)');
    end
    ylabel('Slack (log)'); set(gca, 'YScale', 'log');
    xlabel('IPOPT Iteration'); legend(strrep(fields, '_', '\_'), 'Location','best');

    picturewidth = 50;
    hw_ratio = 0.75;
    set(groot, 'defaultAxesTickLabelInterpreter','latex'); set(groot, 'defaultLegendInterpreter','latex')
    set(findall(ipoptMetFig,'-property','FontSize'),'FontSize',16)
    set(findall(ipoptMetFig,'-property','Box'),'Box','off') % optional
    set(findall(ipoptMetFig,'-property','Interpreter'),'Interpreter','latex')
    set(findall(ipoptMetFig,'-property','TickLabelInterpreter'),'TickLabelInterpreter','latex')
    set(ipoptMetFig,'Units','centimeters','Position',[3 3 picturewidth hw_ratio*picturewidth])
    pos = get(ipoptMetFig,'Position');
    set(ipoptMetFig,'PaperPositionMode','Auto','PaperUnits','centimeters','PaperSize',[pos(3), pos(4)])
    targetFolder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Images');
    if ~isfolder(targetFolder), mkdir(targetFolder); end
    outputpath = fullfile(targetFolder, 'ipoptMetric');
    print(ipoptMetFig, outputpath,'-dpdf','-vector','-fillpage')  
end