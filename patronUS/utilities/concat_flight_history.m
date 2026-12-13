function fh = concat_flight_history(fh_list, t0, segment, labels)
%CONCAT_FLIGHT_HISTORY Join the flight histories of consecutive phases into one.
%   fh_list: cell array of flight_history outputs, in mission order
%   t0:      start time of each phase in mission time [s]
%   segment: name of the joined history (titles, file names)
%   labels:  cell array of phase names (e.g. {'S1', 'S2', 'S3'})
% The first node of every phase after the first one is dropped: it is the
% last node of the previous phase (linked states and controls), and
% interp1 (animate_trajectory) needs strictly increasing times.
% Extra fields: phase (phase index of every node), phase_t0 / phase_tf
% (start and end of each phase in mission time), phase_labels.

if nargin < 4, labels = arrayfun(@(k) sprintf('P%d', k), 1:numel(fh_list), 'UniformOutput', false); end

first = fh_list{1};
names = fieldnames(first);
rows  = names(cellfun(@(f) isnumeric(first.(f)) && isequal(size(first.(f)), [1 first.n]), names));

fh = struct();
fh.segment = segment;
for f = rows', fh.(f{1}) = []; end
fh.phase = [];
fh.phase_t0 = zeros(1, numel(fh_list));
fh.phase_tf = zeros(1, numel(fh_list));

for k = 1:numel(fh_list)
    p = fh_list{k};
    idx = 1:p.n;
    if k > 1, idx = 2:p.n; end
    for f = rows'
        v = p.(f{1});
        if strcmp(f{1}, 't'), v = v + t0(k); end
        fh.(f{1}) = [fh.(f{1}), v(idx)];
    end
    fh.phase = [fh.phase, k*ones(1, numel(idx))];
    fh.phase_t0(k) = t0(k) + p.t(1);
    fh.phase_tf(k) = t0(k) + p.t(end);
end

fh.phase_labels = labels;
fh.n  = numel(fh.t);
fh.tf = fh.t(end) - fh.t(1);

end
