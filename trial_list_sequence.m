function [cond_seq, bg_seq] = trial_list_sequence(TL, n_trials, order)
% trial_list_sequence  Trial order for a trial list loaded by load_trial_list.
%
%   [cond_seq, bg_seq] = trial_list_sequence(TL, n_trials, order)
%
% cond_seq(t)  condition index for trial t.
%              order 'random': conditions are shuffled in blocks; each block holds every
%              condition weight(c) times, so counts stay balanced across the session.
%              order 'sequential': conditions in listed order (each repeated weight times).
% bg_seq(t)    index into TL.bg_files for trial t, 0 = no background. Each condition
%              walks its own shuffled copy of its background pool, so every background
%              appears about equally often with every condition.
%
% Used by engine.m; also runnable on its own to check a trial list without hardware.

if nargin < 3 || isempty(order); order = 'random'; end
assert(any(strcmp(order, {'random', 'sequential'})), 'order must be ''random'' or ''sequential''');

pool = repelem(1:TL.n_cond, TL.cond_weight);
n_blocks = ceil(n_trials / numel(pool));
cond_seq = zeros(1, n_blocks * numel(pool));
for q = 1:n_blocks
    if strcmp(order, 'random')
        block = pool(randperm(numel(pool)));
    else
        block = pool;
    end
    cond_seq((q-1)*numel(pool) + (1:numel(pool))) = block;
end
cond_seq = cond_seq(1:n_trials);

bg_seq = zeros(1, n_trials);
queue = cell(1, TL.n_cond);
for t = 1:n_trials
    c = cond_seq(t);
    bg_pool = TL.cond_bg_pool{c};
    if isempty(bg_pool)
        continue
    end
    if isempty(queue{c})
        queue{c} = bg_pool(randperm(numel(bg_pool)));
    end
    bg_seq(t) = queue{c}(1);
    queue{c}(1) = [];
end
end
