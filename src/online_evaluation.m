function result = online_evaluation(folder,runs,decoder)
% Replay the four online recordings, preserving the original feedback numbers.
hand = find(decoder.model.ClassNames==773);
assert(isscalar(hand) && any(decoder.model.ClassNames==771))
excluded = zeros(numel(runs),1);
blocks = cell(numel(runs),1);
windows = blocks;
for r = 1:numel(runs)
    [X,t,~,excluded(r)] = read_run(folder,runs{r},decoder.grid);
    t.run = repmat(r,height(t),1);
    t.decision = NaN(height(t),1);
    t.forced = t.decision;
    t.time = t.decision;
    t.posterior = cell(height(t),1);
    t.control = t.posterior;
    observations = cell(height(t),1);
    for j = 1:height(t)
        idx = (t.cue(j):t.last(j))';
        [pred,p] = predict(decoder.model,X(idx,decoder.features.Column));
        assert(all(isfinite(p) & p>=0 & p<=1,'all') && all(abs(sum(p,2)-1)<1e-8))
        isFeedback = idx>=t.feedback(j);
        observations{j} = table(repmat(r,size(idx)),repmat(t.trial(j),size(idx)), ...
            idx,isFeedback,repmat(t.label(j),size(idx)),pred, ...
            'VariableNames',{'run','trial','window','feedback','label','prediction'});
        pp = p(isFeedback,hand);
        [D,decision,forced,k] = ema_decision(pp,decoder.alpha,decoder.thresholds);
        t.posterior{j} = pp;
        t.control{j} = D;
        t.decision(j) = decision;
        t.forced(j) = forced;
        t.time(j) = (k-1)*decoder.grid.step;
    end
    blocks{r} = t;
    windows{r} = vertcat(observations{:});
end
t = vertcat(blocks{:});
w = vertcat(windows{:});
classes = [0 773 771];
values = zeros(3,7);
for i = 1:3
    trials = t.label==classes(i) | i==1;
    accepted = trials & isfinite(t.decision);
    win = w.label==classes(i) | i==1;
    values(i,:) = [sum(win),sum(trials),sum(accepted), ...
        100*mean(w.prediction(win)==w.label(win)), ...
        100*mean(t.forced(trials)==t.label(trials)), ...
        100*mean(t.decision(accepted)==t.label(accepted)), ...
        100*sum(accepted)/sum(trials)];
end
result.metrics = array2table(values,'RowNames',{'Overall','Hands','Feet'}, ...
    'VariableNames',{'Windows','Trials','Accepted','WindowPct','ForcedPct','AcceptedPct','CoveragePct'});
result.trials = t;
result.windows = w;
result.excluded = excluded;
end
