function [trials,excluded] = binary_trials(events,nWindows)
% Pair each feedback with a cue in its own trial. Never carry a cue across trials.
types = double(events.TYP(:));
pos = double(events.POS(:));
dur = double(events.DUR(:));
feedback = find(types==781);
trials = zeros(numel(feedback),5);
keep = false(size(feedback));
for k = 1:numel(feedback)
    j = feedback(k);
    if j == 1 || ~ismember(types(j-1),[771 773])
        continue
    end
    first = pos(j-1);
    start = pos(j);
    last = min(nWindows,start+dur(j)-1);
    if first<1 || first>start || start>last
        error('Invalid event bounds at feedback %d.',k)
    end
    trials(k,:) = [k types(j-1) first start last];
    keep(k) = true;
end
excluded = sum(~keep);
trials = array2table(trials(keep,:),'VariableNames', ...
    {'trial','label','cue','feedback','last'});
end
