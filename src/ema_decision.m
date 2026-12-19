function [D,decision,forced,k] = ema_decision(p,alpha,thresholds)
% Reset at feedback onset and keep the first decision even if D crosses back.
previous = 0.5;
D = zeros(size(p));
for i = 1:numel(p)
    D(i) = alpha*p(i) + (1-alpha)*previous;
    previous = D(i);
end
k = find(D<=thresholds(1) | D>=thresholds(2),1);
if isempty(k)
    k = NaN;
    decision = NaN;
    forced = 771 + 2*(D(end)>=0.5);
else
    decision = 771 + 2*(D(k)>=thresholds(2));
    forced = decision;
end
end
