function decoder = train_decoder(folder,runs,protocol)
% Rank features on calibration runs only. Retain the original lab score.
X = cell(1,numel(runs));
y = X;
for r = 1:numel(runs)
    if r==1
        [raw,trials,grid] = read_run(folder,runs{r});
    else
        [raw,trials] = read_run(folder,runs{r},grid);
    end
    labels = zeros(size(raw,1),1);
    for j = 1:height(trials)
        labels(trials.cue(j):trials.last(j)) = trials.label(j);
    end
    X{r} = raw(labels~=0,:);
    y{r} = labels(labels~=0);
end
X = vertcat(X{:});
y = vertcat(y{:});
feet = X(y==771,:);
hands = X(y==773,:);
score = (mean(feet)-mean(hands)).^2 ./ hypot(std(feet),std(hands));
score(~isfinite(score)) = -Inf;
[best,indices] = maxk(score,4);
assert(all(isfinite(best)),'Fewer than four valid calibration features.')
[bin,ch] = ind2sub([numel(grid.f),numel(grid.labels)],indices);
locations = load(fullfile(folder,'chanlocs16.mat'),'chanlocs16');
names = string({locations.chanlocs16(ch).labels});
decoder.features = table(indices(:),names(:),grid.f(bin(:)),best(:), ...
    'VariableNames',{'Column','Channel','Hz','Score'});
decoder.grid = grid;
decoder.protocol = protocol;
decoder.thresholds = [0.2 0.8];
if strcmp(protocol,'final')
    kind = 'quadratic';
    decoder.alpha = 0.04;
else
    kind = 'linear';
    decoder.alpha = 0.16;
end
decoder.model = fitcdiscr(X(:,indices),y,'DiscrimType',kind,'Prior','uniform');
end
