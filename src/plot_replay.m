function fig = plot_replay(result,decoder)
m = result.metrics;
t = result.trials(1,:);
fig = figure('Color','w','Position',[60 60 1050 700]);
tiles = tiledlayout(fig,2,2,'TileSpacing','compact');
names = m.Properties.RowNames;
nexttile
bar(m.WindowPct)
xticklabels(compose('%s (%d)',string(names),m.Windows))
title('Cue to feedback end (windows)')
ylabel('Accuracy (%)')
ylim([0 100])
nexttile
time = (0:numel(t.control{1})-1)*decoder.grid.step;
plot(time,t.posterior{1},'.-',time,t.control{1},'LineWidth',1.2)
yline(decoder.thresholds,'--');
yline(0.5,':');
if isfinite(t.time), xline(t.time,'k-','First decision'); end
legend('P(hands)','EMA','Location','best')
ylim([0 1])
xlabel('Time since feedback onset (s)')
title(sprintf('Run %d, trial %d, cue %d',t.run,t.trial,t.label))
nexttile
bar([m.ForcedPct m.AcceptedPct])
xticklabels(names)
legend('All labelled','Accepted only','Location','south')
title('First threshold crossing')
ylabel('Trial accuracy (%)')
ylim([0 100])
nexttile
bar(m.CoveragePct)
xticklabels(compose('%s (%d/%d)',string(names),m.Accepted,m.Trials))
title('Accepted / labelled trials')
ylabel('Coverage (%)')
ylim([0 100])
features = strjoin(compose('%s %g Hz',decoder.features.Channel,decoder.features.Hz),', ');
title(tiles,{sprintf('%s | alpha %.2f | thresholds %.1f and %.1f', ...
    decoder.model.DiscrimType,decoder.alpha,decoder.thresholds),char(features)})
end
