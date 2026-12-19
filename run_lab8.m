function result = run_lab8(mode, protocol)
%RUN_LAB8 Rebuild, train from existing spectra or replay a saved decoder.
if nargin < 1, mode = 'all'; end
if nargin < 2, protocol = 'final'; end
mode = validatestring(mode, {'all','from_psd','replay'});
protocol = validatestring(protocol, {'final','reference'});
root = fileparts(mfilename('fullpath'));
previous = path;
cleanup = onCleanup(@() path(previous));
addpath(fullfile(root,'src'));
folder = fullfile(root,'data');
offline = {'ah7.20170613.162934.offline.mi.mi_bhbf', ...
           'ah7.20170613.162331.offline.mi.mi_bhbf', ...
           'ah7.20170613.161402.offline.mi.mi_bhbf'};
online = {'ah7.20170613.170929.online.mi.mi_bhbf.ema', ...
          'ah7.20170613.171649.online.mi.mi_bhbf.dynamic', ...
          'ah7.20170613.172356.online.mi.mi_bhbf.dynamic', ...
          'ah7.20170613.173100.online.mi.mi_bhbf.ema'};
if strcmp(mode,'all')
    preprocess_runs(folder, [offline online]);
end
modelPath = fullfile(folder,['decoder_' protocol '.mat']);
if ~strcmp(mode,'replay')
    decoder = train_decoder(folder, offline, protocol);
    save(modelPath,'decoder');
end
saved = load(modelPath,'decoder');
result = online_evaluation(folder, online, saved.decoder);
disp(saved.decoder.features)
disp(result.metrics)
fprintf('Excluded feedback intervals without a binary cue: %d\n',sum(result.excluded))
out = fullfile(root,'results');
if ~isfolder(out), mkdir(out); end
fig = plot_replay(result,saved.decoder);
exportgraphics(fig,fullfile(out,[protocol '.pdf']),'ContentType','vector');
end
