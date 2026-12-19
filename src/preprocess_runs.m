function preprocess_runs(folder, runs)
% Reproduce the Lab 6 spectral grid and the original sample-to-window mapping.
filterData = load(fullfile(folder,'laplacian16.mat'),'lap');
for r = 1:numel(runs)
    [signal,h] = sload(fullfile(folder,[runs{r} '.gdf']));
    fs = h.SampleRate;
    header = struct('samplerate',fs,'wlength',0.5,'wshift',1/16, ...
                    'pshift',0.25,'mlength',1);
    header.labels = h.Label(1:16);
    header.File_name = [runs{r} '.gdf'];
    [PSD,f] = lab_spectrum(signal(:,1:16)*filterData.lap,fs);
    events = h.EVENT;
    % The archived Lab 6 files use a 0.5 s offset, even after PSD smoothing.
    toWindow = @(sample) floor(double(sample)/(fs*header.wshift))+1-8;
    events_win.POS = toWindow(events.POS);
    events_win.TYP = events.TYP;
    events_win.DUR = zeros(size(events.DUR));
    valid = events.DUR > 0;
    last = double(events.POS(valid)) + double(events.DUR(valid)) - 1;
    events_win.DUR(valid) = toWindow(last)-events_win.POS(valid)+1;
    save(fullfile(folder,['PSD_' runs{r} '.mat']),'PSD','f','header','events','events_win');
end
end

function [power,f] = lab_spectrum(signal,fs)
% Average three 500 ms periodograms spaced by 250 ms, advancing by 62.5 ms.
width = fs/2;
hop = fs/16;
nfft = max(256,2^nextpow2(width));
for ch = 1:size(signal,2)
    [~,freq,~,p] = spectrogram(signal(:,ch),width,width-hop,nfft,fs);
    keep = freq>=4 & freq<=48;
    p = p(keep,:);
    if ch == 1
        f = freq(keep);
        power = zeros(size(p,2)-8,numel(f),size(signal,2));
    end
    power(:,:,ch) = (p(:,1:end-8) + p(:,5:end-4) + p(:,9:end)).'/3;
end
end
