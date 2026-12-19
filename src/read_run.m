function [X,trials,grid,excluded] = read_run(folder,name,expected)
% Flatten frequency first, exactly as in the calibration lookup.
s = load(fullfile(folder,['PSD_' name '.mat']),'PSD','f','header','events_win');
grid = struct('f',double(s.f(:)),'fs',s.header.samplerate, ...
    'step',s.header.wshift,'width',s.header.wlength, ...
    'spacing',s.header.pshift,'memory',s.header.mlength);
grid.labels = string(s.header.labels(:));
if nargin==3 && ~isequal(grid,expected)
    error('Channel or spectral settings changed in %s.',name)
end
assert(size(s.PSD,2)==numel(grid.f) && size(s.PSD,3)==numel(grid.labels))
X = reshape(s.PSD,size(s.PSD,1),[]);
if any(~isfinite(X) | X<0,'all'), error('Invalid power in %s.',name); end
X(X==0) = 1e-6;
X = log(X);
[trials,excluded] = binary_trials(s.events_win,size(X,1));
end
