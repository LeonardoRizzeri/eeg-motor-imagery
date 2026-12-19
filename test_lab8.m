function test_lab8
% Synthetic checks for event pairing, rejection, reset and first crossing.
previous = path;
cleanup = onCleanup(@() path(previous));
addpath(fullfile(fileparts(mfilename('fullpath')),'src'))
events.TYP = [786 773 781 897 786 783 781 898 786 771 781]';
events.POS = (1:11)'*10;
events.DUR = ones(11,1)*5;
[t,excluded] = binary_trials(events,112);
assert(excluded==1 && isequal(t.trial,[1;3]) && isequal(t.label,[773;771]))
assert(isequal(t.last,[34;112]))
[~,decision,forced,k] = ema_decision([1 0 0],1,[0.2 0.8]);
assert(decision==773 && forced==773 && k==1)
[~,decision,forced,k] = ema_decision(0.5,0.04,[0.2 0.8]);
assert(isnan(decision) && forced==773 && isnan(k))
[D,decision,forced,k] = ema_decision([0 0 0],0.5,[0.2 0.8]);
assert(D(1)==0.25 && decision==771 && forced==771 && k==2)
disp('Lab 8 synthetic tests passed.')
end
