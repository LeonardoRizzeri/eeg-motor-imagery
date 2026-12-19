clc
clear all
close all
load("Model.mat")

% Definisco i percorsi dei dati.
code_path = pwd;
folder = fullfile(code_path, '..', 'data');

files = {
    'PSD_ah7.20170613.170929.online.mi.mi_bhbf.ema.mat'
    'PSD_ah7.20170613.171649.online.mi.mi_bhbf.dynamic.mat'
    'PSD_ah7.20170613.172356.online.mi.mi_bhbf.dynamic.mat'
    'PSD_ah7.20170613.173100.online.mi.mi_bhbf.ema.mat'
};


n_file = numel(files);

% Preallocazione dei dati e delle informazioni di ogni run.
signals = cell(n_file,1);
headers = cell(n_file,1);
f_run = cell(n_file,1);

N_win_run = zeros(n_file,1);
N_freq = zeros(n_file,1);
N_channels = zeros(n_file,1);
fs_run = zeros(n_file,1);
N_events = zeros(n_file,1);
N_trial=0;

%% CARICAMENTO DEI FILE PSD %%

for r = 1:n_file

    load(fullfile(folder,files{r}));

    signals{r} = PSD;

    [N_win_run(r),N_freq(r),N_channels(r)] = size(PSD);

    f_run{r} = f;
    fs_run(r) = header.samplerate;
    N_events(r) = length(events_win.POS);

    headers{r} = header;
    headers{r}.EVENT.POS = events_win.POS;
    headers{r}.EVENT.DUR = events_win.DUR;
    headers{r}.EVENT.TYP = events_win.TYP;

end



%% CONCATENAMENTO DELLE PSD %%

PSD_cc = vertcat(signals{:});

[N_win_tot,N_f,N_chan] = size(PSD_cc);

fs = fs_run(1);
f = f_run{1};

%% CONCATENAMENTO DEGLI EVENTI %%

h.EVENT.POS = [];
h.EVENT.TYP = [];
h.EVENT.DUR = [];

Rk = zeros(N_win_tot,1);

offset = 0;

for r = 1:n_file

    % POS va traslato del numero di finestre delle run precedenti.
    h.EVENT.POS = [
        h.EVENT.POS
        headers{r}.EVENT.POS + offset
    ];

    h.EVENT.TYP = [
        h.EVENT.TYP
        headers{r}.EVENT.TYP
    ];

    h.EVENT.DUR = [
        h.EVENT.DUR
        headers{r}.EVENT.DUR
    ];

    % Etichetta di appartenenza alla run per ogni finestra.
    Rk(offset+1:offset+N_win_run(r)) = r;

    offset = offset + N_win_run(r);

end

N_event = length(h.EVENT.POS);


% Vettori campione per campione: trial, fixation, cue, feedback, esito.
cindex = zeros(n_file,1);

Tk = zeros(N_win_tot,1);
Fk = zeros(N_win_tot,1);
Ak = zeros(N_win_tot,1);
CFk = zeros(N_win_tot,1);
Xk = zeros(N_win_tot,1);
MIk = zeros(N_win_tot,1);

tipi_di_eventi = unique(h.EVENT.TYP)'

% Decodifica degli eventi e numerazione dei trial per run.
for i = 1:N_event

    if h.EVENT.TYP(i)==786

        Fk(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_win_tot)) ...
            = h.EVENT.TYP(i);

    elseif h.EVENT.TYP(i)==781

        CFk(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_win_tot)) ...
            = h.EVENT.TYP(i);

    elseif h.EVENT.TYP(i)==897 || h.EVENT.TYP(i)==898

        Xk(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_win_tot)) ...
            = h.EVENT.TYP(i);

    elseif h.EVENT.TYP(i)==771 || h.EVENT.TYP(i)==773
            % Classi di motor imagery:
            % 771 = both feet
            % 773 = both hands
        Ak(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_win_tot)) ...
            = h.EVENT.TYP(i);
        N_trial=N_trial+1;

         MIk(h.EVENT.POS(i):min( h.EVENT.POS(i+1)+h.EVENT.DUR(i+1)-1, N_win_tot))= h.EVENT.TYP(i);

    end

    if h.EVENT.TYP(i)==786

        % Inizio del trial
        trial_start = h.EVENT.POS(i);

        r = Rk(trial_start);
        cindex(r) = cindex(r)+1;

    elseif h.EVENT.TYP(i)==781

        % Fine del trial
        trial_end = h.EVENT.POS(i)+h.EVENT.DUR(i)-1;

        r = Rk(trial_start);
        Tk(trial_start:trial_end) = cindex(r);

    end

end

Mask = (MIk == 773 | MIk == 771);
PSD_cc_masked = PSD_cc(Mask,:,:);
PSD_cc_masked(PSD_cc_masked==0)=1e-6;


if any(PSD_cc_masked(:)<=0)
    disp('There are some value <=0, check and deal with them before the ln')
    
else
    disp('All samples are positive, so we can proceed with ln')
end

log_P=log(PSD_cc_masked);
X = reshape(log_P, size(log_P,1), N_f*N_chan);

X_eval = X(:,idx_select);
MIk_masked = MIk(Mask);

[Gk,pp] = predict(Model,X_eval);

idx_hands = find(Model.ClassNames==773);
pp_hands = pp(:,idx_hands);

hands = MIk_masked==773;
feet = MIk_masked==771;

correct = Gk==MIk_masked;

accuracy_tot = 100*sum(correct)/length(correct);
accuracy_hands = 100*sum(correct(hands))/sum(hands);
accuracy_feet = 100*sum(correct(feet))/sum(feet);


alpha = 0.16;
low_th = 0.2;
up_th = 0.8;

Rk_masked = Rk(Mask);
Tk_masked = Tk(Mask);
CFk_masked = CFk(Mask);
D_trials=cell(n_file,max(Tk_masked));
decision_trials=NaN(n_file,max(Tk_masked));
first_crossing=NaN(n_file,max(Tk_masked));

for i = 1:n_file
    for j = 1:max(Tk_masked(Rk_masked==i))

        idx = Rk_masked==i & Tk_masked==j & CFk_masked==781;

        pp_trial = pp_hands(idx);
        D = zeros(length(pp_trial),1);
        D_prev = 0.5;

        for k = 1:length(pp_trial)
            D(k) = alpha*pp_trial(k) + (1-alpha)*D_prev;
            D_prev = D(k);
        end
        k_decision = find(D>=up_th | D<=low_th,1);

        if isempty(k_decision)
            k_decision=NaN;

            decision = NaN;       
        elseif D(k_decision)>=up_th
            decision = 773;       
        else
            decision = 771;       
        end

        D_trials{i,j} = D;
        decision_trials(i,j) = decision;
        first_crossing(i,j) = k_decision;

    end
end
%% RISULTATI DEI TRIAL %%

true_trials = NaN(size(decision_trials));
forced_trials = decision_trials;

for i = 1:n_file
    for j = 1:max(Tk_masked(Rk_masked==i))
        idx = Rk_masked==i & Tk_masked==j & CFk_masked==781;
        if isempty(D_trials{i,j}) % Trial con cue 783, escluso dal confronto MI.
            continue
        end
        if isempty(D_trials{i,j}) % Cue 783, escluso dal confronto MI.
            continue
        end
        true_trials(i,j) = MIk_masked(find(idx,1));

        if isnan(decision_trials(i,j))
            if D_trials{i,j}(end)>=0.5
                forced_trials(i,j) = 773;
            else
                forced_trials(i,j) = 771;
            end
        end
    end
end

% La prima finestra di feedback ha tempo zero.
decision_time = (first_crossing-1)*preprocessing.wshift;
groups = {'Overall','Both hands','Both feet'};
window_count = [length(correct), sum(hands), sum(feet)];
trial_hands = true_trials == 773;
trial_feet = true_trials == 771;
accepted = ~isnan(decision_trials);
correct_accepted = decision_trials == true_trials;
correct_forced = forced_trials == true_trials;

% Ordine dei conteggi: totale, mani, piedi.
N = [nnz(trial_hands | trial_feet), nnz(trial_hands), nnz(trial_feet)];
Nacc = [nnz(accepted), nnz(accepted & trial_hands), nnz(accepted & trial_feet)];
Cacc = [nnz(correct_accepted), nnz(correct_accepted & trial_hands), nnz(correct_accepted & trial_feet)];
Cforced = [nnz(correct_forced), nnz(correct_forced & trial_hands), nnz(correct_forced & trial_feet)];

accuracy_forced = 100*Cforced./N;
accuracy_accepted = 100*Cacc./Nacc;
coverage = 100*Nacc./N;
rejection = 100-coverage;
correct_over_all = 100*Cacc./N;

disp(table(groups',window_count',N',Nacc',Cacc',Cforced',accuracy_forced', ...
    accuracy_accepted',coverage',rejection',correct_over_all', ...
    'VariableNames',{'Group','Windows','Trials','Accepted','CorrectAccepted', ...
    'CorrectForced','ForcedPct','AcceptedPct','CoveragePct','RejectionPct','CorrectAcceptedAllPct'}))

% Con il modello attuale il solo trial rifiutato (piedi) sarebbe corretto
% con la decisione finale: il rifiuto riduce la copertura senza migliorare
% l'accuratezza complessiva sui trial accettati.

%% VISUALIZZAZIONE DEI RISULTATI %%

figure()

subplot(2,2,1)
bar([accuracy_tot accuracy_hands accuracy_feet])
xticks(1:3)
xticklabels(groups)
ylabel('Accuracy (%)')
ylim([0 100])
title('Evaluation-window accuracy')

subplot(2,2,2)
i = 2;
j = 10;
idx = Rk_masked==i & Tk_masked==j & CFk_masked==781;
D = D_trials{i,j};
t = (0:length(D)-1)*preprocessing.wshift;

plot(t,pp_hands(idx))
hold on
plot(t,D)
yline(0.5,':k')
yline(low_th,'--r')
yline(up_th,'--r')
k = first_crossing(i,j);
if ~isnan(k)
    plot(t(k),D(k),'ko')
end
    legend('P(hands)','D')

xlabel('Time from feedback onset (s)')
ylabel('Probability')
ylim([0 1])
title('Evidence accumulation - run 2, trial 10')

subplot(2,2,3)
bar([accuracy_forced' accuracy_accepted'])
xticks(1:3)
xticklabels(groups)
ylabel('Accuracy (%)')
ylim([0 100])
title('Trial accuracy')
legend('Without rejection','Accepted trials')

subplot(2,2,4)
bar(coverage)
xticks(1:3)
xticklabels(groups)
ylabel('Coverage (%)')
ylim([0 100])
title('Accepted trials')

exportgraphics(gcf,'online_evaluation.pdf')
