clc
clear all
close all

%Nota: I commenti al codice possono essere stati generati dall'IA 
%tranne ovviamente l'interpretazione dei risulati del punto 6 della
%consegna

% AGGIUNGI BIOSIG  E EEGLAB AL PATH!

% Avvio EEGLAB e definisco i percorsi dei dati.
eeglab
code_path = pwd;
folder = fullfile(code_path, '..', 'data');


% Elenco delle tre registrazioni offline (una per run).
files = {
    'ah7.20170613.162934.offline.mi.mi_bhbf.gdf'
    'ah7.20170613.162331.offline.mi.mi_bhbf.gdf'
    'ah7.20170613.161402.offline.mi.mi_bhbf.gdf'
};

n_file = numel(files);

% Preallocazione dei dati e delle informazioni di ogni run.
signals = cell(n_file,1);
headers = cell(n_file,1);

N_samples = zeros(n_file,1);
N_channels = zeros(n_file,1);
fs_run = zeros(n_file,1);
N_events = zeros(n_file,1);

% Caricamento GDF e lettura di dimensioni, frequenza ed eventi.
for r = 1:n_file

    [signals{r},headers{r}] = sload(fullfile(folder,files{r}));

    [N_samples(r),N_channels(r)] = size(signals{r});
    fs_run(r) = headers{r}.SampleRate;
    N_events(r) = length(headers{r}.EVENT.POS);

end


% Concatenamento temporale e selezione dei 16 canali EEG.
s = vertcat(signals{:});
s = s(:,1:16);
[N_s,N_chan] = size(s);

fs = fs_run(1);

% Ricostruzione degli eventi sul segnale concatenato.
h.EVENT.POS = [];
h.EVENT.TYP = [];
h.EVENT.DUR = [];

Rk = zeros(N_s,1);

offset = 0;

for r = 1:n_file

    % POS va traslato del numero di campioni delle run precedenti.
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
        headers{r}.EVENT.DUR ];

    % Etichetta di appartenenza alla run, per ogni campione.
    Rk(offset+1:offset+N_samples(r)) = r;

    offset = offset + N_samples(r);

end

N_event = length(h.EVENT.POS);


% Vettori campione per campione: trial, fixation, cue, feedback, esito.
cindex = zeros(n_file,1);

Tk = zeros(N_s,1);
Fk = zeros(N_s,1);
Ak = zeros(N_s,1);
CFk = zeros(N_s,1);
Xk = zeros(N_s,1);

tipi_di_eventi = unique(h.EVENT.TYP)'

% Decodifica degli eventi e numerazione dei trial per run.
for i = 1:N_event

    if h.EVENT.TYP(i)==786

        Fk(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_s)) ...
            = h.EVENT.TYP(i);

    elseif h.EVENT.TYP(i)==781

        CFk(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_s)) ...
            = h.EVENT.TYP(i);

    elseif h.EVENT.TYP(i)==897 || h.EVENT.TYP(i)==898

        Xk(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_s)) ...
            = h.EVENT.TYP(i);

    elseif h.EVENT.TYP(i)==771 || h.EVENT.TYP(i)==773
            % Classi di motor imagery:
            % 771 = both feet
            % 773 = both hands
        Ak(h.EVENT.POS(i):min(h.EVENT.POS(i)+h.EVENT.DUR(i)-1,N_s)) ...
            = h.EVENT.TYP(i);

    end

    if h.EVENT.TYP(i)==1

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

% Il canale di trigger e stato gia escluso con s(:,1:16).
% Le frequenze sono normalizzate rispetto alla frequenza di Nyquist.

Wn_mu=2.*[8,12]./fs;
Wn_beta=2.*[18,22]./fs;

[b_mu,a_mu]=butter(5,Wn_mu);
[b_beta,a_beta]=butter(5,Wn_beta);
% fvtool(b_mu, a_mu, 'Fs', fs)
% fvtool(b_beta, a_beta, 'Fs', fs)

%% Filtraggio Spaziale 

L=load('laplacian16.mat');
lap=L.lap;

%Nota: Il filtraggio spaziale lo faccio per ogni run singolarmente come il
%filtraggio temporale in modo da non introdurre artefatti dovuti alla
%discontinuità tra run diverse

%% FILTRAGGIO TEMPORALE

% Butterworth: mu 8-12 Hz, beta 18-22 Hz; potenza mediata su 1 s.
Window_dur=1;
N=fs*Window_dur;
b_media=ones(1,N)./N;
a_media=1;
for r=1:n_file

% Laplaciano spaziale applicato ai 16 canali della singola run.
s_target=signals{r}; 
s_target=s_target(:,1:16)*lap;



% Filtraggio a fase zero, potenza istantanea e media mobile.
s_filt_mu{r}=filtfilt(b_mu,a_mu,s_target);
s_filt_beta{r}=filtfilt(b_beta,a_beta,s_target);
power_mu{r}=s_filt_mu{r}.^2;
power_beta{r}=s_filt_beta{r}.^2;
power_mu_avg{r}=filter(b_media,a_media,power_mu{r});
power_beta_avg{r}=filter(b_media,a_media,power_beta{r});


end

s_mu=vertcat(s_filt_mu{:});
s_beta=vertcat(s_filt_beta{:});

% Concatenamento delle potenze smussate, senza logaritmo.
P_mu=vertcat(power_mu_avg{:});
P_beta=vertcat(power_beta_avg{:});
% Sostituzione degli zeri per evitare denominatori nulli.
P_mu(P_mu==0)=1e-6; 
P_beta(P_beta==0)=1e-6;
if any(P_mu(:)<=0) || any(P_beta(:)<=0)
    disp('There are some value <=0, check and deal with them before continuing with the ln')
    
else
    disp('All samples are positive, so we can proceed with ln')
end


%% Creazione matrice N_samples x Channels x N_trial

% Numero di trial per run e durata di ciascun trial.
N_trial_run = cindex;
N_trial = sum(N_trial_run);

trial_dur = zeros(N_trial,1);

trial_index = 0;
% Inizio del trial estratto: onset della fixation (TYP 786).
fix_start=h.EVENT.POS(h.EVENT.TYP==786);

for r = 1:n_file

    for k = 1:N_trial_run(r)

        trial_index = trial_index+1;

        idx = find(Tk==k & Rk==r);
        idx=idx(idx>=fix_start(trial_index));

        trial_dur(trial_index) = length(idx);

    end

end

% Durate variabili: tutti i trial saranno tagliati alla minima.
max_dur = max(trial_dur);
min_dur = min(trial_dur);

fprintf('Max duration: %d samples\n',max_dur);
fprintf('Min duration: %d samples\n',min_dur);
fprintf('Difference: %d samples\n',max_dur-min_dur);

% Matrici 3D: [campioni x canali x trial].
Trials_mu = zeros(min_dur,N_chan,N_trial);
Trials_beta = zeros(min_dur,N_chan,N_trial);
Trials_raw = zeros(min_dur,N_chan,N_trial);
Trials_mu_raw = zeros(min_dur,N_chan,N_trial);
Trials_beta_raw = zeros(min_dur,N_chan,N_trial);


Ck = zeros(N_trial,1);
runTrials = zeros(N_trial,1);

trial_index = 0;
% Maschere di fixation e feedback relative ai trial estratti.
Fix_idx = zeros(min_dur,N_trial);
CF_idx = zeros(min_dur,N_trial);


for j = 1:n_file

    for i = 1:N_trial_run(j)

        trial_index = trial_index+1;

        id = find(Tk==i & Rk==j);
        id=id(id>=fix_start(trial_index));

        % Stesso intervallo per EEG, potenza e maschere temporali.
        id = id(1:min_dur);
        Fix_idx(:,trial_index) = Fk(id)==786;
        CF_idx(:,trial_index) = CFk(id)==781;

        Trials_mu(:,:,trial_index) = P_mu(id,:);
        Trials_beta(:,:,trial_index) = P_beta(id,:);
        Trials_mu_raw(:,:,trial_index) = s_mu(id,:);
        Trials_beta_raw(:,:,trial_index) = s_beta(id,:);
        Trials_raw(:,:,trial_index) = s(id,:);


    
        % Classe del cue: 771 piedi, 773 mani.
        Ck(trial_index) = h.EVENT.TYP((trial_index-1)*4+3);

        runTrials(trial_index) = j;

    end

end


% Baseline: potenza media nella fixation di ogni canale e trial.
R_beta=zeros(1,N_chan,N_trial);
R_mu=zeros(1,N_chan,N_trial);

for i=1:N_trial

R_beta(1,:,i)=mean(Trials_beta(find(Fix_idx(:,i)),:,i),1);
R_mu(1,:,i)=mean(Trials_mu(find(Fix_idx(:,i)),:,i),1);

end

% Replico la baseline su tutti i campioni per normalizzare il trial.
R_beta= repmat(R_beta, [size(Trials_beta, 1) 1 1]);

R_mu= repmat(R_mu, [size(Trials_mu, 1) 1 1]);


% ERD/ERS percentuale: negativo = ERD, positivo = ERS.
ERD_beta=100*(Trials_beta-R_beta)./R_beta;
ERD_mu=100*(Trials_mu-R_mu)./R_mu;


%% Temporal Visualization

% Un solo canale sensori-motorio per entrambi i grafici temporali.
canali_target= 7; 
load('chanlocs16.mat')
channel_name=chanlocs16(canali_target).labels;



% 771 = both feet
% 773 = both hands

N_feet=sum(Ck==771);
N_hands=sum(Ck==773);




% Andamento medio nel tempo, calcolato tra i trial di ogni classe.
Mean_ERD_mu_feet=mean(ERD_mu(:,canali_target,Ck==771),3);
Mean_ERD_mu_hands=mean(ERD_mu(:,canali_target,Ck==773),3);

Mean_ERD_beta_feet=mean(ERD_beta(:,canali_target,Ck==771),3);
Mean_ERD_beta_hands=mean(ERD_beta(:,canali_target,Ck==773),3);


% Marker temporali ricavati dalle durate degli eventi del trial scelto.
Cue_start=(h.EVENT.DUR((30)*4 + 2))/fs;
Cue_end=Cue_start+h.EVENT.DUR((30)*4 + 3)/fs;

t=0:1/fs:(length(Mean_ERD_beta_hands)-1)/fs;

% Errore standard: deviazione tra trial divisa per sqrt(N_trial classe).
SE_mu_feet = squeeze(std(ERD_mu(:,canali_target,Ck==771),0,3)/sqrt(N_feet));
SE_mu_hands = squeeze(std(ERD_mu(:,canali_target,Ck==773),0,3)/sqrt(N_hands));
SE_beta_feet = squeeze(std(ERD_beta(:,canali_target,Ck==771),0,3)/sqrt(N_feet));
SE_beta_hands = squeeze(std(ERD_beta(:,canali_target,Ck==773),0,3)/sqrt(N_hands));

Nome_figure=['ERD/ERS channel=' channel_name];

figure('Name',Nome_figure)

% Pannello temporale mu: media e intervalli +/-1 SE.
subplot(321)
    hold on
    plot(t,Mean_ERD_mu_feet,'g',t,Mean_ERD_mu_hands,'r','LineWidth',1.5)
    plot(t,Mean_ERD_mu_hands+SE_mu_hands,'r:', 'LineWidth',0.7)
    plot(t,Mean_ERD_mu_hands-SE_mu_hands,'r:', 'LineWidth',0.7)
    plot(t,Mean_ERD_mu_feet+SE_mu_feet,'g:', 'LineWidth',0.7)
    plot(t,Mean_ERD_mu_feet-SE_mu_feet,'g:', 'LineWidth',0.7)
    plot(t,zeros(length(t)),'k', 'LineWidth',0.7)
    xline(Cue_start, 'k')
    xline(Cue_end, 'k')

    grid on
    ylim([-100,100]);
    xlabel('s')
    ylabel('ERD%')
    legend('Both Feet','Both Hands')
    title(['ERD in \mu band, channel= ' channel_name])
    


% Pannello temporale beta: media e intervalli +/-1 SE.
subplot(322)
    hold on
    plot(t,Mean_ERD_beta_feet,'g',t,Mean_ERD_mu_hands,'r','LineWidth',1.5)
    plot(t,Mean_ERD_beta_hands+SE_beta_hands,'r:', 'LineWidth',0.7)
    plot(t,Mean_ERD_beta_hands-SE_beta_hands,'r:', 'LineWidth',0.7)
    plot(t,Mean_ERD_beta_feet+SE_beta_feet,'g:', 'LineWidth',0.7)
    plot(t,Mean_ERD_beta_feet-SE_beta_feet,'g:', 'LineWidth',0.7)
    plot(t,zeros(length(t)),'k', 'LineWidth',0.7)
    xline(Cue_start, 'k')
    xline(Cue_end, 'k')

    grid on
    ylim([-100,100]);
    xlabel('s')
    ylabel('ERD%')
    legend('Both Feet','Both Hands')
    title(['ERD in \beta band, channel= ' channel_name])
    

    %% Spatial Visualization

%AGGIUNGI EEGLAB AL PATH!


% Per ciascun trial: ERD/ERS medio nel solo continuous feedback.
Mean_ERD_act_mu=zeros(N_chan,N_trial);
Mean_ERD_act_beta=zeros(N_chan,N_trial);

for i=1:N_trial

    Mean_ERD_act_mu(:,i)=mean(ERD_mu(find(CF_idx(:,i)),:,i),1)';
    Mean_ERD_act_beta(:,i)=mean(ERD_beta(find(CF_idx(:,i)),:,i),1)';


end

% Media spaziale tra i trial per classe: un valore per canale.
Mean_ERD_mu_feet_topo=mean(Mean_ERD_act_mu(:,Ck==771),2);
Mean_ERD_mu_hands_topo=mean(Mean_ERD_act_mu(:,Ck==773),2);
Mean_ERD_beta_feet_topo=mean(Mean_ERD_act_beta(:,Ck==771),2);
Mean_ERD_beta_hands_topo=mean(Mean_ERD_act_beta(:,Ck==773),2);

% Valore teorico del riferimento (0%); non e una verifica sui campioni.
ERD_Ref_mu=100*(R_mu-R_mu)./R_mu;

R_topo_hands=mean(mean(ERD_Ref_mu(:,:,Ck==771),1),3);
R_topo_feet=mean(mean(ERD_Ref_mu(:,:,Ck==773),1),3);

% subplot(323)
% topoplot(R_topo_hands,chanlocs16, 'maplimits', [-100,100])
% colormap(turbo)





% Quattro mappe dell'attivita: mani/piedi per le bande mu e beta.
subplot(323)
topoplot(Mean_ERD_mu_hands_topo,chanlocs16, 'maplimits', [-100,100])
colormap(turbo)
colorbar
title('ERD during both hands MI \mu band')


% subplot(325)
% topoplot(R_topo_feet,chanlocs16)


subplot(324)
topoplot(Mean_ERD_mu_feet_topo,chanlocs16,'maplimits', [-100,100])
colormap(turbo)
colorbar
title('ERD during both feet MI \mu band')


subplot(325)
topoplot(Mean_ERD_beta_hands_topo,chanlocs16, 'maplimits', [-100,100])
colormap(turbo)
colorbar
title('ERD during both_hands MI \beta band' )

subplot(326)
topoplot(Mean_ERD_beta_feet_topo,chanlocs16,'maplimits', [-100,100])
colormap(turbo)
colorbar
title('ERD during both feet MI \beta band' )


%% RESULTS INTERPRETATION
%
% Temporal analysis:
% In the mu band, channel C3 shows different responses between
% the two MI tasks during continuous feedback.
% Both feet produces a positive ERS (approximately +40-50%),
% while both hands shows a progressive ERD (approximately -30%).
%
% In the beta band, both tasks show an initial increase in power,
% followed by ERD after approximately 5 seconds.
% The temporal patterns are more similar between the two classes
% compared to the mu band.
%
% Spatial analysis:
% In the mu band, both hands shows strong ERS in posterior regions,
% while both feet shows a localized positive response in
% the centeral left region.
%
% In the beta band, both hands shows bilateral  ERD,
% and both feet presents a more spreaded power decrease.
%
% Limitations:
% The 1-second moving average smooths temporal variations,
% while zero-phase filtering can affect the apparent timing
% of power changes.
% Topographic interpolation is limited by the 16 EEG channels.
% Standard error represents variability of the estimated mean,
% but does not establish statistical significance.