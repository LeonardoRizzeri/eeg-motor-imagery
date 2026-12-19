# Hands versus feet motor imagery from EEG

Two MATLAB analyses examine how sensorimotor rhythms change during imagined movements and how classifier probabilities translate into trial decisions.

## Offline analysis

Run src/offline_erd.m from src with BioSig and EEGLAB on the MATLAB path and Signal Processing Toolbox installed. Put the three GDF recordings named in the script in data/ at the repository root. Supply laplacian16.mat and chanlocs16.mat in src/. The script applies spatial and temporal filtering, extracts trials and plots mu and beta changes over time and scalp position.

## Replay of online recordings

Run src/online_evaluation.m from src with Statistics and Machine Learning Toolbox and the original classifier available. Put Model.mat (Model and idx_select) in src/ and the four PSD files listed in the script in data/. Preserve the training channel and frequency order.

The script merges runs, aligns events, selects log-power features and applies the trained classifier. It smooths the hands posterior with an exponential moving average (alpha 0.16) and uses thresholds 0.2 and 0.8. Inspect rejected trials alongside accuracy. The export is online_evaluation.pdf.

These are separate analyses. The offline script does not train Model.mat or generate the PSD files. Recordings, model and course support files are excluded.
