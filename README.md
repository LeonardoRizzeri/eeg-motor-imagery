# Hands versus feet motor imagery from EEG

This MATLAB project follows a motor imagery experiment from raw EEG to one decision per trial. [run_lab8.m](run_lab8.m) reproduces the final lab using three calibration runs and four separate online recordings from one participant. All scores below come from offline replay.

## What the decoder achieved

| Protocol | Window accuracy | All labelled trials | Accepted trials only | Coverage |
| --- | ---: | ---: | ---: | ---: |
| Final · QDA, α = 0.04 | 76.27% | 73/80 (91.25%) | 67/71 (94.37%) | 71/80 (88.75%) |
| Course reference · LDA, α = 0.16 | 76.81% | 61/80 (76.25%) | 61/80 (76.25%) | 80/80 (100%) |

**Which trials count?** Each evaluation run has 30 feedback periods. Ten follow cue 773 (hands), ten follow 771 (feet) and ten follow 783, which provides neither binary label. [binary_trials.m](src/binary_trials.m) checks the cue immediately before each feedback. This prevents a previous trial's label and windows from leaking into a 783 trial. The 40 unlabelled periods are excluded before scoring. The nine rejections in the final protocol are a separate outcome among the 80 labelled trials.

The window metric pools 6,920 windows from cue onset to feedback end. Threshold decisions use feedback only. Different trial durations give different weights to trials in the window metric. The two configurations differ in the classifier and the smoothing parameter, so the scores cannot isolate either effect. Both describe the same participant.

## Reproduce the analysis

Tested with MATLAB R2025b, Signal Processing Toolbox, Statistics and Machine Learning Toolbox and BioSig for GDF input. Add BioSig's `t200_FileAccess`, `t210_Events` and `t250_ArtifactPreProcessingQualityControl` folders to the path. Skip `maybe-missing` on current MATLAB versions to avoid shadowing built-ins.

1. Open the repository root in MATLAB. Put the seven authorized GDF recordings listed in [run_lab8.m](run_lab8.m) in `data/`, preserving the filenames.
2. Place `laplacian16.mat` (variable `lap`) and `chanlocs16.mat` (variable `chanlocs16`) in the same folder. Maintain the acquisition channel order.
3. Run the following commands. The first requires no data.

```matlab
test_lab8
final = run_lab8();
reference = run_lab8('from_psd','reference');
replay = run_lab8('replay','final');
assert(isequaln(final.metrics,replay.metrics))
```

The default run regenerates all seven PSD files and saves `data/decoder_final.mat`. Use `from_psd` to train on existing lab spectra, or `replay` to evaluate an existing decoder. The protocol is part of the filename. Outputs include a four-panel PDF per protocol in `results/`, a summary table, per-window labels and per-trial trajectories with the original run and feedback indices.

## From signal to decision

1. **Spectra.** [preprocess_runs.m](src/preprocess_runs.m) filters 16 channels with the spatial Laplacian. At 512 Hz, each estimate averages three 500 ms periodograms spaced 250 ms apart. Estimates advance by 62.5 ms and retain 4–48 Hz in 2 Hz steps. The lab's event conversion subtracts eight hops. This reproduces the archived grid and should not be used to infer live system latency.
2. **Calibration.** [read_run.m](src/read_run.m) rejects negative or nonfinite power, replaces exact zeros with 1e-6 and takes natural logarithms. [train_decoder.m](src/train_decoder.m) ranks 368 columns by squared class mean difference divided by the square root of the sum of class variances. Only the 90 calibration trials enter the ranking. The selected pairs are Cz 24 Hz, Cz 22 Hz, C1 12 Hz and C3 12 Hz. Both models use uniform priors.
3. **Replay.** [online_evaluation.m](src/online_evaluation.m) checks the spectral grid and reads the hands probability from the classifier's class order. [ema_decision.m](src/ema_decision.m) resets to 0.5 at each feedback onset. The first crossing of 0.2 or 0.8 selects feet or hands respectively. If neither is crossed, the forced policy uses the final state with ties going to hands. The rejection policy abstains.
4. **Verification.** Recomputed PSDs matched the seven archived arrays to floating-point precision. Converted event positions, durations and types matched exactly. The final model reproduced the four archived feature indices in order. [test_lab8.m](test_lab8.m) exercises ambiguous cues, first crossings, rejection and reset with synthetic data.

## Earlier offline analysis

[src/offline_erd.m](src/offline_erd.m) is the independent ERD/ERS exercise. Run it from `src/` with EEGLAB and BioSig available, the three offline GDF files in `data/` and the two support MAT files beside the script. It clears the workspace and closes figures. Earlier labs on event alignment, concatenation, spatial filtering and feature ranking feed into the final workflow above.

Recordings, trained models, generated spectra and course support files are excluded from the public repository.
