# Hippocampal sharp-wave ripple detection and analysis

MATLAB workflows for detecting sharp-wave ripples (SWRs) in marmoset hippocampal recordings, reviewing candidate events and relating verified events to behavior during navigation.

**Related article**  
Otero C, Piza DB, Aboutorabi E, Martinez-Trujillo JC, Riera J. [A conserved mammalian hippocampal navigation motif reconfigured for primate vision](https://doi.org/10.1016/j.isci.2026.118512). *iScience* (2026), 118512.

This is a portable edition of archived research scripts. See [source and result checks](PROVENANCE.md) for what was reproduced and where the archived detector differs from the written methods. No recordings, curated labels or session tables are included.

**Choosing a detector.** The main batch preserves the archived workflow. For comparison with pre-review event files, use the separate [candidate replay and validation guide](DETECTOR_AUDIT.md). The reconstruction matched the sampled records but differs from the written methods. The two workflows are not interchangeable.

## 1. Test the installation

Use MATLAB with Signal Processing Toolbox. We tested with R2024b. The statistical analyses also use Statistics and Machine Learning Toolbox. See [dependencies](THIRD_PARTY.md) for optional preprocessing and tracking tools.

Open MATLAB in the repository root and run

```matlab
setup_swr
smoke_detector
```

The test creates a 20-second signal and checks for four paired events near 2, 7, 12 and 17 seconds. It requires no recorded data.

## 2. Select your data folder

The default is `data/` beside this README. To use an external folder, run the following once in the MATLAB session. The folder setting survives scripts that call `clear`.

```matlab
folder = uigetdir(pwd,'Choose SWR data folder');
assert(~isequal(folder,0),'Folder selection cancelled')
setup_swr(folder)
disp(swr_path())
```

Use copies of the data. Some scripts save beside the input, in the script folder or in the current working directory. Run the commands from MATLAB's Command Window. Keep the working directory writable. Start a fresh workspace between unrelated analyses.

## 3. Detect candidates from cleaned 1 kHz recordings

Run `batchSWRDetection`. Choose one MAT file per prompt in this order. Each loader takes the first variable in the file.

| Input | Required contents |
| --- | --- |
| Voltage | Cleaned channels × samples matrix, in the original acquisition scale |
| Time | One timestamp per sample, in milliseconds |
| Good channels | Original channel mask. The indices returned by `find(good_channels)` must correspond to the cleaned rows in order. |

Use at least five seconds of data. Confirm voltage calibration before applying the fixed amplitude cutoffs. Enter a session identifier at the save prompt. The file `SWR_results_preusercheck<session>.mat` appears in the voltage directory. Inspect its `SWR_results` structure before continuing.

For a prepared single-channel row vector, the core function returns sample-index pairs.

```matlab
[ripples, waves, paired] = zbandpass_withWindowing_SW_Ripple_Both(v, time_ms, 1000);
```

The batch adds low-pass filtering and event alignment. The separate `comparison_2500Hz/` scripts are intended for sampling-rate checks. For raw Blackrock input, the optional sequence is `runLFPProcessingWithGUI`, then `automateLFPProcessing` on the exported channel files. Install the external dependencies first.

## 4. Review and extract features

Run `Event_Classifier_User`, select the candidate file and choose an output filename. The review GUI writes a temporary `Classifications.mat` in the working folder. Use one session at a time. Inspect the classification decisions and retain verified classical events for the main analyses. Review labels alone do not remove rejected entries from the structure. Keep indices, aligned waveforms and feature vectors in the same event order.

For a curated structure with aligned SWBP and RippleBP windows, use a new output file.

```matlab
[f,p] = uigetfile('*.mat','Select curated SWR_results');
assert(~isequal(f,0),'Selection cancelled')
load(fullfile(p,f),'SWR_results')
[~,stem] = fileparts(f);
SWRresultpath = fullfile(p,[stem '_with_features.mat']);
assert(~isfile(SWRresultpath),'Choose a new output path')
tic
SWR_Feature_extractor
```

## 5. Analyze sessions

For Figure 2, select curated files from one directory. Run the following before each analysis in a fresh workspace.

```matlab
[swrFiles,swrPath] = uigetfile('*.mat','Select sessions','MultiSelect','on');
assert(~isequal(swrFiles,0),'Selection cancelled')
if ischar(swrFiles), swrFiles = {swrFiles}; end
Figure2F_IEI
```

Figure 2F reports raw and nonoverlapping event counts and plots inter-event intervals. For Figure 2D use `Figure2D_Spectrograms` with aligned waveforms. For Figure 2E use `Figure2E_componentfeatures_wfits` with extracted features. Figure 2C requires separate validation files.

For paired behavioral analyses, place `catalogue.mat` under the data root. Store `swrPath` as a folder, `swrFiles` as a cell array of filenames, and `trackingPaths` and `trackingFiles` as matching cell arrays in exactly the same session order. Relative folders resolve from the data root. Replace obsolete absolute paths inside existing MAT catalogues. The loader checks lengths but cannot verify session identities.

```matlab
C = swr_catalogue();
swrPath = C.swrPath;
swrFiles = C.swrFiles;
trackingPaths = C.trackingPaths;
trackingFiles = C.trackingFiles;
```

| Task | Entry point or inputs |
| --- | --- |
| Movement and task periods | Figure 1 and Figure 3 scripts in `analysis/`, matched tracking, `recording_notes.xlsx` and 3Dmarms functions |
| Spatial analyses | `Figure4DEF_all`, maze geometry in `maze/wallfaceceters.mat` and `maze/3Dpartionswithfloor.mat` |
| Session-adjusted Figure 4 regression | Place `GLM_RateVector_LogRate_InteractionVerification.mat` containing the archived rateTable in the data root and run `Recreate_Figure4_LogRate_GLM_FromSavedMAT`. The script writes coefficient and contrast tables in `sensitivity/All_reviewer_response_output/`. |
| Validation and sensitivity | See `validation/` and `sensitivity/`. ROC scripts require separate annotations and prediction files under `Validation/`. Sampling comparisons use `sampling/`. Run the animal-specific Poisson GLME before the corresponding log-rate script. |

These are individual analyses with different input requirements. Example-session scripts retain the original filenames under `sessions/`. Inspect the input section before using another session. Do not commit local data, generated tables or figures.


## 6. Check the archived state-rate workbooks

These functions reconstruct the rate calculations from surviving materials. Choose the foraging workbook first, then the task comparison workbook. Both calls are read-only.

```matlab
[f,p] = uigetfile('*.xlsx','Select the 35-row foraging workbook');
assert(~isequal(f,0))
F = Supplementary_Foragingonly_State_SWRrates(fullfile(p,f));
[f,p] = uigetfile('*.xlsx','Select the 59-row task comparison workbook');
assert(~isequal(f,0))
T = SWR_Rate_Foraging_and_memory(fullfile(p,f));
```

Inspect the RecomputedRate1 through RecomputedRate3 columns. See the [audit](DETECTOR_AUDIT.md) for roster differences and the separate catalogue-based mode.
