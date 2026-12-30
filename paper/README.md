# SWR detection and behavioral states

This workflow follows the experimental methodology of [Otero et al., iScience (2027)](https://doi.org/10.1016/j.isci.2026.118512). It uses the laboratory's 1 kHz MATLAB detector. The parameter table describes what the implementation does. The batch uses a 300 Hz low-pass and five-second reference windows, whereas the written methods describe a 250 Hz low-pass and whole-record normalization.

## Start in MATLAB

The detector was tested with MATLAB R2024b and Signal Processing Toolbox. For `batchSWRDetection`, also install Statistics and Machine Learning Toolbox for the amplitude plots (`boxplot`). Manual review requires Wavelet Toolbox (`cwt`). Behavioral state analysis requires Deep Learning Toolbox (`dist`) and a MATLAB installation providing `quaternion`. See [dependencies](../THIRD_PARTY.md).

Open MATLAB in this folder. Run the synthetic detector check without recordings.

```matlab
setup_swr
smoke_detector
```

To select a data root for state analysis, run

```matlab
folder = uigetdir(pwd,'Select data folder');
assert(~isequal(folder,0))
setup_swr(folder)
```

Use a writable working directory and copies of your inputs. The review GUI writes Classifications.mat there.

## Detect and review events

With cleaned signals, run `batchSWRDetection`. Select one MAT file for each row below in order. The loader reads the first variable in each file.

| Variable | Contents |
| --- | --- |
| voltage | Cleaned channels × samples matrix, sampled at 1 kHz. Preserve the acquisition scale because peak tests use fixed amplitude cutoffs. |
| time | One timestamp per voltage sample in milliseconds on the recording clock |
| good_channels | Mask in original electrode order. Its true entries must correspond one-to-one with cleaned voltage rows. |

For optional raw preprocessing, use `runLFPProcessingWithGUI` for Blackrock import, then `automateLFPProcessing` for channel sorting and EEGLAB cleaning. Confirm channel order, units and time alignment before detection.

The batch saves SWR_results_preusercheck files beside the voltage input. Run `Event_Classifier_User` to review the candidates and select a new destination. Use curated classical SWRs for state analysis. Classification labels alone do not filter the Indices array. Keep the retained event rows and their corresponding waveform and component fields aligned.

### Detector settings

| Operation | Parameter |
| --- | --- |
| Batch low-pass | Fourth-order Butterworth, 300 Hz, forward and reverse |
| Component bands | Ripple 100–250 Hz, order 4. Sharp wave 1–10 Hz, order 1. Both use forward and reverse filtering. |
| Reference power | Five-second segments. Clip the Hilbert amplitude at the mean ± 5 SD, square and smooth using normalized 129-point Kaiser weights. |
| Opening and return | Compare unsmoothed squared amplitude to the SD of the smoothed reference. Ripple opens above 3 SD and sharp wave above 2 SD. Both return at or below 1 SD. |
| Within-component merging | Gaps up to 20 ms for ripples and 5 ms for sharp waves |
| Duration | At least 50 ms for ripples and 10 ms for sharp waves |
| Amplitude | More than three positive ripple peaks above 25 and absolute sharp-wave maximum above 25, in detector input units |
| Pairing | A sharp-wave endpoint must fall within the ripple interval expanded by 50 ms on either side. The combined interval must span 50–300 ms before merging. Pairs within 50 ms are merged. |

For one prepared channel, call `[r,s,o,ri,si] = zbandpass_withWindowing_SW_Ripple_Both(v,time,1000)`. Use at least five seconds. The outputs are one-based start and end sample pairs. The batch stores them in RippleIndices, SWIndices, Indices, SWR_Ripple_Indices and SWR_SW_Indices, respectively.

## Compute state rates

Place catalogue.mat and recording_notes.xlsx in the data root. Keep the original 49-session order. For another study, adapt the task ranges and excluded row in state_rates.m before running.

| Input | Definition |
| --- | --- |
| swrPath and swrFiles | Common event folder and ordered cell array of MAT filenames. Each file contains SWR_results with time in ms and curated Indices per channel. |
| trackingPaths and trackingFiles | One matching folder and filename per row. Relative folders resolve from the data root. |
| TrackingData | Column vectors for neural_time in seconds, XPosition, YPosition and ZPosition in meters, and quaternion components WQuat, iXQuat, jYQuat and kZQuat. The tracking functions assume 60 Hz. |
| recording_notes.xlsx | Header in row 1. Session identifier in column A, foraging and memory start times in F and G. Session lookup uses the first six-digit identifier in the file and path text. |

```matlab
C = swr_catalogue();
assert(numel(C.swrFiles)==49)
T = state_rates();
writetable(T,fullfile(swr_path(),'state_rates.xlsx'))
```

Rows 11–16 are memory sessions. Rows 25–49 split at valid ordered foraging and memory starts. Without a valid split they are memory sessions. Other rows are foraging. Original row 35 is excluded. Each output row represents one session or task epoch.

### How counts and rates are calculated

The state calculations use the October 8 body-movement and head-movement analysis scripts. Body speed above 30 cm/s defines movement. Head angular speed above 250 degrees/s defines rapid head movement. The tracking helpers join short gaps before clipping intervals to the task epoch.

| State | Occupancy |
| --- | --- |
| 1 | Body rest intersected with head fixation |
| 2 | Body rest intersected with rapid head movement |
| 3 | All body movement, regardless of head state |

Only events fully inside the epoch are counted. Channels are processed independently. An event present on two channels can contribute twice.

For states 1 and 2, each body-rest interval contributes the smaller of its overlap with the head interval and its overlap with the SWR, summed over all rest/head pairs. This score can differ from the three-way intersection. State 3 uses the event's overlap with movement. The largest score wins. MATLAB selects the first maximum in a tie, including state 1 when all three scores are zero.

### Output columns

- OriginalRow, SessionID, Monkey, Task and EpochLabel identify the source and task. EpochStart_s and EpochEnd_s bound the interval on the neural clock.
- State1Time_s through State3Time_s give occupancy in seconds. State1Count through State3Count give channel-event counts. Each rate is count divided by occupancy in events/s. The scripts set nonfinite rates to zero. Inspect occupancy before interpreting a zero.
- BodyRestRate divides the combined counts for states 1 and 2 by their combined occupancy. BodyMoveRate uses state 3.
- RestMoveIndex is (BodyRestRate − BodyMoveRate) / (BodyRestRate + BodyMoveRate). HeadIndex uses the same formula with State1Rate and State2Rate. A zero denominator gives NaN.
