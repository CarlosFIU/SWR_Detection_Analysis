# Route-learning SWR detection for brush and laminar probes

Use this extension for simultaneous signals from a unilateral brush or bilateral linear arrays. It screens waveforms across contacts before exporting event times. The [paper detector](../paper/README.md) uses different thresholds and counts individual channel events.

## Inputs

Start in this directory in MATLAB. Install the [dependencies](../THIRD_PARTY.md) under a tools folder containing NPMK/openNSx.m and EEGLab/eeglab2023.1/eeglab.m with clean_rawdata installed. Keep the complete repository together for optional manual review.

Each session needs a 30 kHz NS6 recording, gap.mat with a logical mask of the N−1 intervals between samples and TrackingData.mat with neural_time in seconds. Check filenames and electrode IDs in [the session definitions](run_route_learning_swr.m) before changing recordings.

| Subdirectory under data root | Sessions | Probe assignment |
| --- | --- | --- |
| Leo-unilateral | 250826, 250827 | Right CA3 brush, IDs 1–32 |
| Max- BilateralLinearArray | 260507, 260508 | Right IDs 1–32 in rows 1–32, left IDs 65–96 in rows 33–64 |

The 260508 assignment assumes the same connector layout as 260507. Confirm it before comparing hemispheres. Connector pin numbers do not specify anatomical depth.

## Run detection

```matlab
run_route_learning_swr('selftest')
data = uigetdir(pwd,'Select recording root');
assert(~isequal(data,0))
tools = uigetdir(pwd,'Select tools root');
assert(~isequal(tools,0))
setenv('SWR_ROUTE_TOOLS',tools)
out = fullfile(pwd,'route_results');
run_route_learning_swr('preflight',data,out)
run_route_learning_swr('detect',data,out)
```

Check the clocks, electrode assignments and file availability in preflight before detection. Each session and probe produces SWR_results_preusercheck.mat and Candidates.csv. For manual classification, run `run_route_learning_swr('review',data,out)`. This optional GUI reviews the original candidates separately from automated screening.

## Screen and export

From this directory in a terminal with Python 3.10 and an active virtual environment, run

```bash
python -m pip install -r requirements.txt
python review_route_learning_swr.py
python export_route_swr_timing.py processed
```

The reviewer reads all six probe outputs and saves Retained_SWR_events.csv and diagnostic plots under route_results/Waveform_Review. If you change the results directory, pass it to the reviewer with `--input` and the exporter with `--root`. Use a new export directory for each analysis. For the supplied four-session layout, check the exported timing files in MATLAB with `verify_route_timing(fullfile(pwd,'processed'))`.

For left laminar current source density, provide 32 confirmed superficial-to-deep electrode IDs after `--left-depth-ids`. The default omits that analysis. The optional `--provisional-left-map` assumes the right order plus 64 for exploration only.

## How events are selected

- Preprocessing uses a 300 Hz low-pass, 1 kHz sampling, 60, 120 and 180 Hz notches and a one-second gap guard.
- Five-second blocks provide the reference for ripple (100–250 Hz) and sharp-wave (1–10 Hz) candidates. Opening thresholds are 3 and 2 SD respectively. Both return at 1 SD. Minimum durations are 30 and 50 ms. Ripple screening requires four positive peaks above 5 and sharp-wave amplitude above 10 in input units. Candidate pairing uses 50 ms and a combined span of 50–300 ms.
- Review uses gap-free 400 ms waveforms. Ripple and sharp-wave peaks must be within 75 ms, with component intervals separated by at most 50 ms. Brush events require same-contact support linked to the original candidate. Laminar events may use different contacts on the same probe and require sharp-wave support from at least two contacts within 20 ms.
- The reviewer groups ripple peaks within 20 ms. For pooled animal summaries, it keeps the stronger member of each one-to-one bilateral match within 20 ms. Both probe records remain available.

## Timing variables

| Field | Meaning |
| --- | --- |
| Indices | One-based MATLAB sample bounds for the paired event |
| SWR_Ripple_Indices, SWR_SW_Indices | Sample bounds for each component |
| SWR_SW_ChannelNum | Channel providing the sharp wave |
| time and fields ending in _Times | Timing in milliseconds |
| neural_time, spw_time in the retained CSV | Ripple and sharp-wave timestamps in seconds |
| IncludedInAnimalAverage | Whether the event contributes to the pooled animal summary |

