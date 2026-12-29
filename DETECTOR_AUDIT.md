# Comparing the archived SWR detectors

## Which version matches?

The five-second LFP Western implementation is the closest intact dual-component source to the authors’ Revision 4 methods in several respects. It uses the stated ripple and sharp-wave bands, onset and return multipliers, a 50 ms minimum ripple duration and a 50 ms pairing window. It did **not** reproduce the archived pre-review events. None of the unmodified detectors tested matches both the written method and the stored intervals. See [source checks](PROVENANCE.md) for preprocessing and threshold differences.

The separate function [replay_1khz_candidates](validation/replay_1khz_candidates.m) reproduced all five saved interval arrays for 25 nonempty channels across five 1 kHz recordings. It is a reconstruction for checking the candidate files, not a replacement for the main detector. Agreement does not establish which code produced the final curated dataset.

## Comparison on saved voltage

The test used the voltage field already saved by the batch, without another low-pass step. It compared sample indices directly with the pre-review records. No channel-level detections were pooled into biological event counts.

| Detector | Windows | Paired intervals across the initial ten channels | Channels with all five arrays identical |
| --- | --- | ---: | ---: |
| Stored records | — | 526 | — |
| Archived LFP Western version | 5 s | 1 | 0 |
| FIU–Western toolbox version | 1 s | 2,152 | 0 |
| Parameter-sweep validation helper with 2 and 3 SD thresholds | Full trace | 4,851 | 0 |
| Reconstructed replay | 5 s | 526 | 10 |

Ten channels were used to select the reconstruction. The other fifteen channels from the **same five recordings** contributed 262 more candidate intervals and also matched exactly. This is a replay check within recordings. The comparison did not test the upstream 250 versus 300 Hz preprocessing choice, manual decisions or a full study-wide rerun.

## How the replay was selected

The two archived implementations differed in segmentation, duration, amplitude and pairing rules. The one-second toolbox implementation with five-second segmentation reproduced the component intervals on the first ten channels, but pairing still disagreed. Combining those component settings with the archived five-second detector’s pairing logic reproduced the paired arrays.

Relative to the included main detector, the replay changes only the ripple and sharp-wave amplitude cutoffs from 25 and 25 to 5 and 10 in stored voltage units, and their minimum durations from 50 and 10 ms to 30 and 50 ms. Both use 50 ms pairing and merge tolerances and a 50–300 ms combined duration test before merging. A 30 ms lower bound for combined duration also fit the initial channels, so the historical settings are not uniquely identified. The replay’s 30 ms ripple minimum differs from the written 50 ms criterion.

## Check another pre-review record

Use MATLAB with Signal Processing Toolbox. Run setup_swr from the repository root first. Select a trusted 1 kHz MAT file with the original candidate arrays.

```matlab
[f,p] = uigetfile('*.mat','Select a pre-review recording');
assert(~isequal(f,0))
D = load(fullfile(p,f),'SWR_results');
x = D.SWR_results(1);
assert(x.Samplingrate == 1000)
[r,s,o,ri,si] = replay_1khz_candidates(x.voltage,x.time,1000);
disp([isequal(r,x.RippleIndices), isequal(s,x.SWIndices), ...
      isequal(o,x.Indices), isequal(ri,x.SWR_Ripple_Indices), ...
      isequal(si,x.SWR_SW_Indices)])
```

Five true values indicate identical component, joint and paired-component interval arrays. The comparison used sample indices and does not validate timestamp alignment.

## Reconstructed state-rate analyses

Two original files and their backup copies were unreadable. The functions under the original filenames are clearly marked reconstructions. Their shared event-processing logic comes from the intact same-day script Supp_Stateswithtask.m. Its SHA-256 is `19b8ce58a18f1962e1c907185d42ebb603ad560d1320c6847fb57dbe315561d5`. The recovered functions return rates, without claiming to reproduce the missing plots or statistical code.

With an archived spreadsheet argument, each function verifies the three rates per row by dividing the stored counts by the respective state durations in seconds. All 105 values in the 35-row foraging workbook and all 177 values in the 59-row task workbook passed. The 29 shared foraging rows agreed on all 87 rates. Original session rows 11–16 are labeled foraging in the first workbook and memory in the second. The functions preserve those separate conventions. Resolve the task assignment from recording notes before interpreting the difference.

With no arguments, these functions expect the original ordered 49-session catalogue, tracking dependencies, recording notes and curated data. This path has not been validated end to end. It skips original row 35. Do not apply these roster rules to a reordered or unrelated dataset.
