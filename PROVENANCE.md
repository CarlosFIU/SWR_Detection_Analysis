# Source and result checks

The source comparison uses the local LFP Western analysis archive and the FIU–Western SWR Toolbox. The methods comparison uses the authors' fourth revision of the STAR Methods document. The archive had no frozen run manifest that ties every file to the published results. The journal's final full text was not independently checked. This edition cannot be identified as the exact publication snapshot.

## What was compared

[Source comparison](source_comparison.csv) records SHA-256 checksums for the archived bytes and distribution copies of 54 research scripts. Four are byte-identical, 19 have text normalization and 31 have file-location or related I/O edits. Text normalization includes newline and encoding conversion and prior wording edits. Path edits include file selection, resolving catalogue paths, redirecting external dependency locations and choosing a classification output filename. No detector thresholds, fitting formulas or event-selection criteria were deliberately changed. The setup, path, catalogue and synthetic test helpers are additional utilities.

The same alignStructureFields helper was found in three independent folder locations with identical bytes. The archived copies of SWR_Rate_Foraging_and_memory.m and Supplementary_Foragingonly_State_SWRrates.m contained binary data incompatible with MATLAB source. Their damaged contents are excluded. Functions under these names are reconstructions documented in the [detector and rate audit](DETECTOR_AUDIT.md). The included task and rate scripts have not been verified as replacements.

## Reproduction checks in MATLAB R2024b

- The 62 MATLAB files were screened for syntax errors. The synthetic detector test recovered four paired events near 2, 7, 12 and 17 seconds.
- An external data root and a relative-path session catalogue were tested in a temporary copy. Figure 2F collapsed twelve synthetic detections across two identical channels into six unique events.
- Figure 4 equation 4 was refitted using the archived rateTable in GLM_RateVector_LogRate_InteractionVerification.mat. Against Figure4_Eq4_coefficients_20260810_134629.csv and Figure4_Eq4_withinMode_reward_contrasts_20260810_134629.csv, the largest absolute numeric differences were 4.27 × 10⁻¹⁴ or less across 39 coefficient rows and 2.67 × 10⁻¹⁵ or less across three contrasts. The corresponding saved fitted-model MAT file was unreadable. The comparison used the CSV exports. It checks the regression conditional on the saved rate table and does not reproduce upstream event curation.
- Raw recordings, manual classification, all behavioral sessions and all other figures have not been reproduced end to end.

## Detector differences to resolve

| Step | Revision 4 description | Archived implementation |
| --- | --- | --- |
| Low-pass filtering | Fourth-order zero-phase 250 Hz | The raw import sets lpcorner to 300 Hz. The 1 kHz batch applies a fourth-order 300 Hz low-pass before detection. This is separate from the 100–250 Hz ripple passband. |
| Normalization | Z scores over the entire signal | The core detector uses five-second segments. It computes z scores but compares the unsmoothed squared envelopes against multiples of the SD of the smoothed, clipped power, without subtracting its mean. |
| Threshold levels | Ripple 3 to 1 SD and sharp wave 2 to 1 SD | The multipliers agree. The normalization differences can change detected events. |
| Smoothing | Kaiser-window FIR with a 40 Hz cutoff | The code passes 40 to kaiser_beta and normalizes a 129-point Kaiser window. A 40 Hz filter response cannot be inferred from that argument alone. |
| Artifact handling | High-frequency noise and transient RMS exclusions | The preprocessing calls clean_artifacts. The stated 7-SD RMS exclusion was not independently confirmed in the included path. |

Resolve these differences against the scripts and settings that generated the curated sessions. A new detector tuned to match prose would require a distinct version and fresh validation.
