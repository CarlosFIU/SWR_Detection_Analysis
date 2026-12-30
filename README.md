# Hippocampal sharp-wave ripples in marmosets

Choose the workflow for your recording and analysis question.

| Workflow | Input | Output |
| --- | --- | --- |
| [Paper methodology](paper/README.md) | Cleaned hippocampal local field potentials and synchronized behavioral tracking | Candidate sharp-wave ripples (SWRs), reviewed channel events, and rates by behavioral state and task |
| [Route learning with brush and laminar probes](brush_laminar/README.md) | Unilateral brush and bilateral linear-array recordings with gap masks and tracking | Screened probe events, component timing, waveforms and laminar summaries |

Use the folders separately. The detector settings and rules for combining contacts differ. Neither workflow includes experimental recordings, session catalogues or labels.

## MATLAB requirements

Both detectors were tested with MATLAB R2024b. Install the toolboxes for the steps you plan to run.

| Step | MATLAB requirements |
| --- | --- |
| Detection and synthetic tests | Signal Processing Toolbox |
| Paper batch detection and amplitude plots | Also install Statistics and Machine Learning Toolbox for `boxplot` |
| Manual waveform review in either workflow | Wavelet Toolbox for `cwt` |
| Behavioral state rates in the paper workflow | Deep Learning Toolbox for `dist` and a MATLAB installation providing `quaternion` |

See the [paper setup](paper/README.md), [brush and laminar setup](brush_laminar/README.md) and [external dependencies](THIRD_PARTY.md) for recording formats, preprocessing tools and Python requirements.

## Citation

If you use this software in research, please cite the following article and identify the workflow and commit you used.

Otero C, Piza DB, Aboutorabi E, Martinez-Trujillo JC, Riera J. (2027). [A conserved mammalian hippocampal navigation motif reconfigured for primate vision](https://doi.org/10.1016/j.isci.2026.118512). *iScience*, *30*(1), 118512. [doi:10.1016/j.isci.2026.118512](https://doi.org/10.1016/j.isci.2026.118512)

The route-learning extension applies related methods to a separate dataset. The article is the methods reference for that extension.

## License

Project code is available under the [Apache License 2.0](LICENSE). Keep the relevant [attribution notices](NOTICE) when redistributing it. The paper citation is a scholarly request. See [third-party terms](THIRD_PARTY.md) for dependencies and the separately licensed tracking functions.
