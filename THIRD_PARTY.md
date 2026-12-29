# Third-party software

The project license covers original contributions. The five MATLAB tracking functions in [paper/tracking](paper/tracking/) come from [3Dmarms](https://github.com/DiegoPiza/3Dmarms) and retain the [Unlicense](paper/tracking/LICENSE).

Install these dependencies separately. Check the terms in the version you install.

| Dependency | Purpose | Terms in the inspected copies |
| --- | --- | --- |
| MATLAB and toolboxes | Signal filtering, wavelet display and quaternion operations | Proprietary MathWorks licenses |
| [NPMK](https://github.com/BlackrockNeurotech/NPMK) | Read Blackrock data | BSD-3-Clause |
| [EEGLAB](https://github.com/sccn/eeglab) | LFP preprocessing | BSD-2-Clause for the inspected core. Plugins have separate terms. |
| [clean_rawdata](https://github.com/sccn/clean_rawdata) | Artifact handling | GPL v3 license text in the inspected plugin |
| [Stephen Cobeldick's natsort](https://www.mathworks.com/matlabcentral/fileexchange/34464-customizable-natural-order-sort) | Channel ordering during paper preprocessing | Obtain separately under the upstream File Exchange terms. |
| [Python dependencies](brush_laminar/requirements.txt) | Screening, plots and MAT export | Distributed independently by their maintainers under their respective licenses |

The repository has no grant of access to recordings, behavioral metadata or other research data.
