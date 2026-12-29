# Dependencies and redistribution review

This inventory describes the inspected local copies. Check the distribution for the version you install. The packages below are external dependencies. None is bundled in this snapshot.

| Software | Used for | Review |
| --- | --- | --- |
| [MATLAB](https://www.mathworks.com/products/matlab.html) and toolboxes | Numerical processing, fitting, plotting and optional parallel loops | Proprietary. Install separately with the required entitlements. |
| [Customizable Natural-Order Sort](https://www.mathworks.com/matlabcentral/fileexchange/34464-customizable-natural-order-sort) by Stephen Cobeldick | The two automateLFPProcessing entry points call natsort to order channels | The local file credits Stephen Cobeldick, 2012–2023. Its corresponding redistribution notice could not be verified. Install the upstream package separately and run `which natsort -all` to check which version is active. Verify channel order before analyzing recordings. |
| [Blackrock NPMK](https://github.com/BlackrockNeurotech/NPMK) | Reading Blackrock recordings | Local license.txt contains three-clause BSD terms, copyright 2020 Blackrock Microsystems, LLC. |
| [EEGLAB](https://github.com/sccn/eeglab) | Preprocessing | The local 2023.0 core license contains two-clause BSD terms. Plugins have separate terms. |
| [clean_rawdata](https://github.com/sccn/clean_rawdata) | The clean_artifacts function | The inspected plugin LICENSE contains GNU GPL v3. Check individual components and the installed version separately. |
| [3Dmarms](https://github.com/DiegoPiza/3Dmarms) | Movement, head direction and maze display | The inspected LICENSE contains the Unlicense public-domain dedication. Place the checkout at `3Dmarms-main` in the data root or add its Low_level_functions and Plot_Gym folders to MATLAB. |

The validation scripts also read external predictions and human annotations. No prediction models, training data or recordings are distributed. Group-developed FIU–Western code, including review and tracking helpers, needs author or institutional release clearance. No project-wide license has been selected. Availability of source files alone does not establish permission to redistribute them.

## Release checklist

Confirm rights with contributors, select licensing terms for the project and check any external input permissions.
