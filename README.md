# Julia-based FEM Implementation for Axisymmetrical Continuum Elastic Modeling of Bilayers

This repository contains a Julia-based implementation of a finite element method (FEM) for the axisymmetrical continuum elastic modeling of bilayers. Building on the work of Rolf Ryham (2016), this implementation introduces volume and compositional constraints for each leaflet and encapsulated water using a modified augmented Lagrangian method. The modules are designed with a geometrical approach, facilitating easy setup of initial structures and code modification. Further details can be found in the Supplementary Information of my forthcoming paper.

**NOTE:** This branch has the newer version which has certain benefits for modelling hemifused vesicles. For more information see the upcoming manuscript.
**NOTE:** The I/O files of this version are NOT compatible with the previous version, these changes are due to extensions that might be reported on in a future publication.

## Background

Bilayers are a crucial class of biological membranes involved in various biological processes. Continuum elastic modeling of bilayers is a powerful tool for understanding their mechanical properties and the effects of external stimuli. The FEM implementation presented here extends Ryham's axisymmetrical model by incorporating volume constraints for each leaflet and encapsulated water through a modified augmented Lagrangian method.

## Features

This FEM implementation includes the following features:

- **Axisymmetrical continuum elastic modeling of bilayers**
- **Composition fields over the membrane**: Both predefined domains (non-varying) and general domains with mixing free energy
- **Volume and compositional constraints** for leaflets and encapsulated water via a modified augmented Lagrangian method
- **Geometrical approach**: Facilitates easy setup of initial structures and general code modifications
- **Remeshing scheme**: Provides resolution control
- **Free energy path**: Implemented using the modified Nudged Elastic Band (mNEB) method
- **State management**: Save and load states

## Usage

Example scripts for: 1) Making initial structure 2) Changing the invagination parameter to go through the vesicle invagination process and 3) Minimal free energy path minimization.

### How to run the example scripts (1 → 3)

General notes:
- Run the scripts from the `example_run_scripts` directory so the `include("../ElasticTool.jl")` line resolves correctly.
- Each script creates a `results/` subfolder (set by the script's `MAIN_PATH`) and stores intermediate snapshots in a `states/` folder. A `done.txt` file is written when the run completes.

1) Initial structure
- Script: `InitialStructureCreation.jl`
- Usage: from repository root or `example_run_scripts`:

	cd example_run_scripts
	julia --threads=8 InitialStructureCreation.jl

- What it does: builds and relaxes an initial bilayer configuration and saves the state files to `results/initial_structure/`.
- Important output files (under `results/initial_structure/`):
	- `initial.coords`, `initial.vol_patches`, `initial.rem_patches`: saved initial state files.
	- `states/`: numeric snapshot files named like `1.coords`, `2.coords`, ... plus matching `.vol_patches` and `.rem_patches` for each snapshot.
	- `states/final.coords`, `states/final.vol_patches` and `states/final.rem_patches` and `done.txt` when finished.

2) Phase-space / invagination runs
- Script: `ForInvaginationPhaseSpace.jl`
- Usage:

	cd example_run_scripts
	julia --threads=8 ForInvaginationPhaseSpace.jl <ν_PREV> <ν_CURR> <p0_PREV> <p0_CURR>

	Example:
	julia --threads=12 ForInvaginationPhaseSpace.jl 0.9 1.0 0.35 0.40

- What it does: prepares a run for a specific point in the invagination phase space and minimizes the membrane at higher resolution. Results are written to `results/phase_space/<ν_CURR>/<p0_CURR>/` and initial structure is taken as `results/phase_space/<ν_PREV>/<p0_PREV>/states/final.*` so for the first time running it you'll have to move to this folder the initial structure files you created as instructued above.
- Important outputs (under the script's `MAIN_PATH`):
	- `initial.coords`, `initial.vol_patches`, `initial.rem_patches`: used or created starting files.
	- `states/`: contains snapshot files during the run. The script looks for the largest numeric snapshot and will continue from it if present.
	- `states/final_rough.*` / `states/final.*`: rough and final minimized states.
	- `figs/`: generated figures for inspection.
	- `done.txt`: indicates the run completed successfully.

Resume behavior and tips:
- The scripts sometimes create temporary files with `_` in the name (e.g. `initial_.coords`) when preparing a new run; these are renamed as the run proceeds.

3) Minimum energy path (NEB)
- Script: `MinimizePath.jl`
- Usage:

	cd example_run_scripts
	julia --threads=8 MinimizePath.jl <dummy> <aggressive/no>

	- Pass the literal word `aggressive` or 'no' as the second argument to enable the script's aggressive remeshing/start behavior. The script inspects `ARGS[2]` for this flag.
	- The first ARGS value is unused by the script but the script expects at least two ARGS positions when checking `ARGS[2]`.

- Prerequisites: produce two minimized end states named `A.coords`/`A.vol_patches`/`A.rem_patches` and `B.coords`/`B.vol_patches`/`B.rem_patches` in the current working directory (the script will load `A.*` and `B.*`).
- What it does: interpolates between the two end states, remeshes/splits domains as required, and runs the NEB-style minimization. Results are written to `results/path/` (`final_path/` and `states/`).
- Important outputs:
	- `results/path/initial_path/` and `results/path/final_path/`: saved path representations of the string of states.
	- `results/path/states/`: intermediate NEB snapshots (numeric folders). The script will resume from the highest index if present.
	- `results/path/figs/`: figures created during path minimization.
	- `results/path/done.txt`: indicates the path minimization finished.

Files explained (common across scripts):
- `*.coords`: coordinate/state files for the mesh nodes.
- `*.vol_patches`: volume-patch definitions (volume constraints for domains/leaflets).
- `*.rem_patches`: remeshing and patch resolution settings.
- `states/` folder: chronological snapshots; files are often named by numeric index (e.g. `5.coords`) so the scripts can detect the latest snapshot and continue.
- `final.*`, `final_rough.*`: final state files (rough or refined) produced by the run.
- `done.txt`: simple indicator file that the run completed.

Practical advice:
- Always inspect `results/.../figs/` for quick visual verification.
- If you want to start from a previous run, copy the previous `final.coords`, `final.vol_patches`, and `final.rem_patches` to the new run folder as `initial.coords`, `initial.vol_patches`, and `initial.rem_patches` before launching the script.
- If you run scripts from outside `example_run_scripts`, adjust the `include` path at the top of each script or run with `julia --project=. example_run_scripts/InitialStructureCreation.jl` and ensure the working directory resolves `../ElasticTool.jl` correctly or change it inside the file accordingly (e.g. to '../../ElasticTool.jl').

## File Descriptions

- **ElasticTool.jl**: Loads all the required modules
- **Builder.jl**: Provides functions for constructing the initial configuration with the geometrical elements used in the FEM scheme
- **Diff.jl**: Handles gradient calculations
- **Energetics.jl**: Contains functionalities related to energy calculations over the mesh
- **Geometry.jl**: Defines the geometrical structures that form the model
- **Remesh.jl**: Provides remeshing functionality
- **SaveStates.jl**: Manages saving, loading, and modifying configurations

## Citation

When using this code or some modification of it. please cite the paper:

Lipid Demixing Reduces Energy Barriers for High Curvature Vesicle Budding
Itay Schachter
bioRxiv 2024.10.24.620077. https://doi.org/10.1101/2024.10.24.620077 

As the model is based on Ryham's model, please cite his papers as well:

Ryham, Rolf J., et al. "Calculating transition energy barriers and characterizing activation states for steps of fusion." Biophysical journal 110.5 (2016): 1110-1124.

and 

Ryham, Rolf J. "Local changes in lipid composition to match membrane curvature." Computational and Mathematical Biophysics 4.1 (2016).
