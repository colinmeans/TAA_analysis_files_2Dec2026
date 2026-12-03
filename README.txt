ORIGINAL-CALCULATION BATCH VERSION -- replaces the earlier corrected package.
Requires numpy, pandas, pyvista and vtk in your compute-node Python environment.
Keep the three Python files together.

Preview all extracted values without importing the scientific libraries:
python3 batch_original.py --dry-run

On a compute node, process one case first:
python3 batch_original.py --case TAA_rerun_157_r

Process all folders:
python3 batch_original.py

Separate outputs:
python3 make_appex_random.py
python3 make_spreadsheet_cwm2.py

Options: --root PATH, --output PATH, --case NAME (repeatable), --apex-stride 1, --spreadsheet-stride 20,
--mode both|appex|spreadsheet, --dry-run, --overwrite.
Default root: /home/cwm49/project_pi_jdh24/cwm49/TAA_analysis
Default output: ROOT/Analysis_outputs_original
Separate random_appex_360 and Processed folders, original space-delimited
headers and column order. Names retain run suffixes. Apex samples steps 1,2,3,...;
spreadsheet samples 1,21,41,... . Missing required apex snapshots fail;
spreadsheet skips missing snapshots. The apex is selected from the last available file.

The FIRST MULTIPLIER in each FEB material expression supplies:
production_mechanosensitivity_injury_val -> kp_val
degradation_mechanosensitivity_injury_val -> kd_val
elastin_injury_val -> ke_val
No controller evaluation, spatial multiplier or insult-rate substitution.
This maps ke_val to the elastin amplitude, as in the supplied parameter lists.
The original analysis nevertheless uses ke_val as an exponential rate:
production=(1-kp_val*(1-exp(-time_value*ke_val)))*delta_sigma
degradation=(1-kd_val*(1-exp(-time_value*ke_val)))*delta_sigma**2
That original behavior is deliberately preserved; these are diagnostic columns,
not the full solver kinetics. Review the preview against old input tuples.
Unsupported/ambiguous expressions fail instead of guessing.

The first configuration value supplies ts; time_value=(step-1)*ts.
An edited configuration is not historical evidence of the timestep actually run.
Exact numerical reproduction requires the same VTK data, parameters, timestep,
sample steps and compatible PyVista/VTK environment as the original analysis.

Numerical methods preserved: Q.T @ stress @ Q; inner points [::3]; outer index
apex+2; the original 80-point slices and /81 apex indexing; full 3D apex radius;
transverse thickness; reference stress 467.867217540741; original diagnostic
formulas. These assumptions can be unsuitable for other meshes. No automatic
mesh correction is performed, as requested.

Rounded spreadsheet filenames are also preserved. Collisions cause an error.
Fresh output directory recommended when changing timestep or stride.
Existing outputs are refused unless --overwrite is explicit. Partial outputs
can remain on failure. Cases fail independently and the batch exits nonzero
if any fail. Inputs are never modified. Run in a compute allocation, not on
the transfer node. For Slurm, use your working analysis Python environment.

Validation performed locally: syntax, original-formula preservation and FEB
coefficient extraction. Full legacy numerical execution was not tested here:
PyVista and VTK are not installed in the local runtime.

Read AUDIT_REPORT.txt for every difference and validation limitations.
--stride is supported only in single-output mode.
