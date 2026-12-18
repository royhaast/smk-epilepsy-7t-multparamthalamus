# Thalamic sodium and resting-state fMRI at 7T in epilepsy

Code accompanying:

> Haast RAM, Makhalova J, Gauer L, Knight J, El-Mendili MM, Dary H, Medina Villalon S, Ranjeva J-P, Zaaraoui W, Bartolomei F, Guye M. Integrating multiparametric imaging and electrophysiology reveals thalamic pathology. *medRxiv* (2026). [https://doi.org/10.64898/2026.07.28.26359146](https://doi.org/10.64898/2026.07.28.26359146)

The [Snakemake](https://snakemake.readthedocs.io) workflow extracts sodium (²³Na) and resting-state fMRI metrics from the thalamus and its segments, adjusts them for confounds and expresses them as z-scores relative to controls. The notebooks then run the group statistics, partial least squares (PLS) analyses and patient/control classification, and draw the figures.

**No participant data are included**, not even in de-identified form. `resources/templates` holds header-only versions of the required tables.

## Workflow overview

![Workflow diagram: sodium MRI and resting-state fMRI are processed in parallel, merged with SEEG and clinical data, and analysed in two notebooks](docs/workflow_dag.svg)

Each box is a Snakemake rule, with the rule name in grey. Dashed boxes are notebooks that you run by hand afterwards. Dependencies already implied by a longer path are left out. The figure is also available as [PDF](docs/workflow_dag.pdf).

## Contents

```
config/config.example.yml     Paths, exclusions and processing options
resources/amilut.csv          Labels and grouping of the 7TAMI thalamic nuclei
resources/templates/          Empty input tables showing the expected columns
workflow/Snakefile            Entry point
workflow/rules/               common.smk, sodium.smk, static_rsfmri_v2.smk
workflow/scripts/             Denoising and extraction of regional values
workflow/notebooks/           Notebooks executed by the workflow
docs/                         Workflow figure and its Graphviz source
notebooks/                    Analyses and figures, run by hand after the workflow
```

## Installation

```bash
conda env create -f environment.yml
conda activate sodium_7T
```

The imaging tools run from two Singularity/Apptainer containers, so they don't need to be installed separately. Set the path to each in the config file:

- `fmriprep`: fMRIPrep 20.2.3, for ANTs (`antsApplyTransforms`), FSL (`fslmaths`) and FreeSurfer (`mri_convert`). Other versions may not include all of these tools.
- `afni`: AFNI 22.2.12, for the resting-state metrics (`3dRSFC`, `3dReHo`)

Both can be built from public images:

```bash
singularity build fmriprep_20.2.3.sif docker://nipreps/fmriprep:20.2.3
singularity build afni_22.2.12.sif docker://afni/afni_make_build:AFNI_22.2.12
```

The Python scripts and notebooks run in the conda environment.

`environment.yml` lists versions the notebooks were tested with; it is not an export of the environment used for the paper.

## Input data

1. Copy `config/config.example.yml` to `config/config.yml` and fill in your paths. The workflow expects these preprocessed data:

   | Config entry | Content |
   |---|---|
   | `deriv` | fMRIPrep output (MNI152NLin6Asym), FreeSurfer `aseg_volume.txt`, presurfer output and 7TAMI atlas segmentations |
   | `sodium` | `sodium/{subject}/` with `TSC`, `f`, `NAsf` and `NAlf` maps and the transformation to T1w space; `anat/T1den/{subject}/oT1_ants.mat` |
   | `thalamus_graphs` | `volume/` and `T1/` tables per subject, including `subject_info_filtered_ami_volume.csv`, which defines the subject list |

2. Fill in the tables in `resources/templates` and save them in `resources/`. Subjects are named `sub-001` (patients) and `sub-C001` (controls). In the `bids` column of the patient tables use the number only (`1`), in that of the control table use `C001`. `patients_seeg_data.csv` is generated in step 1 below.

Both `config/config.yml` and filled-in tables are ignored by git.

## Running the analyses

**1. Prepare the SEEG table** with `notebooks/read_seeg_julia.ipynb`.

**2. Run the workflow** from the repository root:

```bash
snakemake --cores 8 --use-singularity
```

Use Snakemake 7, as in `environment.yml`: the rs-fMRI rules rely on how it re-evaluates checkpoints. `--use-singularity` is required; without it, the imaging tools are looked up on your `PATH`. The containers must be able to read the data folders in your config file: add `--singularity-args "--bind /your/data"` if they are outside the default bind paths.

**3. Run the notebooks** from within `notebooks/`:

| Order | Notebook | Purpose | Figure/table |
|---|---|---|---|
| 1 | `joint_multiparametric_analyses.ipynb` | Group statistics, correlations, mediation, PLS, association with SEEG and clinical data; exports the table for the classifiers | Figs. 2–5; Supp. Figs. 1–7; Table 1; Supp. Tables 1–2 |
| 2 | `roc_vis.ipynb` | Classifiers on features with high vs. low bootstrap ratios (BSR), ROC curves, DeLong tests | Fig. 3B |
| any | `thalamus_3D.ipynb` | 3D renderings; set `subject` first | Fig. 2 |
| any | `reho_falff_schematic.ipynb` | Schematic of ReHo and fALFF | Fig. 1 |

In `joint_multiparametric_analyses.ipynb`, run `filter_patients = 'all'` first. The other patient subgroups read a table exported by that run.

The last section of `thalamus_3D.ipynb` needs a map of SEEG contact locations in MNI space (`results/seeg/sub-patients/sub-patients_space-MNI152NLin6Asym_thalamic_coords.nii.gz`), which this repository does not generate.

## License

[CC BY 4.0](LICENSE). Please cite the paper when you use this code; see `CITATION.cff`.
