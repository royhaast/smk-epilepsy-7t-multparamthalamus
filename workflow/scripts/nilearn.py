import os, re
import numpy as np
import nibabel as nib
from pathlib import Path
from nilearn import signal, masking, plotting
from nilearn.maskers import NiftiLabelsMasker
from nilearn.connectome import ConnectivityMeasure
from nilearn.interfaces.fmriprep import load_confounds, load_confounds_strategy
import matplotlib.pyplot as plt

def calculate_connectivity(
    img, fname_base, bp, params, 
    masker, confounds, sample_mask
):
    # Mask, denoise and scrub timeseries
    cleaned_roi_timeseries = masker.fit_transform(img)

    # Calculate correlation matrix
    correlation_measure = ConnectivityMeasure(kind="correlation")
    correlation_matrix  = correlation_measure.fit_transform([cleaned_roi_timeseries])[0]
    
    # Change diagonal to zero
    np.fill_diagonal(correlation_matrix, 0)

    # Plot correlation matrix
    fig, ax = plt.subplots(1, 1, figsize=(10, 8))
    plotting.plot_matrix(   
        correlation_matrix,
        labels=np.arange(0,cleaned_roi_timeseries.shape[1]),
        vmax=1, vmin=-1,
        reorder=params.cluster_matrix,
        axes=ax
    )

    # Save to file
    plt.savefig(fname_base + f"_denoised{bp}_corr.png", bbox_inches='tight')

    # Save to file
    np.savez(
        fname_base + f"_denoised{bp}.npz",
        timeseries=cleaned_roi_timeseries,
        corr=correlation_matrix,
        region_ids_=masker.region_ids_,
        region_atlas_=masker.region_atlas_,
        confounds=confounds,
        sample_mask=sample_mask
    )

# Out path
out_path = os.path.dirname(snakemake.output[0])

# Prepare masking
masker = NiftiLabelsMasker(
    labels_img=snakemake.input.atlas,
)

fnames = []
confounds_dict = {}
sample_mask_dict = {}
timeseries_dict = {}

for vol, conf in zip(snakemake.input.volumes, snakemake.input.confounds):
    # Get confounds and volumes for scrubbing
    confounds, sample_mask = load_confounds(
        vol,
        **snakemake.params.denoise_strategy
    )

    # Only continue in case scrubbing leaves volumes for analyses
    if sample_mask is None:
        sample_mask = np.arange(len(confounds))

    if sample_mask is not None and sample_mask.size > 0:
        confounds_dict[vol]   = confounds
        sample_mask_dict[vol] = sample_mask
        timeseries_dict[vol]  = {}

        # Mask non-GM voxels
        timeseries = masking.apply_mask(
            vol,
            snakemake.input.mask
        )

        # Perform cleaning without bandpass filtering (the band is selected later, by 3dRSFC)
        for bp in ['_nobp']:
            # Denoise voxel timeseries
            cleaned_timeseries = signal.clean(
                timeseries,
                confounds=confounds,
                sample_mask=sample_mask[sample_mask>=snakemake.params.clean_params['steady_state_volumes']],
                t_r=1,
                standardize='zscore_sample'
            )

            timeseries_dict[vol][bp] = cleaned_timeseries

# First iterate through volumes to compute connectivity
for vol in timeseries_dict.keys():
    for bp in ['_nobp']:
        # Move back into 4D image
        cleaned_img = masking.unmask(
            timeseries_dict[vol][bp],
            snakemake.input.mask
        )

        fname_base = f"{out_path}/" + Path(vol).with_suffix('').stem

        # Save to file
        nib.save(cleaned_img, fname_base + f'_denoised{bp}.nii.gz')
        fnames.append(fname_base + f'_denoised{bp}.nii.gz') 

        # Calculate connectivity
        calculate_connectivity(
            cleaned_img, fname_base, bp, snakemake.params,
            masker, confounds_dict[vol], sample_mask_dict[vol]
        )

# Then, if multiple runs, concatenate cleaned timeseries to compute connectivity
if len(timeseries_dict) > 1:
    for bp in ['_nobp']:
        target_key = bp
        result = {
            outer_key: inner_dict[target_key]
            for outer_key, inner_dict in timeseries_dict.items()
            if target_key in inner_dict
        }

        concatenated = np.concatenate(tuple(result.values()))

        # Construct new file name
        fname_base = re.sub(r'dir-(LR|RL)', 'dir-both', next(iter(timeseries_dict)))
        fname_base = re.sub(r'run-(1|2)', 'run-both', fname_base)
        fname_base = f"{out_path}/" + Path(fname_base).with_suffix('').stem

        # Move back into 4D image
        cleaned_img = masking.unmask(
            concatenated,
            snakemake.input.mask
        )

        # Save to file
        nib.save(cleaned_img, fname_base + f'_denoised{bp}.nii.gz')
        fnames.append(fname_base + f'_denoised{bp}.nii.gz')                

        # Calculate connectivity
        calculate_connectivity(
            cleaned_img, fname_base, bp, snakemake.params,
            masker, confounds_dict[vol], sample_mask_dict[vol]
        )

if all([os.path.isfile(f) for f in fnames]):
    os.system(f'touch {snakemake.output}')
