# Bring data in T1 space in MNI space using xfm from fMRIprep
rule coreg_to_mni:
    input: unpack(lambda wildcards: input_data(wildcards, coreg2rsfmri=True, mov=wildcards.mov))
    output: 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_dseg.nii.gz'
    params:
        interp = lambda wildcards: config['interp'][wildcards.mov]
    singularity: config['fmriprep']
    shell:
        """
        antsApplyTransforms -d 3 -i {input.mov} -r {input.ref} -o {output} -n {params.interp} -t {input.xfm1} -v
        """

# Binarize atlas
rule binarize_atlas:
    input: 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_dseg.nii.gz'
    output: 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_mask.nii.gz'
    singularity: config['fmriprep']
    shell:
        """
        fslmaths {input} -bin {output}
        """

# Atlas restricted to voxels labeled in all subjects, used for voxel-wise analyses
rule atlas_across_subjects:
    input:
        expand(
            'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{{mov}}_dseg.nii.gz',
            subject=subjects_filtered
        )
    output: 'results/anat/sub-all/sub-all_space-MNI152NLin6Asym_atlas-{mov}_dseg.nii.gz'
    run:
        import numpy as np
        import nibabel as nib

        for v, vol in enumerate(input):
            img = nib.load(input[v])
            img_data = img.get_fdata()

            if v == 0:
                data = np.zeros((
                    img_data.shape[0],
                    img_data.shape[1],
                    img_data.shape[2],
                    len(input)
                ))

            data[:,:,:,v] = img_data

        mask = np.nonzero(np.min(data, axis=3))

        new_img = np.zeros_like(img_data)
        new_img[mask] = np.max(data, axis=3)[mask]

        img = nib.Nifti1Image(
            new_img,
            affine = img.affine,
            header = img.header
        )
        img.to_filename(output[0])

# Denoise voxel-wise timeseries using Nilearn
checkpoint clean_tseries_voxels:
    """Extract and clean voxel timeseries using Nilearn"""
    input:
        unpack(lambda wildcards: input_data(wildcards, rsfmri=True)),
        mask = 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_mask.nii.gz',
        atlas = 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_dseg.nii.gz'
    output: 'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_clean_tseries_voxels.done'
    params:
        denoise_strategy = lambda wildcards: config['denoise_strategy'][wildcards.denoise_strategy],
        clean_params = lambda wildcards: config['clean_params'],
        cluster_matrix = False
    group: 'rsfmri'
    script: '../scripts/nilearn.py'


# Get mean FD for each run
rule get_mean_fd:
    input:
        unpack(lambda wildcards: input_data(wildcards, rsfmri=True)),
    output: 'results/rsfmri/framewise_displacement/{subject}/{subject}_fd.csv'
    run:
        import numpy as np
        import pandas as pd
        
        df = pd.DataFrame(columns=['Subject', 'FD_run-2', 'FD_run-1', 'FD_run-both'])
        fd_values = {'FD_run-2': np.nan, 'FD_run-1': np.nan}
        
        for vol, conf, json_file in zip(input.volumes, input.confounds, input.confounds_info):
            run = vol.split('_run-')[1].split('_')[0]
            confounds = pd.read_csv(conf, sep='\t')
            fd = np.nanmean(confounds['framewise_displacement'].values)
            fd_values[f'FD_run-{run}'] = fd
        
        fd_values['FD_run-both'] = np.mean([v for v in fd_values.values() if not np.isnan(v)])
        fd_values['Subject'] = wildcards.subject
        df = df.append(fd_values, ignore_index=True)
        df.to_csv(output[0], index=False)

# Calculate resting-state BOLD metrics
checkpoint rsfc:
    input:
        cleaning = 'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_clean_tseries_voxels.done',
        mask = 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_mask.nii.gz',
        volumes = lambda wildcards: sorted(
            glob(f'results/rsfmri/{wildcards.denoise_strategy}/{wildcards.subject}/{wildcards.subject}_*task-rest_*_denoised_nobp.nii.gz')
        )   
    output: 'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_rsfc.done'
    params:
        lp = lambda wildcards: config['clean_params']['lp'],
        hp = lambda wildcards: config['clean_params']['hp']
    singularity: config['afni']    
    group: 'rsfmri'
    shell:
        """
        for vol in {input.volumes} ; do
            fname=`basename $vol .nii.gz`
            dname=`dirname $vol`

            rm -rf ${{dname}}/${{fname}}_amp.nii.gz ${{dname}}/${{fname}}_*.nii.gz

            if [[ "{wildcards.denoise_strategy}" == "scrubbing" || "{wildcards.denoise_strategy}" == "scrubbing_gsr" ]] ; then

                3dLombScargle -prefix ${{dname}}/${{fname}} -inset $vol -mask {input.mask} -nifti
                3dAmpToRSFC -in_amp ${{dname}}/${{fname}}_amp.nii.gz -prefix ${{dname}}/${{fname}} -mask {input.mask} -band {params.lp} {params.hp} -nifti

            else

                3dRSFC -notrans -no_rsfa -mask {input.mask} -prefix ${{dname}}/${{fname}} {params.lp} {params.hp} $vol

                pushd $dname
                    for file in *.HEAD ; do
                        base="${{file%+tlrc.HEAD}}"
                        prefix="${{base%_*}}"
                        suffix="${{base##*_}}"
                        suffix_upper=$(echo "$suffix" | tr '[:lower:]' '[:upper:]')
                        output="${{prefix}}_${{suffix_upper}}.nii.gz"                    

                        3dAFNItoNIFTI -prefix "$output" "$file"
                    done
                    rm *.HEAD *.BRIK
                popd 
            fi

            [ $? -eq 0 ]  || exit 1

        done ; touch {output}
        """

# Calculate ReHo
checkpoint reho:
    input:
        cleaning = 'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_rsfc.done',
        atlas = 'results/anat/{subject}/{subject}_space-MNI152NLin6Asym_atlas-{mov}_mask.nii.gz',
        volumes = lambda wildcards: sorted(
            glob(f'results/rsfmri/{wildcards.denoise_strategy}/{wildcards.subject}/{wildcards.subject}_*task-rest_*_denoised_nobp_LFF.nii.gz')
        )  
    output: 'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_reho.done'
    params:
        connectivity = 27
    singularity: config['afni']    
    group: 'rsfmri'
    shell:
        """
        for vol in {input.volumes} ; do
            fname=`basename $vol .nii.gz`
            dname=`dirname $vol`

            3dReHo -overwrite -prefix ${{dname}}/${{fname}}_ReHo.nii.gz -inset $vol -nneigh {params.connectivity} -mask {input.atlas} 

            [ $? -eq 0 ]  || exit 1

        done ; touch {output}
        """


# Extract summary values
rule rsfmri_summary:
    input:
        atlas = 'results/anat/sub-all/sub-all_space-MNI152NLin6Asym_atlas-{mov}_dseg.nii.gz',
        done = [
            'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_reho.done', 
            'results/rsfmri/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_rsfc.done'
        ],    
        volumes = lambda wildcards: sorted(
            glob(f'results/rsfmri/{wildcards.denoise_strategy}/{wildcards.subject}/{wildcards.subject}_task-rest_*_{wildcards.parameter}.nii.gz')
        ),    
        stats = lambda wildcards: input_data(wildcards, stats=True),
        fd = 'results/rsfmri/framewise_displacement/{subject}/{subject}_fd.csv'
    output: 'results/summary/{denoise_strategy}/{subject}/{subject}_atlas-{mov}_rsfmri-{parameter}.csv'
    params:
        lut = 'resources/amilut.csv',
        subject_info = [
            'resources/control_info.csv',
            'resources/patient_info.csv'
            ]
    script: '../scripts/extract_values.py'
