# Bring data in T1 space in sodium space
rule coreg_to_sodium:
    input: unpack(lambda wildcards: input_data(wildcards, coreg2sodium=True, mov=wildcards.mov))
    output: 'results/anat/{subject}/{subject}_space-23Na_{mov}.nii.gz'
    params:
        interp = lambda wildcards: config['interp'][wildcards.mov]
    singularity: config['fmriprep']
    shell:
        """
        antsApplyTransforms -d 3 -i {input.mov} -r {input.ref} -o {output} -n {params.interp} -t [{input.xfm2},1] -t [{input.xfm1}] -v
        """

# Concatenate transformations
rule concat_coreg:
    input: unpack(lambda wildcards: input_data(wildcards, coreg2sodium=True, mov='T1map'))
    output: 'results/anat/{subject}/{subject}_type-ITK_from-MP2RAGE_to-23Na.mat'
    singularity: config['fmriprep']
    shell:
        """
        antsApplyTransforms -d 3 -o Linear[{output}] -t [{input.xfm2},1] -t [{input.xfm1}] -v
        """

rule concat_coreg_to_fsl:
    input:
        unpack(lambda wildcards: input_data(wildcards, mov='T1map', coreg2sodium=True)),
        xfm_concat = 'results/anat/{subject}/{subject}_type-ITK_from-MP2RAGE_to-23Na.mat'
    output: 'results/anat/{subject}/{subject}_type-FSL_from-MP2RAGE_to-23Na.mat'
    singularity: config['fmriprep']
    shell:    
        """
        c3d_affine_tool -ref {input.ref} -src {input.mov} -itk {input.xfm_concat} -ras2fsl -o {output}
        """

# Smooth brain mask
rule smooth_brain:
    input: 'results/anat/{subject}/{subject}_space-23Na_brain.nii.gz'
    output: 'results/anat/{subject}/{subject}_space-23Na_proc-smoothed_brain.nii.gz'
    params:
        sigma = 2
    singularity: config['fmriprep']
    shell:
        """
        fslmaths {input} -s {params.sigma} {output}
        """

# Copy 23Na maps
rule copy_maps:
    input: lambda wildcards: input_data(wildcards, copy=True)
    output: 'results/sodium/{subject}/{subject}_space-23Na_{parameter}.nii.gz'
    shell:
        """
        cp {input} {output}
        """

# Extract 23Na values
rule sodium_summary:
    input:
        parameter = 'results/sodium/{subject}/{subject}_space-23Na_{parameter}.nii.gz',
        atlas = 'results/anat/{subject}/{subject}_space-23Na_ami-malf.nii.gz',
        brain = 'results/anat/{subject}/{subject}_space-23Na_proc-smoothed_brain.nii.gz',
        stats = lambda wildcards: input_data(wildcards, stats=True)
    output: 'results/summary/sodium/{subject}/{subject}_atlas-ami-malf_sodium-{parameter}.csv'
    params:
        lut = 'resources/amilut.csv',
        subject_info = [
            'resources/control_info.csv',
            'resources/patient_info.csv'
            ]
    script: '../scripts/extract_values.py'
