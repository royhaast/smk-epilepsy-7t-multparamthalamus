# Function to define input
def input_data(wildcards, coreg2sodium=False, coreg2rsfmri=False, mov='ami-malf', copy=False, stats=False, rsfmri=False):
    subject = wildcards.subject
    group   = 'CONTROLS_7T' if subject[4] == 'C' else '7T'
    deriv   = config['input']['deriv'].format(group=group)
    rsfmri  = join(deriv, f'fmriprep')

    if coreg2sodium:
        return {
            'mov': glob(config['input']['moving'][mov].format(deriv=deriv, subject=subject)),
            'ref': join(config['input']['sodium'], 'sodium/{subject}/TSC.nii.gz'),
            'xfm1': join(config['input']['sodium'], 'anat/T1den/{subject}/oT1_ants.mat'),
            'xfm2': join(config['input']['sodium'], 'sodium/{subject}/NAtoT1den0GenericAffine.mat')
        }

    elif coreg2rsfmri:
        return {
            'mov': glob(config['input']['moving'][mov].format(deriv=deriv, subject=subject)),
            'ref': glob(join(rsfmri, f'{subject}/func/{subject}_task-rest_dir-*_run-*_space-MNI152NLin6Asym_boldref.nii.gz'))[0],
            'xfm1': join(rsfmri, f'{subject}/anat/{subject}_acq-MP2RAGE_from-T1w_to-MNI152NLin6Asym_mode-image_xfm.h5'),
            'xfm1_inv': join(rsfmri, f'{subject}/anat/{subject}_acq-MP2RAGE_from-MNI152NLin6Asym_to-T1w_mode-image_xfm.h5')
        }

    elif copy:
        parameter = wildcards.parameter
        return join(config['input']['sodium'], 'sodium/{subject}/{parameter}.nii.gz')
    
    elif stats:
        return join(config['input']['deriv'].format(group=group),'freesurfer/aseg_volume.txt')
    
    elif rsfmri:
        return {
            'confounds': sorted(glob(join(rsfmri, f'{subject}/func/{subject}_task-rest_dir-*_run-*_desc-confounds_timeseries.tsv'))),
            'confounds_info': sorted(glob(join(rsfmri, f'{subject}/func/{subject}_task-rest_dir-*_run-*_desc-confounds_timeseries.json'))),
            'volumes': sorted(glob(join(rsfmri, f'{subject}/func/{subject}_task-rest_dir-*_run-*_space-MNI152NLin6Asym_desc-preproc_bold.nii.gz')))
        }

def flatten(l):
    return [item for sublist in l for item in sublist]


# Copy T1 data to anat folder
rule copy_t1:
    input: unpack(lambda wildcards: input_data(wildcards, coreg2sodium=True, mov='T1map'))
    output: 'results/anat/{subject}/{subject}_space-T1w_T1map.nii.gz'
    singularity: config['fmriprep']
    shell:
        """
        mri_convert -nc {input.mov} {output}
        """

rule copy_atlas:
    input:
        unpack(lambda wildcards: input_data(wildcards, coreg2sodium=True, mov='ami-malf')),
        t1 = 'results/anat/{subject}/{subject}_space-T1w_T1map.nii.gz'
    output: 'results/anat/{subject}/{subject}_space-T1w_{mov}.nii.gz'
    singularity: config['fmriprep']
    shell:
        """
        mri_convert -rl {input.t1} -rt nearest -nc {input.mov} {output}
        """

# Concatenate across subjects
rule concat_summary_sodium:
    input: expand('results/summary/sodium/{subject}/{subject}_atlas-ami-malf_{{parameter_set}}.csv', subject=subjects_filtered)
    output: 'results/summary/sodium/sub-all/sub-all_atlas-ami-malf_{parameter_set}.csv'
    run:
        import pandas as pd

        df_concat = []
        for i in range(0,len(input)):
            df = pd.read_csv(input[i])
            df_concat.append(df)
        df_concat = pd.concat(df_concat)

        df_concat.to_csv(output[0], index=False)

# Concatenate across subjects
rule concat_summary_rsfmri:
    input: expand('results/summary/{{denoise_strategy}}/{subject}/{subject}_atlas-ami-malf_{{parameter_set}}.csv', subject=subjects_filtered)
    output: 'results/summary/{denoise_strategy}/sub-all/sub-all_atlas-ami-malf_{parameter_set}.csv'
    run:
        import pandas as pd

        df_concat = []
        for i in range(0,len(input)):
            df = pd.read_csv(input[i])
            df_concat.append(df)
        df_concat = pd.concat(df_concat)

        df_concat.to_csv(output[0], index=False)


# Deconfound, Z-score and visualize results
# Outliers are listed in the config file. The study excluded three subjects: one for
# rsfmri-ReHo (Z-score > 3), one for sodium-TSC (Z-score > 6) and one for sodium-f (Z-score < -8)
subjects_exclude = config['subjects_exclude']

rule process_summary_sodium:
    input:
        summary = 'results/summary/sodium/sub-all/sub-all_atlas-ami-malf_{parameter_set}.csv',
        patient_info = 'resources/patient_info.csv',
        control_info = 'resources/control_info.csv'
    output: 'results/summary/sodium/sub-all/visualize/processing_{parameter_set}_{patient_group}.done'
    params:
        tle_only = lambda wildcards: True if wildcards.patient_group == 'TLE' else False,
        subjects_exclude = subjects_exclude,
        adjusted = True,
        confound_list = ['Age','Sex','Hemisphere','eTIV'],
        save_figs = True,
        save_csvs = True
    log:
        notebook = 'logs/notebooks/visualize_{parameter_set}_{patient_group}.ipynb'
    notebook: '../notebooks/visualize_2-groups.py.ipynb'


rule process_summary_rsfmri:
    input:
        summary = 'results/summary/{denoise_strategy}/sub-all/sub-all_atlas-ami-malf_{parameter_set}.csv',
        patient_info = 'resources/patient_info.csv',
        control_info = 'resources/control_info.csv'
    output: 'results/summary/{denoise_strategy}/sub-all/visualize/processing_{parameter_set}_{patient_group}.done'
    params:
        tle_only = lambda wildcards: True if wildcards.patient_group == 'TLE' else False,
        subjects_exclude = subjects_exclude,
        adjusted = True,
        confound_list = ['Age','Sex','Hemisphere','eTIV','FD'],
        save_figs = True,
        save_csvs = True
    log:
        notebook = 'logs/notebooks/visualize_{parameter_set}_{denoise_strategy}_{patient_group}.ipynb'
    notebook: '../notebooks/visualize_2-groups.py.ipynb'

rule process_multiparameter_data:
    input:
        rsfmri = expand(
            'results/summary/{{denoise_strategy}}/sub-all/visualize/processing_{parameter_set}_{{patient_group}}.done',
            parameter_set=['rsfmri-ReHo','rsfmri-ALFF', 'rsfmri-FALFF']
        ),
        sodium = expand(
            'results/summary/sodium/sub-all/visualize/processing_{parameter_set}_{{patient_group}}.done',
            parameter_set=['sodium-TSC','sodium-f','sodium-NAsf','sodium-NAlf']
        ),
        patient_info = 'resources/patient_info.csv',
        control_info = 'resources/control_info.csv',
        seeg_data = 'resources/patients_seeg_data.csv',
        ami_lut ='resources/amilut.csv'
    output: 'results/multiparameter/{denoise_strategy}/{segment}-thalamus/processing_multiparameter_{patient_group}.done'
    params:
        tle_only = lambda wildcards: True if wildcards.patient_group == 'TLE' else False,
        save_figs = False,
        save_csvs = True,
        seeg_exclude = config['seeg_exclude'],
        thalamus_graphs = config['input']['thalamus_graphs']
    log:
        notebook = 'logs/notebooks/visualize_{segment}-thalamus_{denoise_strategy}_{patient_group}.ipynb'
    notebook: '../notebooks/multiparametric_2-groups.py.ipynb'
