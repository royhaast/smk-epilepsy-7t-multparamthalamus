import numpy as np
import pandas as pd
import nibabel as nib
from skimage.morphology import erosion
import re

# Some info
subject = snakemake.wildcards.subject
subject_number = subject.split('-')[1].lstrip('0')
group = 'Controls' if subject[4] == 'C' else 'Patients'

# Subject info
info = pd.read_csv(snakemake.params.subject_info[0 if group =='Controls' else 1])
info['bids'] = info['bids'].astype(str)
info = info[info.bids.str.contains(subject_number)]

subgroup = 'Healthy' if group == 'Controls' else 'TLE' if info.type.values[0] == 'Temporal Plus' else 'NTLE'

# Load aseg stats output for eTIV
aseg = pd.read_csv(snakemake.input.stats,delimiter="\t")
aseg = aseg.set_index('Measure:volume')
etiv = aseg.loc[subject]['EstimatedTotalIntraCranialVol']

# Atlas
atlas     = nib.load(snakemake.input.atlas)
atlas_img = atlas.get_fdata()

# Brain and/or image to extract values from
mul_input = False
if hasattr(snakemake.input, 'volumes'):
    if len(snakemake.input.volumes) > 1:    
        mul_input = True
        mov_img = np.stack(
            [nib.load(volume).get_fdata() for volume in snakemake.input.volumes],
            axis=-1
        )
        run_numbers = [re.search(r'run-(\d+|both)', fname).group(0).split('-')[1] for fname in snakemake.input.volumes]
        parameter_columns = [ f'{snakemake.wildcards.parameter}_run-{i}' for i in run_numbers ]
        fd_columns = [ f'FD_run-{i}' for i in run_numbers ]
    else: 
        mov               = nib.load(snakemake.input.volumes)
        mov_img           = mov.get_fdata()
        parameter_columns = [ f'{snakemake.wildcards.parameter}_run-1' ]        
        fd_columns        = [ 'FD_run-1' ]

    fd = pd.read_csv(snakemake.input.fd)

else:
    mov               = nib.load(snakemake.input.parameter)
    mov_img           = mov.get_fdata()
    brain             = nib.load(snakemake.input.brain)
    brain_img         = brain.get_fdata()
    parameter_columns = [snakemake.wildcards.parameter]

# Per hemisphere
for hemi in ['L', 'R']:
    contra = {'L': 'R', 'R': 'L'}

    # Define if contralateral or ipsilateral
    if group == 'Patients':
        type = info.type.values[0]
        side = info.side.values[0]

        if side == hemi:
            contra_ipsi = 'Ipsilateral'
        elif side == 'Bilateral R=L':
            contra_ipsi = 'Bilateral'
        elif side == contra[hemi]:
            contra_ipsi = 'Contralateral'
        elif side.split(' ')[1].split('>')[0] == hemi:
            contra_ipsi = 'Ipsilateral'
        else:
            contra_ipsi = 'Contralateral'

    else:
        type = 'Control'
        side = 'NA'
        contra_ipsi = 'Ipsilateral' if hemi == 'L' else 'Contralateral'

    # Recode thalamic nuclei
    lut = pd.read_csv(snakemake.params.lut, delim_whitespace=True)
    lut = lut[lut.roi.str.contains('Left' if hemi == 'L' else 'Right')]
    nuclei_group = np.unique(lut.group)
    nuclei_group = np.append(nuclei_group, 'whole-thalamus')

    # Per nuclei group
    for g, gg in enumerate(nuclei_group):

        # Get values
        if gg != 'whole-thalamus':
            labels = lut[lut.group==gg].label.values
            ind    = np.argwhere(np.isin(atlas_img, labels))
        elif gg == 'whole-thalamus':
            labels = lut[lut.group.str.contains('thalamus')].label.values
            ind    = np.argwhere(np.isin(atlas_img, labels))

        # Combine with other data
        stacked = np.vstack((
            np.repeat(subject, len(ind)),
            np.repeat(info.age.values[0], len(ind)),
            np.repeat(info.sex.values[0], len(ind)),
            np.repeat(subgroup, len(ind)),
            np.repeat(type, len(ind)),
            np.repeat(side, len(ind)),
            np.repeat(gg, len(ind)),
            np.repeat('Left' if hemi == 'L' else 'Right', len(ind)),
            np.repeat(contra_ipsi, len(ind)),
            np.repeat(etiv, len(ind)),
            atlas_img[ind[:,0],ind[:,1],ind[:,2]],
            brain_img[ind[:,0],ind[:,1],ind[:,2]] if np.isin(snakemake.wildcards.parameter, ['f', 'TSC']) else np.repeat(1, len(ind)),
            np.repeat(len(ind), len(ind))
            ))
        
        if mul_input:
            for i in range(len(snakemake.input.volumes)):
                stacked = np.vstack((
                    stacked,
                    mov_img[ind[:,0],ind[:,1],ind[:,2], i],
                ))
        else:
            stacked = np.vstack((
                stacked,
                mov_img[ind[:,0],ind[:,1],ind[:,2]],
            ))            

        if (hemi == 'L') & (g == 0):
            data = stacked
        else:
            data = np.hstack((
                data, stacked
            ))

# To Pandas dataframe
df_column_names = [
    'Subject','Age','Sex','Group','Type','Side','ROI','Hemisphere',
    'Affected','eTIV','Labels','Probability','Voxels'
] + parameter_columns

df = pd.DataFrame(
    data = data.T,
    columns = df_column_names
)

# Set to numeric datatype
df[parameter_columns] = df[parameter_columns].astype(float)
df['Probability'] = df['Probability'].astype(float)
df['Voxels'] = df['Voxels'].astype(int)

# Define a lambda function to compute the weighted mean based on tissue class probability
wm = lambda x: np.average(x, axis=0, weights=df.loc[x.index, "Probability"])

# In case of multiple rs-fMRI runs
if mul_input:
    agg_dict = {'Voxels': 'mean'}
    for col in parameter_columns:
        agg_dict[col] = wm
    
    df_averages = df.groupby([
        'Subject','Age','Sex','Group','Type','Side','ROI','Hemisphere','Affected','eTIV']).agg(agg_dict).reset_index()
    df_averages.columns = df_averages.columns.str.replace(snakemake.wildcards.parameter, 'Data')
    for i, row in df_averages.iterrows():
        for col in fd_columns:
            df_averages.at[i, col] = fd.loc[fd['Subject'] == row['Subject'], col].values[0]

# Otherwise
else:
    df_averages = df.groupby([
        'Subject','Age','Sex','Group','Type','Side','ROI','Hemisphere','Affected','eTIV']).agg(
            Voxels=('Voxels', 'mean'), Data=(parameter_columns[0], wm)).reset_index()    

# Save to CSV
df_averages.to_csv(snakemake.output[0], index=False)
