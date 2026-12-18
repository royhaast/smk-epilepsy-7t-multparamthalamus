def deconfound(df, train_group='Control', metric='TSC', roi=None, confound_list=['eTIV']):
    import numpy as np
    import pandas as pd
    from confounds import Residualize
    
    hemi_map = {'Left':0, 'Right':1}
    sex_map  = {'M':0, 'F': 1}

    if roi:
        df = df[df['ROI']==roi]
    
    new_column = np.zeros((len(df)))
    notna_ind  = df[metric].notna().values
    
    df = df.dropna(axis=0, subset=[metric])   

    train_df = df[df['Type']==train_group].set_index(
        ['Subject','Age','Sex','Group','Type','Side','ROI','Hemisphere','Affected','eTIV','Voxels'] + (['FD'] if 'rsfmri' in metric else [])
    )[metric].unstack('ROI').reset_index()
    train_df['Hemisphere'] = train_df['Hemisphere'].map(hemi_map)
    train_df['Sex'] = train_df['Sex'].map(sex_map)

    train_X = train_df.iloc[:,-1:].values
    for c, cc in enumerate(confound_list):
        if c == 0:
            train_C = train_df[cc].values[:,np.newaxis]
        else:
            train_C = np.concatenate(
                (
                    train_C,
                    train_df[cc].values[:,np.newaxis]
                ),
                axis=1
            )

    resid = Residualize()
    resid.fit(train_X, train_C)
    deconf_train_X = resid.transform(train_X, train_C)

    test_df = df.set_index(
        ['Subject','Age','Sex','Group','Type','Side','ROI','Hemisphere','Affected','eTIV','Voxels'] + (['FD'] if 'rsfmri' in metric else [])
    )[metric].unstack('ROI').reset_index()
    test_df['Hemisphere'] = test_df['Hemisphere'].map(hemi_map)
    test_df['Sex'] = test_df['Sex'].map(sex_map)
    
    test_X = test_df.iloc[:,-1:].values 
    for c, cc in enumerate(confound_list):
        if c == 0:
            test_C = test_df[cc].values[:,np.newaxis]
        else:
            test_C = np.concatenate(
                (
                    test_C,
                    test_df[cc].values[:,np.newaxis]
                ),
                axis=1
            )    
    
    deconf_train_X = resid.transform(test_X, test_C)

    new_column[notna_ind] = resid.transform(test_X, test_C).flatten(order='F')
    
    return(new_column)
