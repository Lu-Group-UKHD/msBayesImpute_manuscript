from bpca import BPCA
import pandas as pd
def bpcaImputePy(data_df, n_components = 2):
    bpca = BPCA(n_components = n_components)
    z = bpca.fit_transform(data_df.T)
    w = bpca.components_
    X_impute = (z @ w).T
    X_impute_df = pd.DataFrame(X_impute,
                               columns = data_df.columns,
                               index = data_df.index
                              )
    return X_impute_df