from pimmslearn.sklearn.ae_transformer import AETransformer
def pimmsImpute(data_df):
    model = AETransformer(
        model = 'DAE', # or 'VAE'
        hidden_layers = [512,],
        latent_dim = 50, # dimension of joint sample and item embedding
        batch_size = 10,
    )
    model.fit(data_df,
              cuda = False,
              epochs_max = 100,
              )
    X_impute_df = model.transform(data_df)
    return X_impute_df