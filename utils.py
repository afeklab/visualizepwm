import numpy as np
import pandas as pd

def get_vis_df(prob_df):

    # calculate entropy
    entropy = np.sum(prob_df * np.log2(prob_df / 0.25), axis=1)

    # scale each position of P with the entropy value
    prob_scaled = prob_df.values * entropy.values.reshape(-1, 1)
    return pd.DataFrame(prob_scaled, columns=prob_df.columns, index=prob_df.index)