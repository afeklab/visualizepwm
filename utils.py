import numpy as np
import pandas as pd

def get_vis_df(prob_df, rev_comp=False, start_from_1=False):
    """
    Get a probability PWM DataFrame scaled by entropy suitable for visualization (as in enoLOGOS).

    Each position is scaled by its information content (entropy) as in Eq. [2] from Workman et al. (2005), and optionally reversed or reindexed.

    Parameters
    ----------
    prob_df : pd.DataFrame
        A DataFrame representing a probability position weight matrix (PWM).
        Rows are positions, columns must include ['A', 'C', 'G', 'T'].

    rev_comp : bool, optional
        If True, reverse-complement the matrix.
        Default is False.

    start_from_1 : bool, optional
        If True, set index to start from 1 instead of 0.
        Default is False.

    Returns
    -------
    pd.DataFrame
        A DataFrame scaled by information content per position, suitable for sequence logo visualization.
    """

    # Calculate entropy - Eq. [2] in  Workman et al. (2005).
    log2 = np.log2(prob_df[prob_df > 0] / 0.25).fillna(0)
    entropy = np.sum(prob_df * log2, axis=1)

    # Scale each position of P with the entropy value
    prob_scaled = prob_df.values * entropy.values.reshape(-1, 1)
    prob_scaled = pd.DataFrame(prob_scaled, columns=prob_df.columns, index=prob_df.index)

    # Arange letters according to A, C, G, T
    prob_scaled = prob_scaled[['A', 'C', 'G', 'T']]

    if rev_comp:
        prob_scaled = pd.DataFrame(prob_scaled.values[::-1, ::-1], columns=prob_df.columns)

    if start_from_1:
        prob_scaled.index = range(1, len(prob_scaled) + 1)
    
    return prob_scaled

def get_pwms_from_perl_snw(path):
    """
    Extract probability position weight matrices (PWMs) from a file output by the Perl Seed-and-wobble (SNW) pipeline.

    Parameters
    ----------
    path : str
        Path to the output file from the Perl SNW pipeline.

    Returns
    -------
    List[pd.DataFrame]
        A list of probability PWMs as pandas DataFrames (according to their order in the file). 
        Each DataFrame has nucleotides as columns ['A', 'C', 'G', 'T'] and positions as rows.
    """

    # Read the entire result file
    with open(path, 'r') as file:
        s = file.read().split('\n')

    # Search probability matrix in lines and add string values to pwm_dict
    pwm_dict = {}
    k = 0
    for i in range(len(s)):
        line = s[i]
        if 'Probability matrix' in line:
            pwm_dict[k] = s[i + 2 : i + 6]
            k += 1

    # For every key (a probability pwm that was found)
    for k in pwm_dict:

        # Split every line by \t
        pwm = pwm_dict[k]
        for j in range(4):
            pwm[j] = pwm[j].split('\t')

        # every line transform into a key and a value into a dict
        pwm = {pwm[j][0].replace(':', '') : np.array(pwm[j][1:]).astype(float) for j in range(4)}
        
        # Convert into a DataFrame
        pwm = pd.DataFrame(pwm)
        pwm_dict[k] = pwm 
    
    return list(pwm_dict.values())

def get_pwm_from_jaspar_freq(path):
    """
    Parse a frequency matrix file in JASPAR format and return it as a probability PWM.

    Parameters
    ----------
    path : str
        Path to a JASPAR-style frequency matrix file.

    Returns
    -------
    pd.DataFrame
        A probability PWM DataFrame with nucleotides as columns ['A', 'C', 'G', 'T'] and positions as rows, normalized so each row sums to 1.
    """

    # Read the entire result file
    with open(path, 'r') as file:
        s = file.read().split('\n')[1:] # skip title

    s = [line.split(' ') for line in s]

    pwm = {s[i][0] : np.array(s[i][1:]).astype(str) for i in range(4)}
    pwm = {k : pwm[k][np.char.isnumeric(pwm[k])].astype(int) for k in pwm}
    pwm = pd.DataFrame(pwm)
    pwm = pwm.div(pwm.sum(axis=1), axis=0)
    return pwm