"""Loader for the Karnataka village networks (second-wave household networks).

The data are NOT included in this repository. They are part of the replication package of
Banerjee, Breza, Chandrasekhar, Duflo, Jackson and Kinnan, "Changes in Social Network Structure in Response
to Exposure to Formal Credit Markets", Zenodo, doi:10.5281/zenodo.7706650 (CC BY 4.0).
Download the package and set the environment variable WAVE2_MAT to the path of
'FINAL REPLICATION/Wave Matching/Wave_2.mat' inside it (default: ../data/Wave_2.mat relative to this file).
"""
import os
import numpy as np
import scipy.io as sio
import scipy.sparse as sp

WAVE2 = os.environ.get("WAVE2_MAT",
                       os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "Wave_2.mat"))
LAYERS = ['visitgo', 'visitcome', 'nonrel', 'rel', 'medic', 'keroricego', 'keroricecome',
          'templecompany', 'borrowmoney', 'lendmoney', 'helpdecision', 'locleader', 'giveadvice']
USE = [j for j, n in enumerate(LAYERS) if n != 'locleader']


def load_wave2():
    """Return {village_number: (n, layers)} with layers a list of 12 dense 0/1 symmetric arrays."""
    Z = sio.loadmat(WAVE2)["Z"]
    out = {}
    for v in range(Z.shape[1]):
        L = Z[0, v]
        if L.size == 0:
            continue
        mats = []
        for j in USE:
            a = sp.csr_matrix(L[0, j]).toarray()
            a = ((a + a.T) > 0).astype(np.int8)
            np.fill_diagonal(a, 0)
            mats.append(a)
        out[v + 1] = (mats[0].shape[0], mats)
    return out


def union(mats, idx=None):
    idx = range(len(mats)) if idx is None else idx
    U = np.zeros_like(mats[0], dtype=np.int16)
    for j in idx:
        U += mats[j]
    return U
