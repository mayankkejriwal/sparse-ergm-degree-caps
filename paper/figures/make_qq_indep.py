"""QQ figure for the AoS draft from independent replicates (table1_indep_z.npz, made by make_table1_indep.py).
Rows: D = 20 with two correction terms (theta = 0, 0.5); D = 4 with the total-derivative correction (theta = 0, 0.5).
Columns: n = 4,000, 16,000, 64,000."""
import numpy as np, matplotlib
from scipy import stats
matplotlib.use('Agg')
import matplotlib.pyplot as plt
Z = np.load('table1_indep_z.npz')
rows = [('D20_th0', 'two', r'$D=20$, $\theta=0$'), ('D20_th0.5', 'two', r'$D=20$, $\theta=0.5$'),
        ('D4_th0', 'corr', r'$D=4$, $\theta=0$'), ('D4_th0.5', 'corr', r'$D=4$, $\theta=0.5$')]
fig, axes = plt.subplots(4, 3, figsize=(7.2, 8.6), sharex=True, sharey=True)
for i, (key, kind, lab) in enumerate(rows):
    for j, n in enumerate((4000, 16000, 64000)):
        ax = axes[i, j]
        z = np.sort(Z[f'{key}_n{n}_{kind}'])
        q = stats.norm.ppf((np.arange(1, len(z) + 1) - 0.5) / len(z))
        ax.plot(q, z, '.', ms=2, color='0.2'); ax.plot([-4, 4], [-4, 4], '-', lw=0.8, color='red')
        ax.set_xlim(-4, 4); ax.set_ylim(-4, 6); ax.tick_params(labelsize=7)
        ax.set_title(lab + r', $n=%s$' % '{:,}'.format(n), fontsize=8)
for ax in axes[-1]: ax.set_xlabel('N(0,1) quantile', fontsize=8)
for ax in axes[:, 0]: ax.set_ylabel('standardized estimate', fontsize=8)
fig.tight_layout(); fig.savefig('fig_qq_indep.pdf'); print('ok')
