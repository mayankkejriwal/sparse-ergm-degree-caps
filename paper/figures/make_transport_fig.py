"""Fig. 3 of the AoS draft: village-fitted parameters transported to larger n, with and without the cap.
Data: application/transport.json (memo 10, Section 5). Pooled parameters: borrowing (beta, theta) = (0.964, -0.710),
D = 22; relatives (-0.034, 0.117), D = 12. Hub-start uncapped runs at n = 16,000 are short (30 + 20 sweeps)."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d = json.load(open(_ROOT + '/application/transport.json'))
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
style = {('cap', 'er'): ('o-', '0.2', 'capped, sparse start'), ('cap', 'hub'): ('s--', '0.5', 'capped, hub start'),
         ('nocap', 'er'): ('^-', 'tab:blue', 'no cap, sparse start'), ('nocap', 'hub'): ('v-', 'tab:red', 'no cap, hub start')}
for ax, lay, title in zip(axes, ('borrowmoney', 'rel'), ('Borrowing (D = 22)', 'Relatives (D = 12)')):
    for (cap, start), (mk, col, lab) in style.items():
        pts = sorted((r['n'], r['En']) for r in d if r['lay'] == lay and r['cap'] == cap and r['start'] == start)
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], mk, color=col, ms=4, lw=1, label=lab)
    ax.set_xscale('log'); ax.set_title(title, fontsize=9); ax.set_xlabel('n', fontsize=8); ax.tick_params(labelsize=7)
axes[0].set_ylabel('links per node, E/n', fontsize=8)
axes[0].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig('fig3_transport.pdf')
print(sorted({(r['lay'], r['cap'], r['start']) for r in d}))
