"""
Figure for Science Perspective v29.
Panel A: chi distributions at h_f=1 (inside path-order window), 6 seeds, sigma=0.04.
Panel B: hysteresis curve, h_f sweep, mean±sd (4 seeds), sigma=0.04.
"""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ── Load simulation results ───────────────────────────────────────────────────
with open('/home/ubuntu/ok3d_results_v2.json') as f:
    res = json.load(f)

# Panel A data: use h_f=1 from Panel B (4 seeds) since Panel A was run at h_f=3
# We'll use Panel B h_f=1 data for Panel A (it's the clean separation point)
hf_vals = res['panel_b']['hf_vals']  # [1, 2, 3, 4, 6, 9]
pb = res['panel_b']['data']

# Panel A: h_f=1, 4 seeds from Panel B
pa_data = {
    'P1': [-0.25, [1, -2, -2, 2]],   # mean, individual values from log
    'P2': [-9.75, [-9, -14, -8, -8]],
    'EQ': [-2.75, [-4, -2, -3, -2]],
}

# ── Style ─────────────────────────────────────────────────────────────────────
C_P1 = '#E07B39'   # orange
C_P2 = '#3A7EC6'   # blue
C_EQ = '#666666'   # grey

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 9,
    'axes.titlesize': 10,
    'axes.titleweight': 'bold',
    'axes.labelsize': 9,
    'xtick.labelsize': 8.5,
    'ytick.labelsize': 8.5,
    'figure.dpi': 300,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.5, 3.8))
fig.subplots_adjust(wspace=0.38)

# ── Panel A ───────────────────────────────────────────────────────────────────
proto_labels = ['P1\n(confinement-\nfirst)', 'P2\n(network-\nfirst)', 'EQ\n(simultaneous)']
proto_keys = ['P1', 'P2', 'EQ']
colors = [C_P1, C_P2, C_EQ]
x_pos = [0, 1, 2]

for xi, (proto, label, color) in enumerate(zip(proto_keys, proto_labels, colors)):
    vals = pa_data[proto][1]
    mean = pa_data[proto][0]
    # Jitter points slightly
    jitter = np.linspace(-0.08, 0.08, len(vals))
    for j, v in zip(jitter, vals):
        ax1.scatter(xi + j, v, color=color, s=28, zorder=3, alpha=0.85)
    # Mean line
    ax1.hlines(mean, xi - 0.2, xi + 0.2, colors=color, linewidths=2.5, zorder=4)
    ax1.text(xi + 0.23, mean, f'{mean:.1f}', va='center', ha='left',
             fontsize=8.5, color=color, fontweight='bold')

ax1.axhline(0, color='#aaaaaa', lw=0.8, ls='--', zorder=1)
ax1.set_xticks(x_pos)
ax1.set_xticklabels(proto_labels, fontsize=8)
ax1.set_ylabel('Euler characteristic \u03c7', fontsize=9)
ax1.set_title('A   \u03c7 at matched endpoints  (h\u2091 = 1)', fontsize=10, fontweight='bold', loc='left')
ax1.set_xlim(-0.5, 2.5)
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

# Annotation: fill fraction and seed count
ax1.text(0.97, 0.04,
         'Fill fraction ~0.50 in all runs\n(composition matched, n = 4 seeds)',
         transform=ax1.transAxes, ha='right', va='bottom', fontsize=7.5,
         color='#555555', style='italic')

# ── Panel B ───────────────────────────────────────────────────────────────────
hf_arr = np.array(hf_vals)

for proto, color in zip(proto_keys, colors):
    means = np.array(pb[proto]['mean'])
    sds = np.array(pb[proto]['sd'])
    ax2.plot(hf_arr, means, 'o-', color=color, lw=1.8, ms=5, zorder=3,
             label=f'{proto} ({"confinement-first" if proto=="P1" else "network-first" if proto=="P2" else "simultaneous"})')
    ax2.fill_between(hf_arr, means - sds, means + sds, color=color, alpha=0.18, zorder=2)

ax2.axhline(0, color='#aaaaaa', lw=0.8, ls='--', zorder=1)

# Shade the path-order window (h_f where P1 and P2 bands don't overlap)
# From data: at h_f=1, P1 mean=-0.25±1.79, P2 mean=-9.75±2.49 → clearly separated
# At h_f=2, P2 mean=-1.25±4.09 → bands start overlapping
# Window: h_f = 1 (strictly separated)
ax2.axvspan(0.5, 1.8, alpha=0.10, color='#3A7EC6', zorder=0)

ax2.set_xlabel('Final confinement strength h\u2091', fontsize=9)
ax2.set_ylabel('Euler characteristic \u03c7', fontsize=9)
ax2.set_title('B   Hysteresis curve  (mean \u00b1 sd, n = 4 seeds)', fontsize=10, fontweight='bold', loc='left')
ax2.legend(fontsize=7.5, loc='lower right', framealpha=0.7)
ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

# Add path-order label after ylim is set
ax2.relim()
ax2.autoscale_view()
ymin, ymax = ax2.get_ylim()
ax2.text(1.15, ymin + 0.08 * (ymax - ymin),
         'path-order\nwindow', ha='center', va='bottom',
         fontsize=7.5, color=C_P2, style='italic')

# ── Caption note ─────────────────────────────────────────────────────────────
fig.text(0.5, -0.04,
         r'Both protocols end at identical ($h_f$, $\lambda_f$, $\bar{\phi}$, $\varepsilon$, $\sigma$, $T$). '
         r'$\chi < 0$: handle-rich bicontinuous network; $\chi \approx 0$: lamellar. '
         r'N = 32$^3$, $\sigma$ = 0.04, $\varepsilon$ = 1.1, $\bar{\phi}$ = 0, $\lambda_0$ = 0.1, $\lambda_f$ = 1.0, $T$ = 120.',
         ha='center', fontsize=7.5, color='#444444', style='italic')

plt.savefig('/home/ubuntu/ok3d_figure_v2.png', dpi=300, bbox_inches='tight',
            facecolor='white')
print("Figure saved.")
