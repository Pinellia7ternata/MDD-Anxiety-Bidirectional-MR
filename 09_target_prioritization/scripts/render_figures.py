# -*- coding: utf-8 -*-
"""Render Figure 2: brain cis-eQTL heatmap for the twelve prioritized targets across 13 GTEx v8 regions.

Paths are relative to this script: data from ../data, output to ../figures
(override with the FIG_DIR environment variable). PDF metadata are fixed so
repeated runs are byte-identical.
"""
import json, os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'
OUT = Path(os.environ.get('FIG_DIR', str(HERE.parent / 'figures')))
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.linewidth': 0.8})
PDF_META = {'CreationDate': None}

data = json.load(open(DATA / 'eqtl_matrix_12genes.json'))
genes = data['genes']; tissues = data['tissues']; M = data['matrix']

def nsig(g):
    return sum(1 for t in tissues if M[g][t] is not None and M[g][t] > 1.3)

genes = sorted(genes, key=nsig, reverse=True)
short = {'Anterior_cingulate_cortex_BA24': 'ACC BA24', 'Caudate_basal_ganglia': 'Caudate',
         'Cerebellar_Hemisphere': 'Cereb Hemi', 'Cerebellum': 'Cerebellum', 'Cortex': 'Cortex',
         'Frontal_Cortex_BA9': 'BA9', 'Hippocampus': 'Hippocampus', 'Hypothalamus': 'Hypothal',
         'Nucleus_accumbens_basal_ganglia': 'NAc', 'Putamen_basal_ganglia': 'Putamen',
         'Spinal_cord_cervical_c-1': 'Spinal', 'Substantia_nigra': 'SN', 'Amygdala': 'Amygdala'}
tlab = [short.get(t, t) for t in tissues]

fig, ax = plt.subplots(figsize=(11, 6.2))
Z = np.full((len(genes), len(tissues)), np.nan)
for i, g in enumerate(genes):
    for j, t in enumerate(tissues):
        v = M[g][t]
        Z[i, j] = v if v is not None else 0
cmap = plt.cm.YlOrRd.copy()
cmap.set_bad('#f0f0f0')
im = ax.imshow(np.ma.masked_invalid(Z), aspect='auto', cmap=cmap, vmin=0, vmax=12)
ax.set_xticks(range(len(tissues))); ax.set_xticklabels(tlab, rotation=45, ha='right', fontsize=9)
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=10)
for i, g in enumerate(genes):
    for j, t in enumerate(tissues):
        v = M[g][t]
        if v is not None and v > 1.3:
            ax.text(j, i, f'{v:.0f}', ha='center', va='center', fontsize=7,
                    color='white' if v > 6 else '#333')
ax.set_xticks(np.arange(-.5, len(tissues), 1), minor=True)
ax.set_yticks(np.arange(-.5, len(genes), 1), minor=True)
ax.grid(which='minor', color='white', linewidth=1.2)
ax.tick_params(which='minor', length=0)
cb = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cb.set_label('-log10(q)  (eQTL significance)', fontsize=9)
ax.set_title('Brain cis-eQTL evidence for the 12 prioritized druggable targets across 13 GTEx v8 brain regions',
             fontsize=11, pad=12)
ax.set_xlabel('GTEx v8 brain region'); ax.set_ylabel('Target gene')
plt.tight_layout()
plt.savefig(OUT / 'Figure2_eQTL_heatmap.png', dpi=200, bbox_inches='tight')
plt.savefig(OUT / 'Figure2_eQTL_heatmap.pdf', bbox_inches='tight', metadata=PDF_META)
plt.close()
print('Fig2 done ->', OUT)
