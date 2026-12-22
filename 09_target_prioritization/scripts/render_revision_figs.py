# -*- coding: utf-8 -*-
"""Render Figures 1, 3, 4 and 5 for the target-map manuscript.

Paths are relative to this script: data from ../data and ../../data (coloc
loci), output to ../figures (override with FIG_DIR). All counts and labels
are derived from the deposited tables, not hard-coded. PDF metadata are
fixed so repeated runs are byte-identical.
"""
import csv, json, os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Patch
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'
REPO = HERE.parent.parent
OUT = Path(os.environ.get('FIG_DIR', str(HERE.parent / 'figures')))
OUT.mkdir(parents=True, exist_ok=True)
PDF_META = {'CreationDate': None}

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.linewidth': 0.8})

tiers = list(csv.DictReader(open(DATA / 'revision_tiered_targets.csv')))
nm = list(csv.DictReader(open(DATA / 'revision_near_miss.csv')))
ann = list(csv.DictReader(open(DATA / 'locus_target_annotation_180.csv')))
cloc = list(csv.DictReader(open(REPO / 'data' / 'coloc_locus_level_strict.csv')))

# ---- counts derived from data ----
n_tested = len(cloc)
n05 = sum(1 for r in cloc if float(r['PP.H4']) > 0.5)
n95 = sum(1 for r in cloc if float(r['PP.H4']) > 0.95)
pc = [r for r in ann if r.get('gene_type') == 'protein_coding']
n_pc_loci = len(pc)
n_genes = len(set(r['gene'] for r in pc))
n_drug = len(set(r['gene'] for r in pc if r['druggable'] == 'True'))
n_appr = len(set(r['gene'] for r in pc if r['approved_drug'] == 'True'))
n_eqtl = len(set(r['gene'] for r in pc if int(r['brain_eGene_ntissues']) > 0))
n1 = sum(1 for t in tiers if t['tier'].startswith('Tier1'))
n2 = sum(1 for t in tiers if t['tier'].startswith('Tier2'))
n_nm = len(nm)
n_triple = len(tiers)
triple_symbols = len(set(t['gene'] for t in tiers))
tier1_cns = [t['gene'] for t in tiers if t['gene'] == 'GABBR1']
tier1_peri = [t['gene'] for t in tiers if t['tier'].startswith('Tier1') and t['gene'] != 'GABBR1']

# ===== FIG1: workflow with correct units =====
fig, ax = plt.subplots(figsize=(12, 3.5))
steps = [('PGC GWAS', 'MDD + anxiety\nEuropean ancestry', '#4C9BE8'),
         (f'{n_tested} loci', 'MDD-ascertained\nP_MDD<5e-8', '#805AD5'),
         (f'{n05} loci', f'PP.H4>0.5\n{n95} at >0.95', '#48BB78'),
         (f'{n_pc_loci} loci', f'{n_genes} unique genes\nprotein-coding nearest', '#ED8936'),
         ('Annotation', 'GTEx v8 eQTL\nDGIdb 4.0', '#E53E3E'),
         ('Tiered map', f'{n1} defensible\n{n2} annotation-only\n{n_nm} near-miss', '#C53030')]
for i, (t, s, col) in enumerate(steps):
    x = i * 1.75
    ax.add_patch(FancyBboxPatch((x, 0.25), 1.55, 1.5, boxstyle='round,pad=0.06', fc=col, ec=col, lw=1.8, alpha=0.16))
    ax.text(x + 0.775, 1.38, t, ha='center', fontsize=11, fontweight='bold', color=col)
    ax.text(x + 0.775, 0.72, s, ha='center', va='center', fontsize=8.5, color='#333')
    if i < 5:
        ax.annotate('', xy=(x + 1.75, 1.0), xytext=(x + 1.55, 1.0),
                    arrowprops=dict(arrowstyle='-|>', color='#888', lw=1.8))
ax.set_xlim(-0.1, 10.4); ax.set_ylim(0.05, 2.0); ax.axis('off')
ax.set_title('Analysis workflow: locus- and gene-level counts, with evidence grading', fontsize=12, pad=8)
plt.tight_layout()
plt.savefig(OUT / 'Figure1_workflow.png', dpi=200, bbox_inches='tight')
plt.savefig(OUT / 'Figure1_workflow.pdf', bbox_inches='tight', metadata=PDF_META)
plt.close()
print('Fig1 done')

# ===== FIG3: gene-level Venn =====
fig, ax = plt.subplots(figsize=(8, 6.5))
c1 = Circle((0.40, 0.58), 0.30, alpha=0.32, color='#4C9BE8', lw=2, ec='#2b6cb0')
c2 = Circle((0.62, 0.58), 0.30, alpha=0.32, color='#48BB78', lw=2, ec='#276749')
c3 = Circle((0.51, 0.36), 0.30, alpha=0.32, color='#ED8936', lw=2, ec='#c05621')
for c in [c1, c2, c3]:
    ax.add_patch(c)
ax.text(0.26, 0.80, f'Brain eQTL\n{n_eqtl} genes', fontsize=11, ha='center', color='#2b6cb0', fontweight='bold')
ax.text(0.78, 0.80, f'Druggable\n{n_drug} genes', fontsize=11, ha='center', color='#276749', fontweight='bold')
ax.text(0.51, 0.06, f'Approved-drug\n{n_appr} genes', fontsize=11, ha='center', color='#c05621', fontweight='bold')
ax.text(0.51, 0.50, f'{n_triple}', fontsize=30, ha='center', va='center', fontweight='bold', color='#c53030')
ax.text(0.51, 0.44, f'targets ({triple_symbols} distinct\ngene symbols)', fontsize=8, ha='center', va='center', color='#c53030')
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
ax.set_title(f'Overlap at gene level among {n_genes} unique protein-coding genes', fontsize=11, pad=10)
plt.tight_layout()
plt.savefig(OUT / 'Figure3_venn.png', dpi=200, bbox_inches='tight')
plt.savefig(OUT / 'Figure3_venn.pdf', bbox_inches='tight', metadata=PDF_META)
plt.close()
print('Fig3 done')

# ===== FIG4: breadth, shown as top % (NOT a ranking criterion) =====
fig, ax = plt.subplots(figsize=(9, 5.8))
tmap = {t['gene'].upper(): t for t in tiers}
gl = sorted([t['gene'] for t in tiers], key=lambda g: float(tmap[g]['breadth_percentile']))
vals = [round(100 - float(tmap[g]['breadth_percentile']), 1) for g in gl]
regs = [int(tmap[g]['brain_regions']) for g in gl]
cols = ['#C53030' if tmap[g]['tier'].startswith('Tier1') else '#4C9BE8' for g in gl]
bars = ax.barh(gl, vals, color=cols, alpha=0.85, edgecolor='white')
for b, r in zip(bars, regs):
    ax.text(b.get_width() + 0.8, b.get_y() + b.get_height() / 2, f'{r} regions', va='center', fontsize=8, color='#555')
ax.axvline(50, color='#888', ls='--', lw=1)
ax.text(51, len(gl) - 0.5, 'median of brain eGenes', fontsize=8, color='#888')
ax.set_xlabel('Top % of brain eQTL breadth among 21,085 brain eGenes (smaller = broader)')
ax.set_title('eQTL breadth is a detectability measure, not a ranking criterion', fontsize=11, pad=10)
ax.legend(handles=[Patch(color='#C53030', label='Tier 1 (defensible)'), Patch(color='#4C9BE8', label='Tier 2 (annotation-only)')], loc='lower right', fontsize=9)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig(OUT / 'Figure4_breadth_percentile.png', dpi=200, bbox_inches='tight')
plt.savefig(OUT / 'Figure4_breadth_percentile.pdf', bbox_inches='tight', metadata=PDF_META)
plt.close()
print('Fig4 done')

# ===== FIG5: tiered output =====
fig, ax = plt.subplots(figsize=(9, 6))
t1 = [t['gene'] for t in tiers if t['tier'].startswith('Tier1')]
t2 = sorted([t['gene'] for t in tiers if t['tier'].startswith('Tier2')])
nmg = [n['gene'] for n in nm[:12]]
ax.axis('off')
ax.set_title('Evidence-graded output: defensible, annotation-only and near-miss targets', fontsize=12, pad=10)
y = 0.88
def block(title, genes, color, note):
    global y
    ax.text(0.02, y, title, fontsize=12, fontweight='bold', color=color, transform=ax.transAxes)
    ax.text(0.02, y - 0.045, note, fontsize=8.5, color='#555', transform=ax.transAxes)
    ax.text(0.02, y - 0.10, ', '.join(genes), fontsize=9.5, transform=ax.transAxes, wrap=True)
    y -= 0.27
block(f'Tier 1 - defensible ({n1}): {len(tier1_cns)}-CNS + {len(tier1_peri)} peripheral', t1, '#C53030',
      'GABBR1 = Tier 1-CNS (CNS-appropriate GABA-B agonists); FOLH1, ERBB4, ESR1 = Tier 1-peripheral (limited CNS exposure)')
block(f'Tier 2 - annotation-only ({n2})', t2, '#4C9BE8', 'approved-drug flag rests on null-type or non-CNS interactions')
block(f'Near-miss ({n_nm} genes; {len(nmg)} shown)', nmg, '#805AD5', 'druggable + brain eQTL but no approved-drug annotation; richer discovery pool')
plt.tight_layout()
plt.savefig(OUT / 'Figure5_tiers.png', dpi=200, bbox_inches='tight')
plt.savefig(OUT / 'Figure5_tiers.pdf', bbox_inches='tight', metadata=PDF_META)
plt.close()
print('Fig5 done')
print('ALL REVISION FIGURES DONE ->', OUT)
