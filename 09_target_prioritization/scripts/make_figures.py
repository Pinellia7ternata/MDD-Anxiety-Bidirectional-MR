# -*- coding: utf-8 -*-
"""Extract q-value matrix for 12 triple-hit genes across 13 brain tissues (for Fig2 heatmap)."""
import tarfile, gzip, io, csv, json

BASE='D:/2026年/文章/因果推断'
TRIP=['VAMP2','FOLH1','GABBR1','MCHR1','ERBB4','ARID5B','ESR1','ASIC2','CAMK1D','SERPING1','MMP9','EYA2']

tf=tarfile.open(BASE+'/03_GTEx_eQTL/GTEx_Analysis_v8_eQTL.tar')
tissues=[]
mat={g:{} for g in TRIP}
for m in tf.getmembers():
    if not m.name.endswith('.v8.egenes.txt.gz') or 'Brain' not in m.name: continue
    tissue=m.name.split('/')[-1].split('.')[0].replace('Brain_','')
    tissues.append(tissue)
    f=tf.extractfile(m)
    with gzip.GzipFile(fileobj=io.BytesIO(f.read())) as gz:
        for r in csv.DictReader(io.TextIOWrapper(gz,encoding='utf-8'),delimiter='\t'):
            g=r.get('gene_name','').upper()
            if g in TRIP:
                try:
                    q=float(r['qval'])
                    if g not in mat or tissue not in mat[g] or q<mat[g][tissue]:
                        mat[g][tissue]=q
                except: pass
tf.close()
tissues=sorted(set(tissues))
print('tissues:',tissues)
# matrix: -log10(q), cap at 20, NaN if absent
import math
out={}
for g in TRIP:
    out[g]={}
    for t in tissues:
        q=mat[g].get(t)
        out[g][t]=(-math.log10(q) if q and q>0 else (20.0 if q==0 else None)) if q is not None else None
json.dump({'genes':TRIP,'tissues':tissues,'matrix':out},open(BASE+'/04_TargetPrioritization/eqtl_matrix_12genes.json','w'),indent=1)
print('matrix saved')
# print compact
for g in TRIP:
    print(g, {t: (round(out[g][t],1) if out[g][t] is not None else '-') for t in tissues})
