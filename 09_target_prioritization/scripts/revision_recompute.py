# -*- coding: utf-8 -*-
"""Recompute all data required for the major revision (tiering, thresholds, percentiles, near-miss)."""
import csv, json, re, gzip, tarfile, io
from collections import defaultdict

BASE='D:/2026年/文章/因果推断'
D=BASE+'/04_TargetPrioritization'
R=BASE+'/MDD-Anxiety-Bidirectional-MR/data'

rows=list(csv.DictReader(open(D+'/locus_target_annotation_180.csv')))
pc=[r for r in rows if r['gene_type']=='protein_coding']
allgenes=set(r['gene'] for r in pc)
print('protein-coding loci:',len(pc),'| unique genes:',len(allgenes))

# ---- breadth percentile (from GTEx eGene counts, recomputed) ----
cnt=defaultdict(int)
tf=tarfile.open(BASE+'/03_GTEx_eQTL/GTEx_Analysis_v8_eQTL.tar')
for m in tf.getmembers():
    if not m.name.endswith('.v8.egenes.txt.gz') or 'Brain' not in m.name: continue
    f=tf.extractfile(m)
    with gzip.GzipFile(fileobj=io.BytesIO(f.read())) as gz:
        for r in csv.DictReader(io.TextIOWrapper(gz,encoding='utf-8'),delimiter='\t'):
            g=r.get('gene_name','')
            try:
                if float(r['qval'])<0.05 and g: cnt[g]+=1
            except: pass
tf.close()
allv=sorted(cnt.values()); n=len(allv)
def pct(v):
    below=sum(1 for x in allv if x<v); same=sum(1 for x in allv if x==v)
    return 100.0*(below+0.5*same)/n
print('eGene universe:',n)

# ---- druggability class (DGIdb categories) ----
cat=defaultdict(set)
for r in csv.DictReader(open(D+'/dgidb_categories.tsv'),delimiter='\t'):
    if r['name'] and r.get('name-2'): cat[r['name'].upper()].add(r['name-2'])
# interaction evidence
ev=defaultdict(list)
for r in csv.DictReader(open(D+'/dgidb_interactions.tsv'),delimiter='\t'):
    g=(r.get('gene_name') or r.get('gene_claim_name') or '').upper()
    if g and r.get('approved','').lower()=='true':
        ev[g].append({'drug':r.get('drug_name') or r.get('drug_claim_name',''),
                      'type':r.get('interaction_type',''),
                      'source':r.get('interaction_source_db_name',''),
                      'score':r.get('interaction_score','')})

# ---- 12 triple-hit with tiers ----
trip=[r for r in pc if r['druggable']=='True' and r['approved_drug']=='True' and int(r['brain_eGene_ntissues'])>0]
# curated CNS/interpretable set (from real evidence above)
DEFENSIBLE={'GABBR1','ERBB4','FOLH1','ESR1'}
tiers=[]
for r in trip:
    g=r['gene'].upper(); rec=ev.get(g,[])
    typed=[x for x in rec if x['type'] and x['type']!='NULL']
    tiers.append({
      'gene':r['gene'],'locus':r['locus'],'PP.H4':r['PP.H4'],
      'brain_regions':int(r['brain_eGene_ntissues']),
      'breadth_percentile':round(pct(cnt.get(r['gene'].upper(),0)),1),
      'approved_links':len(rec),'typed_links':len(typed),
      'sources':';'.join(sorted(set(x['source'] for x in rec if x['source']))),
      'top_drugs':';'.join(sorted(set(x['drug'] for x in typed))[:5]),
      'tier':'Tier1_defensible' if r['gene'].upper() in DEFENSIBLE else 'Tier2_annotation_only',
    })
tiers.sort(key=lambda x:(x['tier'],-x['brain_regions']))
with open(D+'/revision_tiered_targets.csv','w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(tiers[0].keys())); w.writeheader(); w.writerows(tiers)
print('tiered targets saved:',len(tiers),'| Tier1:',sum(1 for t in tiers if t['tier'].startswith('Tier1')))

# ---- near-miss pool: druggable + brain eQTL, no approved ----
nm=[r for r in pc if r['druggable']=='True' and int(r['brain_eGene_ntissues'])>0 and r['approved_drug']!='True']
# dedup by gene keeping best
best={}
for r in nm:
    g=r['gene']
    if g not in best or (int(r['brain_eGene_ntissues']),float(r['PP.H4']))>(int(best[g]['brain_eGene_ntissues']),float(best[g]['PP.H4'])):
        best[g]=r
nearmiss=[{'gene':g,'PP.H4':r['PP.H4'],'brain_regions':int(r['brain_eGene_ntissues']),
           'breadth_percentile':round(pct(cnt.get(g.upper(),0)),1)} for g,r in best.items()]
nearmiss.sort(key=lambda x:-x['brain_regions'])
with open(D+'/revision_near_miss.csv','w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(nearmiss[0].keys())); w.writeheader(); w.writerows(nearmiss)
print('near-miss unique genes:',len(nearmiss))

# ---- threshold sensitivity table (PP.H4 x q) ----
# q max per gene from matrix
qm={}
mat=json.load(open(D+'/eqtl_matrix_12genes.json'))['matrix']
for g,v in mat.items():
    qm[g.upper()]=min([10**(-x) for x in v.values() if x is not None] or [1])
panel=[]
for pp in [0.5,0.8,0.95]:
    for q in [0.05,0.01]:
        keep=[t['gene'] for t in tiers if float(t['PP.H4'])>pp and qm.get(t['gene'].upper(),1)<q]
        panel.append({'PP.H4_cut':pp,'q_cut':q,'n_targets':len(keep),'targets':';'.join(sorted(keep))})
with open(D+'/revision_threshold_panel.csv','w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(panel[0].keys())); w.writeheader(); w.writerows(panel)
print('threshold panel:')
for p in panel: print(f"  PP.H4>{p['PP.H4_cut']} q<{p['q_cut']}: {p['n_targets']} targets")

# ---- independent regions (1Mb & 500kb bins) ----
for bp in [500000,1000000]:
    regs=set((r['chr'],int(r['pos'])//bp) for r in pc)
    print(f'{bp//1000}kb bins: {len(regs)} distinct regions among 102 loci')
print('ALL RECOMPUTE DONE')
