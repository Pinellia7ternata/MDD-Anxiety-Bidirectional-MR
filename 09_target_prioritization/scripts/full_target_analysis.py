# -*- coding: utf-8 -*-
"""
Full target-prioritization analysis for the 180 colocalizing loci (PP.H4>0.5).
Steps:
 1. Parse GENCODE v19 (hg19) gene coordinates (protein_coding + lncRNA).
 2. Map each lead SNP (chr,pos) to the nearest gene (nearest TSS or overlapping).
 3. Cross with DGIdb druggable + approved-drug gene sets.
 4. Cross with GTEx v8 brain eGene significance (by gene symbol, via egenes tables).
 5. Aggregate and export a per-locus table + summary counts.
"""
import csv, gzip, re, tarfile, io
from collections import defaultdict

BASE='D:/2026年/文章/因果推断'
D=BASE+'/04_TargetPrioritization'
REPO=BASE+'/MDD-Anxiety-Bidirectional-MR/data'

# ---------- 1. GENCODE gene coordinates ----------
genes=[]   # (chr, start, end, gene_name, gene_type)
gpat=re.compile(r'gene_name "([^"]+)"')
tpat=re.compile(r'gene_type "([^"]+)"')
with gzip.open(D+'/gencode.v19.annotation.gtf.gz','rt') as f:
    for l in f:
        if l.startswith('#'): continue
        p=l.rstrip('\n').split('\t')
        if len(p)<9 or p[2]!='gene': continue
        chrom=p[0].replace('chr','')
        try: s,e=int(p[3]),int(p[4])
        except: continue
        gm=gpat.search(p[8]); tm=tpat.search(p[8])
        g=gm.group(1) if gm else ''
        gt=tm.group(1) if tm else ''
        if g: genes.append((chrom,s,e,g,gt))
print('GENCODE genes:',len(genes))
# index by chrom
bychrom=defaultdict(list)
for g in genes: bychrom[g[0]].append(g)

# ---------- 2. Map 180 lead SNPs ----------
loci=[r for r in csv.DictReader(open(REPO+'/coloc_locus_level_strict.csv')) if float(r['PP.H4'])>0.5]
def nearest(chrom,pos):
    best=None; bd=None
    for g in bychrom.get(chrom,[]):
        _,s,e,gname,gt=g
        if s<=pos<=e:
            return (gname,gt,0)  # inside gene
        d=min(abs(pos-s),abs(pos-e))
        if bd is None or d<bd: best=(gname,gt,d); bd=d
    return best if best else ('','',None)
mapped={}
for r in loci:
    ch=r['CHR'].replace('chr',''); pos=int(r['Lead_BP'])
    gname,gt,dist=nearest(ch,pos)
    mapped[r['Lead_SNP']]={'locus':r['Locus'],'chr':ch,'pos':pos,'gene':gname,'gene_type':gt,'dist':dist,'PP.H4':r['PP.H4']}
print('mapped lead SNPs:',len(mapped))
# stats
pc=sum(1 for v in mapped.values() if v['gene_type']=='protein_coding')
print('nearest gene protein_coding:',pc)

# ---------- 3. DGIdb ----------
cat=set()
for r in csv.DictReader(open(D+'/dgidb_categories.tsv'),delimiter='\t'):
    if r['name'] and r.get('name-2'): cat.add(r['name'].upper())
appr=set(); allg=set()
for r in csv.DictReader(open(D+'/dgidb_interactions.tsv'),delimiter='\t'):
    g=(r.get('gene_name') or r.get('gene_claim_name') or '').upper()
    if g:
        allg.add(g)
        if r.get('approved','').lower()=='true': appr.add(g)
print('DGIdb druggable:',len(cat),'approved:',len(appr))

# ---------- 4. GTEx v8 brain eGene significance by gene symbol ----------
eqtl=defaultdict(set)   # gene -> set of brain tissues with q<0.05
tf=tarfile.open(BASE+'/03_GTEx_eQTL/GTEx_Analysis_v8_eQTL.tar')
for m in tf.getmembers():
    if not m.name.endswith('.v8.egenes.txt.gz') or 'Brain' not in m.name: continue
    tissue=m.name.split('/')[-1].split('.')[0]
    f=tf.extractfile(m)
    with gzip.GzipFile(fileobj=io.BytesIO(f.read())) as gz:
        for r in csv.DictReader(io.TextIOWrapper(gz,encoding='utf-8'),delimiter='\t'):
            g=r.get('gene_name','')
            try:
                if float(r['qval'])<0.05 and g: eqtl[g.upper()].add(tissue)
            except: pass
tf.close()
print('brain eGene genes (any tissue):',len(eqtl))

# ---------- 5. Aggregate ----------
out=[]
for snp,v in mapped.items():
    g=v['gene'].upper()
    ntis=len(eqtl.get(g,[]))
    out.append({
        'locus':v['locus'],'lead_snp':snp,'chr':v['chr'],'pos':v['pos'],'PP.H4':v['PP.H4'],
        'gene':v['gene'],'gene_type':v['gene_type'],'dist_to_gene':v['dist'],
        'druggable': v['gene'].upper() in cat,
        'approved_drug': v['gene'].upper() in appr,
        'brain_eGene_ntissues': ntis,
        'brain_tissues': ';'.join(sorted(eqtl.get(g,[])))[:120],
    })

with open(D+'/locus_target_annotation_180.csv','w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)

# ---------- Summary ----------
pc_rows=[r for r in out if r['gene_type']=='protein_coding']
print()
print('========== SUMMARY ==========')
print('180 loci mapped to nearest gene')
print('protein-coding nearest genes:',len(pc_rows))
print('druggable:',sum(1 for r in pc_rows if r['druggable']))
print('approved drug:',sum(1 for r in pc_rows if r['approved_drug']))
print('brain eGene (>=1 tissue):',sum(1 for r in pc_rows if r['brain_eGene_ntissues']>0))
# triple-hit: druggable AND approved AND brain eQTL
triple=[r for r in pc_rows if r['druggable'] and r['approved_drug'] and r['brain_eGene_ntissues']>0]
print('TRIPLE (druggable+approved+brain eQTL):',len(triple))
for r in triple: print('   ',r['gene'],'| brain tissues:',r['brain_eGene_ntissues'],'| locus',r['locus'])
# strong loci only
strong=[r for r in pc_rows if float(r['PP.H4'])>0.95]
print('strong (PP.H4>0.95) protein-coding:',len(strong),'| druggable:',sum(1 for r in strong if r['druggable']),'| approved:',sum(1 for r in strong if r['approved_drug']))
