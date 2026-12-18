#!/usr/bin/env python3
"""Occurrence-thresholded intron-chain merge of many per-run StringTie GTFs.
Single streaming pass: for every transcript, build its intron-chain key
(chrom, strand, sorted junction coords). Count in how many DISTINCT runs each
chain occurs, keep a representative exon structure (widest span seen), then emit
one GTF per occurrence threshold K in {1,2,3,5}. Mono-exon transcripts (no
intron chain) are handled separately by (chrom,strand,rounded-locus) occurrence.
"""
import sys, glob, os, re
from collections import defaultdict

gtf_dir = sys.argv[1]
out_prefix = sys.argv[2]          # e.g. merged_occurrence
Ks = [1,2,3,5]

tid_re = re.compile(r'transcript_id "([^"]+)"')

# chain_key -> [distinct_run_count, rep_chrom, rep_strand, rep_start, rep_end, rep_exons(list of (s,e))]
chains = {}
mono   = {}   # mono-exon: key=(chrom,strand,start//1000? ) -> count + rep

files = sorted(glob.glob(os.path.join(gtf_dir, "*.gtf")))
sys.stderr.write("merging %d GTFs\n" % len(files)); sys.stderr.flush()

for fi, path in enumerate(files):
    # gather exons per transcript for THIS file
    tx_exons = defaultdict(list)
    tx_meta  = {}
    with open(path) as fh:
        for line in fh:
            if line[0]=='#': continue
            f = line.rstrip("\n").split("\t")
            if len(f)<9 or f[2]!="exon": continue
            m = tid_re.search(f[8])
            if not m: continue
            tid = m.group(1)
            s=int(f[3]); e=int(f[4])
            tx_exons[tid].append((s,e))
            if tid not in tx_meta: tx_meta[tid]=(f[0], f[6])
    # dedupe chains within this file (so a chain seen twice in one run counts once)
    seen_here=set(); seen_mono=set()
    for tid, exons in tx_exons.items():
        exons.sort()
        chrom,strand = tx_meta[tid]
        span_s, span_e = exons[0][0], exons[-1][1]
        if len(exons)==1:
            key=(chrom,strand, span_s//1000, span_e//1000)
            if key in seen_mono: continue
            seen_mono.add(key)
            if key in mono:
                mono[key][0]+=1
                if span_e-span_s > mono[key][4]-mono[key][3]:
                    mono[key][3]=span_s; mono[key][4]=span_e; mono[key][5]=exons
            else:
                mono[key]=[1,chrom,strand,span_s,span_e,exons]
        else:
            # intron chain = junctions
            juncs=tuple((exons[i][1], exons[i+1][0]) for i in range(len(exons)-1))
            key=(chrom,strand,juncs)
            if key in seen_here: continue
            seen_here.add(key)
            if key in chains:
                chains[key][0]+=1
                if (span_e-span_s) > (chains[key][4]-chains[key][3]):
                    chains[key][3]=span_s; chains[key][4]=span_e; chains[key][5]=exons
            else:
                chains[key]=[1,chrom,strand,span_s,span_e,exons]
    if (fi+1)%100==0:
        sys.stderr.write("  %d files, %d chains, %d mono\n"%(fi+1,len(chains),len(mono))); sys.stderr.flush()

sys.stderr.write("total: %d multi-exon chains, %d mono loci\n"%(len(chains),len(mono))); sys.stderr.flush()

def write_gtf(K, path):
    ntx=0; ng=0
    with open(path,"w") as out:
        gi=0
        for key,val in chains.items():
            cnt,chrom,strand,s,e,exons=val
            if cnt<K: continue
            gi+=1; ntx+=1
            tid="IC%08d"%gi; gid="ICG%08d"%gi
            out.write(f'{chrom}\tmerge\ttranscript\t{s}\t{e}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}"; n_runs "{cnt}";\n')
            for (es,ee) in exons:
                out.write(f'{chrom}\tmerge\texon\t{es}\t{ee}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}"; n_runs "{cnt}";\n')
        for key,val in mono.items():
            cnt,chrom,strand,s,e,exons=val
            if cnt<K: continue
            gi+=1; ntx+=1
            tid="ICM%08d"%gi; gid="ICMG%08d"%gi
            out.write(f'{chrom}\tmerge\ttranscript\t{s}\t{e}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}"; n_runs "{cnt}";\n')
            out.write(f'{chrom}\tmerge\texon\t{s}\t{e}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}"; n_runs "{cnt}";\n')
    return ntx

stats=[]
for K in Ks:
    p=f"{out_prefix}_k{K}.gtf"
    n=write_gtf(K,p)
    multi=sum(1 for v in chains.values() if v[0]>=K)
    mon=sum(1 for v in mono.values() if v[0]>=K)
    stats.append((K,n,multi,mon))
    sys.stderr.write(f"K={K}: {n} transcripts ({multi} multi-exon, {mon} mono)\n"); sys.stderr.flush()

with open(f"{out_prefix}_occurrence_stats.tsv","w") as st:
    st.write("K\ttotal_tx\tmulti_exon\tmono_exon\n")
    for K,n,multi,mon in stats:
        st.write(f"{K}\t{n}\t{multi}\t{mon}\n")
print("DONE")
