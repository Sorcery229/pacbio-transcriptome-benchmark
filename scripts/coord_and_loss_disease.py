#!/usr/bin/env python3
"""
Answers Alla's two questions, computed from intron chains:

 A) Coordinate accuracy of de novo StringTie vs reference-guided:
    - splice-junction accuracy: exact / slightly-off (<=10 bp) / novel  vs GENCODE
    - transcript start(5')/end(3') offset for FSM transcripts (chain == a reference chain)

 B) Novel multi-sample isoforms lost by guided mode:
    - novel (not-in-reference) intron chains supported in >=2 runs (occurrence K>=2)
    - how many of those are ABSENT from the reference-guided merge (i.e. lost)
"""
import sys, gzip, json
from collections import defaultdict

REF   = "/alina-data1/gboldirev1/pacbio_healthy/ref/gencode.v46.primary_assembly.annotation.gtf"
DENOVO= "merged/merged_denovo_default.gtf"
GUIDED= "merged/merged_guided_default.gtf"
K2    = "merged/merged_occurrence_k2.gtf"
NEAR  = 10   # bp window for "slightly off" junctions

def op(p):
    return gzip.open(p,"rt") if p.endswith(".gz") else open(p)

def parse_transcripts(path):
    """yield (chrom, strand, tid, [ (exon_start,exon_end), ... ]) grouped by transcript, streaming."""
    chrom=strand=tid=None; exons=[]
    with op(path) as fh:
        for line in fh:
            if line[0]=="#": continue
            f=line.split("\t")
            if len(f)<9: continue
            if f[2]!="exon": continue
            attr=f[8]
            i=attr.find('transcript_id "')
            if i<0: continue
            j=attr.find('"', i+15)
            t=attr[i+15:j]
            if t!=tid:
                if tid is not None and exons:
                    yield chrom,strand,tid,exons
                tid=t; chrom=f[0]; strand=f[6]; exons=[]
            exons.append((int(f[3]), int(f[4])))
    if tid is not None and exons:
        yield chrom,strand,tid,exons

def introns_of(exons):
    exons=sorted(exons)
    return tuple((exons[i][1], exons[i+1][0]) for i in range(len(exons)-1))

def chain_key(chrom,strand,exons):
    ins=introns_of(exons)
    return (chrom,strand,ins), ins

# ---------- build reference ----------
ref_junctions=set()
ref_chain_ends=defaultdict(list)
nref=0
for chrom,strand,tid,exons in parse_transcripts(REF):
    if len(exons)<2: continue
    ck, ins = chain_key(chrom,strand,exons)
    es=sorted(exons)
    ref_chain_ends[ck].append((es[0][0], es[-1][1]))
    for d,a in ins:
        ref_junctions.add((chrom,strand,d,a))
    nref+=1
ref_chain_set=set(ref_chain_ends.keys())
sys.stderr.write(f"ref: {nref} multiexon tx, {len(ref_chain_set)} chains, {len(ref_junctions)} junctions\n")

def near_hit(chrom,strand,d,a):
    for dd in range(-NEAR,NEAR+1):
        for da in range(-NEAR,NEAR+1):
            if (chrom,strand,d+dd,a+da) in ref_junctions:
                return True
    return False

def q(v,p):
    if not v: return None
    v=sorted(v); i=min(len(v)-1, int(p/100.0*len(v)))
    return v[i]

def analyze_coords(path,label):
    jn_exact=jn_near=jn_novel=0
    seen_j=set()
    fsm_n=0; off5=[]; off3=[]
    for chrom,strand,tid,exons in parse_transcripts(path):
        if len(exons)<2: continue
        ck, ins = chain_key(chrom,strand,exons)
        es=sorted(exons)
        for d,a in ins:
            key=(chrom,strand,d,a)
            if key in seen_j: continue
            seen_j.add(key)
            if key in ref_junctions: jn_exact+=1
            elif near_hit(chrom,strand,d,a): jn_near+=1
            else: jn_novel+=1
        if ck in ref_chain_set:
            fsm_n+=1
            ts,te=es[0][0], es[-1][1]
            best5=best3=None
            for rts,rte in ref_chain_ends[ck]:
                if strand=="+":
                    d5=abs(ts-rts); d3=abs(te-rte)
                else:
                    d5=abs(te-rte); d3=abs(ts-rts)
                best5 = d5 if best5 is None else min(best5,d5)
                best3 = d3 if best3 is None else min(best3,d3)
            off5.append(best5); off3.append(best3)
    def pct(x,tot): return round(100.0*x/tot,2) if tot else 0.0
    tot=jn_exact+jn_near+jn_novel
    res=dict(label=label, distinct_junctions=tot,
             jn_exact=jn_exact, jn_near=jn_near, jn_novel=jn_novel,
             jn_exact_pct=pct(jn_exact,tot), jn_near_pct=pct(jn_near,tot), jn_novel_pct=pct(jn_novel,tot),
             fsm_transcripts=fsm_n,
             off5_median=q(off5,50), off5_p90=q(off5,90), off5_mean=round(sum(off5)/len(off5),2) if off5 else None,
             off3_median=q(off3,50), off3_p90=q(off3,90), off3_mean=round(sum(off3)/len(off3),2) if off3 else None,
             off5_exact_pct=pct(sum(1 for x in off5 if x==0),len(off5)) if off5 else None,
             off3_exact_pct=pct(sum(1 for x in off3 if x==0),len(off3)) if off3 else None,
             off5_within10_pct=pct(sum(1 for x in off5 if x<=10),len(off5)) if off5 else None,
             off3_within10_pct=pct(sum(1 for x in off3 if x<=10),len(off3)) if off3 else None)
    sys.stderr.write(f"done {label}\n")
    return res

resA=[analyze_coords(DENOVO,"stringtie_denovo"), analyze_coords(GUIDED,"stringtie_guided")]

# ---------- B ----------
guided_chains=set()
for chrom,strand,tid,exons in parse_transcripts(GUIDED):
    if len(exons)<2: continue
    ck,_=chain_key(chrom,strand,exons); guided_chains.add(ck)
sys.stderr.write(f"guided chains: {len(guided_chains)}\n")

k2_total=k2_novel=0; novel_in_guided=0; novel_lost=0
for chrom,strand,tid,exons in parse_transcripts(K2):
    if len(exons)<2: continue
    ck,_=chain_key(chrom,strand,exons)
    k2_total+=1
    if ck in ref_chain_set: continue
    k2_novel+=1
    if ck in guided_chains: novel_in_guided+=1
    else: novel_lost+=1

resB=dict(k2_multiexon=k2_total, k2_novel_chains=k2_novel,
          novel_recovered_by_guided=novel_in_guided, novel_lost_by_guided=novel_lost,
          novel_lost_pct=round(100.0*novel_lost/k2_novel,2) if k2_novel else None,
          guided_chains_total=len(guided_chains))

out=dict(coord_accuracy=resA, novel_loss=resB, ref_chains=len(ref_chain_set), ref_junctions=len(ref_junctions))
json.dump(out, open("coord_loss_results.json","w"), indent=2)
sys.stderr.write("ALL DONE\n")
print(json.dumps(out, indent=2))
