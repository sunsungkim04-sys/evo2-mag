#!/bin/bash
# D6331 chimera labeling (발전.md 방식 A): contig→reference minimap2 → species majority vote
# CAMI2 parity: true_chimera = (bin의 contig들이 ≥2 distinct species). E.coli 5 strain→species 합침.
set -eo pipefail

D=~/evo2-mag/results/D6331_mmlong2
REFDIR=~/evo2-mag/data/D6331/D6331.refseq/genomes
OUT=~/evo2-mag/results/D6331_label
MM2=~/miniforge3/envs/mra-ecoli/bin/minimap2
mkdir -p "$OUT"

ASM="$D/results/D6331_mmlong2_assembly.fasta"
CONTIGS_TSV="$D/results/D6331_mmlong2_contigs.tsv"

echo "=== [1] reference 합치기 + species 맵 (E.coli 5→1) ==="
REF_ALL="$OUT/refs_all.fasta"
: > "$REF_ALL"
: > "$OUT/refseq2species.tsv"
for fa in "$REFDIR"/*.fasta; do
    base=$(basename "$fa" .fasta)
    # species 라벨: E.coli 5 strain은 Escherichia_coli로 합침, 나머지는 파일명(typo도 그대로 키로)
    case "$base" in
        Escherichia_coli_*) sp="Escherichia_coli" ;;
        Candida_albican)    sp="Candida_albicans" ;;
        *)                  sp="$base" ;;
    esac
    # 각 ref contig 헤더 → species 기록, 헤더에 species 태그 prefix 부여(중복 헤더 충돌 방지)
    awk -v sp="$sp" -v base="$base" '/^>/{hdr=substr($1,2); print base"|"hdr"\t"sp >> "'"$OUT/refseq2species.tsv"'"; print ">"base"|"hdr; next}{print}' "$fa" >> "$REF_ALL"
done
echo "  refs: $(grep -c '>' $REF_ALL) sequences, species: $(cut -f2 $OUT/refseq2species.tsv | sort -u | wc -l)종"
cut -f2 "$OUT/refseq2species.tsv" | sort -u

echo "=== [2] minimap2 정렬 (D6331 contigs vs refs, asm20) ==="
PAF="$OUT/contigs_vs_refs.paf"
"$MM2" -x asm20 -t 24 --secondary=no "$REF_ALL" "$ASM" > "$PAF" 2>"$OUT/minimap2.log"
echo "  PAF rows: $(wc -l < $PAF)"

echo "=== [3] per-contig dominant species + [4] bin chimera label ==="
python3 - <<'PY'
import os, re
from collections import defaultdict, Counter

OUT=os.path.expanduser("~/evo2-mag/results/D6331_label")
D=os.path.expanduser("~/evo2-mag/results/D6331_mmlong2")
PAF=f"{OUT}/contigs_vs_refs.paf"
CONTIGS_TSV=f"{D}/results/D6331_mmlong2_contigs.tsv"

# refseq header(base|hdr) → species
ref2sp={}
with open(f"{OUT}/refseq2species.tsv") as f:
    for line in f:
        h,sp=line.rstrip("\n").split("\t"); ref2sp[h]=sp

# PAF: query=col0, qlen=col1, target=col5, alnblock matchlen=col10 (number of matching bases incl), block len col10?
# PAF cols (0-idx): 0 qname,1 qlen,2 qstart,3 qend,4 strand,5 tname,6 tlen,7 tstart,8 tend,9 nmatch,10 alnlen,11 mapq
contig_sp_bp=defaultdict(lambda: defaultdict(int))  # contig -> species -> aligned bp (nmatch)
contig_qlen={}
with open(PAF) as f:
    for line in f:
        p=line.rstrip("\n").split("\t")
        q=p[0]; qlen=int(p[1]); t=p[5]; nmatch=int(p[9])
        sp=ref2sp.get(t)
        if sp is None: continue
        contig_sp_bp[q][sp]+=nmatch
        contig_qlen[q]=qlen

# per-contig dominant species (majority by matched bp)
contig2sp={}
contig_multi={}  # contig -> set of species with >=10% of qlen aligned (chimeric-contig 보너스)
for c,spd in contig_sp_bp.items():
    dom=max(spd.items(), key=lambda x:x[1])[0]
    contig2sp[c]=dom
    ql=contig_qlen[c]
    multi={s for s,bp in spd.items() if ql>0 and bp/ql>=0.10}
    contig_multi[c]=multi

# gold standard 출력 (CAMI biobox: contig -> species)
with open(f"{OUT}/D6331_gold_standard.tsv","w") as o:
    o.write("@@SEQUENCEID\tBINID\n")
    for c in sorted(contig2sp):
        o.write(f"{c}\t{contig2sp[c]}\n")

# contig -> bin (from _contigs.tsv: col0 contig, col8 bin)
bin_contigs=defaultdict(list)
with open(CONTIGS_TSV) as f:
    hdr=f.readline().rstrip("\n").split("\t")
    bi=hdr.index("bin"); ci=hdr.index("contig")
    for line in f:
        p=line.rstrip("\n").split("\t")
        b=p[bi]
        if b and b not in ("NA","",""): bin_contigs[b].append(p[ci])

# bin chimera label (CAMI2 parity: distinct dominant-species >=2)
rows=[]
n_chim=0
for b,cs in sorted(bin_contigs.items()):
    sps=set(); n_mapped=0
    multi_union=set()
    for c in cs:
        s=contig2sp.get(c)
        if s is not None:
            sps.add(s); n_mapped+=1
            multi_union|=contig_multi.get(c,set())
    true_chim = len(sps)>=2
    if true_chim: n_chim+=1
    rows.append((b,len(cs),n_mapped,len(sps),";".join(sorted(sps)) if sps else "NA",
                 "YES" if true_chim else "no", len(multi_union)>=2))

with open(f"{OUT}/D6331_bin_chimera_labels.tsv","w") as o:
    o.write("bin\tn_contigs\tn_mapped\tn_species\tspecies\ttrue_chimera\tcontig_level_multi\n")
    for r in rows:
        o.write("\t".join(map(str,r))+"\n")

# 요약
n_bins=len(bin_contigs)
print(f"총 bin: {n_bins}, contig 매핑: {len(contig2sp)}/{sum(1 for _ in open(CONTIGS_TSV))-1}")
print(f"★ true chimera bins (≥2 species): {n_chim}/{n_bins}")
print(f"{'bin':28s} {'nctg':>4s} {'nmap':>4s} {'nsp':>3s} {'chim':>4s}  species")
for b,nc,nm,ns,sp,ch,cm in rows:
    print(f"{b:28s} {nc:4d} {nm:4d} {ns:3d} {ch:>4s}  {sp}")
PY
echo "=== 라벨링 완료: $OUT/D6331_bin_chimera_labels.tsv ==="
