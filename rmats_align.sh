#!/bin/bash
# Remakes one of the three rMATS tables used to compare our splicing measure with the standard one (rmats_compare.py, block c16):
# it reads the reads from ENA, aligns them with STAR 2.7.11b to the GRCh38 genome with the GENCODE v44 annotation, and runs rMATS 4.3.0.
# Same steps and same parameters as the measurement made on 29/11/2026 on Linux machines.
# It runs on Linux (also WSL). It needs about 60 GB of memory for the STAR index and about 100 GB of disk.
# If STAR and rmats.py are missing, it installs them with micromamba (bioconda) inside the work folder.
# usage: bash rmats_align.sh <list.tsv> <read length> <name> [pairs per sample] [processes] [work folder]
#        list.tsv: side <TAB> run <TAB> address of reads 1 <TAB> address of reads 2 (side = perdita, that is loss, or controllo, that is control)
#        bash rmats_align.sh rmats/list_ewing.tsv 101 ewing     (A673/ASP14, reads of 101 bases)
#        bash rmats_align.sh rmats/list_ber.tsv 51 ber          (BER-DSRCT, reads of 51 bases)
#        bash rmats_align.sh rmats/list_jn.tsv 51 jn            (JN-DSRCT-1, reads of 51 bases)
# Output: rmats/<name>_SE.MATS.JCEC.txt.gz (it replaces the stored table). The first <pairs per sample> read pairs are read
# (20 million, as in the stored measurement).
# If the read files are already in dati/reads/ (data list, group rmats), those copies are read instead of downloading them.
set -euo pipefail
RADICE=$(cd "$(dirname "$0")" && pwd)
LISTA=$(realpath "$1"); RL=$2; NOME=$3; NP=${4:-20000000}; T=${5:-8}; W=$(realpath -m "${6:-$RADICE/rmats/lavoro}")
DATI=${FMS_DATI:-$RADICE/dati/}
leggi() { f="$DATI/reads/$(basename "$1")"; if [ -f "$f" ]; then zcat "$f"; else curl -sL "https://$1" | zcat; fi; }
mkdir -p "$W"; cd "$W"
if ! command -v STAR >/dev/null || ! command -v rmats.py >/dev/null; then
  if [ ! -x mm/bin/micromamba ]; then mkdir -p mm/bin; curl -Ls https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 -o mm/bin/micromamba; chmod +x mm/bin/micromamba; fi
  export MAMBA_ROOT_PREFIX="$W/mm/root"
  [ -d mm/root/envs/r ] || mm/bin/micromamba create -y -q -n r -c conda-forge -c bioconda star=2.7.11b rmats=4.3.0 samtools
  eval "$(mm/bin/micromamba shell hook -s bash)"; micromamba activate r
fi
STAR --version; rmats.py --version
G=ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44
[ -f g.fa ] || (curl -sL $G/GRCh38.primary_assembly.genome.fa.gz | gunzip > g.fa)
[ -f g.gtf ] || (curl -sL $G/gencode.v44.primary_assembly.annotation.gtf.gz | gunzip > g.gtf)
# the index depends on the read length (sjdbOverhang = length - 1): one folder per length
IDX=idx_$RL
[ -f $IDX/SA ] || STAR --runMode genomeGenerate --runThreadN $T --genomeDir $IDX --genomeFastaFiles g.fa --sjdbGTFfile g.gtf --sjdbOverhang $((RL-1)) --limitGenomeGenerateRAM 55000000000
mkdir -p $NOME; cd $NOME; : > b_perdita.txt; : > b_controllo.txt
while IFS=$'\t' read -r lato run u1 u2; do
  [ -n "$run" ] || continue
  if [ ! -f $run.bam ]; then
    (leggi "$u1" 2>/dev/null | head -n $((NP*4)) > ${run}_1.fq || true) & (leggi "$u2" 2>/dev/null | head -n $((NP*4)) > ${run}_2.fq || true) & wait
    STAR --runThreadN $T --genomeDir ../$IDX --readFilesIn ${run}_1.fq ${run}_2.fq --outSAMtype BAM SortedByCoordinate --outFileNamePrefix ${run}. --outSAMstrandField intronMotif --limitBAMsortRAM 20000000000 --outSAMattributes NH HI AS nM
    mv ${run}.Aligned.sortedByCoord.out.bam $run.bam; rm -f ${run}_1.fq ${run}_2.fq; grep -E "Uniquely mapped reads %|Number of input reads" ${run}.Log.final.out
  fi
  echo -n "$PWD/$run.bam," >> b_$lato.txt; echo "aligned $run"
done < "$LISTA"
sed -i 's/,$//' b_perdita.txt b_controllo.txt
rmats.py --b1 b_perdita.txt --b2 b_controllo.txt --gtf ../g.gtf -t paired --readLength $RL --variable-read-length --nthread $T --od out --tmp tmp
gzip -c out/SE.MATS.JCEC.txt > "$RADICE/rmats/${NOME}_SE.MATS.JCEC.txt.gz"
echo "written rmats/${NOME}_SE.MATS.JCEC.txt.gz"
