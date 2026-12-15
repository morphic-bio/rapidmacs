#!/bin/bash
# Download the smaller inputs of the benchmark, and make the files that were derived from them.
#
# Usage: fetch_inputs.sh DIR [SET...]
#
#   SET            downloads                                    lines of the records that it serves
#   se             ENCFF453EJM.bam (0.7 GB, ENCODE)             se/set_ENCFF453EJM, se/bedset_ENCFF453EJM
#   chip           ENCFF686KKV.bam, ENCFF181CXT.bam             pe/chip_small, bedpe/chip, bedpe/chip_t,
#                  (1.4 and 4.8 GB, ENCODE)                     bedpe/chip_bgz
#   atac           ENCFF646NWY.bam (2.8 GB, ENCODE)             pe/atac_small, bedpe/atac, cs/encode_atac,
#                                                               cs/encode_atac_bdg
#   pbmc           pbmc_unsorted_3k_atac_fragments.tsv.gz       pe/frag_small, cs/archr_pbmc
#                  (0.5 GB, 10x Genomics)
#
# Without a SET: se chip atac pbmc. A file that is in DIR with the right MD5 sum is not downloaded or made again.
# Every downloaded file is checked against its size and MD5 sum; every derived file against the MD5 sum of the
# file that the paper's runs read. The derived files take about 5 GB more.
#
# The inputs that are our own alignments of public reads are made by make_alignments.sh.
#
# Needs: curl, the GNU core utilities and grep, samtools, bedtools (se), bgzip (chip), awk.
# The derived files were made with samtools 1.13 and bedtools 2.30.0.
set -euo pipefail
export LC_ALL=C

[ $# -ge 1 ] || { sed -n '2,22p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
dir=$1; shift
sets=("$@"); [ ${#sets[@]} -gt 0 ] || sets=(se chip atac pbmc)
mkdir -p "$dir"; cd "$dir"
differ=0

need() { for t in "$@"; do command -v "$t" > /dev/null || { echo "$t is not on the PATH" >&2; exit 1; }; done; }
sum() { md5sum "$1" | cut -c1-32; }
have() { [ -s "$1" ] && [ "$(sum "$1")" = "$2" ]; }      # FILE MD5

# Is FILE, which has its full size, the file with this MD5 sum? If it is not, look in it for error messages of the
# server and download those places again: ENA's server can write such a message (about 200 bytes that begin with
# "<Error><Code>") in place of data, in a response that is otherwise whole.
mended() {                                               # FILE URL BYTES MD5
    local at a b round
    for round in 1 2 3; do
        [ "$(sum "$1")" != "$4" ] || return 0
        at=$(grep -a -b -o -F '<Error><Code>' "$1" | cut -d: -f1) || true
        [ -n "$at" ] || return 1
        for a in $at; do
            a=$(( a > 65536 ? a - 65536 : 0 )); b=$(( a + 262143 < $3 ? a + 262143 : $3 - 1 ))
            echo "$1: an error message of the server at byte $a; downloading 256 KiB again" >&2
            if curl -fsSL -r "$a-$b" -o "$1.mend" "$2" && [ "$(stat -c %s "$1.mend")" = $(( b - a + 1 )) ]; then
                dd if="$1.mend" of="$1" bs=1M seek="$a" oflag=seek_bytes conv=notrunc status=none
            fi
            rm -f "$1.mend"
        done
    done
    [ "$(sum "$1")" = "$4" ]
}

fetch() {                                                # FILE URL BYTES MD5
    if have "$1" "$4"; then echo "$1: present"; return; fi
    # An unfinished download is continued, and so is one that the server breaks off, for as long as it gains
    # bytes: five attempts in a row without a gain end it. Every continuation starts 1 MiB before the end of what
    # is there, in case a response that broke off ended with something other than data. A download that has its
    # full size and is not the file, and cannot be mended, is made again.
    if [ -e "$1.part" ] && [ "$(stat -c %s "$1.part")" -ge "$3" ]; then
        [ "$(stat -c %s "$1.part")" = "$3" ] && mended "$1.part" "$2" "$3" "$4" || rm -f "$1.part"
    fi
    if [ ! -e "$1.part" ] || [ "$(stat -c %s "$1.part")" -lt "$3" ]; then
        echo "$1: downloading"
        local idle=0 before now
        while :; do
            now=$(stat -c %s "$1.part" 2> /dev/null || echo 0)
            before=$(( now > 1048576 ? now - 1048576 : 0 ))
            [ "$now" = 0 ] || truncate -s "$before" "$1.part"
            curl -fL -C - -o "$1.part" "$2" && break
            now=$(stat -c %s "$1.part" 2> /dev/null || echo 0)
            if [ "$now" -gt $((before + 1048576)) ]; then idle=0; else idle=$((idle + 1)); fi
            [ "$idle" -lt 5 ] || { echo "$1: the download failed" >&2; exit 1; }
            echo "$1: broken off at $now of $3 bytes; continuing" >&2; sleep 10
        done
        [ "$(stat -c %s "$1.part")" = "$3" ] || { echo "$1: $(stat -c %s "$1.part") bytes, expected $3" >&2; exit 1; }
        mended "$1.part" "$2" "$3" "$4" || { echo "$1: MD5 sum is not $4" >&2; rm -f "$1.part"; exit 1; }
    fi
    mv "$1.part" "$1"
}
encode() { fetch "$1.bam" "https://www.encodeproject.org/files/$1/@@download/$1.bam" "$2" "$3"; }

made() {                                                 # FILE MD5: after FILE.part was written
    mv "$1.part" "$1"
    if [ "$(sum "$1")" = "$2" ]; then echo "$1: made, the file of the paper's runs"
    else echo "$1: made, but its MD5 sum is not the $2 of the paper's runs" >&2; differ=1; fi
}
index() { [ -s "$1.bai" ] || samtools index -@ 4 "$1"; }

# The fragments of a paired-end BAM file as BEDPE: properly paired, mapped, primary, passing quality control, not
# duplicates; one line for each pair, from the mate with the positive template length.
pairs() { samtools view -@ 4 -f 3 -F 2828 "$@" | awk 'BEGIN{OFS="\t"} $9>0{print $3,$4-1,$4-1+$9}'; }
bedpe() { have "$2" "$3" || { pairs "$1" > "$2.part"; made "$2" "$3"; }; }      # BAM BEDPE MD5

for s in "${sets[@]}"; do
    case $s in
    se)
        need curl md5sum truncate grep dd bedtools
        encode ENCFF453EJM 746711189 0e1a42cade8de2eeb8e31eb9e9225dd6       # no index: the runs read it without one
        have ENCFF453EJM.bed c4bd9e490225a6a7aa5d4c1ca016e0d2 || {
            bedtools bamtobed -i ENCFF453EJM.bam > ENCFF453EJM.bed.part
            made ENCFF453EJM.bed c4bd9e490225a6a7aa5d4c1ca016e0d2; }
        ;;
    chip)
        need curl md5sum truncate grep dd samtools bgzip awk
        encode ENCFF686KKV 1374732192 bedc2707c0be9f6d61c09edf811d655e; index ENCFF686KKV.bam
        encode ENCFF181CXT 4804121478 ffec8961e15783bafb161fb7ab534568; index ENCFF181CXT.bam
        bedpe ENCFF686KKV.bam chip.t.bedpe 17ea7f104b003d373311955205333954
        bedpe ENCFF181CXT.bam chip.c.bedpe 72bef388b1daef9c3ef9db7164bfeb93
        for x in t c; do                # bgzip's bytes vary with its version; the content is that of the BEDPE file
            [ -s chip.$x.bedpe.gz ] || { bgzip -@ 8 -c chip.$x.bedpe > chip.$x.bedpe.gz.part
                                         mv chip.$x.bedpe.gz.part chip.$x.bedpe.gz; echo "chip.$x.bedpe.gz: made"; }
        done
        ;;
    atac)
        need curl md5sum truncate grep dd samtools awk sort
        encode ENCFF646NWY 2828953464 63f2d76a79216d623872f66653ec0d41; index ENCFF646NWY.bam
        bedpe ENCFF646NWY.bam atac.t.bedpe ed1bf598b2abf9e1ad6fcae739322a10
        # Both read ends of each fragment as single-end tags of 100 nt (the reads are 100 nt), the form of the
        # tagAlign file that the ENCODE ATAC-seq pipeline gives to MACS2, without the Tn5 shift. Sorted by position
        # within each chromosome, chromosomes in the order of the BAM file.
        have ENCFF646NWY.tags.bed d75bed6b719d54ed44c4c8775289c8df || {
            awk 'BEGIN{OFS="\t"}{if(!($1 in c))c[$1]=++n; a=$2+100; if(a>$3)a=$3; b=$3-100; if(b<$2)b=$2;
                 print c[$1],$1,$2,a,"N",1000,"+"; print c[$1],$1,b,$3,"N",1000,"-"}' atac.t.bedpe \
                | sort -k1,1n -k3,3n -k4,4n -S 4G -T . | cut -f2- > ENCFF646NWY.tags.bed.part
            made ENCFF646NWY.tags.bed d75bed6b719d54ed44c4c8775289c8df; }
        ;;
    pbmc)
        need curl md5sum truncate grep dd awk sort gzip
        fetch pbmc_unsorted_3k_atac_fragments.tsv.gz \
            https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_3k/pbmc_unsorted_3k_atac_fragments.tsv.gz \
            537308082 5737fbfcb85d5ebf4dab234a1592e740
        # The two ends of each fragment of chromosomes 1 to 3 as 1-bp tags, the form of the insertion BED that ArchR
        # gives to MACS2. Sorted by position within each chromosome.
        have pbmc_chr1-3.ends.bed 28c8edcd0cc5c2838d04d31c883c1d50 || {
            gzip -dc pbmc_unsorted_3k_atac_fragments.tsv.gz \
                | awk 'BEGIN{OFS="\t"; c["chr1"]=1;c["chr2"]=2;c["chr3"]=3} /^#/{next}
                       ($1 in c){print c[$1],$1,$2,$2+1,"r",0,"+"; print c[$1],$1,($3>0?$3-1:0),$3,"r",0,"-"}' \
                | sort -k1,1n -k3,3n -k4,4n -S 4G -T . | cut -f2- > pbmc_chr1-3.ends.bed.part
            made pbmc_chr1-3.ends.bed 28c8edcd0cc5c2838d04d31c883c1d50; }
        ;;
    *)
        echo "unknown set: $s (se, chip, atac, pbmc); make_alignments.sh has cutrun, atac-chromap and tc71" >&2; exit 2
        ;;
    esac
done
[ $differ = 0 ] && echo "done: $dir" || { echo "done, with derived files that are not those of the paper's runs: $dir" >&2; exit 3; }
