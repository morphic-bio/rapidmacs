#!/bin/bash
# Make the inputs of the benchmark that are our own alignments, and the two BEDPE files made from them, from the
# public reads. The work is done in a container: the host needs Docker only.
#
# Usage: make_alignments.sh [OPTION...] DIR [SET...]
#
#   SET            reads                                       makes                              lines of the records
#   cutrun         GEO series GSE172236: runs SRR14255054      SRR14255054.bam, SRR14255053.bam,  pe/cutrun_small, bedpe/cutrun
#                  (CTCF) and SRR14255053 (IgG); 3.8 GB, ENA   cutrun.t.bedpe, cutrun.c.bedpe
#   atac-chromap   ENCODE experiment ENCSR095QNB: ENCFF196VAZ  ENCSR095QNB.chromap.sorted.bam     pe/atac_small_chromap
#                  and ENCFF195FRB; 4.2 GB, ENCODE
#   tc71           GEO series GSE144685: runs SRR11006202 and  SRR11006202.bam, SRR11006203.bam,  pe/cutrun_tc71_ewsfli
#                  SRR11006203 (EWS/FLI), SRR11006208 and      SRR11006208.bam, SRR11006209.bam
#                  SRR11006209 (control); 56 GB, ENA
#
# Without a SET: cutrun atac-chromap. The files go to DIR, with their indexes, where run_benchmark.py --inputs DIR
# and fetch_inputs.sh DIR have theirs.
#
#   --reference FASTA   align to this reference and not to the one that the script makes
#   --index FILE        the Chromap index of FASTA; without it the index is made in DIR/reference
#   --threads N         threads of Chromap (default: all processors)
#   --keep-reads        keep the reads of a run when its alignment has passed its check
#   --image NAME        the image (default: rapidmacs-alignments:chromap-suite-1.2.1, which is built from the
#                       recipe in alignments/ when it is not there: Chromap Suite 1.2.1 and samtools 1.13, x86-64)
#
# Without --reference the script makes one in DIR/reference (15 GB): the primary assembly of GRCh38 from Ensembl
# (release 98) with the sequence names chr1 to chr22, chrX, chrY and chrM, the other sequences keeping their names,
# and its Chromap index. Aligned to it, the reads give the alignment records of the files of the paper's runs.
#
# Every downloaded file is checked against its size and MD5 sum. Every alignment is checked against the alignment
# records of the file that the paper's runs read, by the MD5 sum of the output of samtools view: the header is
# left out, because it holds the command line with its paths. The two BEDPE files are checked against the MD5
# sums of the files of the paper's runs. A file that is in DIR and passes its check is not made again. With
# another reference the files are made all the same, and the script says that they are not those of the paper's
# runs. The reads of a run are removed when its alignment has passed. The log of each run of Chromap, with its
# time and memory, stays in DIR/logs.
set -euo pipefail
export LC_ALL=C

if [ "${1:-}" != --inside ]; then                        # on the host: build the image, start the container
    usage() { sed -n '2,36p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
    image=rapidmacs-alignments:chromap-suite-1.2.1
    reference=; index=; threads=; keep=
    while [ $# -gt 0 ]; do
        case $1 in
        --reference) reference=${2:?--reference needs a file}; shift 2 ;;
        --index) index=${2:?--index needs a file}; shift 2 ;;
        --threads) threads=${2:?--threads needs a number}; shift 2 ;;
        --keep-reads) keep=1; shift ;;
        --image) image=${2:?--image needs a name}; shift 2 ;;
        -h | --help) usage ;;
        --*) echo "unknown option: $1" >&2; exit 2 ;;
        *) break ;;
        esac
    done
    [ $# -ge 1 ] || usage
    here=$(cd "$(dirname "$0")" && pwd)
    command -v docker > /dev/null || { echo "docker is not on the PATH" >&2; exit 1; }
    own=()
    if [ -n "$index" ] && [ -z "$reference" ]; then echo "--index needs --reference" >&2; exit 2; fi
    for f in "$reference" "$index"; do [ -z "$f" ] || [ -s "$f" ] || { echo "$f is not a file" >&2; exit 1; }; done
    dir=$1; shift
    mkdir -p "$dir"; dir=$(cd "$dir" && pwd)
    [ -z "$reference" ] || own+=(-v "$(realpath "$reference")":/reference/genome.fa:ro -e REF=/reference/genome.fa)
    [ -z "$index" ] || own+=(-v "$(realpath "$index")":/reference/genome.index:ro -e IDX=/reference/genome.index)
    docker image inspect "$image" > /dev/null 2>&1 || docker build -t "$image" "$here/alignments"
    exec docker run --rm --init -u "$(id -u):$(id -g)" -e HOME=/tmp -e THREADS="$threads" -e KEEP_READS="$keep" \
        ${own[@]+"${own[@]}"} -v "$dir":/data -v "$here/make_alignments.sh":/opt/bench/make_alignments.sh:ro -w /data \
        "$image" bash /opt/bench/make_alignments.sh --inside "$@"
fi

shift                                                    # in the container, in DIR
cd /data
sets=("$@"); [ ${#sets[@]} -gt 0 ] || sets=(cutrun atac-chromap)
threads=${THREADS:-$(nproc)}
refsum=46c8022ace600b277a05a94b0cb2f4fa                  # MD5 sum of the reference that the script makes
ref=${REF:-reference/genome.fa}
idx=${IDX:-reference/genome.index}
ready=
differ=0
mkdir -p reads logs work

sum() { md5sum "$1" | cut -c1-32; }
have() { [ -s "$1" ] && [ "$(sum "$1")" = "$2" ]; }      # FILE MD5
records() { samtools view -@ 4 "$1" | md5sum | cut -c1-32; }
aligned() { [ -s "$1" ] && [ "$(records "$1")" = "$2" ]; }                # BAM MD5 of the records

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
# ENA's copy of one file of reads; sizes and MD5 sums as ENA lists them.
ena() { local r=${1%_*}; fetch "reads/$1.fastq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/${r:0:6}/0${r: -2}/$r/$1.fastq.gz" "$2" "$3"; }
encode() { fetch "reads/$1.fastq.gz" "https://www.encodeproject.org/files/$1/@@download/$1.fastq.gz" "$2" "$3"; }

# A command of Chromap with its log, time and memory in logs/NAME.log and logs/NAME.time.
run() { /usr/bin/time -v -o "logs/$1.time" "${@:2}" > "logs/$1.log" 2>&1 || { tail -n 5 "logs/$1.log" >&2; echo "$1: Chromap failed" >&2; exit 1; }; }

# The reference and its index, once, before the first alignment.
reference() {
    [ -z "$ready" ] || return 0
    local gz=Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz m
    mkdir -p reference
    if [ -n "${REF:-}" ]; then
        m=$(sum $ref)
        if [ "$m" = $refsum ]; then echo "reference: yours; it is the file that the script makes"
        else echo "reference: yours; it is not the file that the script makes (MD5 sum $m, not $refsum)"; fi
        if [ -z "${IDX:-}" ]; then                       # its index, made here and kept with the sum of its reference
            idx=reference/own.index
            if [ ! -s $idx ] || [ "$(cat $idx.of 2> /dev/null)" != "$m" ]; then
                echo "$idx: indexing"
                run index chromap -i -r $ref -o $idx.part
                mv $idx.part $idx; echo "$m" > $idx.of
            fi
        fi
    else
        if ! have $ref $refsum; then
            fetch reference/$gz https://ftp.ensembl.org/pub/release-98/fasta/homo_sapiens/dna/$gz \
                881211416 f58a039f83d8944ceb79cdd16cbda583
            gzip -dc reference/$gz | awk '/^>/ { n = substr($1, 2); m = n
                                                   if (n ~ /^([0-9]+|X|Y)$/) m = "chr" n; else if (n == "MT") m = "chrM"
                                                   print ">" m " " n; next } { print }' > $ref.part
            [ "$(sum $ref.part)" = $refsum ] || { echo "$ref: MD5 sum is not $refsum" >&2; exit 1; }
            mv $ref.part $ref; rm -f reference/$gz $idx
            echo "$ref: made"
        fi
        if [ ! -s $idx ]; then
            echo "$idx: indexing"
            run index chromap -i -r $ref -o $idx.part
            mv $idx.part $idx
        fi
    fi
    ready=1
}

placed() {                                               # BAM MD5 READS...: after work/BAM was written
    mv "work/$1" "$1"
    if [ -e "work/$1.bai" ]; then mv "work/$1.bai" "$1.bai"; else samtools index -@ 8 "$1"; fi
    rm -rf work; mkdir -p work
    if [ "$(records "$1")" = "$2" ]; then
        echo "$1: made, the alignment records of the file of the paper's runs"
        [ -n "${KEEP_READS:-}" ] || (cd reads && rm -f "${@:3}")
    else
        echo "$1: made, but its alignment records are not those of the file of the paper's runs" >&2; differ=1
    fi
}

# The fragments of a paired-end BAM file as BEDPE: properly paired, mapped, primary, passing quality control, not
# duplicates; one line for each pair, from the mate with the positive template length.
pairs() { samtools view -@ 4 -f 3 -F 2828 "$@" | awk 'BEGIN{OFS="\t"} $9>0{print $3,$4-1,$4-1+$9}'; }
bedpe() {                                                # BAM BEDPE MD5
    if have "$2" "$3"; then echo "$2: present"; return; fi
    pairs "$1" > "$2.part"; mv "$2.part" "$2"
    if [ "$(sum "$2")" = "$3" ]; then echo "$2: made, the file of the paper's runs"
    else echo "$2: made, but its MD5 sum is not the $3 of the paper's runs" >&2; differ=1; fi
}

# The pair of GSE172236: reads to SAM, sorted with samtools.
small() {                                                # RUN RECORDS BYTES_1 MD5_1 BYTES_2 MD5_2
    if aligned "$1.bam" "$2"; then
        echo "$1.bam: present"; [ -s "$1.bam.bai" ] || samtools index -@ 8 "$1.bam"; return
    fi
    ena "$1_1" "$3" "$4"; ena "$1_2" "$5" "$6"; reference
    echo "$1.bam: aligning"
    run "$1" chromap -x $idx -r $ref -1 "reads/$1_1.fastq.gz" -2 "reads/$1_2.fastq.gz" -e 8 -s 2 -f 500,1000 -l 2000 \
        -q 30 --min-read-length 30 --SAM -t "$threads" -o "work/$1.sam"
    samtools sort -@ 8 -T "work/$1.sort" -o "work/$1.bam" "work/$1.sam"
    placed "$1.bam" "$2" "$1_1.fastq.gz" "$1_2.fastq.gz"
}

# The runs of GSE144685: the same mapping options; Chromap sorts and indexes, with its mappings on the disk.
large() {                                                # RUN RECORDS BYTES_1 MD5_1 BYTES_2 MD5_2
    if aligned "$1.bam" "$2"; then echo "$1.bam: present"; return; fi
    ena "$1_1" "$3" "$4"; ena "$1_2" "$5" "$6"; reference
    echo "$1.bam: aligning"
    mkdir -p work/tmp
    run "$1" chromap -x $idx -r $ref -1 "reads/$1_1.fastq.gz" -2 "reads/$1_2.fastq.gz" -e 8 -s 2 -f 500,1000 -l 2000 \
        -q 30 --min-read-length 30 -t "$threads" --hts-threads 8 --low-mem --temp-dir work/tmp --BAM --sort-bam \
        --write-index -o "work/$1.bam"
    placed "$1.bam" "$2" "$1_1.fastq.gz" "$1_2.fastq.gz"
}

for s in "${sets[@]}"; do
    case $s in
    cutrun)
        small SRR14255054 b1fb468a398fa58b648b6d598b358d32 \
            1561701131 c3a10f1dbadba9e21bd2d6006d968bb2 1534160692 110e63a1298591f5cad84b942bcebb0a
        small SRR14255053 677c4c4ab712916763c72c72211ebef4 \
            351350967 ce1b6be737b06fc0fc54ad253cddf507 342912965 9b38a4c0a41d6ec7dcfb90ab83127ee5
        bedpe SRR14255054.bam cutrun.t.bedpe ed480780b2111837ea8d282b03c56b61
        bedpe SRR14255053.bam cutrun.c.bedpe 4efd9e3ce0a96d8ab16181d0ad85d16c
        ;;
    atac-chromap)
        # Chromap's preset for ATAC-seq, which removes duplicate fragments: the BAM file holds the two reads of
        # each fragment that is kept.
        b=ENCSR095QNB.chromap.sorted.bam
        if aligned $b 98eb31e62367e87650e01535c494560a; then echo "$b: present"
        else
            encode ENCFF196VAZ 1962873612 3909b5296a4f1aa5090274961463c3c0
            encode ENCFF195FRB 2205863307 e58702dfb804a94cfb29acfccf825f2f
            reference
            echo "$b: aligning"
            mkdir -p work/tmp
            run ENCSR095QNB chromap --preset atac -t "$threads" -x $idx -r $ref -1 reads/ENCFF196VAZ.fastq.gz \
                -2 reads/ENCFF195FRB.fastq.gz --BAM --sort-bam --write-index --hts-threads 4 --sort-bam-ram 20G \
                --atac-fragments work/fragments.tsv.gz --summary work/summary.tsv --temp-dir work/tmp -o work/$b
            placed $b 98eb31e62367e87650e01535c494560a ENCFF196VAZ.fastq.gz ENCFF195FRB.fastq.gz
        fi
        ;;
    tc71)
        large SRR11006202 6415b0f4d291047264df49311aa72f22 \
            5475609393 ab70ecd01aed15bae311575f61fbf6f6 5863841552 936a74ee7de6a22d4fbefed386df893a
        large SRR11006203 ec334597e1b6a131d9d10cbaeac32e2f \
            7024190362 3e707f31765cf48462c068507a43e129 7371242365 0406ce93ef9300f6771c3734ac7059bb
        large SRR11006208 4116484b8c678621d7349808662158fb \
            5835729827 aee5160ce186589211f1b33854125856 6286888219 f51cdc8f187b8ffabf3801097754b9f2
        large SRR11006209 704bcbc0f59564e7f9d624ed32e3c58c \
            8947485648 aeb56c48125aebcec7baf0e63f501cbb 9529192235 6db8938ad4e4d4fe6c7874ec424bc636
        ;;
    *)
        echo "unknown set: $s (cutrun, atac-chromap, tc71)" >&2; exit 2
        ;;
    esac
done
rmdir work reads 2> /dev/null || true
[ $differ = 0 ] && echo "done" || { echo "done, with files that are not those of the paper's runs" >&2; exit 3; }
