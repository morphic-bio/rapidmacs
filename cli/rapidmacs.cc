// RapidMACS: standalone MACS3-compatible paired-fragment narrow peak caller.
#include <cstring>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cerrno>
#include <cctype>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <sys/stat.h>
#include <sys/types.h>

#include <htslib/bgzf.h>

#include "rapidmacs/binned_signal.h"
#include "rapidmacs/bdgpeakcall.h"
#include "rapidmacs/call_peaks.h"
#include "rapidmacs/fragment_input.h"
#include "rapidmacs/bampe_stream.h"
#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_bed_callpeak.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"
#include "rapidmacs/peak_io.h"
#include "rapidmacs/signac_bed_projection.h"
#include "rapidmacs/stage_profile.h"
#include "rapidmacs/streaming.h"
#include "rapidmacs/version.h"
#include "../src/path_identity.h"

namespace {

void Usage() {
  std::cerr
      << "Usage: rapidmacs -t <treatment> [-c <control>] "
         "[--out-prefix <path/prefix>] [options]\n"
         "       rapidmacs callpeak [options of macs2/macs3 callpeak]  (rapidmacs callpeak -h)\n"
         "       rapidmacs --version\n"
         "  --treatment|-t, --input|-i  Treatment fragments/BAMPE/BEDPE input\n"
         "  --control|-c PATH            Optional matched input/IgG control\n"
         "    For BAMPE peak calls, -t and -c each accept multiple coordinate-sorted files.\n"
         "    The fragment length is the mean over all the treatment files.\n"
         "  --reproducible-multifile  Several BAMPE files: take the fragment length from the last\n"
         "                treatment file, as MACS2 and MACS3 do. Reproduces their output for the\n"
         "                same files in the same order (same as --bam-treatment-mean macs3-last)\n"
         "  --bam-treatment-mean {pooled,macs3-last}  Pre-cap fragment mean (default: pooled)\n"
         "  --format|-f {FRAG,BAMPE,BEDPE,BED,BAM,AUTO}  Input format (default: FRAG;\n"
         "                accepts 5-col barcoded or 7-col Chromap bulk fragments).\n"
         "                BED and BAM are single-end reads (requires --nomodel).\n"
         "                AUTO: BAM or BED by the content of the file, as MACS (never a\n"
         "                paired format); the default after the word callpeak.\n"
         "  --out-prefix   Writes <prefix>.narrowPeak and companion outputs\n"
         "  --name|-n NAME Peaks are named \"<NAME>_peak_<i>\". "
         "Callpeak output defaults to \"NA\", matching MACS3.\n"
         "  --outdir DIR   Directory of the output named by -n (default: the working directory).\n"
         "                On FRAG, BAMPE and BEDPE input, -n or --outdir without an output option asks for the\n"
         "                peak call and writes DIR/NAME_peaks.narrowPeak and DIR/NAME_summits.bed,\n"
         "                the names MACS3 gives them.\n"
         "  -B, --bdg  Write NAME_treat_pileup.bdg and NAME_control_lambda.bdg beside the peaks.\n"
         "  --SPMR     With -B, write both tracks as signal per million reads: the values of\n"
         "             MACS2 by default and of MACS3 with --macs3 (they differ in the last digit).\n"
         "  --input-fragments PATH  Project fragments to Signac/MACS BED input\n"
         "  --barcodes PATH  FRAG peak calls: keep only the fragments whose barcode (column 4) is\n"
         "                listed in PATH, one barcode per line (MACS3's --barcodes). Applies to -t\n"
         "                and -c; the peak length and gap default to MACS3's, from the mean\n"
         "                fragment length of the whole file before the selection\n"
         "  --cells PATH   With --input-fragments: optional barcode allow-list of the Signac BED\n"
         "                projection. On FRAG input without it: the same as --barcodes\n"
         "  --barcode-group-tsv PATH  Optional barcode/group table for per-group BED projection\n"
         "  --group-column NAME  Group column when --barcode-group-tsv has a header\n"
         "  --macs-profile signac-atac  Resolve BED callpeak defaults: BED, --nomodel,\n"
         "                --extsize 200 --shift -100 -g 2700000000 -q 0.05 --llocal 10000\n"
         "  --macs-bed-input PATH  Existing BED/tag input for BED callpeak compatibility\n"
         "  --macs-input-format {BED,BAM}  Single-end format for --macs-bed-input\n"
         "  --macs-bed-out PATH  Projected BED output for single-sample projection\n"
         "  --macs-bed-out-dir DIR  Projected per-group BED output directory\n"
         "  --macs-bed-peaks-out PATH  BED callpeak narrowPeak output\n"
         "  --macs-bed-summits-out PATH  BED callpeak summits BED output\n"
         "  --effective-genome-size N  BED callpeak -g effective genome size\n"
         "  --qvalue Q / --pvalue P  BED callpeak q/p threshold (mutually exclusive)\n"
         "  --nomodel --extsize N --shift N --llocal N  Single-end callpeak options\n"
         "  --slocal N  Small control window for a single-end control (default: 1000)\n"
         "  --macs-bed-load-sort  Use the older single-end path that collects and sorts tags\n"
         "  --nolambda  Use genome-wide background only; skip local-window work\n"
         "  --macs2, --macs-version 3.0.3  Output as MACS2 2.2.9.1 and MACS3 3.0.3 (the default):\n"
         "                  their subpeaks with --call-summits; -g names (hs, mm, ce, dm) with\n"
         "                  MACS2's sizes; fragment files, which MACS2 does not read, as MACS3\n"
         "                  3.0.3 without a control (its summits and its -g sizes).\n"
         "                  --macs-version 2.2.9.1 is the same.\n"
         "  --macs3, --macs-version 3.1.0  Output as MACS3 3.1.0: its -g sizes, its fragment-file\n"
         "                  summits, and with --call-summits its subpeaks, with the smoothed slope\n"
         "                  computed with integer weights (see --exact-rounding)\n"
         "  --call-summits  Call multiple subpeak summits, by the rules of the version chosen\n"
         "  --macs3-legacy-summits  With --macs3: --call-summits with the smoothed slope in floating\n"
         "                  point as MACS3 3.1.0 computes it on OpenBLAS's Haswell kernels, the\n"
         "                  library of NumPy's package: MACS3's files byte for byte there. For\n"
         "                  smoothing windows (minimum peak lengths) up to 1001 bp. Implies --macs3\n"
         "  --macs2-legacy-summits  In the default mode: --call-summits with the smoothed slope in\n"
         "                  floating point as MACS2 2.2.9.1 and MACS3 3.0.3 compute it on OpenBLAS's\n"
         "                  Haswell kernels: their files byte for byte there. For smoothing windows\n"
         "                  up to 1001 bp. Not with --macs3\n"
         "  --exact-rounding  With --call-summits, in either mode: the smoothed slope as an exact sum\n"
         "                  on every smoothing window and pileup. Without it the sum is exact on a\n"
         "                  pileup of whole numbers and on a scaled pileup with an ordinary window,\n"
         "                  and not with a window of thousands of bases over a scaled pileup. Not\n"
         "                  with the two legacy-summits options\n"
         "  --min-length N / --max-gap N  Minimum peak length and largest gap to join (0 = default:\n"
         "                the mean fragment length, as MACS; on FRAG input the mean over the rows\n"
         "                of the file, before any selection by barcode)\n"
         "  --treatment-reader CMD / --control-reader CMD  Run CMD with the input path as its "
         "final argument; read BAM from stdout. Use -t - or -c - for stdin.\n"
         "  --keep-dup {all,N}  Keep all or at most positive N duplicate coordinates\n"
         "                (BAMPE/BEDPE and BED; default: 1). FRAG always keeps all.\n"
         "  --macs-bed-summary PATH  Resolved BED callpeak parameters and projection stats\n"
         "  --pileup-bdg   Binned Tn5-extended *cut* pileup bedGraph (diagnostic; "
         "differs from MACS3 `pileup -f FRAG`)\n"
         "  --frag-span-pileup-bdg  Fragment-span pileup bedGraph ([start,end) weighted by "
         "col5; matches MACS3 `pileup -f FRAG` when --frag-pileup-macs3-uint8-counts is set)\n"
         "  --frag-pileup-max-count N  Cap col5 like MACS3 --max-count (0 = no cap; applies "
         "to FRAG pileups, background totals, and summit endpoints)\n"
         "  --frag-pileup-macs3-uint8-counts  Coerce fragment weights through uint8 (MACS3 "
         "PETrackII); recommended for byte-for-byte parity vs macs3 pileup\n"
         "  --macs3-frag-summit-parity  FRAG without a control: summits as MACS3 3.0.4 and earlier\n"
         "                place them (the default; --macs3 or --no-macs3-frag-summit-parity gives\n"
         "                those of 3.0.5 and later)\n"
         "  --frag-lambda-bdg  MACS3 `control_lambda` diagnostic (matched control, or "
         "treatment-derived llocal when no control is supplied)\n"
         "  --frag-lambda-effective-genome N  -g size (default 2913022398 = hs GRCh38)\n"
         "  --gsize|-g {hs,mm,ce,dm,N}  Effective genome size\n"
         "  --llocal N, --frag-lambda-llocal N  Large local window in bp (default: 10000)\n"
         "  --slocal N, --frag-lambda-slocal N  Small local control window in bp (default: 1000; "
         "0 = none)\n"
         "  --frag-score-ppois-bdg PATH  MACS3 `bdgcmp -m ppois` score bedGraph (diagnostic)\n"
         "  --frag-score-fe-bdg PATH     MACS3 `bdgcmp -m FE` score bedGraph (diagnostic)\n"
         "  --frag-score-pseudocount X   Same as `macs3 bdgcmp -p` (default: 0)\n"
         "  --bdgpeakcall-input PATH     Score bedGraph; run MACS3-style bdgpeakcall (diagnostic)\n"
         "  --bdgpeakcall-output PATH    BED3 regions (requires --bdgpeakcall-input)\n"
         "  --preset NAME                Apply a named parameter preset, then continue\n"
         "                parsing flags. Place this BEFORE per-flag overrides if you\n"
         "                want explicit flags to win. Supported: shiftTAG, chip, cutrun.\n"
         "                chip/cutrun select BAMPE, -q 0.05, and MACS3's dynamic\n"
         "                paired-end peak geometry; chip requires -c. shiftTAG sets\n"
         "                --bdgpeakcall-cutoff 2 (= -log10(0.01)) so the FRAG\n"
         "                narrowPeak path matches MACS3 callpeak with -p 0.01\n"
         "                --extsize 150 --shift -75 --keep-dup all --nomodel\n"
         "                --call-summits -g hs (other defaults already align).\n"
         "  --bdgpeakcall-cutoff X       -c cutoff (default: 5)\n"
         "  --macs3-frag-pvalue P        Raw p-value threshold for --macs3-frag-* "
         "(sets --bdgpeakcall-cutoff=-log10(P); default: 1e-5)\n"
         "  --macs3-frag-qvalue Q        q-value/FDR threshold for --macs3-frag-* "
         "(mutually exclusive with explicit --macs3-frag-pvalue)\n"
         "  --bdgpeakcall-min-len N      The same as --min-length (--bdgpeakcall-input alone: 200)\n"
         "  --bdgpeakcall-max-gap N      The same as --max-gap (--bdgpeakcall-input alone: 30)\n"
         "  --macs3-frag-narrowpeak PATH  Diagnostic narrowPeak (FRAG: ppois+lambda+span;\n"
         "                pileup/lambda/ppois bedGraphs are written automatically if omitted)\n"
         "  --macs3-frag-summits PATH    Summits BED5 (one row per called summit)\n"
         "  --macs3-frag-ppois-bdg PATH  Override ppois bedGraph for --macs3-frag-* (else "
         "--frag-score-ppois-bdg)\n"
         "  --bin-width    Bin width in bp (default: 50)\n"
         "  --ext-size     Tn5 extension in bp, symmetric; default 150 (2x75; shiftTAG-like)\n"
         "  --local-window  Half-window in bins for local lambda (default: 200; ~20kb for 50bp)\n"
         "  --fdr          FDR (BH) threshold (default: 0.05)\n"
         "  --p-value      Raw p upper tail threshold (default: 0.01)\n"
         "  --merge-gap     Merge significant bins separated by up to this many bins (0)\n"
         "  --min-peak-bp   Drop peaks narrower than this width in bp (0 = off)\n"
         "  --min-summit-cuts  Drop peaks whose summit bin count is below this (0 = off)\n"
         "  --profile-stages PATH  Optional stage timing TSV (wall/user/sys/RSS/rows/bytes)\n"
         "  --peak-score-mode MODE  Streaming peak scorer: auto (default), pairs, or capped-memo\n"
         "  --peak-caller-threads N  Threads for peak calling and for single-end readers (default: 1)\n"
         "  -q|--qvalue Q  MACS3 q-value cutoff (default in chip/cutrun: 0.05)\n"
         "  -p|--pvalue P  MACS3 p-value cutoff\n"
         "  --scale-to {small,large}  Treatment/control depth target (default: small)\n"
         "  --to-large     Alias for --scale-to large\n"
         "  --threads N    The same as --peak-caller-threads (the name of MACS3 3.1.0)\n"
         "  -s|--tsize N   Single-end input: the tag size in place of the detected one, which is\n"
         "                 the default of --max-gap\n"
         "  --max-count N  FRAG: the same as --frag-pileup-max-count (the name of MACS3)\n"
         "  --fe-cutoff X  Drop peaks whose fold enrichment is below X (default: 1.0, as MACS)\n"
         "  The other options of macs2/macs3 callpeak are accepted where they change nothing here\n"
         "  and refused in one line where they are not implemented: see rapidmacs callpeak -h\n"
         "  -h|--help      This message\n";
}

// `rapidmacs callpeak -h`: the options of `macs2 callpeak` (2.2.9.1) and
// `macs3 callpeak` (3.1.0) and what RapidMACS does with each. On standard
// output, as argparse prints it. ArchR looks for "--shift SHIFT" in this text.
void CallpeakUsage() {
  std::cout
      << "usage: rapidmacs callpeak [-h] -t TFILE [TFILE ...] [-c [CFILE ...]]\n"
         "                          [-f {AUTO,BAM,BED,BAMPE,BEDPE,FRAG}] [-g GSIZE] [-s TSIZE]\n"
         "                          [--keep-dup KEEPDUPLICATES] [--barcodes BARCODEFILE]\n"
         "                          [--max-count MAXCOUNT] [--outdir OUTDIR] [--threads THREADS]\n"
         "                          [-n NAME] [-B] [--SPMR] [--nomodel] [--shift SHIFT]\n"
         "                          [--extsize EXTSIZE] [-q QVALUE | -p PVALUE]\n"
         "                          [--scale-to {large,small}] [--nolambda] [--slocal SMALLLOCAL]\n"
         "                          [--llocal LARGELOCAL] [--max-gap MAXGAP] [--min-length MINLEN]\n"
         "                          [--call-summits] [--fe-cutoff FECUTOFF] [--to-large]\n"
         "                          [--macs2 | --macs3] [--reproducible-multifile]\n"
         "\n"
         "The narrow-peak call of `macs2 callpeak` and `macs3 callpeak`, with MACS's option\n"
         "names, defaults and output files: OUTDIR/NAME_peaks.narrowPeak and\n"
         "OUTDIR/NAME_summits.bed, and with -B OUTDIR/NAME_treat_pileup.bdg and\n"
         "OUTDIR/NAME_control_lambda.bdg. NAME_peaks.xls and the model script are not written.\n"
         "The values are those of MACS2 2.2.9.1 and MACS3 3.0.3 by default and those of MACS3\n"
         "3.1.0 with --macs3. Without the word callpeak, rapidmacs -h lists RapidMACS's own\n"
         "options; they are accepted here too.\n"
         "\n"
         "Supported:\n"
         "  -t TFILE [TFILE ...], --treatment TFILE [TFILE ...]\n"
         "                        Treatment file. Several files: BAMPE and BEDPE only.\n"
         "  -c [CFILE ...], --control [CFILE ...]\n"
         "                        Control file.\n"
         "  -f FORMAT, --format FORMAT\n"
         "                        AUTO (the default: BAM or BED by content, never a paired\n"
         "                        format, as MACS), BAM, BED, BAMPE, BEDPE or FRAG. Text input\n"
         "                        may be gzip-compressed. Paired formats and fragment files must\n"
         "                        be sorted by coordinate; a single-end BED or BAM file that is\n"
         "                        not is sorted in memory.\n"
         "  -g GSIZE, --gsize GSIZE\n"
         "                        Effective genome size: hs, mm, ce, dm or a number such as\n"
         "                        2.7e9. DEFAULT: hs\n"
         "  -s TSIZE, --tsize TSIZE\n"
         "                        Single-end input: tag size, in place of the size of the first\n"
         "                        ten tags; it is the default of --max-gap.\n"
         "  --keep-dup KEEPDUPLICATES\n"
         "                        Copies of a tag or fragment to keep: a number or all.\n"
         "                        DEFAULT: 1. Fragment files keep all, as in MACS3.\n"
         "  --barcodes BARCODEFILE\n"
         "                        FRAG: keep the fragments whose barcode is listed.\n"
         "  --max-count MAXCOUNT  FRAG: the largest count taken from the fifth column.\n"
         "  --outdir OUTDIR       Directory of the output files; created if missing.\n"
         "  -n NAME, --name NAME  Name of the experiment, used in the file names and the peak\n"
         "                        names. DEFAULT: NA\n"
         "  -B, --bdg             Write the pileup and the local lambda as bedGraph files.\n"
         "  --SPMR                With -B: signal per million reads.\n"
         "  --nomodel             Required for single-end input: no model is built.\n"
         "  --shift SHIFT         Single-end input: shift of the 5' ends, in bp. DEFAULT: 0\n"
         "  --extsize EXTSIZE     Single-end input: extension of the tags, in bp. DEFAULT: 200\n"
         "  -q QVALUE, --qvalue QVALUE\n"
         "                        q-value cutoff. DEFAULT: 0.05\n"
         "  -p PVALUE, --pvalue PVALUE\n"
         "                        p-value cutoff, in place of the q-value cutoff.\n"
         "  --scale-to {large,small}, --to-large\n"
         "                        Which of treatment and control is scaled. DEFAULT: small\n"
         "  --nolambda            Use the genome-wide background only.\n"
         "  --slocal SMALLLOCAL, --llocal LARGELOCAL\n"
         "                        Windows of the local background. DEFAULT: 1000 and 10000\n"
         "  --max-gap MAXGAP, --min-length MINLEN\n"
         "                        Largest gap joined and shortest peak. DEFAULT: the tag size\n"
         "                        (paired input: the fragment length) and the fragment length\n"
         "  --call-summits        Report the subpeak summits of each peak.\n"
         "  --fe-cutoff FECUTOFF  Lowest fold enrichment of a reported peak. DEFAULT: 1.0\n"
         "  --threads THREADS     Threads (the same as --peak-caller-threads). DEFAULT: 1\n"
         "  --macs2, --macs3      Output as MACS2 2.2.9.1 and MACS3 3.0.3 (the default), or as\n"
         "                        MACS3 3.1.0\n"
         "  --reproducible-multifile\n"
         "                        Several BAMPE files: fragment length from the last file, as\n"
         "                        MACS takes it\n"
         "\n"
         "Accepted, no effect here:\n"
         "  --verbose VERBOSE, --tempdir TEMPDIR, --buffer-size BUFFER_SIZE,\n"
         "  --process-backend {auto,serial}\n"
         "                        They do not change the output of MACS; RapidMACS writes no\n"
         "                        temporary files and has no such buffer.\n"
         "  --seed SEED           Seeds --down-sample, which is not implemented.\n"
         "  --bw BW, --d-min D_MIN, -m MFOLD MFOLD, --mfold MFOLD MFOLD, --fix-bimodal\n"
         "                        Options of the model. No model is built for paired-end input\n"
         "                        or with --nomodel.\n"
         "  -s TSIZE on paired-end input\n"
         "                        MACS replaces it by the mean fragment length there.\n"
         "  --max-count MAXCOUNT on input other than FRAG\n"
         "                        MACS reads it for fragment files only.\n"
         "\n"
         "Not implemented (the call is refused):\n"
         "  model building        Single-end input without --nomodel\n"
         "  --broad, --broad-cutoff BROADCUTOFF\n"
         "                        Broad peaks\n"
         "  --keep-dup auto       The number of copies from the binomial distribution (on a\n"
         "                        fragment file every value means all, as in MACS3)\n"
         "  --down-sample         Random sampling in place of linear scaling\n"
         "  --ratio RATIO         A scaling ratio given by hand\n"
         "  --trackline           Track lines in the output files\n"
         "  --cutoff-analysis     NAME_cutoff_analysis.txt\n"
         "  -f SAM, ELAND, ELANDMULTI, ELANDEXPORT, BOWTIE\n"
         "  the other subcommands of MACS (bdgcmp, bdgpeakcall, pileup, filterdup, predictd, ...)\n";
}

std::string JoinArgv(int argc, char** argv) {
  std::ostringstream o;
  for (int i = 0; i < argc; ++i) {
    if (i) {
      o << ' ';
    }
    o << argv[i];
  }
  return o.str();
}

std::string UpperAscii(std::string s) {
  for (char& c : s) {
    if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
  }
  return s;
}

bool LoadInput(const std::string& format, const std::string& path,
               std::vector<chromap::peaks::ChromFragments>* out,
               chromap::peaks::FragmentInputStats* stats,
               int num_threads, int max_duplicates,
               const macs3::BarcodeSet* barcodes = nullptr, std::string* error = nullptr) {
  if (format == "BAMPE") {
    return chromap::peaks::LoadFragmentsFromBampe(path, out, stats,
                                                   num_threads, max_duplicates);
  }
  if (format == "BEDPE") {
    return chromap::peaks::LoadFragmentsFromBedpe(path, out, stats,
                                                   max_duplicates);
  }
  if (format == "FRAG") {
    macs3::FragmentRowTotals all_rows;
    const bool ok = chromap::peaks::LoadFragmentsFromTsv(path, out, barcodes, &all_rows, error);
    if (stats) {
      *stats = chromap::peaks::FragmentInputStats();
      for (const chromap::peaks::ChromFragments& ch : *out) {
        for (const chromap::peaks::Fragment& f : ch.frags) {
          stats->records_read += 1;
          stats->rows_parsed += 1;
          stats->row_bp_parsed += int64_t(f.end) - f.start;
          stats->fragments_parsed += f.count;
          stats->fragments_retained += f.count;
          stats->fragment_bp_parsed +=
              static_cast<int64_t>(f.end - f.start) * f.count;
        }
      }
      // With a selection by barcode the rows that were not kept still count
      // toward MACS3's fragment length.
      if (barcodes != nullptr) {
        stats->rows_parsed = all_rows.rows;
        stats->row_bp_parsed = all_rows.row_bp;
      }
    }
    return ok;
  }
  return false;
}

// Loads the treatment and, if given, the control. Paired BAMs are loaded
// together so that their decoding shares the thread budget; other formats are
// loaded one after the other. Prints the same per-file statistics lines as the
// single-file reader, treatment first.
bool LoadTreatmentAndControl(
    const std::string& format, const std::string& input,
    const std::string& control,
    std::vector<chromap::peaks::ChromFragments>* chs,
    chromap::peaks::FragmentInputStats* treatment_stats,
    std::vector<chromap::peaks::ChromFragments>* control_chs,
    chromap::peaks::FragmentInputStats* control_stats, int num_threads,
    int max_duplicates, const macs3::BarcodeSet* barcodes = nullptr) {
  if (format == "BAMPE" && !control.empty()) {
    std::vector<std::vector<chromap::peaks::ChromFragments>> loaded;
    std::vector<chromap::peaks::FragmentInputStats> stats;
    int failed = -1;
    if (!chromap::peaks::LoadFragmentsFromBampeFiles(
            {input, control}, &loaded, &stats, num_threads, max_duplicates,
            nullptr, &failed)) {
      std::cerr << (failed == 1 ? "Failed to read control: "
                                : "Failed to read input: ")
                << (failed == 1 ? control : input) << "\n";
      return false;
    }
    *chs = std::move(loaded[0]);
    *control_chs = std::move(loaded[1]);
    *treatment_stats = stats[0];
    *control_stats = stats[1];
    for (const auto& st : stats) {
      std::fprintf(stderr,
                   "[RapidMACS] BAMPE: %lld fragments parsed, %lld retained, "
                   "%lld coordinate duplicates removed, %lld records skipped\n",
                   static_cast<long long>(st.fragments_parsed),
                   static_cast<long long>(st.fragments_retained),
                   static_cast<long long>(st.duplicates_removed),
                   static_cast<long long>(st.records_skipped));
    }
    return true;
  }
  std::string load_error;
  if (!LoadInput(format, input, chs, treatment_stats, num_threads,
                 max_duplicates, barcodes, &load_error)) {
    std::cerr << "Failed to read input: " << input
              << (load_error.empty() ? "" : "\n" + load_error) << "\n";
    return false;
  }
  if (!control.empty() &&
      !LoadInput(format, control, control_chs, control_stats, num_threads,
                 max_duplicates, barcodes, &load_error)) {
    std::cerr << "Failed to read control: " << control
              << (load_error.empty() ? "" : "\n" + load_error) << "\n";
    return false;
  }
  return true;
}

bool ParseKeepDupMax(const std::string& value, int* max_duplicates) {
  if (max_duplicates == nullptr) return false;
  if (value == "all") {
    *max_duplicates = -1;
    return true;
  }
  if (value.empty()) return false;
  for (char c : value) {
    if (c < '0' || c > '9') return false;
  }
  char* end = nullptr;
  errno = 0;
  const long parsed = std::strtol(value.c_str(), &end, 10);
  if (errno != 0 || end == value.c_str() || *end != '\0' || parsed < 1 ||
      parsed > std::numeric_limits<int>::max()) {
    return false;
  }
  *max_duplicates = static_cast<int>(parsed);
  return true;
}

bool EnsureDir(const std::string& path) {
  if (path.empty() || path == ".") {
    return true;
  }
  struct stat st;
  if (stat(path.c_str(), &st) == 0) {
    return S_ISDIR(st.st_mode);
  }
  // With its parents, as MACS creates --outdir (os.makedirs).
  const size_t slash = path.find_last_of('/');
  if (slash != std::string::npos && slash > 0 && slash + 1 < path.size() &&
      !EnsureDir(path.substr(0, slash))) {
    return false;
  }
  if (mkdir(path.c_str(), 0775) == 0) {
    return true;
  }
  if (errno == EEXIST && stat(path.c_str(), &st) == 0) {
    return S_ISDIR(st.st_mode);
  }
  return false;
}

std::string PathJoin(const std::string& dir, const std::string& name) {
  if (dir.empty() || dir == ".") {
    return name;
  }
  if (!dir.empty() && dir.back() == '/') {
    return dir + name;
  }
  return dir + "/" + name;
}

// Explicit peak filenames take precedence over -n and --outdir.
std::string PeakFileStem(const std::string& path, const std::string& out_prefix) {
  if (!out_prefix.empty() && path == out_prefix + ".narrowPeak") return out_prefix;
  for (const std::string suffix : {"_peaks.narrowPeak", "_summits.bed", ".summits.bed"}) {
    if (path.size() > suffix.size() &&
        path.compare(path.size() - suffix.size(), suffix.size(), suffix) == 0)
      return path.substr(0, path.size() - suffix.size());
  }
  const size_t dot = path.rfind('.');
  const size_t slash = path.rfind('/');
  if (dot != std::string::npos && dot > (slash == std::string::npos ? 0 : slash + 1))
    return path.substr(0, dot);
  return path;
}

// With -B every file the call reads or writes is known before any is opened.
// An output must not be an input, and no two outputs may be one file.
bool BedGraphPathsAreDistinct(const std::vector<std::string>& inputs,
                              const std::vector<std::string>& outputs) {
  for (size_t i = 0; i < outputs.size(); ++i) {
    for (const auto& in : inputs)
      if (chromap::peaks::OverwritesInput(outputs[i], in)) {
        std::cerr << "-B/--bdg: the output " << outputs[i] << " is also the input " << in
                  << "; nothing was written\n";
        return false;
      }
    for (size_t j = 0; j < i; ++j)
      if (chromap::peaks::SameFile(outputs[i], outputs[j])) {
        std::cerr << "-B/--bdg: two outputs would be written to the same file, " << outputs[j]
                  << " and " << outputs[i] << "; nothing was written\n";
        return false;
      }
  }
  return true;
}

std::string SanitizeForPath(const std::string& s) {
  std::string out;
  out.reserve(s.size());
  for (char ch : s) {
    const unsigned char c = static_cast<unsigned char>(ch);
    if (std::isalnum(c) || ch == '_' || ch == '-' || ch == '.') {
      out.push_back(ch);
    } else {
      out.push_back('_');
    }
  }
  return out.empty() ? "group" : out;
}

// The NAME part of an output file. After the word callpeak it is used as it is
// given, as MACS joins it to --outdir, so it may carry a directory (the ENCODE
// pipelines pass a path in -n). Otherwise it is made a plain file name.
std::string OutputName(const std::string& name, bool as_macs) {
  return as_macs ? name : SanitizeForPath(name);
}

// The fragment length MACS3 takes from a fragment file (FragParser.build_petrack,
// 3.0.3 and 3.1.0): the mean over its rows, whatever their counts, as the
// float32 total divided by the number of rows.
double FragmentFileMeanLength(const chromap::peaks::FragmentInputStats& stats) {
  return static_cast<float>(static_cast<float>(stats.row_bp_parsed) /
                            static_cast<float>(stats.rows_parsed));
}

// A window width in base pairs. atoi read 1e4 as 1 and 10000x as 10000.
bool ParseWindowWidth(const std::string& option, const std::string& s, long least, int32_t* width) {
  char* end = nullptr;
  errno = 0;
  const long v = std::strtol(s.c_str(), &end, 10);
  if (s.empty() || *end != '\0' || errno == ERANGE || v < least || v > 1000000000L) {
    std::cerr << "Invalid value for " << option << ": " << s
              << " (a whole number of base pairs, at least " << least << ")\n";
    return false;
  }
  *width = static_cast<int32_t>(v);
  return true;
}

// Effective genome size: a MACS3 shortcut or a positive number, also in the
// 2.7e9 form MACS3 takes. Anything else is refused: atoll read 2.7e9 as 2.
// The names stand for MACS2's sizes (OptValidator.efgsize) in the default mode,
// --macs2, and for MACS3's with --macs3 and for fragment files.
bool ParseGenomeSize(const std::string& option, const std::string& s, bool macs2, int64_t* size) {
  if (s == "hs") *size = macs2 ? 2700000000LL : 2913022398LL;
  else if (s == "mm") *size = macs2 ? 1870000000LL : 2652783500LL;
  else if (s == "ce") *size = macs2 ? 90000000LL : 100286401LL;
  else if (s == "dm") *size = macs2 ? 120000000LL : 142573017LL;
  else {
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (s.empty() || *end != '\0' || !(v >= 1.0 && v < 9.0e18)) {
      std::cerr << "Invalid genome size for " << option << ": " << s
                << " (use hs, mm, ce, dm or a positive number such as 2.7e9)\n";
      return false;
    }
    *size = static_cast<int64_t>(v + 0.5);
  }
  return true;
}

// MACS's -f AUTO: BAM if the file is one, BED otherwise. MACS tries its
// single-end parsers in turn and never selects a paired format; of those
// parsers RapidMACS has BAM and BED.
bool DetectAutoFormat(const std::string& path, std::string* format, std::string* error) {
  if (path == "-") {
    *error = "-f AUTO cannot tell the format of standard input; give -f BAM or -f BED";
    return false;
  }
  BGZF* fp = bgzf_open(path.c_str(), "r");
  if (fp == nullptr) {
    *error = "-f AUTO: cannot open " + path;
    return false;
  }
  char magic[4] = {0, 0, 0, 0};
  const ssize_t got = bgzf_read(fp, magic, 4);
  bgzf_close(fp);
  *format = got == 4 && std::memcmp(magic, "BAM\1", 4) == 0 ? "BAM" : "BED";
  return true;
}

// A whole number given to an option; atoi read 1e3 as 1 and 10x as 10.
bool ParseWholeNumber(const std::string& option, const std::string& s, long least, long* value) {
  char* end = nullptr;
  errno = 0;
  const long v = std::strtol(s.c_str(), &end, 10);
  if (s.empty() || *end != '\0' || errno == ERANGE || v < least || v > 2000000000L) {
    std::cerr << "Invalid value for " << option << ": " << s << " (a whole number, at least "
              << least << ")\n";
    return false;
  }
  *value = v;
  return true;
}

const char* ThresholdModeName(chromap::peaks::Macs3FragThresholdMode mode) {
  return mode == chromap::peaks::Macs3FragThresholdMode::kQValue ? "qvalue"
                                                                 : "pvalue";
}

bool WriteMacsBedSummary(
    const std::string& path, const std::string& argv_line,
    const std::string& profile, const std::string& bed_input,
    const std::string& narrowpeak_out, const std::string& summits_out,
    const chromap::peaks::Macs3BedCallPeakParams& params,
    const chromap::peaks::Macs3BedCallPeakStats& stats,
    const chromap::peaks::SignacBedProjectionResult* projection) {
  if (path.empty()) {
    return true;
  }
  std::ofstream out(path.c_str());
  if (!out) {
    return false;
  }
  out << "argv\t" << argv_line << "\n";
  out << "macs_profile\t" << (profile.empty() ? "none" : profile) << "\n";
  out << "macs_input_format\tBED\n";
  out << "bed_input\t" << bed_input << "\n";
  out << "narrowpeak_out\t" << narrowpeak_out << "\n";
  out << "summits_out\t" << summits_out << "\n";
  out << "nomodel\t" << (params.nomodel ? "true" : "false") << "\n";
  out << "extsize\t" << params.extsize << "\n";
  out << "shift\t" << params.shift << "\n";
  out << "effective_genome_size\t" << params.effective_genome_size << "\n";
  out << "threshold_mode\t" << ThresholdModeName(params.threshold_mode) << "\n";
  out << "qvalue\t" << params.qvalue_cutoff << "\n";
  out << "pvalue\t" << params.pvalue_cutoff << "\n";
  out << "keep_dup\t" << params.keep_dup << "\n";
  out << "keep_dup_max\t" << stats.keep_dup_max << "\n";
  out << "llocal\t" << params.llocal_bp << "\n";
  out << "broad\t" << (params.broad ? "true" : "false") << "\n";
  out << "broad_cutoff\t" << params.broad_cutoff << "\n";
  out << "nolambda\t" << (params.no_lambda ? "true" : "false") << "\n";
  out << "call_summits\t" << (params.call_summits ? "true" : "false") << "\n";
  out << "detected_tag_size\t" << stats.detected_tag_size << "\n";
  out << "resolved_min_length\t" << stats.resolved_min_length << "\n";
  out << "resolved_max_gap\t" << stats.resolved_max_gap << "\n";
  out << "total_tags\t" << stats.total_tags << "\n";
  out << "tags_after_filtering\t" << stats.tags_after_filtering << "\n";
  out << "peak_count\t" << stats.peak_count << "\n";
  if (projection != nullptr) {
    out << "projection_input_fragment_rows\t" << projection->input_fragment_rows << "\n";
    out << "projection_written_bed_rows\t" << projection->written_bed_rows << "\n";
    out << "projection_selected_cell_count\t" << projection->selected_cell_count << "\n";
    out << "projection_group_count\t" << projection->group_count << "\n";
    out << "projection_count_expansion_used\t"
        << (projection->count_expansion_used ? "true" : "false") << "\n";
    for (const auto& kv : projection->group_rows) {
      out << "projection_group_rows." << kv.first << "\t" << kv.second << "\n";
    }
  }
  out.close();
  return static_cast<bool>(out);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string argv_line = JoinArgv(argc, argv);
  // `rapidmacs callpeak ...` is the command line of `macs2 callpeak` and
  // `macs3 callpeak`: the word selects MACS's defaults where the options leave
  // a choice (-f AUTO, -n NA, --outdir ., -q 0.05) and MACS's output names.
  bool macs_cli = false;
  if (argc > 1) {
    const std::string word = argv[1];
    if (word == "callpeak") {
      macs_cli = true;
      for (int i = 1; i + 1 < argc; ++i) argv[i] = argv[i + 1];
      --argc;
    } else {
      for (const char* other : {"bdgbroadcall", "bdgcmp", "bdgdiff", "bdgopt", "bdgpeakcall", "callvar",
                                "cmbreps", "filterdup", "hmmratac", "pileup", "predictd", "randsample",
                                "refinepeak"}) {
        if (word == other) {
          std::cerr << "rapidmacs implements callpeak only: the MACS subcommand " << word
                    << " is not implemented\n";
          return 2;
        }
      }
    }
  }
  if (argc > 1 && std::strcmp(argv[1], "--version") == 0) {
    std::cout << "rapidmacs " RAPIDMACS_VERSION "\n";
    return 0;
  }
  std::string input;
  std::string control;
  std::vector<std::string> treatment_files, control_files;
  std::string bam_mean_mode;
  std::string treatment_reader, control_reader;
  std::string input_format = macs_cli ? "AUTO" : "FRAG";
  std::string input_fragments;
  std::string cells_path;
  std::string barcodes_path;
  std::string barcode_group_tsv;
  std::string group_column;
  std::string macs_profile;
  std::string macs_input_format;
  std::string macs_bed_input;
  std::string macs_bed_out;
  std::string macs_bed_out_dir;
  std::string macs_bed_peaks_out;
  std::string macs_bed_summits_out;
  std::string macs_bed_summary;
  std::string outdir = ".";
  bool outdir_explicit = false;
  bool macs_bed_expand_counts = false;
  bool macs_bed_nomodel = false;
  bool macs_bed_nomodel_explicit = false;
  bool macs_bed_extsize_explicit = false;
  bool macs_bed_shift_explicit = false;
  bool macs_bed_egs_explicit = false;
  bool macs_bed_qvalue_explicit = false;
  bool macs_bed_pvalue_explicit = false;
  bool macs_bed_keep_dup_explicit = false;
  bool macs_bed_llocal_explicit = false;
  bool macs_bed_broad_cutoff_explicit = false;
  chromap::peaks::Macs3FragThresholdMode macs_bed_threshold_mode =
      chromap::peaks::Macs3FragThresholdMode::kQValue;
  int32_t macs_bed_extsize = 200;
  int32_t macs_bed_shift = 0;
  int64_t macs_bed_effective_genome_size = 2913022398LL;
  double macs_bed_qvalue = 0.05;
  double macs_bed_pvalue = 0.0;
  std::string macs_bed_keep_dup = "1";
  int32_t macs_bed_llocal = 10000;
  int32_t macs_bed_slocal = 1000;
  bool macs_bed_slocal_explicit = false;
  bool macs_bed_load_sort = false;
  bool bedgraph = false;
  bool bedgraph_spmr = false;
  bool gsize_explicit = false;
  bool macs_bed_broad = false;
  double macs_bed_broad_cutoff = 0.1;
  bool macs_no_lambda = false;
  bool macs_bed_call_summits = false;
  // The output follows MACS2 2.2.9.1 and MACS3 3.0.3 (the default, --macs2,
  // --macs-version 3.0.3) or MACS3 3.1.0 (--macs3, --macs-version 3.1.0).
  bool macs2 = true;
  bool macs3_legacy_summits = false;
  bool macs2_legacy_summits = false;
  bool exact_rounding = false;
  std::string macs_bed_treat_bdg;
  std::string macs_bed_lambda_bdg;
  std::string macs_bed_ppois_bdg;
  std::string out_prefix;
  std::string name_prefix;
  std::string pileup_bdg;
  std::string frag_span_pileup_bdg;
  std::string frag_lambda_bdg;
  std::string frag_score_ppois_bdg;
  std::string frag_score_fe_bdg;
  int32_t frag_pileup_max_count = 0;
  bool frag_pileup_macs3_uint8 = false;
  bool macs3_frag_summit_parity = false;  // the summit rule of MACS3 3.0.4 and earlier
  const char* summit_option = nullptr;
  int64_t frag_lambda_effective_genome = 2913022398LL;  // MACS3 Constants.EFFECTIVEGS["hs"]
  std::string frag_gsize_arg;  // -g as given, to read its name again for fragment files
  int32_t frag_lambda_slocal = 1000;
  int32_t frag_lambda_llocal = 10000;
  bool frag_lambda_slocal_explicit = false;
  bool frag_lambda_llocal_explicit = false;
  bool scale_to_large = false;
  bool cutoff_is_qvalue = false;
  bool cutoff_configured = false;
  bool preset_requires_control = false;
  bool auto_min_length = false;
  bool auto_max_gap = false;
  bool min_length_explicit = false;
  bool max_gap_explicit = false;
  double frag_score_pseudocount = 0.0;
  std::string bdgpeakcall_input;
  std::string bdgpeakcall_output;
  float bdgpeakcall_cutoff = 5.f;
  double macs3_frag_qvalue = 0.0;
  bool macs3_frag_pvalue_explicit = false;
  bool macs3_frag_qvalue_explicit = false;
  bool bdgpeakcall_cutoff_explicit = false;
  int32_t bdgpeakcall_min_len = 200;
  int32_t bdgpeakcall_max_gap = 30;
  std::string macs3_frag_narrowpeak_out;
  std::string macs3_frag_summits_out;
  std::string macs3_frag_ppois_override;
  int32_t bin_width = 50;
  int32_t ext_size = 150;
  int32_t local_window = 200;
  double fdr = 0.05;
  double pval = 0.01;
  int32_t merge_gap = 0;
  int32_t min_peak_bp = 0;
  int64_t min_summit_cuts = 0;
  std::string profile_stages_path;
  using chromap::peaks::StreamPeakScoreMode;
  auto stream_score_mode = StreamPeakScoreMode::automatic;
  int peak_caller_threads = 1;
  // Options of MACS that have their own handling below.
  long macs_tsize = 0;       // -s/--tsize; 0: the size of the first ten tags
  long macs_max_count = 0;   // --max-count
  bool max_count_given = false, seed_given = false;
  double fe_cutoff = 1.0;    // --fe-cutoff
  std::vector<std::string> model_options;  // --bw, --d-min, -m, --fix-bimodal as given
  // The version changes what -g hs means, wherever its option stands.
  {
    bool legacy_asked = false, macs310_asked = false, legacy_summits_asked = false;
    for (int i = 1; i < argc; ++i) {
      const std::string a = argv[i];
      if (a == "--macs2") {
        legacy_asked = true;
      } else if (a == "--macs3") {
        macs310_asked = true;
      } else if (a == "--macs3-legacy-summits") {
        legacy_summits_asked = true;
      } else if (a == "--macs-version") {
        const std::string v = i + 1 < argc ? argv[++i] : "";
        if (v == "2.2.9.1" || v == "3.0.3") {
          legacy_asked = true;
        } else if (v == "3.1.0") {
          macs310_asked = true;
        } else {
          std::cerr << "--macs-version requires 2.2.9.1, 3.0.3 or 3.1.0\n";
          return 2;
        }
      }
    }
    if (legacy_asked && macs310_asked) {
      std::cerr << "--macs2 (MACS2 2.2.9.1, MACS3 3.0.3) and --macs3 (MACS3 3.1.0) ask for the "
                   "output of different programs; give one of them\n";
      return 2;
    }
    // --macs3-legacy-summits names subpeaks that only MACS3 3.0.5 to 3.1.0 write.
    macs2 = !macs310_asked && !(legacy_summits_asked && !legacy_asked);
  }
  macs3_frag_summit_parity = macs2;
  if (macs2) ParseGenomeSize("-g", "hs", true, &frag_lambda_effective_genome);
  if (macs2) ParseGenomeSize("-g", "hs", true, &macs_bed_effective_genome_size);

  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "-h" || a == "--help") {
      if (macs_cli) {
        CallpeakUsage();
      } else {
        Usage();
      }
      return 0;
    }
    if (a == "--input" || a == "-i" || a == "--treatment" || a == "-t" ||
        a == "--control" || a == "-c") {
      const bool is_control = a == "--control" || a == "-c";
      auto& files = is_control ? control_files : treatment_files;
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      files.emplace_back(argv[++i]);
      while (i + 1 < argc && (argv[i+1][0] != '-' || std::string(argv[i+1]) == "-"))
        files.emplace_back(argv[++i]);
      (is_control ? control : input) = files.front();
    } else if (a == "-B" || a == "--bdg") {
      bedgraph = true;
    } else if (a == "--SPMR") {
      bedgraph_spmr = true;
    } else if (a == "--reproducible-multifile") {
      bam_mean_mode = "macs3-last";
    } else if (a == "--bam-treatment-mean") {
      if (i + 1 == argc || ((bam_mean_mode = argv[++i]) != "pooled" && bam_mean_mode != "macs3-last")) {
        std::cerr << "--bam-treatment-mean requires pooled or macs3-last\n";
        return 2;
      }
    } else if (a == "--format" || a == "-f") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      input_format = UpperAscii(argv[++i]);
      if (input_format == "SAM" || input_format == "BOWTIE" ||
          input_format.compare(0, 5, "ELAND") == 0) {
        std::cerr << "-f " << input_format << " is not implemented: RapidMACS reads FRAG, BAMPE, "
                     "BEDPE, BED and BAM\n";
        return 2;
      }
      if (input_format != "FRAG" && input_format != "BAMPE" && input_format != "AUTO" &&
          input_format != "BEDPE" && input_format != "BED" && input_format != "BAM") {
        std::cerr << "Unsupported format: " << input_format
                  << " (expected FRAG, BAMPE, BEDPE, BED, BAM, or AUTO)\n";
        return 2;
      }
    } else if (a == "--input-fragments") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      input_fragments = argv[++i];
    } else if (a == "--cells") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      cells_path = argv[++i];
    } else if (a == "--barcodes") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      barcodes_path = argv[++i];
    } else if (a == "--barcode-group-tsv") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      barcode_group_tsv = argv[++i];
    } else if (a == "--group-column") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      group_column = argv[++i];
    } else if (a == "--macs-profile") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_profile = argv[++i];
    } else if (a == "--macs-input-format") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_input_format = argv[++i];
    } else if (a == "--macs-bed-input") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_input = argv[++i];
    } else if (a == "--macs-bed-out") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_out = argv[++i];
    } else if (a == "--macs-bed-out-dir") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_out_dir = argv[++i];
    } else if (a == "--macs-bed-expand-counts") {
      macs_bed_expand_counts = true;
    } else if (a == "--macs-bed-peaks-out") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_peaks_out = argv[++i];
    } else if (a == "--macs-bed-summits-out") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_summits_out = argv[++i];
    } else if (a == "--macs-bed-summary") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_summary = argv[++i];
    } else if (a == "--outdir") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      outdir = argv[++i];
      outdir_explicit = true;
    } else if (a == "--effective-genome-size") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseGenomeSize(a, argv[++i], macs2, &macs_bed_effective_genome_size)) return 2;
      macs_bed_egs_explicit = true;
    } else if (a == "--qvalue") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_qvalue = std::atof(argv[++i]);
      if (!(macs_bed_qvalue > 0.0 && macs_bed_qvalue <= 1.0)) {
        std::cerr << "--qvalue must be in (0,1]\n";
        return 2;
      }
      macs_bed_qvalue_explicit = true;
      macs_bed_threshold_mode = chromap::peaks::Macs3FragThresholdMode::kQValue;
      bdgpeakcall_cutoff =
          chromap::peaks::BdgPeakCallCutoffFromPValue(macs_bed_qvalue);
      cutoff_is_qvalue = true;
      cutoff_configured = true;
    } else if (a == "--pvalue") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_pvalue = std::atof(argv[++i]);
      if (!(macs_bed_pvalue > 0.0 && macs_bed_pvalue <= 1.0)) {
        std::cerr << "--pvalue must be in (0,1]\n";
        return 2;
      }
      macs_bed_pvalue_explicit = true;
      macs_bed_threshold_mode = chromap::peaks::Macs3FragThresholdMode::kPValue;
      bdgpeakcall_cutoff =
          chromap::peaks::BdgPeakCallCutoffFromPValue(macs_bed_pvalue);
      cutoff_is_qvalue = false;
      cutoff_configured = true;
    } else if (a == "--nomodel") {
      macs_bed_nomodel = true;
      macs_bed_nomodel_explicit = true;
    } else if (a == "--extsize") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_extsize = std::atoi(argv[++i]);
      macs_bed_extsize_explicit = true;
    } else if (a == "--shift") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_shift = std::atoi(argv[++i]);
      macs_bed_shift_explicit = true;
    } else if (a == "--treatment-reader" || a == "--control-reader") {
      if (i + 1 >= argc) {
        std::cerr << "Missing BAM reader command\n";
        return 2;
      }
      (a == "--treatment-reader" ? treatment_reader : control_reader) = argv[++i];
    } else if (a == "--keep-dup") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_keep_dup = argv[++i];
      macs_bed_keep_dup_explicit = true;
    } else if (a == "--llocal") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      // 0 leaves the large window of a control out, as in MACS3.
      if (!ParseWindowWidth(a, argv[++i], 0, &macs_bed_llocal)) return 2;
      macs_bed_llocal_explicit = true;
    } else if (a == "--slocal") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseWindowWidth(a, argv[++i], 0, &macs_bed_slocal)) return 2;
      macs_bed_slocal_explicit = true;
    } else if (a == "--macs-bed-load-sort") {
      macs_bed_load_sort = true;
    } else if (a == "--broad" || a == "--broad-cutoff") {
      std::cerr << a << " is not implemented: RapidMACS calls narrow peaks only\n";
      return 2;
    } else if (a == "--nolambda") {
      macs_no_lambda = true;
    } else if (a == "--macs2" || a == "--macs3") {
      // read before this loop
    } else if (a == "--macs-version") {
      ++i;  // read before this loop
    } else if (a == "--macs3-legacy-summits") {
      macs3_legacy_summits = true;
    } else if (a == "--macs2-legacy-summits") {
      macs2_legacy_summits = true;
    } else if (a == "--exact-rounding") {
      exact_rounding = true;
    } else if (a == "--call-summits") {
      macs_bed_call_summits = true;
    } else if (a == "--macs-bed-treat-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_treat_bdg = argv[++i];
    } else if (a == "--macs-bed-lambda-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_lambda_bdg = argv[++i];
    } else if (a == "--macs-bed-ppois-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs_bed_ppois_bdg = argv[++i];
    } else if (a == "--out-prefix") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      out_prefix = argv[++i];
    } else if (a == "--name" || a == "-n") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      name_prefix = argv[++i];
    } else if (a == "--pileup-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      pileup_bdg = argv[++i];
    } else if (a == "--frag-span-pileup-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      frag_span_pileup_bdg = argv[++i];
    } else if (a == "--frag-pileup-max-count") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      frag_pileup_max_count = std::atoi(argv[++i]);
    } else if (a == "--frag-pileup-macs3-uint8-counts") {
      frag_pileup_macs3_uint8 = true;
    } else if (a == "--macs3-frag-summit-parity") {
      macs3_frag_summit_parity = true;
      summit_option = "--macs3-frag-summit-parity";
    } else if (a == "--no-macs3-frag-summit-parity") {
      macs3_frag_summit_parity = false;
      summit_option = "--no-macs3-frag-summit-parity";
    } else if (a == "--frag-lambda-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      frag_lambda_bdg = argv[++i];
    } else if (a == "--frag-lambda-effective-genome") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseGenomeSize(a, argv[++i], macs2, &frag_lambda_effective_genome)) return 2;
      frag_gsize_arg = argv[i];
    } else if (a == "--gsize" || a == "-g") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      gsize_explicit = true;
      if (!ParseGenomeSize(a, argv[++i], macs2, &frag_lambda_effective_genome)) return 2;
      frag_gsize_arg = argv[i];
    } else if (a == "--frag-lambda-llocal") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseWindowWidth(a, argv[++i], 1, &frag_lambda_llocal)) return 2;
      frag_lambda_llocal_explicit = true;
    } else if (a == "--frag-lambda-slocal") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseWindowWidth(a, argv[++i], 0, &frag_lambda_slocal)) return 2;
      frag_lambda_slocal_explicit = true;
    } else if (a == "--qvalue" || a == "-q") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      const double q = std::atof(argv[++i]);
      if (!(q > 0.0 && q <= 1.0)) {
        std::cerr << "-q/--qvalue must be in (0,1]\n";
        return 2;
      }
      bdgpeakcall_cutoff = chromap::peaks::BdgPeakCallCutoffFromPValue(q);
      cutoff_is_qvalue = true;
      cutoff_configured = true;
      macs_bed_qvalue = q;
      macs_bed_qvalue_explicit = true;
      macs_bed_threshold_mode = chromap::peaks::Macs3FragThresholdMode::kQValue;
    } else if (a == "--pvalue" || a == "-p") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      const double p = std::atof(argv[++i]);
      if (!(p > 0.0 && p <= 1.0)) {
        std::cerr << "-p/--pvalue must be in (0,1]\n";
        return 2;
      }
      bdgpeakcall_cutoff = chromap::peaks::BdgPeakCallCutoffFromPValue(p);
      cutoff_is_qvalue = false;
      cutoff_configured = true;
      macs_bed_pvalue = p;
      macs_bed_pvalue_explicit = true;
      macs_bed_threshold_mode = chromap::peaks::Macs3FragThresholdMode::kPValue;
    } else if (a == "--scale-to") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      const std::string target = argv[++i];
      if (target == "small") {
        scale_to_large = false;
      } else if (target == "large") {
        scale_to_large = true;
      } else {
        std::cerr << "--scale-to must be small or large\n";
        return 2;
      }
    } else if (a == "--to-large") {
      scale_to_large = true;
    } else if (a == "--frag-score-ppois-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      frag_score_ppois_bdg = argv[++i];
    } else if (a == "--frag-score-fe-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      frag_score_fe_bdg = argv[++i];
    } else if (a == "--frag-score-pseudocount") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      frag_score_pseudocount = std::atof(argv[++i]);
    } else if (a == "--bdgpeakcall-input") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      bdgpeakcall_input = argv[++i];
    } else if (a == "--bdgpeakcall-output") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      bdgpeakcall_output = argv[++i];
    } else if (a == "--preset") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      const std::string preset = argv[++i];
      if (preset == "shiftTAG" || preset == "shifttag" ||
          preset == "shift-tag" || preset == "shift_tag") {
        // MACS3 callpeak shiftTAG settings: -p 0.01 → bdgpeakcall cutoff
        // 2.0 in -log10 space. Other shiftTAG defaults (--extsize 150,
        // -g hs, llocal=10000, -q 0.05, --nomodel, --keep-dup all) are
        // already the RapidMACS defaults.
        bdgpeakcall_cutoff = 2.f;
        cutoff_is_qvalue = false;
        cutoff_configured = true;
        input_format = "FRAG";
        preset_requires_control = false;
      } else if (preset == "chip") {
        input_format = "BAMPE";
        bdgpeakcall_cutoff =
            chromap::peaks::BdgPeakCallCutoffFromPValue(0.05);
        cutoff_is_qvalue = true;
        cutoff_configured = true;
        preset_requires_control = true;
        auto_min_length = true;
        auto_max_gap = true;
      } else if (preset == "cutrun" || preset == "cut-and-run" ||
                 preset == "cut_and_run") {
        input_format = "BAMPE";
        bdgpeakcall_cutoff =
            chromap::peaks::BdgPeakCallCutoffFromPValue(0.05);
        cutoff_is_qvalue = true;
        cutoff_configured = true;
        preset_requires_control = false;
        auto_min_length = true;
        auto_max_gap = true;
      } else {
        std::cerr << "Unknown --preset \"" << preset
                  << "\" (supported: shiftTAG, chip, cutrun)\n";
        return 2;
      }
    } else if (a == "--bdgpeakcall-cutoff") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      bdgpeakcall_cutoff = static_cast<float>(std::atof(argv[++i]));
      cutoff_is_qvalue = false;
      cutoff_configured = true;
      bdgpeakcall_cutoff_explicit = true;
    } else if (a == "--macs3-frag-pvalue") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs3_frag_pvalue_explicit = true;
      const double p = std::atof(argv[++i]);
      bdgpeakcall_cutoff = chromap::peaks::BdgPeakCallCutoffFromPValue(p);
    } else if (a == "--macs3-frag-qvalue") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs3_frag_qvalue_explicit = true;
      macs3_frag_qvalue = std::atof(argv[++i]);
    } else if (a == "--bdgpeakcall-min-len") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseWindowWidth(a, argv[++i], 1, &bdgpeakcall_min_len)) return 2;
      min_length_explicit = true;
      auto_min_length = false;
    } else if (a == "--min-length" || a == "--max-gap") {
      // MACS's names. 0 leaves the default, as there.
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      int32_t value;
      if (!ParseWindowWidth(a, argv[++i], 0, &value)) return 2;
      const bool length = a == "--min-length";
      if (value > 0) {
        (length ? bdgpeakcall_min_len : bdgpeakcall_max_gap) = value;
        (length ? min_length_explicit : max_gap_explicit) = true;
        (length ? auto_min_length : auto_max_gap) = false;
      }
    } else if (a == "--bdgpeakcall-max-gap") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (!ParseWindowWidth(a, argv[++i], 0, &bdgpeakcall_max_gap)) return 2;
      max_gap_explicit = true;
      auto_max_gap = false;
    } else if (a == "--macs3-frag-narrowpeak") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs3_frag_narrowpeak_out = argv[++i];
    } else if (a == "--macs3-frag-summits") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs3_frag_summits_out = argv[++i];
    } else if (a == "--macs3-frag-ppois-bdg") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      macs3_frag_ppois_override = argv[++i];
    } else if (a == "--bin-width") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      bin_width = std::atoi(argv[++i]);
    } else if (a == "--ext-size") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      ext_size = std::atoi(argv[++i]);
    } else if (a == "--local-window") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      local_window = std::atoi(argv[++i]);
    } else if (a == "--fdr") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      fdr = std::atof(argv[++i]);
    } else if (a == "--p-value") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      pval = std::atof(argv[++i]);
    } else if (a == "--merge-gap") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      merge_gap = std::atoi(argv[++i]);
    } else if (a == "--min-peak-bp") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      min_peak_bp = std::atoi(argv[++i]);
    } else if (a == "--min-summit-cuts") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      min_summit_cuts = std::atoll(argv[++i]);
    } else if (a == "--profile-stages") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      profile_stages_path = argv[++i];
    } else if (a == "--peak-score-mode") {
      if (i + 1 >= argc) {
        std::cerr << "--peak-score-mode requires auto, pairs, or capped-memo\n";
        return 1;
      }
      const std::string mode = argv[++i];
      if (mode == "auto") stream_score_mode = StreamPeakScoreMode::automatic;
      else if (mode == "pairs") stream_score_mode = StreamPeakScoreMode::pairs;
      else if (mode == "capped-memo") stream_score_mode = StreamPeakScoreMode::capped_memo;
      else {
        std::cerr << "Unknown --peak-score-mode " << mode << " (choose auto, pairs, or capped-memo)\n";
        return 1;
      }
    } else if (a == "--peak-caller-threads" || a == "--threads") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      peak_caller_threads = std::atoi(argv[++i]);
    } else if (a == "-s" || a == "--tsize" || a == "--max-count") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      if (a == "--max-count") {
        if (!ParseWholeNumber(a, argv[++i], 0, &macs_max_count)) return 2;
        max_count_given = true;
      } else if (!ParseWholeNumber(a, argv[++i], 1, &macs_tsize)) {
        return 2;
      }
    } else if (a == "--fe-cutoff") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      const std::string v = argv[++i];
      char* end = nullptr;
      fe_cutoff = std::strtod(v.c_str(), &end);
      if (v.empty() || *end != '\0' || !(fe_cutoff >= 0.0) || std::isinf(fe_cutoff)) {
        std::cerr << "Invalid value for --fe-cutoff: " << v << " (a number, at least 0)\n";
        return 2;
      }
    } else if (a == "--verbose" || a == "--tempdir" || a == "--buffer-size" ||
               a == "--process-backend" || a == "--seed" || a == "--bw" || a == "--d-min") {
      // Options of MACS that change nothing here (rapidmacs callpeak -h).
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        return 2;
      }
      ++i;
      if (a == "--seed") seed_given = true;
      if (a == "--bw" || a == "--d-min") model_options.push_back(a);
    } else if (a == "-m" || a == "--mfold") {
      if (i + 2 >= argc) {
        std::cerr << a << " takes two values, the lower and the upper fold\n";
        return 2;
      }
      i += 2;
      model_options.push_back(a);
    } else if (a == "--fix-bimodal") {
      model_options.push_back(a);
    } else if (a == "--down-sample") {
      std::cerr << "--down-sample is not implemented: the larger sample is scaled linearly, as MACS "
                   "does without the option\n";
      return 2;
    } else if (a == "--ratio") {
      std::cerr << "--ratio is not implemented: treatment and control are scaled by their depths\n";
      return 2;
    } else if (a == "--trackline") {
      std::cerr << "--trackline is not implemented: the output files are written without track lines\n";
      return 2;
    } else if (a == "--cutoff-analysis") {
      std::cerr << "--cutoff-analysis is not implemented: NAME_cutoff_analysis.txt is not written\n";
      return 2;
    } else {
      std::cerr << "Unknown argument: " << a << "\n";
      if (macs_cli) {
        std::cerr << "rapidmacs callpeak -h lists the options of MACS and what is done with each\n";
      } else {
        Usage();
      }
      return 2;
    }
  }
  if (macs_cli && treatment_files.empty()) {
    std::cerr << "callpeak requires a treatment file: -t FILE\n";
    return 2;
  }
  std::string auto_format_note;
  if (input_format == "AUTO") {
    std::string why;
    if (input.empty()) why = "-f AUTO requires a treatment file (-t FILE)";
    if (!why.empty() || !DetectAutoFormat(input, &input_format, &why)) {
      std::cerr << why << "\n";
      return 2;
    }
    auto_format_note = "[RapidMACS] -f AUTO: " + input + " is read as single-end " + input_format + "\n";
  }
  // MACS's --keep-dup auto takes the number of copies from a binomial test.
  // On a fragment file MACS3 sets every value of the option to all, and so does
  // the code below; on the other formats the value is refused.
  if (macs_bed_keep_dup == "auto" && input_format != "FRAG") {
    std::cerr << "--keep-dup auto is not implemented: give the number of copies to keep, or all\n";
    return 2;
  }
  // MACS builds its model of the fragment length on single-end input unless
  // --nomodel is given. That step is not implemented, so the call is refused
  // here, before any other line is printed. The Signac profile sets --nomodel.
  if ((input_format == "BED" || input_format == "BAM") && !macs_bed_nomodel && macs_profile.empty()) {
    std::cerr << "single-end input requires --nomodel: model building is not implemented\n";
    return 2;
  }
  std::cerr << auto_format_note;
  if (max_count_given) {
    if (input_format != "FRAG") {
      std::cerr << "[RapidMACS] --max-count has no effect on " << input_format
                << " input: MACS reads it for fragment files only\n";
    } else if (frag_pileup_max_count != 0 && frag_pileup_max_count != macs_max_count) {
      std::cerr << "--max-count and --frag-pileup-max-count are the same setting; they were given "
                   "different values\n";
      return 2;
    } else {
      frag_pileup_max_count = static_cast<int32_t>(macs_max_count);
    }
  }
  if (macs_cli && treatment_files.size() > 1 && bam_mean_mode.empty() &&
      (input_format == "BAMPE" || input_format == "BEDPE")) {
    std::cerr << "[RapidMACS] several treatment files: the fragment length is the mean over all "
                 "of them, which gives MACS's output for the merged file; "
                 "--reproducible-multifile takes it from the last file, as MACS does\n";
  }
  if (seed_given) {
    std::cerr << "[RapidMACS] --seed has no effect: it seeds --down-sample, which is not implemented\n";
  }
  // Selection of fragments by cell barcode on a FRAG peak call. --barcodes is
  // MACS3's option. --cells is the allow-list of the Signac BED projection
  // (--input-fragments) and, on FRAG input without that projection, an alias of
  // --barcodes. Neither is ever dropped silently.
  {
    const bool bed_anchor =
        !macs_profile.empty() || !input_fragments.empty() || !barcode_group_tsv.empty() ||
        !group_column.empty() || !macs_input_format.empty() || !macs_bed_input.empty() ||
        !macs_bed_out.empty() || !macs_bed_out_dir.empty() || !macs_bed_peaks_out.empty() ||
        !macs_bed_summits_out.empty() || !macs_bed_summary.empty() ||
        !macs_bed_treat_bdg.empty() || !macs_bed_lambda_bdg.empty() || !macs_bed_ppois_bdg.empty();
    if (!barcodes_path.empty() && !cells_path.empty()) {
      std::cerr << "--barcodes and --cells both name an allow-list of barcodes; give one of them\n";
      return 2;
    }
    if (!barcodes_path.empty()) {
      if (input_format != "FRAG") {
        std::cerr << "--barcodes selects fragments by the barcode in column 4 of a FRAG input "
                     "(-f FRAG); it cannot be used with -f " << input_format << "\n";
        return 2;
      }
      if (bed_anchor) {
        std::cerr << "--barcodes belongs to FRAG peak calling; with --input-fragments (the "
                     "Signac BED projection) the allow-list is --cells, and the single-end BED "
                     "options take no barcodes\n";
        return 2;
      }
    } else if (!cells_path.empty() && input_fragments.empty()) {
      if (input_format == "FRAG" && !bed_anchor) {
        barcodes_path = cells_path;  // the alias
        cells_path.clear();
      } else {
        std::cerr << "--cells is the barcode allow-list of the Signac BED projection "
                     "(--input-fragments FILE --cells LIST) and, on FRAG input, an alias of "
                     "--barcodes (-f FRAG -t FILE --cells LIST); it was given with neither, so "
                     "it would select nothing\n";
        return 2;
      }
    }
    if (!barcodes_path.empty()) {
      if (treatment_files.empty()) {
        std::cerr << "--barcodes selects fragments of the treatment: give it with -t FILE\n";
        return 2;
      }
      if (treatment_files.size() > 1 || control_files.size() > 1) {
        std::cerr << "--barcodes takes one FRAG file per role: give one -t file and at most "
                     "one -c file\n";
        return 2;
      }
    }
  }
  // MACS accepts --SPMR without -B and writes no track.
  if (bedgraph_spmr && !bedgraph) std::cerr << "[RapidMACS] --SPMR has no effect without -B\n";
  if (bedgraph) {
    const std::pair<bool, const char*> conflicts[] = {
        {!macs_profile.empty(), "--macs-profile"}, {!input_fragments.empty(), "--input-fragments"},
        {macs_bed_load_sort, "--macs-bed-load-sort"}, {macs_bed_broad, "--broad"},
        {macs_bed_broad_cutoff_explicit, "--broad-cutoff"},
        {!barcode_group_tsv.empty(), "--barcode-group-tsv"}, {!group_column.empty(), "--group-column"},
        {!cells_path.empty(), "--cells"}, {macs_bed_expand_counts, "--macs-bed-expand-counts"},
        {!macs_bed_out.empty(), "--macs-bed-out"},
        {!macs_bed_out_dir.empty(), "--macs-bed-out-dir"}, {!pileup_bdg.empty(), "--pileup-bdg"},
        {!frag_lambda_bdg.empty(), "--frag-lambda-bdg"},
        {!frag_span_pileup_bdg.empty(), "--frag-span-pileup-bdg"},
        {!frag_score_fe_bdg.empty(), "--frag-score-fe-bdg"},
        {!frag_score_ppois_bdg.empty(), "--frag-score-ppois-bdg"},
        {!macs3_frag_ppois_override.empty(), "--macs3-frag-ppois-bdg"},
        {!macs_bed_lambda_bdg.empty(), "--macs-bed-lambda-bdg"},
        {!macs_bed_treat_bdg.empty(), "--macs-bed-treat-bdg"},
        {!macs_bed_ppois_bdg.empty(), "--macs-bed-ppois-bdg"},
        {!bdgpeakcall_input.empty(), "--bdgpeakcall-input"},
        {!bdgpeakcall_output.empty(), "--bdgpeakcall-output"}};
    for (const auto& conflict : conflicts) {
      if (conflict.first) {
        std::cerr << "-B/--bdg cannot be combined with " << conflict.second << "\n";
        return 2;
      }
    }
  }
  const bool paired_alignment_input =
      input_format == "BAMPE" || input_format == "BEDPE";
  if (paired_alignment_input) {
    if (!min_length_explicit) auto_min_length = true;
    if (!max_gap_explicit) auto_max_gap = true;
    if (!cutoff_configured) {
      bdgpeakcall_cutoff =
          chromap::peaks::BdgPeakCallCutoffFromPValue(0.05);
      cutoff_is_qvalue = true;
    }
  }
  // A fragment file takes MACS3's default length and gap too: its fragment
  // length, the mean over the rows of the file. (The cutoff stays the fragment
  // caller's own default.)
  if (input_format == "FRAG") {
    if (!min_length_explicit) auto_min_length = true;
    if (!max_gap_explicit) auto_max_gap = true;
  }
  // After the word callpeak the cutoff of a fragment file is MACS's default too.
  if (macs_cli && input_format == "FRAG" && !cutoff_configured && !macs3_frag_pvalue_explicit &&
      !macs3_frag_qvalue_explicit) {
    bdgpeakcall_cutoff = chromap::peaks::BdgPeakCallCutoffFromPValue(0.05);
    cutoff_is_qvalue = true;
  }
  if (preset_requires_control && control.empty()) {
    std::cerr << "--preset chip requires -c/--control\n";
    return 2;
  }
  // -f BED and -f BAM: single-end tags, called through the BED callpeak surface.
  if (input_format == "BED" || input_format == "BAM") {
    if (treatment_files.size() > 1 || control_files.size() > 1) {
      std::cerr << "Several single-end files per role are not supported yet; give one -t "
                   "and at most one -c file\n";
      return 2;
    }
    if (input.empty()) {
      std::cerr << "-f " << input_format << " requires a treatment file (-t FILE)\n";
      return 2;
    }
    if (!macs_bed_input.empty() && macs_bed_input != input) {
      std::cerr << "Give the single-end treatment once, with -t or with --macs-bed-input\n";
      return 2;
    }
    macs_bed_input = input;
    if (!macs_input_format.empty() && macs_input_format != input_format) {
      std::cerr << "-f " << input_format << " conflicts with --macs-input-format "
                << macs_input_format << "\n";
      return 2;
    }
    macs_input_format = input_format;
    if (!out_prefix.empty()) {
      if (macs_bed_peaks_out.empty()) macs_bed_peaks_out = out_prefix + ".narrowPeak";
      if (macs_bed_summits_out.empty()) macs_bed_summits_out = out_prefix + ".summits.bed";
    }
  }
  if (!control.empty() && input.empty() && macs_bed_input.empty()) {
    std::cerr << "A treatment input is required with -c/--control\n";
    return 2;
  }
  if (!control.empty() && !frag_score_fe_bdg.empty()) {
    std::cerr << "--frag-score-fe-bdg is currently a no-control diagnostic; "
                 "it cannot be combined with -c/--control\n";
    return 2;
  }
  // For paired-end formats, --out-prefix denotes the validated MACS3 path,
  // not the historical binned ATAC caller.
  if ((paired_alignment_input || !control.empty()) && !out_prefix.empty()) {
    if (macs3_frag_narrowpeak_out.empty()) {
      macs3_frag_narrowpeak_out = out_prefix + ".narrowPeak";
    }
    if (macs3_frag_summits_out.empty()) {
      macs3_frag_summits_out = out_prefix + ".summits.bed";
    }
  }

  if (!macs_profile.empty()) {
    chromap::peaks::Macs3BedCallPeakProfile profile;
    std::string err;
    if (!chromap::peaks::ResolveMacs3BedCallPeakProfile(macs_profile, &profile,
                                                        &err)) {
      std::cerr << err << "\n";
      return 2;
    }
    if (macs_input_format.empty()) {
      macs_input_format = profile.input_format;
    }
    const chromap::peaks::Macs3BedCallPeakParams& pp = profile.params;
    if (!macs_bed_nomodel_explicit) {
      macs_bed_nomodel = pp.nomodel;
    }
    if (!macs_bed_extsize_explicit) {
      macs_bed_extsize = pp.extsize;
    }
    if (!macs_bed_shift_explicit) {
      macs_bed_shift = pp.shift;
    }
    if (!macs_bed_egs_explicit) {
      macs_bed_effective_genome_size = pp.effective_genome_size;
    }
    if (!macs_bed_qvalue_explicit && !macs_bed_pvalue_explicit) {
      macs_bed_threshold_mode = pp.threshold_mode;
      macs_bed_qvalue = pp.qvalue_cutoff;
      macs_bed_pvalue = pp.pvalue_cutoff;
    }
    if (!macs_bed_llocal_explicit) {
      macs_bed_llocal = pp.llocal_bp;
    }
    if (!macs_bed_keep_dup_explicit) {
      macs_bed_keep_dup = pp.keep_dup;
    }
    if (!macs_bed_broad_cutoff_explicit) {
      macs_bed_broad_cutoff = pp.broad_cutoff;
    }
  }

  // Shared MACS options such as --qvalue also belong to BAMPE/BEDPE. Enter
  // the BED compatibility surface only when a BED/projection-specific option
  // anchors that mode.
  const bool macs_bed_surface =
      !macs_profile.empty() || !input_fragments.empty() || !cells_path.empty() ||
      !barcode_group_tsv.empty() || !group_column.empty() ||
      !macs_input_format.empty() || !macs_bed_input.empty() ||
      !macs_bed_out.empty() || !macs_bed_out_dir.empty() ||
      !macs_bed_peaks_out.empty() || !macs_bed_summits_out.empty() ||
      !macs_bed_summary.empty() ||
      !macs_bed_treat_bdg.empty() || !macs_bed_lambda_bdg.empty() ||
      !macs_bed_ppois_bdg.empty();

  // Options of MACS that change nothing on this input.
  if (!model_options.empty() && (!macs_bed_surface || macs_bed_nomodel)) {
    std::string list;
    for (const auto& o : model_options) list += (list.empty() ? "" : ", ") + o;
    std::cerr << "[RapidMACS] " << list << (model_options.size() > 1 ? " have" : " has")
              << " no effect: no model is built "
              << (macs_bed_surface ? "with --nomodel" : "for paired-end input") << "\n";
  }
  if (macs_tsize > 0 && !macs_bed_surface) {
    std::cerr << "[RapidMACS] -s/--tsize has no effect on " << input_format
              << " input: MACS takes the mean fragment length there\n";
  }

  std::string paired_bdg_prefix;
  if (bedgraph && !macs_bed_surface) {
    if (input_format == "FRAG" && control.empty() && !out_prefix.empty()) {
      std::cerr << "-B/--bdg cannot be combined with --out-prefix on treatment-only FRAG "
                   "(binned peak caller). Use -n/--outdir or --macs3-frag-narrowpeak.\n";
      return 2;
    }
    if (macs3_frag_narrowpeak_out.empty() && macs3_frag_summits_out.empty()) {
      if (!EnsureDir(outdir)) {
        std::cerr << "Failed to create --outdir: " << outdir << "\n";
        return 1;
      }
      const std::string name = OutputName(name_prefix.empty() ? "NA" : name_prefix, macs_cli);
      paired_bdg_prefix = PathJoin(outdir, name);
      macs3_frag_narrowpeak_out = paired_bdg_prefix + "_peaks.narrowPeak";
      macs3_frag_summits_out = paired_bdg_prefix + "_summits.bed";
    } else {
      const auto& peak_path = macs3_frag_narrowpeak_out.empty() ? macs3_frag_summits_out
                                                                : macs3_frag_narrowpeak_out;
      paired_bdg_prefix = PeakFileStem(peak_path, out_prefix);
      // The treatment-only FRAG iterator requires both peak destinations.
      if (input_format == "FRAG" && control.empty()) {
        if (macs3_frag_narrowpeak_out.empty())
          macs3_frag_narrowpeak_out = paired_bdg_prefix + "_peaks.narrowPeak";
        if (macs3_frag_summits_out.empty())
          macs3_frag_summits_out = paired_bdg_prefix + "_summits.bed";
      }
    }
    std::vector<std::string> inputs = treatment_files;
    inputs.insert(inputs.end(), control_files.begin(), control_files.end());
    inputs.push_back(input);
    inputs.push_back(control);
    if (!BedGraphPathsAreDistinct(
            inputs, {macs3_frag_narrowpeak_out, macs3_frag_summits_out, profile_stages_path,
                     paired_bdg_prefix + "_treat_pileup.bdg",
                     paired_bdg_prefix + "_control_lambda.bdg"}))
      return 2;
  }
  // MACS's way of naming the output. On a fragment file and on BAMPE and BEDPE
  // input, -n NAME or --outdir DIR without any output option asks for the peak
  // call, written to DIR/NAME_peaks.narrowPeak and DIR/NAME_summits.bed. After
  // the word callpeak that is the output in any case, with MACS's NAME, NA.
  if (!bedgraph && !macs_bed_surface &&
      (input_format == "FRAG" || paired_alignment_input) && !input.empty() &&
      (macs_cli || !name_prefix.empty() || outdir_explicit) && out_prefix.empty() &&
      macs3_frag_narrowpeak_out.empty() && macs3_frag_summits_out.empty() &&
      pileup_bdg.empty() && frag_span_pileup_bdg.empty() && frag_lambda_bdg.empty() &&
      frag_score_ppois_bdg.empty() && frag_score_fe_bdg.empty() &&
      macs3_frag_ppois_override.empty() && bdgpeakcall_input.empty() &&
      bdgpeakcall_output.empty()) {
    if (!EnsureDir(outdir)) {
      std::cerr << "Failed to create --outdir: " << outdir << "\n";
      return 1;
    }
    const std::string stem =
        PathJoin(outdir, OutputName(name_prefix.empty() ? "NA" : name_prefix, macs_cli));
    macs3_frag_narrowpeak_out = stem + "_peaks.narrowPeak";
    macs3_frag_summits_out = stem + "_summits.bed";
  }
  if (macs2 && macs3_legacy_summits) {
    std::cerr << "--macs2 and --macs3-legacy-summits ask for the subpeaks of different programs; "
                 "give one of them\n";
    return 2;
  }
  if (!macs2 && macs2_legacy_summits) {
    std::cerr << "--macs2-legacy-summits and --macs3 (or --macs3-legacy-summits) ask for the subpeaks "
                 "of different programs; give one of them\n";
    return 2;
  }
  // Either option: the smoothed slope in floating point, under the rules of the mode.
  const bool legacy_slope = macs3_legacy_summits || macs2_legacy_summits;
  if (legacy_slope && !macs_bed_call_summits) {
    std::cerr << "[RapidMACS] " << (macs2_legacy_summits ? "--macs2-legacy-summits" : "--macs3-legacy-summits")
              << " has no effect without --call-summits\n";
  }
  // The smoothed slope as an exact sum on every window and pileup.
  if (exact_rounding && legacy_slope) {
    std::cerr << "--exact-rounding computes the smoothed slope exactly and "
              << (macs2_legacy_summits ? "--macs2-legacy-summits" : "--macs3-legacy-summits")
              << " computes it in floating point as MACS does; give one of them\n";
    return 2;
  }
  if (exact_rounding && !macs_bed_call_summits) {
    std::cerr << "[RapidMACS] --exact-rounding has no effect without --call-summits\n";
  }
  // MACS2 does not read fragment files. In the default mode they follow MACS3
  // 3.0.3, the last release of MACS2's line that reads them, so a name given
  // to -g stands for MACS3's size there.
  if (macs2 && !macs_bed_surface && input_format == "FRAG") {
    ParseGenomeSize("-g", frag_gsize_arg.empty() ? "hs" : frag_gsize_arg, false,
                    &frag_lambda_effective_genome);
  }
  // A fragment file with a control follows MACS3 3.1.0 in both modes, with
  // --call-summits too: MACS2 does not read it and 3.0.3's windows are not
  // usable there, so there are no legacy subpeaks to reproduce.
  const bool legacy_subpeaks =
      macs2 && (macs_bed_surface || input_format != "FRAG" || control.empty());
  // --SPMR: MACS2 multiplies by the reciprocal of the depth where MACS3 divides.
  // Fragment files, which MACS2 does not read, follow MACS3.
  const bool spmr_macs2 = macs2 && (macs_bed_surface || input_format != "FRAG");
  std::cerr << "[RapidMACS] output as "
            << (!macs2 ? "MACS3 3.1.0 (--macs3)"
                : macs_bed_surface || input_format != "FRAG"
                    ? "MACS2 2.2.9.1 and MACS3 3.0.3 (the default; --macs3 gives MACS3 3.1.0)"
                : control.empty()
                    ? "MACS3 3.0.3 on fragment files (the default; --macs3 gives MACS3 3.1.0)"
                    : "MACS3 3.1.0 on fragment files with a control (in both modes)")
            << "; effective genome size "
            << (macs_bed_surface && (macs_bed_egs_explicit || !gsize_explicit)
                    ? macs_bed_effective_genome_size
                    : frag_lambda_effective_genome)
            << "\n";
  if (macs_bed_surface && max_gap_explicit && bdgpeakcall_max_gap == 0) {
    std::cerr << "--bdgpeakcall-max-gap 0 is not available for single-end input\n";
    return 2;
  }
  // MACS3's --llocal and --slocal are the same settings as --frag-lambda-llocal
  // and --frag-lambda-slocal for paired-end input. Single-end input reads both
  // itself.
  if (!macs_bed_surface) {
    if ((macs_bed_llocal_explicit && frag_lambda_llocal_explicit &&
         macs_bed_llocal != frag_lambda_llocal) ||
        (macs_bed_slocal_explicit && frag_lambda_slocal_explicit && macs_bed_slocal != frag_lambda_slocal)) {
      std::cerr << "--llocal and --frag-lambda-llocal, and --slocal and --frag-lambda-slocal, are "
                   "the same settings; they were given different values\n";
      return 2;
    }
    if (macs_bed_llocal_explicit) frag_lambda_llocal = macs_bed_llocal;
    if (macs_bed_slocal_explicit) frag_lambda_slocal = macs_bed_slocal;
    if (frag_lambda_llocal == 0) {
      if (control.empty() || frag_lambda_slocal == 0) {
        std::cerr << "--llocal 0 needs a control and a small window; use --nolambda for the "
                     "genome-wide background\n";
        return 2;
      }
      // Only a large window wider than the small one is built.
      frag_lambda_llocal = frag_lambda_slocal;
    }
    // Without a control the small window is not used, so it cannot conflict.
    if (control.empty()) frag_lambda_slocal = std::min(frag_lambda_slocal, frag_lambda_llocal);
    if (macs_no_lambda && (macs_bed_llocal_explicit || macs_bed_slocal_explicit)) {
      std::cerr << "[RapidMACS] --llocal and --slocal have no effect with --nolambda\n";
    } else if (macs_bed_slocal_explicit && control.empty()) {
      std::cerr << "[RapidMACS] --slocal has no effect without a control\n";
    }
  } else if (macs_bed_slocal_explicit && control.empty()) {
    std::cerr << "[RapidMACS] --slocal has no effect without a control\n";
  }

  const bool need_macs3_frag_np =
      !macs3_frag_narrowpeak_out.empty() || !macs3_frag_summits_out.empty();
  if (fe_cutoff != 1.0 && !macs_bed_surface && !need_macs3_frag_np) {
    std::cerr << "--fe-cutoff belongs to the MACS peak call (-n NAME, --outdir DIR or "
                 "--macs3-frag-narrowpeak); no such call was asked for\n";
    return 2;
  }
  // Only fragment files without a control have two summit rules: that of MACS3
  // 3.0.4 and earlier, the default, and that of 3.0.5 and later, with --macs3.
  // MACS3 3.0.3 and 3.1.0 place the same BAMPE and BEDPE summits, fragment
  // files with a control follow 3.1.0 in both modes (3.0.3 reads those windows
  // through a strided array), and with --call-summits the version alone
  // decides: the subpeaks of 3.0.3 need its rows.
  if (!macs_bed_surface) {
    const bool two_rules = input_format == "FRAG" && control.empty();
    if (summit_option != nullptr && (!two_rules || macs_bed_call_summits)) {
      std::cerr << "[RapidMACS] " << summit_option << " has no effect on " << input_format
                << (!two_rules && input_format != "FRAG"
                        ? " input: MACS3 3.0.3 and 3.1.0 place the same summits"
                    : two_rules ? " input with --call-summits: the subpeaks follow the version "
                                  "chosen (--macs2 or --macs3)"
                                : " input with a control: its summits follow MACS3 3.1.0")
                << "\n";
    }
    macs3_frag_summit_parity =
        !two_rules || (macs_bed_call_summits ? macs2 : macs3_frag_summit_parity);
  }
  // Text fragments (BEDPE, and FRAG with a control) stream when only the
  // peak files are wanted: the bedGraph and legacy outputs need fragments.
  bool text_streamed = !macs_bed_surface && need_macs3_frag_np &&
                       (input_format == "BEDPE" || (input_format == "FRAG" && !control.empty())) &&
                       pileup_bdg.empty() && frag_score_fe_bdg.empty() &&
                       frag_span_pileup_bdg.empty() && frag_lambda_bdg.empty() &&
                       frag_score_ppois_bdg.empty() && macs3_frag_ppois_override.empty();
  const bool streamed = !macs_bed_surface && input_format == "BAMPE" && need_macs3_frag_np;
  if ((!treatment_reader.empty() || !control_reader.empty()) &&
      (!streamed || (!control_reader.empty() && control.empty()))) {
    std::cerr << "A reader command requires the corresponding BAMPE peak-call input\n";
    return 2;
  }
  if (text_streamed && input_format == "FRAG" &&
      (treatment_files.size() > 1 || control_files.size() > 1)) {
    std::cerr << "Several FRAG files per role are not supported; give one -t and one -c file\n";
    return 2;
  }
  if (!streamed && !text_streamed &&
      (treatment_files.size() > 1 || control_files.size() > 1 || !bam_mean_mode.empty())) {
    std::cerr << "Multiple inputs per role and --bam-treatment-mean require a BAMPE or "
                 "BEDPE peak call without bedGraph outputs\n";
    return 2;
  }
  if ((streamed || text_streamed) &&
      std::count(treatment_files.begin(), treatment_files.end(), "-") +
              std::count(control_files.begin(), control_files.end(), "-") > 1) {
    std::cerr << "Only one BAM input can use stdin\n";
    return 2;
  }
  int max_duplicates = 1;
  if (!macs_bed_surface && input_format == "FRAG") {
    // MACS3's FRAG parser treats the count column as the already-collapsed
    // duplicate multiplicity. It accepts every --keep-dup spelling, warns,
    // and forces `all` instead of trying to filter rows again.
    if (macs_bed_keep_dup_explicit && macs_bed_keep_dup != "all") {
      std::cerr << "Since the format is 'FRAG', `--keep-dup` will be set as "
                   "'all'.\n";
    }
    max_duplicates = -1;
  } else if (!ParseKeepDupMax(macs_bed_keep_dup, &max_duplicates)) {
    std::cerr << "--keep-dup must be 'all' or a positive integer\n";
    return 2;
  }

  if (macs_bed_surface) {
    if (!macs_input_format.empty() && macs_input_format != "BED" && macs_input_format != "BAM") {
      std::cerr << "--macs-input-format supports BED and BAM (single-end)\n";
      return 2;
    }
    if (macs_bed_qvalue_explicit && macs_bed_pvalue_explicit) {
      std::cerr << "--qvalue and --pvalue are mutually exclusive\n";
      return 2;
    }
    if (macs_bed_effective_genome_size < 1 || macs_bed_extsize < 1 ||
        macs_bed_llocal < 1) {
      std::cerr << "Invalid BED callpeak genome size, extsize, or llocal\n";
      return 2;
    }
    if (!EnsureDir(outdir)) {
      std::cerr << "Failed to create --outdir: " << outdir << "\n";
      return 1;
    }
    const std::string default_name =
        name_prefix.empty() ? (macs_cli ? "NA" : "macs_bed") : name_prefix;
    const bool wants_call =
        !macs_profile.empty() || !macs_bed_input.empty() ||
        !macs_bed_peaks_out.empty() || !macs_bed_summits_out.empty() ||
        macs_bed_qvalue_explicit || macs_bed_pvalue_explicit ||
        macs_bed_nomodel_explicit || macs_bed_extsize_explicit ||
        macs_bed_shift_explicit || macs_bed_egs_explicit ||
        macs_bed_keep_dup_explicit || macs_bed_llocal_explicit ||
        macs_bed_broad || macs_bed_broad_cutoff_explicit ||
        macs_no_lambda || macs_bed_call_summits ||
        !macs_bed_treat_bdg.empty() ||
        !macs_bed_lambda_bdg.empty() || !macs_bed_ppois_bdg.empty();

    // Nothing was asked of a BED call, so the call to run would be a FRAG one,
    // and the FRAG outputs are not written from here. Say so before anything is
    // done instead of returning 0 with them missing.
    if (!wants_call && (!macs3_frag_narrowpeak_out.empty() || !macs3_frag_summits_out.empty() ||
                        !out_prefix.empty())) {
      std::cerr << "--out-prefix, --macs3-frag-narrowpeak and --macs3-frag-summits name the "
                   "outputs of FRAG, BAMPE and BEDPE peak calls; the BED projection options "
                   "given here (--input-fragments, --macs-bed-*) do not write them, so nothing "
                   "was done\n";
      return 2;
    }

    chromap::peaks::SignacBedProjectionResult projection;
    bool have_projection = false;
    std::string bed_input = macs_bed_input;
    const bool grouped = !barcode_group_tsv.empty();
    if (!input_fragments.empty()) {
      chromap::peaks::SignacBedProjectionParams pp;
      pp.fragments_path = input_fragments;
      pp.cells_path = cells_path;
      pp.barcode_group_tsv_path = barcode_group_tsv;
      pp.group_column = group_column;
      pp.expand_counts = macs_bed_expand_counts;
      if (grouped) {
        pp.bed_out_dir =
            macs_bed_out_dir.empty()
                ? PathJoin(outdir, OutputName(default_name, macs_cli) + "_signac_beds")
                : macs_bed_out_dir;
      } else {
        pp.bed_out =
            macs_bed_out.empty()
                ? (wants_call ? PathJoin(outdir, OutputName(default_name, macs_cli) +
                                                    "_signac_input.bed")
                              : "")
                : macs_bed_out;
      }
      std::string err;
      if (!chromap::peaks::ProjectFragmentsToSignacBed(pp, &projection, &err)) {
        std::cerr << err << "\n";
        return 1;
      }
      have_projection = true;
      if (!grouped) {
        bed_input = projection.bed_path;
      }
    }
    if (!wants_call) {
      return 0;
    }
    if (grouped) {
      if (!macs_bed_peaks_out.empty() || !macs_bed_summits_out.empty()) {
        std::cerr << "--macs-bed-peaks-out/--macs-bed-summits-out are single-output "
                     "paths; omit them for grouped calls\n";
        return 2;
      }
      // Grouped projections use the load-and-sort path: one thread, no control.
      if (!control.empty()) {
        std::cerr << "A single-end control (-c) is read only by the streaming path; it cannot be "
                     "combined with --barcode-group-tsv\n";
        return 2;
      }
      if (gsize_explicit && !macs_bed_egs_explicit)
        std::cerr << "[RapidMACS] -g/--gsize has no effect on the single-end load-and-sort path "
                     "(--barcode-group-tsv); use --effective-genome-size\n";
      if (peak_caller_threads > 1)
        std::cerr << "[RapidMACS] --peak-caller-threads " << peak_caller_threads
                  << " has no effect: the single-end load-and-sort path (--barcode-group-tsv) "
                     "runs one thread\n";
      for (const auto& kv : projection.group_bed_paths) {
        const std::string group = kv.first;
        const std::string group_base = SanitizeForPath(group);
        chromap::peaks::Macs3BedCallPeakParams bp;
        bp.threshold_mode = macs_bed_threshold_mode;
        bp.qvalue_cutoff = macs_bed_qvalue;
        bp.pvalue_cutoff = macs_bed_pvalue;
        bp.effective_genome_size = macs_bed_effective_genome_size;
        bp.nomodel = macs_bed_nomodel;
        bp.extsize = macs_bed_extsize;
        bp.shift = macs_bed_shift;
        bp.llocal_bp = macs_bed_llocal;
        bp.keep_dup = macs_bed_keep_dup;
        bp.broad = macs_bed_broad;
        bp.broad_cutoff = macs_bed_broad_cutoff;
        bp.no_lambda = macs_no_lambda;
        bp.call_summits = macs_bed_call_summits;
        bp.macs2_subpeaks = macs2;
        bp.legacy_slope = legacy_slope;
        bp.exact_rounding = exact_rounding;
        bp.tag_size = static_cast<int32_t>(macs_tsize);
        bp.fold_enrichment_cutoff = fe_cutoff;
        if (min_length_explicit) bp.min_length = bdgpeakcall_min_len;
        if (max_gap_explicit) bp.max_gap = bdgpeakcall_max_gap;
        bp.name_prefix = group;
        const std::string np = PathJoin(outdir, group_base + "_peaks.narrowPeak");
        const std::string sm = PathJoin(outdir, group_base + "_summits.bed");
        const std::string summary =
            macs_bed_summary.empty()
                ? PathJoin(outdir, group_base + "_chromap_macs_bed_summary.tsv")
                : macs_bed_summary + "." + group_base + ".tsv";
        chromap::peaks::Macs3BedCallPeakStats st;
        std::string err;
        if (!chromap::peaks::RunMacs3BedCallPeak(kv.second, bp, np, sm, &st, &err)) {
          std::cerr << err << "\n";
          return 1;
        }
        if (!WriteMacsBedSummary(summary, argv_line, macs_profile,
                                 kv.second, np, sm, bp, st,
                                 have_projection ? &projection : nullptr)) {
          std::cerr << "Failed to write BED callpeak summary: " << summary << "\n";
          return 1;
        }
      }
      return 0;
    }
    if (bed_input.empty()) {
      std::cerr << "BED callpeak requires --macs-bed-input or --input-fragments\n";
      return 2;
    }
    chromap::peaks::Macs3BedCallPeakParams bp;
    bp.threshold_mode = macs_bed_threshold_mode;
    bp.qvalue_cutoff = macs_bed_qvalue;
    bp.pvalue_cutoff = macs_bed_pvalue;
    bp.effective_genome_size = macs_bed_effective_genome_size;
    bp.nomodel = macs_bed_nomodel;
    bp.extsize = macs_bed_extsize;
    bp.shift = macs_bed_shift;
    bp.llocal_bp = macs_bed_llocal;
    bp.keep_dup = macs_bed_keep_dup;
    bp.broad = macs_bed_broad;
    bp.broad_cutoff = macs_bed_broad_cutoff;
    bp.no_lambda = macs_no_lambda;
    bp.call_summits = macs_bed_call_summits;
    bp.macs2_subpeaks = macs2;
    bp.legacy_slope = legacy_slope;
    bp.exact_rounding = exact_rounding;
    bp.tag_size = static_cast<int32_t>(macs_tsize);
    bp.fold_enrichment_cutoff = fe_cutoff;
    if (min_length_explicit) bp.min_length = bdgpeakcall_min_len;
    if (max_gap_explicit) bp.max_gap = bdgpeakcall_max_gap;
    // After the word callpeak the peaks carry MACS's default name, NA.
    bp.name_prefix = macs_cli && name_prefix.empty() ? "NA" : name_prefix;
    bp.treat_bdg = macs_bed_treat_bdg;
    bp.lambda_bdg = macs_bed_lambda_bdg;
    bp.ppois_bdg = macs_bed_ppois_bdg;
    const std::string np =
        macs_bed_peaks_out.empty()
            ? PathJoin(outdir, OutputName(default_name, macs_cli) + "_peaks.narrowPeak")
            : macs_bed_peaks_out;
    const std::string sm =
        macs_bed_summits_out.empty()
            ? PathJoin(outdir, OutputName(default_name, macs_cli) + "_summits.bed")
            : macs_bed_summits_out;
    // MACS writes no such file: after the word callpeak it is written only when
    // --macs-bed-summary names it.
    const std::string summary =
        macs_bed_summary.empty()
            ? (macs_cli ? std::string()
                        : PathJoin(outdir, OutputName(default_name, macs_cli) +
                                               "_chromap_macs_bed_summary.tsv"))
            : macs_bed_summary;
    bp.bedgraph_spmr = bedgraph_spmr;
    bp.bedgraph_spmr_macs2 = spmr_macs2;
    if (bedgraph) {
      bp.bedgraph_prefix = PeakFileStem(np, out_prefix);
      if (!BedGraphPathsAreDistinct({bed_input, input, control},
                                    {np, sm, summary, profile_stages_path,
                                     bp.bedgraph_prefix + "_treat_pileup.bdg",
                                     bp.bedgraph_prefix + "_control_lambda.bdg"}))
        return 2;
    }
    // With -B the summary is written before the bedGraphs replace earlier ones,
    // so that a summary that cannot be written leaves those alone.
    bool summary_written = false;
    if (bedgraph)
      bp.before_bedgraphs = [&](const chromap::peaks::Macs3BedCallPeakStats& stats, std::string* message) {
        summary_written = WriteMacsBedSummary(summary, argv_line, macs_profile, bed_input, np, sm,
                                              bp, stats, have_projection ? &projection : nullptr);
        if (!summary_written) *message = "Failed to write BED callpeak summary: " + summary;
        return summary_written;
      };
    bp.slocal_bp = macs_bed_slocal;
    bp.input_format = macs_input_format.empty() ? "BED" : macs_input_format;
    bp.scale_to_large = scale_to_large;
    if (summit_option != nullptr)
      std::cerr << "[RapidMACS] " << summit_option << " has no effect on single-end input: "
                   "MACS3 3.0.3 and 3.1.0 place the same summits\n";
    // The load-and-sort path serves the Signac profile, fragment projection,
    // the bedGraph diagnostics and an explicit request. Everything else
    // streams (SPEC_SINGLE_END.md).
    std::vector<std::string> load_sort_reasons;
    if (macs_bed_load_sort) load_sort_reasons.push_back("--macs-bed-load-sort");
    if (!macs_profile.empty()) load_sort_reasons.push_back("--macs-profile");
    if (have_projection) load_sort_reasons.push_back("--input-fragments");
    if (!macs_bed_treat_bdg.empty()) load_sort_reasons.push_back("--macs-bed-treat-bdg");
    if (!macs_bed_lambda_bdg.empty()) load_sort_reasons.push_back("--macs-bed-lambda-bdg");
    if (!macs_bed_ppois_bdg.empty()) load_sort_reasons.push_back("--macs-bed-ppois-bdg");
    std::string load_sort_why;
    for (const auto& r : load_sort_reasons)
      load_sort_why += (load_sort_why.empty() ? "" : ", ") + r;
    bool load_sort = !load_sort_reasons.empty();
    if (load_sort && bp.input_format == "BAM") {
      std::cerr << "Single-end BAM is read only by the streaming path; it cannot be combined with "
                << load_sort_why << "\n";
      return 2;
    }
    if (load_sort && !control.empty()) {
      std::cerr << "A single-end control (-c) is read only by the streaming path; it cannot be "
                   "combined with " << load_sort_why << "\n";
      return 2;
    }
    if (gsize_explicit && !macs_bed_egs_explicit) {
      // Reported, not refused: an existing Signac-profile command keeps running.
      if (load_sort)
        std::cerr << "[RapidMACS] -g/--gsize has no effect on the single-end load-and-sort path ("
                  << load_sort_why << "); use --effective-genome-size\n";
      else
        bp.effective_genome_size = frag_lambda_effective_genome;
    }
    chromap::peaks::Macs3BedCallPeakStats st;
    std::string err;
    std::unique_ptr<chromap::peaks::StageProfileCollector> bed_profile;
    std::unique_ptr<chromap::peaks::StageProfileTotalGuard> bed_profile_total;
    int64_t bed_profile_tags = 0;
    int64_t bed_profile_peaks = 0;
    if (!profile_stages_path.empty()) {
      bed_profile.reset(new chromap::peaks::StageProfileCollector(profile_stages_path));
      if (!bed_profile->IsOpen()) {
        std::cerr << "Failed to open --profile-stages output: " << profile_stages_path << "\n";
        return 1;
      }
      bed_profile_total.reset(new chromap::peaks::StageProfileTotalGuard(
          bed_profile.get(), chromap::peaks::StageProfileCollector::Now(), &bed_profile_tags,
          &bed_profile_peaks));
    }
    if (!load_sort) {
      using chromap::peaks::Macs3BedStreamStatus;
      const auto status = chromap::peaks::RunMacs3BedStreamCallPeak(
          bed_input, control, bp, peak_caller_threads, np, sm, &st, &err, bed_profile.get());
      if (status == Macs3BedStreamStatus::error) {
        std::cerr << err << "\n";
        return 1;
      }
      if (status == Macs3BedStreamStatus::unsorted) {
        // A regular file out of order was read again by the reader, which
        // sorted its tags in memory. What arrives here cannot be read twice.
        std::cerr << "Single-end input is not coordinate-sorted ("
                  << (bed_input == "-" ? "stdin" : bed_input + (control.empty() ? "" : " or " + control))
                  << "); sort it ("
                  << (bp.input_format == "BAM" ? "samtools sort" : "sort -k1,1 -k2,2n")
                  << ") or give it as a file, which is sorted in memory\n";
        return 1;
      }
    }
    if (load_sort) {
      if (peak_caller_threads > 1)
        std::cerr << "[RapidMACS] --peak-caller-threads " << peak_caller_threads
                  << " has no effect: the single-end load-and-sort path (" << load_sort_why
                  << ") runs one thread\n";
      if (!chromap::peaks::RunMacs3BedCallPeak(bed_input, bp, np, sm, &st, &err,
                                               bed_profile.get())) {
        std::cerr << err << "\n";
        return 1;
      }
    }
    bed_profile_tags = st.total_tags;
    bed_profile_peaks = st.peak_count;
    if (summary_written) return 0;
    if (!WriteMacsBedSummary(summary, argv_line, macs_profile,
                             bed_input, np, sm, bp, st,
                             have_projection ? &projection : nullptr)) {
      std::cerr << "Failed to write BED callpeak summary: " << summary << "\n";
      return 1;
    }
    return 0;
  }
  const bool bdgpeakcall_pair =
      !bdgpeakcall_input.empty() || !bdgpeakcall_output.empty();
  if (bdgpeakcall_pair &&
      (bdgpeakcall_input.empty() || bdgpeakcall_output.empty())) {
    std::cerr << "Both --bdgpeakcall-input and --bdgpeakcall-output are required "
                 "together.\n";
    return 2;
  }
  const bool need_fragment_input =
      !out_prefix.empty() || !pileup_bdg.empty() || !frag_span_pileup_bdg.empty() ||
      !frag_lambda_bdg.empty() || !frag_score_ppois_bdg.empty() ||
      !frag_score_fe_bdg.empty() || need_macs3_frag_np;
  if (need_fragment_input && input.empty()) {
    Usage();
    return 2;
  }
  if (!barcodes_path.empty() && (!need_fragment_input || !bdgpeakcall_input.empty())) {
    std::cerr << "--barcodes selects fragments of a peak call, and none was asked for: give "
                 "-n NAME or --outdir DIR, or --macs3-frag-narrowpeak and --macs3-frag-summits "
                 "(or --out-prefix)\n";
    return 2;
  }
  if (input.empty() && !bdgpeakcall_pair) {
    Usage();
    return 2;
  }
  if (!bdgpeakcall_pair && out_prefix.empty() && pileup_bdg.empty() &&
      frag_span_pileup_bdg.empty() && frag_lambda_bdg.empty() &&
      frag_score_ppois_bdg.empty() && frag_score_fe_bdg.empty() &&
      !need_macs3_frag_np) {
    Usage();
    std::cerr << "\nNo output was asked for. "
              << (input_format == "FRAG"
                      ? "On FRAG input give -n NAME or --outdir DIR for the peak files as MACS3 "
                        "names them, or --macs3-frag-narrowpeak and --macs3-frag-summits.\n"
                      : "Give -n NAME or --outdir DIR for the peak files as MACS names them, or "
                        "--out-prefix PREFIX.\n");
    return 2;
  }
  const bool need_bins = !out_prefix.empty() || !pileup_bdg.empty();
  if (need_bins && (bin_width < 1 || ext_size < 2 || (ext_size % 2) != 0)) {
    std::cerr
        << "Invalid --bin-width or --ext-size (ext-size must be even, >=2)\n";
    return 2;
  }
  if (frag_pileup_max_count < 0) {
    std::cerr << "Invalid --frag-pileup-max-count\n";
    return 2;
  }
  if (min_peak_bp < 0 || min_summit_cuts < 0) {
    std::cerr << "Invalid --min-peak-bp or --min-summit-cuts\n";
    return 2;
  }
  if (frag_lambda_slocal < 0 || frag_lambda_llocal < 1 ||
      (!control.empty() && frag_lambda_slocal > frag_lambda_llocal) ||
      frag_lambda_effective_genome < 1) {
    std::cerr << "Invalid --slocal/--llocal (the small window must not be wider than the large "
                 "one) or --frag-lambda-effective-genome\n";
    return 2;
  }
  if (bdgpeakcall_min_len < 1 || bdgpeakcall_max_gap < 0) {
    std::cerr << "Invalid --bdgpeakcall-min-len or --bdgpeakcall-max-gap\n";
    return 2;
  }
  if (macs3_frag_pvalue_explicit && macs3_frag_qvalue_explicit) {
    std::cerr << "--macs3-frag-pvalue and --macs3-frag-qvalue are mutually exclusive\n";
    return 2;
  }
  if (bdgpeakcall_cutoff_explicit && macs3_frag_qvalue_explicit) {
    std::cerr << "--bdgpeakcall-cutoff and --macs3-frag-qvalue are mutually exclusive\n";
    return 2;
  }
  if (std::isnan(bdgpeakcall_cutoff) || bdgpeakcall_cutoff < 0.f) {
    std::cerr << "Invalid --macs3-frag-pvalue or --bdgpeakcall-cutoff\n";
    return 2;
  }
  if (macs3_frag_qvalue_explicit &&
      (std::isnan(macs3_frag_qvalue) || macs3_frag_qvalue <= 0.0 ||
       macs3_frag_qvalue > 1.0)) {
    std::cerr << "--macs3-frag-qvalue must be in (0, 1]\n";
    return 2;
  }
  if (peak_caller_threads < 1) {
    std::cerr << "Invalid --peak-caller-threads\n";
    return 2;
  }
  if (fdr < 0.0 || fdr > 1.0 || pval < 0.0 || pval > 1.0) {
    return 2;
  }
  std::unique_ptr<chromap::peaks::StageProfileCollector> profile_coll;
  std::unique_ptr<chromap::peaks::StageProfileTotalGuard> profile_total_guard;
  int64_t profile_frags = 0;
  int64_t profile_out_peaks = 0;
  if (!profile_stages_path.empty()) {
    profile_coll.reset(new chromap::peaks::StageProfileCollector(profile_stages_path));
    if (!profile_coll->IsOpen()) {
      std::cerr << "Failed to open --profile-stages output: " << profile_stages_path << "\n";
      return 1;
    }
    profile_total_guard.reset(new chromap::peaks::StageProfileTotalGuard(
        profile_coll.get(), chromap::peaks::StageProfileCollector::Now(), &profile_frags,
        &profile_out_peaks));
  }
  if (!bdgpeakcall_input.empty()) {
    if (!chromap::peaks::RunMacs3StyleBdgPeakCallFromBedGraph(
            bdgpeakcall_input, bdgpeakcall_output, bdgpeakcall_cutoff,
            bdgpeakcall_min_len, bdgpeakcall_max_gap)) {
      std::cerr << "Failed MACS3-style bdgpeakcall diagnostic\n";
      return 1;
    }
    if (!need_fragment_input) {
      return 0;
    }
  }
  // The barcode allow-list, read once into an immutable hash table that every
  // reader thread shares. MACS3 decides the peak length and gap from the whole
  // file, before it selects; so do the readers here, which count every row.
  std::unique_ptr<const macs3::BarcodeSet> barcode_set;
  if (!barcodes_path.empty()) {
    std::string berr, bwarn;
    barcode_set = macs3::BarcodeSet::Load(barcodes_path, &berr, &bwarn);
    if (!barcode_set) {
      std::cerr << berr << "\n";
      return 2;
    }
    if (!bwarn.empty()) std::cerr << "[RapidMACS] warning: " << bwarn << "\n";
    std::cerr << "[RapidMACS] barcodes: " << barcode_set->size() << " distinct from "
              << barcode_set->lines() << " lines of " << barcodes_path << "; selecting the "
              << (control.empty() ? "treatment" : "treatment and the control") << "\n";
  }
  const macs3::BarcodeSet* const barcodes = barcode_set.get();

  // Streaming fast path: when only narrowPeak is requested (no diagnostic
  // bedGraph emission, no MACS3-style FRAG narrowPeak, no profile-stages
  // accounting), drain the fragments file through StreamingPeakCaller without
  // ever materializing the per-chrom fragment list. This is the default for
  // standalone rapidmacs invocations.
  const bool can_stream =
      input_format == "FRAG" && control.empty() && !out_prefix.empty() &&
      pileup_bdg.empty() && frag_span_pileup_bdg.empty() &&
      frag_lambda_bdg.empty() && frag_score_ppois_bdg.empty() &&
      frag_score_fe_bdg.empty() && !need_macs3_frag_np && !profile_coll;
  if (can_stream) {
    auto it = macs3::OpenFileFragmentIterator(input, 1, barcodes);
    if (!it || !it->Error().empty()) {
      std::cerr << "Failed to open fragments: " << input;
      if (it && !it->Error().empty()) std::cerr << ": " << it->Error();
      std::cerr << "\n";
      return 1;
    }
    macs3::StreamingParams sp;
    sp.bin_width = bin_width;
    sp.ext_size = ext_size;
    sp.local_window_bins = local_window;
    sp.fdr = fdr;
    sp.p_value = pval;
    sp.merge_bin_gap = merge_gap;
    macs3::StreamingPeakCaller scc(sp);
    std::string serr;
    std::vector<chromap::peaks::Peak> all;
    macs3::StreamingStats stream_stats;
    if (!scc.CallPeaks(*it, &all, &serr, &stream_stats)) {
      std::cerr << "fragments stream error: " << serr << "\n";
      return 1;
    }
    if (barcodes != nullptr && stream_stats.fragments_consumed == 0) {
      macs3::FragmentRowTotals t;
      it->RowTotals(&t);
      std::cerr << chromap::peaks::NoSelectedFragmentsMessage(*barcodes, "treatment", t.rows)
                << "\n";
      return 1;
    }
    if (min_peak_bp > 0 || min_summit_cuts > 0) {
      std::vector<chromap::peaks::Peak> keep;
      keep.reserve(all.size());
      for (const auto& p : all) {
        if (p.end <= p.start) continue;
        if (min_peak_bp > 0 && (p.end - p.start) < min_peak_bp) continue;
        if (min_summit_cuts > 0 && p.max_signal < min_summit_cuts) continue;
        keep.push_back(p);
      }
      all.swap(keep);
    }
    const std::string np = out_prefix + ".narrowPeak";
    const std::string sm = out_prefix + ".summary.tsv";
    if (!chromap::peaks::WriteNarrowPeak(np, all, name_prefix)) {
      std::cerr << "Failed to write " << np << "\n";
      return 1;
    }
    std::ostringstream pstr;
    pstr.setf(std::ios::fixed);
    pstr << "bin_width=" << bin_width << " ext_size=" << ext_size
         << " local_window_bins=" << local_window
         << " fdr=" << std::setprecision(4) << fdr << " p_value=" << pval
         << " merge_bin_gap=" << merge_gap << " min_peak_bp=" << min_peak_bp
         << " min_summit_cuts=" << min_summit_cuts << " input=" << input;
    if (!chromap::peaks::WriteRunSummaryTsv(sm, all, argv_line,
                                            pstr.str(), stream_stats.total_bins,
                                            stream_stats.saturated_bins)) {
      std::cerr << "Failed to write " << sm << "\n";
      return 1;
    }
    return 0;
  }

  // MACS3 FRAG streaming fast path: when only --macs3-frag-narrowpeak is
  // requested (no flags that need a materialized fragment list — the legacy
  // custom narrowPeak via --out-prefix, --pileup-bdg, or --frag-score-fe-bdg
  // each need direct fragment access), drain the FragmentIterator straight
  // into the workspace via RunMacs3FragPeakPipelineFromIterator. The
  // intermediate treat/lambda/ppois bedGraphs (--frag-span-pileup-bdg,
  // --frag-lambda-bdg, --frag-score-ppois-bdg) still emit because the
  // pipeline writes them from the workspace tracks.
  const bool can_iter_macs3_frag =
      input_format == "FRAG" && control.empty() && need_macs3_frag_np &&
      out_prefix.empty() && pileup_bdg.empty() &&
      frag_score_fe_bdg.empty();
  if (can_iter_macs3_frag) {
    chromap::peaks::Macs3FragPeakPipelineParams pr;
    pr.threshold_mode = macs3_frag_qvalue_explicit
                            ? chromap::peaks::Macs3FragThresholdMode::kQValue
                            : chromap::peaks::Macs3FragThresholdMode::kPValue;
    pr.bdgpeakcall_cutoff = bdgpeakcall_cutoff;
    pr.cutoff_is_qvalue = cutoff_is_qvalue;
    // CallPeakUnit stores pscore histogram keys and qscore values as float32
    // for FRAG as well as BAMPE/BEDPE.  Use that representation for every
    // callpeak-compatible path; the old round-5/double mode changed ATAC
    // q-values despite identical peak coordinates.
    pr.macs3_float_score_math = true;
    pr.qvalue_cutoff = macs3_frag_qvalue;
    pr.min_length = bdgpeakcall_min_len;
    pr.max_gap = bdgpeakcall_max_gap;
    pr.barcodes = barcodes;
    pr.min_length_from_rows = auto_min_length;
    pr.max_gap_from_rows = auto_max_gap;
    pr.frag_pileup_max_count = frag_pileup_max_count;
    pr.macs3_uint8_counts = frag_pileup_macs3_uint8;
    pr.byte_parity_summits = macs3_frag_summit_parity;
    pr.effective_genome_size = frag_lambda_effective_genome;
    pr.slocal_bp = frag_lambda_slocal;
    pr.llocal_bp = frag_lambda_llocal;
    pr.scale_to_large = scale_to_large;
    pr.no_lambda = macs_no_lambda;
    pr.call_summits = macs_bed_call_summits;
    pr.macs2_subpeaks = legacy_subpeaks;
    pr.legacy_slope = legacy_slope;
    pr.exact_rounding = exact_rounding;
    pr.score_pseudocount = frag_score_pseudocount;
    pr.fold_enrichment_cutoff = fe_cutoff;
    pr.peak_caller_threads = peak_caller_threads;
    pr.stream_score_mode = stream_score_mode;
    pr.name_prefix = name_prefix.empty() ? "NA" : name_prefix;
    if (bedgraph) pr.bedgraph_prefix = paired_bdg_prefix;
    pr.bedgraph_spmr = bedgraph_spmr;
    pr.bedgraph_spmr_macs2 = spmr_macs2;
    chromap::peaks::Macs3FragPeakPipelinePaths io;
    io.treat_bdg = frag_span_pileup_bdg;
    io.lambda_bdg = frag_lambda_bdg;
    io.ppois_bdg = !macs3_frag_ppois_override.empty() ? macs3_frag_ppois_override
                                                      : frag_score_ppois_bdg;
    std::string err;
    std::string work_dir;
    // With several threads, read a BGZF file as several pieces. This does not
    // apply to diagnostic tracks, or when the file cannot be cut or fails a check.
    bool pieces_ok = false;
    if (io.treat_bdg.empty() && io.lambda_bdg.empty() && io.ppois_bdg.empty() &&
        std::getenv("RAPIDMACS_FRAGMENT_SINGLE_STREAM") == nullptr &&
        chromap::peaks::RunMacs3FragPeakPipelineFromFragmentPieces(
            input, peak_caller_threads, pr, macs3_frag_narrowpeak_out, macs3_frag_summits_out,
            &pieces_ok, &err, profile_coll.get())) {
      if (!pieces_ok) {
        std::cerr << err << "\n";
        return 1;
      }
      return 0;
    }
    auto it = macs3::OpenFileFragmentIterator(input, peak_caller_threads, barcodes);
    if (!it || !it->Error().empty()) {
      std::cerr << "Failed to open fragments: " << input;
      if (it && !it->Error().empty()) std::cerr << ": " << it->Error();
      std::cerr << "\n";
      return 1;
    }
    // Consume sorted TSVs directly. Reopen a seekable file for the general
    // events workspace only after a reported chromosome or start violation.
    if (!chromap::peaks::RunMacs3FragPeakPipelineFromSortedIterator(
            *it, pr, io, macs3_frag_narrowpeak_out, macs3_frag_summits_out, "",
            "", &work_dir, &err, profile_coll.get())) {
      const bool sort_violation =
          err.find("not chrom-grouped") != std::string::npos ||
          err.find("not start-sorted") != std::string::npos;
      if (!sort_violation) {
        std::cerr << err << "\n";
        return 1;
      }
      if (bedgraph) {
        std::cerr << "-B/--bdg requires coordinate order. Please sort the input by chromosome and start.\n";
        return 1;
      }
      const std::string sweep_err = err;
      err.clear();
      auto fallback =
          macs3::OpenFileFragmentIterator(input, peak_caller_threads, barcodes);
      if (!fallback || !fallback->Error().empty()) {
        std::cerr << "[rapidmacs] sweep failed (" << sweep_err
                  << "); fallback re-open failed";
        if (fallback && !fallback->Error().empty())
          std::cerr << ": " << fallback->Error();
        std::cerr << "\n";
        return 1;
      }
      std::cerr << "[rapidmacs] sweep-line workspace rejected input ("
                << sweep_err
                << "); falling back to events-buffer workspace\n";
      if (!chromap::peaks::RunMacs3FragPeakPipelineFromIterator(
              *fallback, pr, io, macs3_frag_narrowpeak_out,
              macs3_frag_summits_out, "", "", &work_dir, &err,
              profile_coll.get())) {
        std::cerr << err << "\n";
        return 1;
      }
    }
    return 0;
  }

  std::vector<chromap::peaks::ChromFragments> chs;
  std::vector<chromap::peaks::ChromFragments> control_chs;
  chromap::peaks::FragmentInputStats treatment_stats;
  chromap::peaks::FragmentInputStats control_stats;
  using chromap::peaks::BamStreamResult;
  chromap::peaks::BamStreamTracks treatment_counts, control_counts;
  double treatment_fragment_length = 0.0;
  if (streamed) {
    const auto start = chromap::peaks::StageProfileCollector::Now();
    std::string error;
    chromap::peaks::BamReaderPool pool;
    std::vector<chromap::peaks::BamFragmentTotals> treatment_totals, control_totals;
    auto read_counts = [&](const std::vector<std::string>& paths, bool is_control,
                           chromap::peaks::BamStreamTracks* counts) {
      chromap::peaks::BamWindowParams windows;
      windows.pool = &pool;
      windows.control = is_control;
      windows.reader_command = is_control ? control_reader : treatment_reader;
      windows.treatment_local = control.empty() && (!macs_no_lambda || !frag_score_fe_bdg.empty());
      windows.bin_width = !is_control && !pileup_bdg.empty() ? bin_width : 0;
      windows.extension = ext_size;
      windows.slocal = frag_lambda_slocal;
      windows.llocal = frag_lambda_llocal;
      if (is_control && !macs_no_lambda)
        windows.d = int32_t(float(treatment_fragment_length));
      if (paths.size() > 1)
        return chromap::peaks::StreamPooledBamTracks(paths, peak_caller_threads, max_duplicates,
            windows, counts, is_control ? &control_totals : &treatment_totals, &error);
      const auto& path = paths.front();
      auto result = chromap::peaks::StreamBamTracks(path, peak_caller_threads, max_duplicates,
                                                    windows, counts, &error);
      if (result != BamStreamResult::unsorted) return result == BamStreamResult::ok;
      if (path == "-" || !windows.reader_command.empty()) {
        error = "BAM records out of coordinate order in non-seekable input " + path;
        return false;
      }
      std::cerr << "[RapidMACS] BAM records out of coordinate order in " << path
                << "; falling back to collect and sort for this file\n";
      return chromap::peaks::CountUnsortedBam(path, peak_caller_threads, max_duplicates, windows,
                                              counts, &error);
    };
    if (!read_counts(treatment_files, false, &treatment_counts)) {
      std::cerr << error << "\n";
      return 1;
    }
    int64_t length_bases = treatment_counts.stats.fragment_bp_parsed;
    int64_t length_count = treatment_counts.stats.fragments_parsed;
    if (bam_mean_mode == "macs3-last" && !treatment_totals.empty()) {
      length_bases = treatment_totals.back().bases;
      length_count = treatment_totals.back().count;
    }
    if (!length_count) {
      std::cerr << "No usable fragments for the treatment mean"
                << (bam_mean_mode == "macs3-last" ? " in " + treatment_files.back() : "") << "\n";
      return 1;
    }
    treatment_fragment_length = double(length_bases) / length_count;
    if (bam_mean_mode == "macs3-last") treatment_fragment_length = float(treatment_fragment_length);
    if (treatment_files.size() > 1 || !bam_mean_mode.empty()) {
      fprintf(stderr, "[RapidMACS] treatment_mean_mode=%s fragments=%lld bases=%lld mean_bp=%.9g\n",
              bam_mean_mode == "macs3-last" ? "macs3-last" : "pooled",
              (long long)length_count, (long long)length_bases, treatment_fragment_length);
    }
    if (!control_files.empty() && !read_counts(control_files, true, &control_counts)) {
      std::cerr << error << "\n";
      return 1;
    }
    treatment_stats = treatment_counts.stats;
    control_stats = control_counts.stats;
    profile_frags = treatment_stats.fragments_retained;
    if (profile_coll)
      profile_coll->Record("stream_bam_runs", start, chromap::peaks::StageProfileCollector::Now(),
                           profile_frags, treatment_counts.chroms.size(), 0, "live_integer_runs");
  }
  bool use_stream = streamed;
  if (text_streamed) {
    const auto start = chromap::peaks::StageProfileCollector::Now();
    const bool frag = input_format == "FRAG";
    chromap::peaks::TextFragmentOptions options;
    options.frag = frag;
    options.frag_max_count = frag_pileup_max_count;
    options.macs3_uint8_counts = frag_pileup_macs3_uint8;
    options.cap = frag ? -1 : max_duplicates;
    options.threads = peak_caller_threads;
    options.barcodes = frag ? barcodes : nullptr;
    options.windows.treatment_local = control.empty() && !macs_no_lambda;
    options.windows.slocal = frag_lambda_slocal;
    options.windows.llocal = frag_lambda_llocal;
    options.windows.fragment_windows = frag;
    std::string error;
    std::vector<chromap::peaks::BamFragmentTotals> treatment_totals, control_totals;
    // 0: streamed; 1: failed; 2: out of coordinate order.
    auto read_text = [&](const std::vector<std::string>& paths, bool is_control,
                         chromap::peaks::BamStreamTracks* counts,
                         std::vector<chromap::peaks::BamFragmentTotals>* totals) {
      chromap::peaks::TextFragmentOptions o = options;
      o.windows.control = is_control;
      if (is_control) o.windows.d = macs_no_lambda ? 0 : int32_t(float(treatment_fragment_length));
      chromap::peaks::TextFragmentStats text;
      const auto result = chromap::peaks::StreamTextFragments(paths, o, counts, totals, &text, &error);
      if (result == chromap::peaks::BamStreamResult::unsorted) return 2;
      if (result != chromap::peaks::BamStreamResult::ok) return 1;
      if (text.malformed) {
        std::cerr << "[RapidMACS] " << text.malformed << " BEDPE line"
                  << (text.malformed == 1 ? "" : "s") << " in the "
                  << (is_control ? "control" : "treatment")
                  << " could not be parsed and were skipped; examples:\n";
        for (const auto& example : text.examples) std::cerr << "[RapidMACS]   " << example << "\n";
      }
      const auto& st = counts->stats;
      std::fprintf(stderr,
                   "[RapidMACS] %s: %lld %s lines, %lld fragments parsed, %lld retained, "
                   "%lld coordinate duplicates removed, %lld lines skipped; %zu pieces, %d readers\n",
                   paths.size() == 1 ? paths[0].c_str() : "pooled text fragments",
                   static_cast<long long>(st.records_read), frag ? "FRAG" : "BEDPE",
                   static_cast<long long>(st.fragments_parsed),
                   static_cast<long long>(st.fragments_retained),
                   static_cast<long long>(st.duplicates_removed),
                   static_cast<long long>(st.records_skipped), text.pieces, text.readers);
      return 0;
    };
    auto unsorted_message = [&](const std::vector<std::string>& paths) {
      std::string names;
      for (const auto& x : paths) names += (names.empty() ? "" : ", ") + x;
      return names;
    };
    int status = read_text(treatment_files, false, &treatment_counts, &treatment_totals);
    if (status == 0) {
      int64_t length_bases = treatment_counts.stats.fragment_bp_parsed;
      int64_t length_count = treatment_counts.stats.fragments_parsed;
      if (bam_mean_mode == "macs3-last" && !treatment_totals.empty()) {
        length_bases = treatment_totals.back().bases;
        length_count = treatment_totals.back().count;
      }
      if (!length_count) {
        if (barcodes != nullptr && frag)
          std::cerr << chromap::peaks::NoSelectedFragmentsMessage(
                           *barcodes, "treatment", treatment_counts.stats.rows_parsed) << "\n";
        else
          std::cerr << "No usable fragments for the treatment mean in "
                    << unsorted_message(treatment_files) << "\n";
        return 1;
      }
      if (frag) {
        treatment_fragment_length = FragmentFileMeanLength(treatment_counts.stats);
      } else {
        // BEDPEParser.build_petrack: the float32 total divided by the count.
        treatment_fragment_length = static_cast<float>(
            static_cast<float>(length_bases) / static_cast<float>(length_count));
      }
      if (treatment_files.size() > 1 || !bam_mean_mode.empty()) {
        fprintf(stderr, "[RapidMACS] treatment_mean_mode=%s fragments=%lld bases=%lld mean_bp=%.9g\n",
                bam_mean_mode == "macs3-last" ? "macs3-last" : "pooled",
                (long long)length_count, (long long)length_bases, treatment_fragment_length);
      }
      if (!control_files.empty())
        status = read_text(control_files, true, &control_counts, &control_totals);
      if (status == 0 && barcodes != nullptr && frag && !control_files.empty() &&
          control_counts.stats.fragments_parsed == 0) {
        std::cerr << chromap::peaks::NoSelectedFragmentsMessage(
                         *barcodes, "control", control_counts.stats.rows_parsed) << "\n";
        return 1;
      }
    }
    if (status == 1) {
      std::cerr << error << "\n";
      return 1;
    }
    if (status == 2) {
      if (bedgraph) {
        std::cerr << "-B/--bdg requires coordinate order. Please sort the input by chromosome and start.\n";
        return 1;
      }
      // The sequential loader (collect and sort) reads each file again from
      // its start, as the paired-end fallback for unsorted BAM does.
      const bool single = treatment_files.size() == 1 && control_files.size() <= 1;
      if (!single) {
        std::cerr << "[RapidMACS] input out of coordinate order in "
                  << unsorted_message(treatment_files)
                  << (control_files.empty() ? "" : " or " + unsorted_message(control_files))
                  << "; pooled files must be coordinate-sorted (sort -k1,1 -k2,2n)\n";
        return 1;
      }
      if (input == "-" || control == "-") {
        std::cerr << "[RapidMACS] standard input is not coordinate-sorted; sort it "
                     "(sort -k1,1 -k2,2n)\n";
        return 1;
      }
      std::cerr << "[RapidMACS] " << input_format << " records out of coordinate order in "
                << unsorted_message(treatment_files)
                << (control_files.empty() ? "" : " or " + unsorted_message(control_files))
                << "; falling back to collect and sort\n";
      treatment_fragment_length = 0.0;
      treatment_counts = chromap::peaks::BamStreamTracks();
      control_counts = chromap::peaks::BamStreamTracks();
    } else {
      use_stream = true;
      treatment_stats = treatment_counts.stats;
      control_stats = control_counts.stats;
      profile_frags = treatment_stats.fragments_retained;
      if (profile_coll)
        profile_coll->Record("stream_text_runs", start, chromap::peaks::StageProfileCollector::Now(),
                             profile_frags, treatment_counts.chroms.size(), 0, "live_integer_runs");
    }
  }
  if (!use_stream) {
    const auto start = chromap::peaks::StageProfileCollector::Now();
    if (!LoadTreatmentAndControl(input_format, input, control, &chs,
                                 &treatment_stats, &control_chs,
                                 &control_stats, peak_caller_threads,
                                 max_duplicates, barcodes)) return 1;
    if (profile_coll) {
      const auto end = chromap::peaks::StageProfileCollector::Now();
      for (const auto& ch : chs) profile_frags += ch.frags.size();
      profile_coll->Record("load_fragments", start, end, profile_frags, chs.size(), 0, "");
      profile_coll->Record("sort_fragments_by_chrom", end, end, profile_frags, chs.size(), 0,
                           "included_in_load_fragments;not_timed_separately");
    }
  }
  if (!use_stream && treatment_stats.fragments_parsed > 0) {
    if (input_format == "FRAG") {
      treatment_fragment_length = FragmentFileMeanLength(treatment_stats);
    } else if (input_format == "BEDPE") {
      // BEDPEParser.build_petrack explicitly casts the accumulated length to
      // float32 before division; BAMPEParser divides the integer totals and
      // only rounds on assignment. The one-ULP distinction propagates into
      // paired-control score formatting on deep inputs.
      treatment_fragment_length = static_cast<float>(
          static_cast<float>(treatment_stats.fragment_bp_parsed) /
          static_cast<float>(treatment_stats.fragments_parsed));
    } else {
      treatment_fragment_length =
          static_cast<double>(treatment_stats.fragment_bp_parsed) /
          static_cast<double>(treatment_stats.fragments_parsed);
    }
  }
  if (treatment_fragment_length <= 0.0) {
    std::cerr << "Treatment contains no usable paired-end fragments\n";
    return 1;
  }
  const int32_t macs_default_peak_geometry =
      std::max<int32_t>(1, static_cast<int32_t>(treatment_fragment_length));
  if (auto_min_length) bdgpeakcall_min_len = macs_default_peak_geometry;
  if (auto_max_gap) bdgpeakcall_max_gap = macs_default_peak_geometry;
  if (input_format == "FRAG" && (auto_min_length || auto_max_gap))
    std::fprintf(stderr,
                 "[RapidMACS] fragment length of all rows%s: %.9g bp"
                 " (MACS3's d); minimum peak length %d, maximum gap %d\n",
                 barcodes != nullptr ? " before the barcode selection" : "",
                 treatment_fragment_length, bdgpeakcall_min_len, bdgpeakcall_max_gap);
  if (!control.empty() &&
      treatment_fragment_length > static_cast<double>(frag_lambda_llocal)) {
    std::cerr << "Treatment mean fragment length (" << treatment_fragment_length
              << " bp) exceeds --llocal " << frag_lambda_llocal << "\n";
    return 2;
  }
  if (!control.empty() && frag_lambda_slocal > 0 &&
      static_cast<int32_t>(static_cast<float>(treatment_fragment_length)) > frag_lambda_slocal) {
    std::cerr << "Treatment mean fragment length (" << treatment_fragment_length
              << " bp) exceeds --slocal " << frag_lambda_slocal << "\n";
    return 2;
  }
  if (!pileup_bdg.empty()) {
    if (!(use_stream ? chromap::peaks::WriteBamBinnedPileup(treatment_counts, pileup_bdg, bin_width)
                   : chromap::peaks::WritePileupBedGraph(pileup_bdg, chs, bin_width, ext_size))) {
      std::cerr << "Failed to write pileup bedGraph: " << pileup_bdg << "\n";
      return 1;
    }
  }
  if (need_macs3_frag_np) {
    chromap::peaks::Macs3FragPeakPipelineParams pr;
    pr.threshold_mode = macs3_frag_qvalue_explicit
                            ? chromap::peaks::Macs3FragThresholdMode::kQValue
                            : chromap::peaks::Macs3FragThresholdMode::kPValue;
    pr.bdgpeakcall_cutoff = bdgpeakcall_cutoff;
    pr.cutoff_is_qvalue = cutoff_is_qvalue;
    pr.macs3_float_score_math = true;
    pr.qvalue_cutoff = macs3_frag_qvalue;
    pr.min_length = bdgpeakcall_min_len;
    pr.max_gap = bdgpeakcall_max_gap;
    pr.frag_pileup_max_count = frag_pileup_max_count;
    pr.macs3_uint8_counts = frag_pileup_macs3_uint8;
    pr.byte_parity_summits = macs3_frag_summit_parity;
    pr.effective_genome_size = frag_lambda_effective_genome;
    pr.slocal_bp = frag_lambda_slocal;
    pr.llocal_bp = frag_lambda_llocal;
    pr.treatment_fragment_length_bp = treatment_fragment_length;
    pr.keep_duplicates_all = max_duplicates < 0;
    pr.scale_to_large = scale_to_large;
    pr.fragment_windows = input_format == "FRAG";
    pr.no_lambda = macs_no_lambda;
    pr.call_summits = macs_bed_call_summits;
    pr.macs2_subpeaks = legacy_subpeaks;
    pr.legacy_slope = legacy_slope;
    pr.exact_rounding = exact_rounding;
    pr.score_pseudocount = frag_score_pseudocount;
    pr.fold_enrichment_cutoff = fe_cutoff;
    pr.peak_caller_threads = peak_caller_threads;
    pr.stream_score_mode = stream_score_mode;
    pr.name_prefix = name_prefix.empty() ? "NA" : name_prefix;
    if (bedgraph) pr.bedgraph_prefix = paired_bdg_prefix;
    pr.bedgraph_spmr = bedgraph_spmr;
    pr.bedgraph_spmr_macs2 = spmr_macs2;
    chromap::peaks::Macs3FragPeakPipelinePaths io;
    io.treat_bdg = frag_span_pileup_bdg;
    io.lambda_bdg = frag_lambda_bdg;
    io.ppois_bdg = !macs3_frag_ppois_override.empty() ? macs3_frag_ppois_override
                                                         : frag_score_ppois_bdg;
    std::string err;
    std::string work_dir;
    const bool release_fragments_after_workspace = frag_score_fe_bdg.empty();
    const std::vector<chromap::peaks::ChromFragments>* control_ptr =
        control.empty() ? nullptr : &control_chs;
    if (use_stream && !frag_score_fe_bdg.empty() &&
        !chromap::peaks::WriteBamFoldEnrichment(treatment_counts, frag_score_fe_bdg,
                                                frag_lambda_effective_genome, frag_lambda_llocal,
                                                frag_score_pseudocount)) {
      std::cerr << "Failed to write MACS3-style FE score bedGraph\n";
      return 1;
    }
    if (use_stream && io.treat_bdg.empty() && io.lambda_bdg.empty() && io.ppois_bdg.empty()) {
      if (!chromap::peaks::CallBamStreamPeaks(
              &treatment_counts, control.empty() ? nullptr : &control_counts, pr,
              macs3_frag_narrowpeak_out, macs3_frag_summits_out, profile_coll.get(), &err)) {
        std::cerr << err << "\n";
        return 1;
      }
    } else if (use_stream) {
      chromap::peaks::Macs3FragPeakWorkspace workspace;
      const auto start = chromap::peaks::StageProfileCollector::Now();
      if (!chromap::peaks::BuildBamStreamTracks(treatment_counts,
              control.empty() ? nullptr : &control_counts, pr, &workspace)) {
        std::cerr << "Failed to build tracks from BAM coordinate counts\n";
        return 1;
      }
      treatment_counts = chromap::peaks::BamStreamTracks();
      control_counts = chromap::peaks::BamStreamTracks();
      if (profile_coll)
        profile_coll->Record("stream_scale_tracks", start,
                             chromap::peaks::StageProfileCollector::Now(), profile_frags,
                             workspace.chrom_names.size(), 0, "treatment_and_background");
      if (!chromap::peaks::RunMacs3FragPeakPipelineFromWorkspace(&workspace, pr, io,
              macs3_frag_narrowpeak_out, macs3_frag_summits_out, "", "", &work_dir,
              &err, profile_coll.get(), true)) {
        std::cerr << err << "\n";
        return 1;
      }
    } else if (!chromap::peaks::RunMacs3FragPeakPipelineFromFragments(
                   &chs, pr, io, macs3_frag_narrowpeak_out, macs3_frag_summits_out, "", "",
                   &work_dir, &err, profile_coll.get(), release_fragments_after_workspace,
                   control_ptr,
                   release_fragments_after_workspace && !control.empty() ? &control_chs
                                                                         : nullptr)) {
      std::cerr << err << "\n";
      return 1;
    }
    if (profile_coll && !macs3_frag_narrowpeak_out.empty()) {
      int64_t nb = 0, nl = 0;
      (void)chromap::peaks::StageProfileCollector::FileMetrics(macs3_frag_narrowpeak_out, &nb,
                                                               &nl);
      profile_out_peaks = nl;
    }
    if (!use_stream && !frag_score_fe_bdg.empty()) {
      if (!chromap::peaks::WriteFragMacs3BdgcmpScoreBedGraphs(
              "", frag_score_fe_bdg, chs, frag_pileup_max_count, frag_pileup_macs3_uint8,
              frag_lambda_effective_genome, frag_lambda_llocal, frag_score_pseudocount,
              input_format == "FRAG")) {
        std::cerr << "Failed to write MACS3-style FE score bedGraph\n";
        return 1;
      }
    }
  } else {
    if (!frag_span_pileup_bdg.empty()) {
      if (!chromap::peaks::WriteFragSpanPileupBedGraph(
              frag_span_pileup_bdg, chs, frag_pileup_max_count, frag_pileup_macs3_uint8)) {
        std::cerr << "Failed to write fragment-span pileup bedGraph: "
                  << frag_span_pileup_bdg << "\n";
        return 1;
      }
    }
    if (!frag_lambda_bdg.empty()) {
      if (!chromap::peaks::WriteFragMacs3NoControlLambdaBedGraph(
              frag_lambda_bdg, chs, frag_pileup_max_count, frag_pileup_macs3_uint8,
              frag_lambda_effective_genome, frag_lambda_llocal, input_format == "FRAG")) {
        std::cerr << "Failed to write frag lambda bedGraph: " << frag_lambda_bdg << "\n";
        return 1;
      }
    }
    if (!frag_score_ppois_bdg.empty() || !frag_score_fe_bdg.empty()) {
      if (!chromap::peaks::WriteFragMacs3BdgcmpScoreBedGraphs(
              frag_score_ppois_bdg, frag_score_fe_bdg, chs, frag_pileup_max_count,
              frag_pileup_macs3_uint8, frag_lambda_effective_genome, frag_lambda_llocal,
              frag_score_pseudocount, input_format == "FRAG")) {
        std::cerr << "Failed to write MACS3-style score bedGraph(s)\n";
        return 1;
      }
    }
  }
  if (paired_alignment_input || !control.empty()) {
    return 0;
  }
  if (out_prefix.empty()) {
    return 0;
  }
  std::vector<chromap::peaks::Peak> all;
  int64_t in_mem_total_bins = 0;
  int64_t in_mem_saturated_bins = 0;
  for (const chromap::peaks::ChromFragments& ch : chs) {
    std::vector<uint16_t> obs;
    int32_t max_c = 0;
    if (!chromap::peaks::BuildBinnedCutSignal(ch, bin_width, ext_size, &obs, &max_c)) {
      continue;
    }
    for (uint16_t v : obs) {
      ++in_mem_total_bins;
      if (v == 65535u) ++in_mem_saturated_bins;
    }
    std::vector<chromap::peaks::Peak> out;
    chromap::peaks::CallPeaksOnBins(ch.name, bin_width, obs, local_window, fdr, pval,
                                merge_gap, &out);
    for (const auto& p : out) {
      all.push_back(p);
    }
  }
  if (min_peak_bp > 0 || min_summit_cuts > 0) {
    std::vector<chromap::peaks::Peak> keep;
    keep.reserve(all.size());
    for (const auto& p : all) {
      if (p.end <= p.start) {
        continue;
      }
      if (min_peak_bp > 0 && (p.end - p.start) < min_peak_bp) {
        continue;
      }
      if (min_summit_cuts > 0 && p.max_signal < min_summit_cuts) {
        continue;
      }
      keep.push_back(p);
    }
    all.swap(keep);
  }
  const std::string np = out_prefix + ".narrowPeak";
  const std::string sm = out_prefix + ".summary.tsv";
  if (!chromap::peaks::WriteNarrowPeak(np, all)) {
    std::cerr << "Failed to write " << np << "\n";
    return 1;
  }
  std::ostringstream pstr;
  pstr.setf(std::ios::fixed);
  pstr << "bin_width=" << bin_width << " ext_size=" << ext_size
       << " local_window_bins=" << local_window << " fdr=" << std::setprecision(4) << fdr
       << " p_value=" << pval << " merge_bin_gap=" << merge_gap
       << " min_peak_bp=" << min_peak_bp << " min_summit_cuts=" << min_summit_cuts
       << " input=" << input;
  if (!chromap::peaks::WriteRunSummaryTsv(sm, all, argv_line, pstr.str(),
                                          in_mem_total_bins, in_mem_saturated_bins)) {
    std::cerr << "Failed to write " << sm << "\n";
    return 1;
  }
  return 0;
}
