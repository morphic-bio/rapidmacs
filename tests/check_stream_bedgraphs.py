#!/usr/bin/env python3
"""Compare complete -B tracks to frozen MACS3 3.1.0 checksums, or to a live MACS3."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "tests/fixtures"
GOLD = ROOT / "tests/golden/stream_bedgraphs.sha256"
TRACKS = ("x_treat_pileup.bdg", "x_control_lambda.bdg")


def inputs(work):
    paired = (FIX / "chipseq_ENCFF686KKV.chr21_20m_30m.bam",
              FIX / "chipseq_ENCFF181CXT.chr21_20m_30m.bam")
    bedpe = tuple(FIX / f"pe_fragments_{role}.chr21_20m_24m.bedpe.gz" for role in "tc")
    fragments = []
    for role, src in zip("tc", bedpe):
        path = work / f"{role}.frag"
        with gzip.open(src, "rt") as source, path.open("w") as out:
            for line in source:
                chrom, start, end = line.split()
                weight = 1 if int(end) - int(start) <= 200 else 2 + int(end) % 7
                print(chrom, start, end, "barcode", weight, sep="\t", file=out)
        fragments.append(path)
    return {"BAMPE": paired, "BEDPE": bedpe, "FRAG": fragments,
            "BED": (FIX / "se_ENCFF453EJM.chr21_20m_30m.trimmed.bed.gz",
                    FIX / "se_control.chr21_20m_30m.bed.gz"), "BAM": paired}


def arguments(fmt, treatment, control, controlled):
    args = ["-f", fmt, "-t", str(treatment), "-g", "hs", "-q", "0.05", "-n", "x"]
    if controlled:
        args.extend(["-c", str(control)])
    if fmt in ("BAM", "BED"):
        args.extend(["--nomodel", "--extsize", "200"])
    return args


def run(command, out):
    out.mkdir(exist_ok=True, parents=True)
    with (out / "run.log").open("wb") as log:
        subprocess.run(command, cwd=out, stdout=log, stderr=log, check=True)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def option_checks(work, cli):
    out = work / "cli"
    out.mkdir(exist_ok=True)
    bad = out / "unsorted"
    for flag in ("--macs-profile", "--input-fragments", "--macs-bed-load-sort",
                 "--broad", "--broad-cutoff", "--barcode-group-tsv", "--group-column",
                 "--cells", "--macs-bed-expand-counts", "--macs-bed-out", "--macs-bed-out-dir", "--pileup-bdg",
                 "--frag-span-pileup-bdg", "--frag-lambda-bdg", "--frag-score-ppois-bdg",
                 "--frag-score-fe-bdg", "--macs3-frag-ppois-bdg", "--macs-bed-treat-bdg",
                 "--macs-bed-lambda-bdg", "--macs-bed-ppois-bdg", "--bdgpeakcall-input",
                 "--bdgpeakcall-output"):
        args = [flag] if flag in ("--broad", "--macs-bed-load-sort", "--macs-bed-expand-counts") else [flag, "x"]
        result = subprocess.run([cli, *args, "--bdg"], cwd=out, capture_output=True, text=True)
        assert result.returncode and flag in result.stderr and "-B/--bdg" in result.stderr, flag
    for fmt, suffix in (("BEDPE", ""), ("FRAG", "\tbarcode\t1"), ("BED", "\t.\t0\t+")):
        bad.write_text(f"chr1\t90\t100{suffix}\nchr1\t10\t20{suffix}\n")
        for with_control in (False, True):
            args = [cli, "-B", "-f", fmt, "-t", str(bad), "-n", "x"]
            if fmt == "BED":
                args.append("--nomodel")
            if with_control:
                good = out / "sorted"
                good.write_text(f"chr1\t10\t20{suffix}\nchr1\t90\t100{suffix}\n")
                args[args.index(str(bad))] = str(good)
                args += ["-c", str(bad)]
            result = subprocess.run(args, cwd=out, capture_output=True, text=True)
            assert result.returncode and "sort the input" in result.stderr, (fmt, result.stderr)
            assert not list(out.glob("*.bdg")), fmt
    pe = FIX / "pe_fragments_t.chr21_20m_24m.bedpe.gz"
    frag = FIX / "summit_plateau_boundary.fragments.tsv"
    bed = FIX / "singleton_strands.bed"
    for fmt, path, flags, expected in [
            ("BEDPE", pe, [], "NA"),
            ("BED", bed, ["--nomodel"], "macs_bed"),
            ("FRAG", frag, ["--macs3-frag-narrowpeak", "chosen_peaks.narrowPeak"], "chosen"),
            ("FRAG", frag, ["--macs3-frag-summits", "only_summits.bed"], "only"),
            ("BEDPE", pe, ["-n", "label", "--out-prefix", "explicit_peaks"], "explicit_peaks")]:
        dest = out / expected
        dest.mkdir(exist_ok=True)
        run([cli, "-f", fmt, "-t", str(path), "--bdg", "--outdir", "results", *flags], dest)
        prefix = (dest / "results" if expected in ("NA", "macs_bed") else dest) / expected
        for suffix in ("_treat_pileup.bdg", "_control_lambda.bdg"):
            assert Path(str(prefix) + suffix).stat().st_size > 0, prefix
    result = subprocess.run([cli, "-f", "FRAG", "-t", str(frag), "--out-prefix", "legacy", "-B"],
                            cwd=out, capture_output=True, text=True)
    assert result.returncode and "--out-prefix" in result.stderr and "-B/--bdg" in result.stderr
    print("PASS option conflicts, unsorted text, filenames and --outdir", flush=True)


def check_tails(work, options, checks):
    inputs = []
    for role, ends in (("treat", (3000, 700)), ("control", (800, 4200))):
        path = work / (role + ".bedpe")
        with path.open("w") as out:
            for chrom, last in zip(("chr2", "chr10", role), (*ends, 1500)):
                for start in [0, 10, 20, 50, *range(251, 410, 5), last, last + 10]:
                    print(chrom, start, start + 16, sep="\t", file=out)
        inputs.append(str(path))
    for case, flags in (("local", []), ("nolambda", ["--nolambda"]),
                        ("precision", ["--llocal", "2000000", "--slocal", "0"])):
        dest = work / ("tails_" + case)
        args = ["-f", "BEDPE", "-t", inputs[0], "-c", inputs[1], "-g", "100000000",
                "-n", "x", "--keep-dup", "all", "-B", *flags]
        run([options.rapidmacs, *args], dest)
        if options.macs3:
            run([options.macs3, "callpeak", *args], dest / "reference")
        for track in TRACKS:
            if options.macs3:
                subprocess.run(["cmp", dest / track, dest / "reference" / track], check=True)
            assert digest(dest / track) == checks["tails_" + case + "/" + track]
    # Each endpoint changes the large window by less than 1e-5. Consecutive
    # changes eventually cross that threshold relative to the last emitted run.
    epsilon = work / "epsilon.bedpe"
    with epsilon.open("w") as out:
        for start in range(1100000, 1104000, 100):
            print("chr1", start, start + 12, sep="\t", file=out)
    args = ["-f", "BEDPE", "-t", str(epsilon), "--llocal", "2000000", "-g", "1000000000",
            "--keep-dup", "all", "-B", "-n", "x"]
    dest = work / "epsilon"
    run([options.rapidmacs, *args], dest)
    if options.macs3:
        run([options.macs3, "callpeak", *args], dest / "reference")
    for track in TRACKS:
        if options.macs3:
            subprocess.run(["cmp", dest / track, dest / "reference" / track], check=True)
        assert digest(dest / track) == checks["epsilon/" + track]
    print("PASS chromosome order, unequal tails and sub-precision level changes", flush=True)


def check_unsorted_bampe(work, cli):
    if not shutil.which("samtools"):
        print("SKIP unsorted BAMPE fixture generation requires samtools")
        return
    # Both files contain the same alignments. Reverse coordinate order to
    # exercise the announced collect-and-sort fallback through the shared scorer.
    rows = []
    for i in range(20):
        left, right = 51 + i * 9, 101 + i * 9
        for flag, pos, mate, length in [(99, left, right, 60), (147, right, left, -60)]:
            rows.append((pos, f"r{i}\t{flag}\tchr1\t{pos}\t60\t10M\t=\t{mate}\t{length}\tAAAAAAAAAA\tIIIIIIIIII"))
    for unsorted in (False, True):
        dest = work / ("unsorted_bampe" if unsorted else "sorted_bampe")
        dest.mkdir(exist_ok=True)
        sam = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:2000\n" + "".join(
            row + "\n" for _, row in sorted(rows, reverse=unsorted))
        subprocess.run(["samtools", "view", "-b", "-o", dest / "input.bam", "-"],
                       input=sam, text=True, check=True)
        run([cli, "-f", "BAMPE", "-t", "input.bam", "-n", "x", "-B"], dest)
        if unsorted:
            assert "falling back to collect and sort" in (dest / "run.log").read_text()
            for track in TRACKS:
                subprocess.run(["cmp", dest / track, work / "sorted_bampe" / track], check=True)
    print("PASS unsorted BAMPE fallback and both complete tracks", flush=True)


def matrix(work, options):
    option_checks(work, options.rapidmacs)
    checks = {name: checksum for checksum, name in (line.split() for line in GOLD.read_text().splitlines())}
    check_tails(work, options, checks)
    check_unsorted_bampe(work, options.rapidmacs)
    for fmt, (treatment, control) in inputs(work).items():
        for controlled in (False, True):
            case = fmt + ("_tc" if controlled else "_t")
            args = arguments(fmt, treatment, control, controlled)
            for n in options.threads:
                out = work / f"{case}_{n}"
                run([options.rapidmacs, *args, "-B", "--peak-caller-threads", str(n)], out)
                if options.macs3:
                    ref = out / "reference"
                    run([options.macs3, "callpeak", *args, "-B", "--threads", str(n)], ref)
                for track in TRACKS:
                    checksum = digest(out / track)
                    if options.macs3:
                        subprocess.run(["cmp", out / track, ref / track], check=True)
                    assert checksum == checks[f"{case}/{track}"], (case, n, track, checksum)
                print(f"PASS {case} {n}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rapidmacs", default=os.environ.get("RAPIDMACS", str(ROOT / "bin/rapidmacs")))
    parser.add_argument("--macs3", help="also compare both whole files to a MACS3 3.1.0 executable")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 8, 24])
    parser.add_argument("--workdir", type=Path, help="keep logs and tracks in this directory")
    options = parser.parse_args()
    if options.macs3 and subprocess.check_output([options.macs3, "--version"]).strip() != b"macs3 3.1.0":
        parser.error("--macs3 must be version 3.1.0")
    if options.workdir:
        options.workdir.mkdir(parents=True, exist_ok=True)
        matrix(options.workdir.resolve(), options)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            matrix(Path(tmp), options)
