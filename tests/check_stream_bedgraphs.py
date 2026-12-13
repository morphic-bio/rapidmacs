#!/usr/bin/env python3
"""Compare complete -B tracks to frozen MACS3 3.1.0 checksums, or to a live MACS3.

With --SPMR the tracks are also compared to frozen MACS2 2.2.9.1 checksums, or
to a live MACS2 (--macs2), whose values differ from MACS3's in the last digit.
"""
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


def run(command, out, env=None):
    out.mkdir(exist_ok=True, parents=True)
    with (out / "run.log").open("wb") as log:
        subprocess.run(command, cwd=out, stdout=log, stderr=log, check=True,
                       env=dict(os.environ, **env) if env else None)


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
    # Broad peaks are not implemented: the options are refused on their own, with -B too.
    for flag in ("--broad", "--broad-cutoff"):
        result = subprocess.run([cli, flag, "--bdg"], cwd=out, capture_output=True, text=True)
        assert result.returncode == 2 and f"{flag} is not implemented" in result.stderr, flag
    for flag in ("--macs-profile", "--input-fragments", "--macs-bed-load-sort",
                 "--barcode-group-tsv", "--group-column",
                 "--macs-bed-expand-counts", "--macs-bed-out", "--macs-bed-out-dir", "--pileup-bdg",
                 "--frag-span-pileup-bdg", "--frag-lambda-bdg", "--frag-score-ppois-bdg",
                 "--frag-score-fe-bdg", "--macs3-frag-ppois-bdg", "--macs-bed-treat-bdg",
                 "--macs-bed-lambda-bdg", "--macs-bed-ppois-bdg", "--bdgpeakcall-input",
                 "--bdgpeakcall-output"):
        args = [flag] if flag in ("--macs-bed-load-sort", "--macs-bed-expand-counts") else [flag, "x"]
        result = subprocess.run([cli, *args, "--bdg"], cwd=out, capture_output=True, text=True)
        assert result.returncode and flag in result.stderr and "-B/--bdg" in result.stderr, flag
    # --cells is the list of the BED projection, which -B refuses above (--input-fragments).
    # On a FRAG peak call it stands for --barcodes and -B writes the tracks of the selected
    # fragments (tests/run_frag_barcodes.sh); without a treatment it is refused under that name.
    result = subprocess.run([cli, "--cells", "x", "--bdg"], cwd=out, capture_output=True, text=True)
    assert result.returncode and "--barcodes" in result.stderr, "--cells"
    for fmt, suffix in (("BEDPE", ""), ("FRAG", "\tbarcode\t1"), ("BED", "\t.\t0\t+")):
        bad.write_text(f"chr1\t90\t100{suffix}\nchr1\t10\t20{suffix}\n")
        good = out / "sorted"
        good.write_text(f"chr1\t10\t20{suffix}\nchr1\t90\t100{suffix}\n")
        for with_control in (False, True):
            args = [cli, "-B", "-f", fmt, "-t", str(bad), "-n", "x"]
            if fmt == "BED":
                args.append("--nomodel")
            if with_control:
                args[args.index(str(bad))] = str(good)
                args += ["-c", str(bad)]
            result = subprocess.run(args, cwd=out, capture_output=True, text=True)
            if fmt == "BED":
                # A single-end BED file out of order, treatment or control, is read again and
                # sorted in memory. The tracks are those of the sorted file.
                assert result.returncode == 0 and "sorting the tags in memory" in result.stderr, result.stderr
                want = [str(good) if a == str(bad) else "y" if a == "x" else a for a in args]
                run(want, out)
                for track in ("_treat_pileup.bdg", "_control_lambda.bdg"):
                    assert (out / ("x" + track)).read_bytes() == (out / ("y" + track)).read_bytes(), track
                    assert (out / ("x" + track)).stat().st_size > 0, track
                for made in list(out.glob("x_*")) + list(out.glob("y_*")):
                    made.unlink()
                continue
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
    # MACS accepts --SPMR without -B and writes no track; so does RapidMACS, and says so.
    dest = out / "spmr_alone"
    dest.mkdir(exist_ok=True)
    result = subprocess.run([cli, "-f", "BEDPE", "-t", str(pe), "--SPMR", "--out-prefix", "alone"],
                            cwd=dest, capture_output=True, text=True)
    assert not result.returncode and "--SPMR has no effect without -B" in result.stderr, result.stderr
    assert (dest / "alone.narrowPeak").stat().st_size > 0 and not list(dest.glob("*.bdg"))
    # A control that shares no chromosome with the treatment is refused, with --nolambda too.
    dest = out / "no_shared_chromosome"
    dest.mkdir(exist_ok=True)
    (dest / "t").write_text("".join(f"chr1\t{100 + i}\t{300 + i}\n" for i in range(50)))
    (dest / "c").write_text("".join(f"chr2\t{100 + i}\t{300 + i}\n" for i in range(50)))
    for flags in ([], ["--nolambda"]):
        result = subprocess.run([cli, "-f", "BEDPE", "-t", "t", "-c", "c", "-n", "x", "-B", *flags],
                                cwd=dest, capture_output=True, text=True)
        assert result.returncode and "no shared scoreable chromosomes" in result.stderr, (flags, result.stderr)
        assert not list(dest.glob("x_*")), flags
    print("PASS option conflicts, unsorted text, filenames and --outdir", flush=True)


def check_output_safety(work, cli):
    """No input or other output is overwritten, and a failed export changes nothing."""
    rows = {"BEDPE": "chr1\t{0}\t{1}\n", "FRAG": "chr1\t{0}\t{1}\tAC\t1\n",
            "BED": "chr1\t{0}\t{1}\t.\t0\t+\n"}

    def fresh(name, fmt="BEDPE"):
        dest = work / "safety" / name
        dest.mkdir(parents=True)
        (dest / "in").write_text("".join(rows[fmt].format(10000 + 7 * i, 10200 + 7 * i) for i in range(400)))
        return dest

    def snapshot(dest):
        return {p.name: p.read_bytes() for p in dest.iterdir() if p.is_file() and not p.is_symlink()}

    def call(dest, fmt, treatment, *extra, stdin=None):
        args = [cli, "-f", fmt, "-t", treatment, "-g", "1000000", "-n", "x", "-B", *extra]
        if fmt == "BED":
            args.append("--nomodel")
        if stdin is None:
            return subprocess.run(args, cwd=dest, capture_output=True, text=True)
        with (dest / stdin).open() as source:
            return subprocess.run(args, cwd=dest, capture_output=True, text=True, stdin=source)

    for fmt in rows:
        for track in TRACKS:
            for link in ("name", "symlink", "hardlink", "dotpath", "control"):
                dest = fresh(f"{fmt}_{track}_{link}", fmt)
                treatment, extra = track, []
                if link == "name":
                    (dest / "in").rename(dest / track)
                elif link == "symlink":
                    (dest / track).symlink_to("in")
                    treatment = "in"
                elif link == "hardlink":
                    os.link(dest / "in", dest / track)
                    treatment = "in"
                elif link == "dotpath":
                    (dest / "in").rename(dest / track)
                    treatment = "./../" + dest.name + "/" + track
                else:
                    shutil.copy(dest / "in", dest / track)
                    treatment, extra = "in", ["-c", track]
                before = snapshot(dest)
                result = call(dest, fmt, treatment, *extra)
                assert result.returncode == 2 and "is also the input" in result.stderr, (fmt, track, link, result.stderr)
                assert snapshot(dest) == before, (fmt, track, link)
    peaks = "--macs3-frag-narrowpeak", "--macs3-frag-summits"
    bed = "--macs-bed-peaks-out", "--macs-bed-summits-out"
    for fmt, (np, sm) in (("BEDPE", peaks), ("FRAG", peaks), ("BED", bed)):
        for case, extra in {
                "summits_lambda": [np, "x_peaks.narrowPeak", sm, "x_control_lambda.bdg"],
                "summits_treat": [np, "x_peaks.narrowPeak", sm, "./x_treat_pileup.bdg"],
                "peaks_summits": [np, "x_peaks.narrowPeak", sm, "x_peaks.narrowPeak"],
                "profile_lambda": [np, "x_peaks.narrowPeak", sm, "x_summits.bed",
                                   "--profile-stages", "x_control_lambda.bdg"]}.items():
            dest = fresh(f"{fmt}_{case}", fmt)
            before = snapshot(dest)
            result = call(dest, fmt, "in", *extra)
            assert result.returncode == 2 and "same file" in result.stderr, (fmt, case, result.stderr)
            assert snapshot(dest) == before, (fmt, case)
    for fmt in rows:
        for track in TRACKS:
            for spelling in ("-", "/dev/stdin", "/dev/fd/0"):
                dest = fresh(f"{fmt}_{track}_stdin_{spelling.replace('/', '_')}", fmt)
                (dest / "in").rename(dest / track)
                before = snapshot(dest)
                result = call(dest, fmt, spelling, stdin=track)
                assert result.returncode and ("is also the input" in result.stderr or fmt == "FRAG"), \
                    (fmt, track, spelling, result.stderr)
                assert snapshot(dest) == before, (fmt, track, spelling)
        # A call that fails at its peak files leaves both earlier tracks.
        for peak in ("x_peaks.narrowPeak", "x_summits.bed"):
            dest = fresh(f"{fmt}_peaks_{peak}", fmt)
            (dest / peak).mkdir()
            for track in TRACKS:
                (dest / track).write_text("earlier track\n")
            result = call(dest, fmt, "in")
            assert result.returncode, (fmt, peak, result.stderr)
            assert all((dest / t).read_text() == "earlier track\n" for t in TRACKS), (fmt, peak)
            assert not list(dest.glob(".rapidmacs-*")), (fmt, peak)
        if fmt == "BED":
            for kind in ("directory", "readonly"):
                dest = fresh(f"{fmt}_summary_{kind}", fmt)
                (dest / "s").mkdir()
                if kind == "directory":
                    (dest / "s" / "sum.tsv").mkdir()
                else:
                    if os.geteuid() == 0:
                        continue
                    (dest / "s").chmod(0o500)
                for track in TRACKS:
                    (dest / track).write_text("earlier track\n")
                result = call(dest, fmt, "in", "--macs-bed-summary", "s/sum.tsv")
                (dest / "s").chmod(0o700)
                assert result.returncode and "summary" in result.stderr, (kind, result.stderr)
                assert all((dest / t).read_text() == "earlier track\n" for t in TRACKS), kind
                assert not list(dest.glob(".rapidmacs-*")), kind
        # The longest name the file system takes is enough for a track.
        dest = fresh(f"{fmt}_long", fmt)
        limit = os.pathconf(dest, "PC_NAME_MAX")
        stem = "x" * (limit - len("_control_lambda.bdg"))
        np, sm = ("--macs-bed-peaks-out", "--macs-bed-summits-out") if fmt == "BED" else \
                 ("--macs3-frag-narrowpeak", "--macs3-frag-summits")
        result = call(dest, fmt, "in", np, stem + ".bed", sm, "s.bed")
        assert result.returncode == 0 and (dest / (stem + "_control_lambda.bdg")).stat().st_size > 0, (fmt, result.stderr)
    probe = work / "safety" / "Probe"
    probe.write_text("")
    if (work / "safety" / "pROBE").exists():  # a disk that does not distinguish case
        dest = fresh("case")
        result = call(dest, "BEDPE", "in", peaks[0], "x_peaks.narrowPeak", peaks[1], "X_Control_Lambda.bdg")
        assert result.returncode == 2 and "same file" in result.stderr, result.stderr
        assert [p.name for p in dest.iterdir()] == ["in"], list(dest.iterdir())
    for fmt in rows:
        for track, other in (TRACKS, TRACKS[::-1]):
            dest = fresh(f"{fmt}_failed_{track}", fmt)
            (dest / other).write_text("earlier track\n")
            (dest / track).mkdir()
            result = call(dest, fmt, "in")
            assert result.returncode and "Cannot open bedGraph" in result.stderr, (fmt, track, result.stderr)
            assert (dest / other).read_text() == "earlier track\n", (fmt, track)
            assert not list(dest.glob(".rapidmacs-*")), (fmt, track)
        limited = subprocess.run(["bash", "-c", "trap '' XFSZ; ulimit -f 4; head -c 20000 /dev/zero > probe"],
                                 cwd=work, capture_output=True)
        if limited.returncode == 0:
            print("SKIP a full disk: no file size limit here (emulation)", flush=True)
        else:
            # The tracks cannot be written: the limit is less than either of them.
            dest = fresh(f"{fmt}_full", fmt)
            for track in TRACKS:
                (dest / track).write_text("earlier track\n")
            result = subprocess.run(["bash", "-c", "trap '' XFSZ; ulimit -f 4; exec \"$@\"", "limited", cli, "-f", fmt, "-t", "in",
                                     "-g", "1000000", "-n", "x", "-B", *(["--nomodel"] if fmt == "BED" else [])],
                                    cwd=dest, capture_output=True, text=True)
            assert result.returncode and "Cannot write" in result.stderr, (fmt, result.stderr)
            assert all((dest / t).read_text() == "earlier track\n" for t in TRACKS), fmt
            assert not list(dest.glob(".rapidmacs-*")), fmt
        dest = fresh(f"{fmt}_replace", fmt)
        (dest / "real").mkdir()
        (dest / TRACKS[0]).symlink_to("real/track")
        (dest / TRACKS[1]).write_text("earlier track\n")
        (dest / TRACKS[1]).chmod(0o640)
        result = call(dest, fmt, "in", "--profile-stages", "stages.tsv")
        assert result.returncode == 0, (fmt, result.stderr)
        assert (dest / TRACKS[0]).is_symlink() and (dest / "real/track").stat().st_size > 0, fmt
        assert (dest / TRACKS[1]).stat().st_mode & 0o777 == 0o640, fmt
        assert not list(dest.rglob(".rapidmacs-*")), fmt
        row = [l.split("\t") for l in (dest / "stages.tsv").read_text().splitlines() if l.startswith("write_bedgraphs")]
        texts = [(dest / t).read_text() for t in TRACKS]
        assert [int(x) for x in row[0][6:8]] == [sum(t.count("\n") for t in texts), sum(map(len, texts))], row
    print("PASS no input or output is overwritten, failed exports change nothing, profile counts", flush=True)


def check_exceptions(work, options):
    """Inputs on which the tracks differ from MACS3 3.1.0's and RapidMACS's are kept."""
    dest = work / "exception_negative"
    dest.mkdir()
    (dest / "in").write_text("".join(f"chr1\t{50 + 9 * i}\t{250 + 9 * i}\tAC\t1\n" for i in range(300)))
    args = ["-f", "FRAG", "-t", "in", "-g", "1000000", "-q", "0.05", "-n", "x", "-B"]
    run([options.rapidmacs, *args], dest)

    def rows(path):
        return [line.split() for line in path.read_text().splitlines()]

    def clipped(track):
        out = []
        for chrom, start, end, value in track:
            start, end = max(0, int(start)), int(end)
            if end <= start:
                continue
            if out and out[-1][0] == chrom and out[-1][2] == start and out[-1][3] == value:
                out[-1][2] = end
            else:
                out.append([chrom, start, end, value])
        return out
    for track in TRACKS:
        assert int(rows(dest / track)[0][1]) == 0 and all(0 <= int(r[1]) < int(r[2]) for r in rows(dest / track))
    assert rows(dest / TRACKS[1]) == [["chr1", "0", "2941", "6.00000"]]
    if options.macs3:
        ref = dest / "reference"
        ref.mkdir()
        shutil.copy(dest / "in", ref / "in")
        run([options.macs3, "callpeak", *args], ref)
        assert any(int(r[2]) < 0 for r in rows(ref / TRACKS[1])), "MACS3 no longer writes negative coordinates"
        for track in TRACKS:
            assert clipped(rows(ref / track)) == clipped(rows(dest / track)), track
    dest = work / "exception_one_base"
    dest.mkdir()
    (dest / "t").write_text("chr1\t10000\t10001\nchr1\t11000\t11001\n")
    (dest / "c").write_text("chr1\t9000\t9001\nchr1\t12000\t12001\n")
    args = ["-f", "BEDPE", "-t", "t", "-c", "c", "-g", "1000000", "-q", "0.05", "-n", "x", "-B"]
    run([options.rapidmacs, *args], dest)
    depth = {tuple(map(int, r[1:3])): r[3] for r in rows(dest / TRACKS[0])}
    assert depth[(10000, 10001)] == "1.00000" and depth[(11000, 11001)] == "1.00000", depth
    if options.macs3:
        ref = dest / "reference"
        ref.mkdir()
        for name in "tc":
            shutil.copy(dest / name, ref / name)
        run([options.macs3, "callpeak", *args], ref)
        assert int(rows(ref / TRACKS[0])[-1][2]) == 9000, "MACS3's one-base treatment track has changed"
    dest = work / "exception_weight"
    dest.mkdir()
    with (dest / "in").open("w") as out:
        # 30 million counted fragments at one locus, more than a float32 sum counts exactly (MACS3 issue 834)
        for i in range(120000):
            print("chr1", 100000 + i % 2000, 100200 + i % 2000, "b", 250, sep="\t", file=out)
        print("chr1", 300000, 300200, "b", 1, sep="\t", file=out)
    subprocess.run("LC_ALL=C sort -k1,1 -k2,2n -k3,3n in > sorted && mv sorted in", shell=True, cwd=dest, check=True)
    args = ["-f", "FRAG", "-t", "in", "-g", "100000000", "-q", "0.05", "-n", "x", "-B"]

    def at(path, position):
        return [float(r[3]) for r in rows(path) if int(r[1]) <= position < int(r[2])]
    run([options.rapidmacs, *args], dest)
    # 30,000,000 fragments of 200 bp in a 10 kb window: 200 / 10,000 of them at every base
    assert at(dest / TRACKS[1], 100500) == [600000.0], at(dest / TRACKS[1], 100500)
    if options.macs3:
        ref = dest / "reference"
        ref.mkdir()
        shutil.copy(dest / "in", ref / "in")
        run([options.macs3, "callpeak", *args], ref)
        assert at(ref / TRACKS[1], 100500) != [600000.0], "MACS3's local background is exact now"
    print("PASS the three documented differences from MACS3 3.1.0 tracks", flush=True)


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
        # The fallback writes the same --SPMR tracks too, in each mode.
        for mode, flags in (("spmr", ["--SPMR"]), ("spmr_macs3", ["--SPMR", "--macs3"])):
            run([cli, "-f", "BAMPE", "-t", "../input.bam", "-n", "x", "-B", *flags], dest / mode)
        if unsorted:
            assert "falling back to collect and sort" in (dest / "run.log").read_text()
            for track in TRACKS:
                subprocess.run(["cmp", dest / track, work / "sorted_bampe" / track], check=True)
                for mode in ("spmr", "spmr_macs3"):
                    subprocess.run(["cmp", dest / mode / track, work / "sorted_bampe" / mode / track], check=True)
                    assert digest(dest / mode / track) != digest(dest / track), (mode, track)
    print("PASS unsorted BAMPE fallback and both complete tracks, with --SPMR too", flush=True)


def reference_inputs(work):
    """Copies inside the working directory, the only one a MACS2 container sees."""
    data = work / "inputs"
    data.mkdir(exist_ok=True)

    def local(path):
        path = Path(path)
        if not (data / path.name).exists():
            shutil.copy(path, data / path.name)
        return data / path.name
    return local


def check_spmr(work, options, checks, golden):
    """-B --SPMR: MACS2's values by default, MACS3's with --macs3; peaks unchanged."""
    local = reference_inputs(work)
    last = options.threads[-1]

    def reference(tool, args, dest):
        # MACS2 runs in the working directory with --outdir, so that a container sees the inputs.
        dest.mkdir(parents=True, exist_ok=True)
        command = [tool, "callpeak", *args, "-B", "--SPMR", "--outdir", str(dest)]
        with (dest / "run.log").open("wb") as log:
            subprocess.run(command, cwd=work, stdout=log, stderr=log, check=True)

    def compare(name, out, tool, args):
        """RapidMACS's two tracks in `out` against the frozen sums, and a live reference if given."""
        if tool:
            reference(tool, args, out / "reference")
        for track in TRACKS:
            if tool:
                subprocess.run(["cmp", out / track, out / "reference" / track], check=True)
                golden.append(f"{digest(out / 'reference' / track)}  {name}/{track}")
            if not options.print_spmr_golden:
                assert digest(out / track) == checks[f"{name}/{track}"], (name, track)

    for fmt, (treatment, control) in inputs(work).items():
        treatment, control = local(treatment), local(control)
        for controlled in (False, True):
            case = fmt + ("_tc" if controlled else "_t")
            args = arguments(fmt, treatment, control, controlled)
            tracks = {}
            for mode, flags in (("macs3", ["--macs3"]), ("macs2", [])):
                for n in (1, last):
                    out = work / f"spmr_{mode}_{case}_{n}"
                    run([options.rapidmacs, *args, *flags, "-B", "--SPMR", "--peak-caller-threads", str(n)], out)
                    tracks[(mode, n)] = [digest(out / track) for track in TRACKS]
                assert tracks[(mode, 1)] == tracks[(mode, last)], (case, mode, "threads")
                # The frozen sums are MACS3 3.1.0's for --macs3 and MACS2 2.2.9.1's for the
                # default mode. MACS2 does not read fragment files: there both modes divide.
                if mode == "macs3":
                    compare(f"spmr_macs3/{case}", out, options.macs3, args)
                elif fmt != "FRAG":
                    compare(f"spmr_macs2/{case}", out, options.macs2, args)
                else:
                    assert tracks[("macs2", 1)] == tracks[("macs3", 1)], (case, "fragment file modes")
            # --SPMR changes the tracks and nothing else.
            spmr, plain = work / f"spmr_macs3_{case}_{last}", work / f"{case}_{last}"
            for name in ("x_peaks.narrowPeak", "x_summits.bed"):
                subprocess.run(["cmp", spmr / name, plain / name], check=True)
            for track in TRACKS:
                assert digest(spmr / track) != digest(plain / track), (case, track)
            if fmt != "FRAG":
                assert tracks[("macs2", 1)] != tracks[("macs3", 1)], (case, "MACS2's values are MACS3's")
            # Compaction in pieces writes the same tracks: the rows MACS2's first line depends on are kept.
            out = work / f"spmr_macs2_{case}_pieces"
            run([options.rapidmacs, *args, "-B", "--SPMR", "--peak-caller-threads", str(last)], out,
                {"RAPIDMACS_COMPACT_PIECE_BP": "1000000"})
            assert [digest(out / track) for track in TRACKS] == tracks[("macs2", last)], (case, "pieces")
            print(f"PASS --SPMR {case}", flush=True)
    # Small libraries whose first level on a chromosome is not zero. MACS2 divides that level and
    # multiplies the later ones by a reciprocal, and so ends the first line at the second row.
    for label, fmt, extra in (("pe", "BEDPE", ["-g", "1000000", "--scale-to", "large", "--keep-dup", "all"]),
                              ("se", "BED", ["-g", "1000000", "--nomodel", "--extsize", "150"])):
        suffix = "bedpe" if fmt == "BEDPE" else "bed"
        treatment, control = (local(FIX / f"spmr_first_line_{label}_{role}.{suffix}") for role in "tc")
        args = ["-f", fmt, "-t", str(treatment), "-c", str(control), "-n", "x", "-q", "0.05", *extra]
        sums = {}
        for mode, flags, tool in (("macs2", [], options.macs2), ("macs3", ["--macs3"], options.macs3)):
            out = work / f"spmr_first_line_{label}_{mode}"
            run([options.rapidmacs, *args, *flags, "-B", "--SPMR"], out)
            compare(f"spmr_first_line_{label}/{mode}", out, tool, args)
            sums[mode] = [(out / track).read_bytes() for track in TRACKS]
        assert sums["macs2"][0].count(b"\n") > sums["macs3"][0].count(b"\n"), (label, "no extra first line")
    print("PASS --SPMR first lines of a chromosome as MACS2 writes them", flush=True)


def matrix(work, options):
    option_checks(work, options.rapidmacs)
    check_output_safety(work, options.rapidmacs)
    check_exceptions(work, options)
    checks = {name: checksum for checksum, name in (line.split() for line in GOLD.read_text().splitlines())}
    check_tails(work, options, checks)
    check_unsorted_bampe(work, options.rapidmacs)
    for fmt, (treatment, control) in inputs(work).items():
        for controlled in (False, True):
            case = fmt + ("_tc" if controlled else "_t")
            args = arguments(fmt, treatment, control, controlled)
            for n in options.threads:
                out = work / f"{case}_{n}"
                # The checksums are MACS3 3.1.0's, which reads -g hs as its own size.
                run([options.rapidmacs, *args, "--macs3", "-B", "--peak-caller-threads", str(n)], out)
                if options.macs3:
                    ref = out / "reference"
                    run([options.macs3, "callpeak", *args, "-B", "--threads", str(n)], ref)
                for track in TRACKS:
                    checksum = digest(out / track)
                    if options.macs3:
                        subprocess.run(["cmp", out / track, ref / track], check=True)
                    assert checksum == checks[f"{case}/{track}"], (case, n, track, checksum)
                print(f"PASS {case} {n}", flush=True)
            # Compaction cut into pieces of about 1 Mb, not only where many
            # threads make it pay, must write the same four files.
            whole = work / f"{case}_{options.threads[-1]}"
            out = work / f"{case}_pieces"
            run([options.rapidmacs, *args, "--macs3", "-B", "--peak-caller-threads", str(options.threads[-1])], out,
                {"RAPIDMACS_COMPACT_PIECE_BP": "1000000"})
            for track in TRACKS:
                assert digest(out / track) == checks[f"{case}/{track}"], (case, "pieces", track)
            for name in ("x_peaks.narrowPeak", "x_summits.bed"):
                subprocess.run(["cmp", out / name, whole / name], check=True)
            print(f"PASS {case} compaction in pieces", flush=True)
    golden = []
    check_spmr(work, options, checks, golden)
    if options.print_spmr_golden:
        print("\n".join(golden))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rapidmacs", default=os.environ.get("RAPIDMACS", str(ROOT / "bin/rapidmacs")))
    parser.add_argument("--macs3", help="also compare both whole files to a MACS3 3.1.0 executable")
    parser.add_argument("--macs2", help="also compare the default mode's --SPMR tracks to a MACS2 2.2.9.1 executable")
    parser.add_argument("--print-spmr-golden", action="store_true",
                        help="print the --SPMR checksums of the two live references (needs --macs2 and --macs3)")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 8, 24])
    parser.add_argument("--workdir", type=Path, help="keep logs and tracks in this directory")
    options = parser.parse_args()
    if options.macs3 and subprocess.check_output([options.macs3, "--version"]).strip() != b"macs3 3.1.0":
        parser.error("--macs3 must be version 3.1.0")
    if options.macs2 and subprocess.check_output([options.macs2, "--version"]).strip() != b"macs2 2.2.9.1":
        parser.error("--macs2 must be version 2.2.9.1")
    if options.print_spmr_golden and not (options.macs2 and options.macs3):
        parser.error("--print-spmr-golden needs --macs2 and --macs3")
    if options.workdir:
        options.workdir.mkdir(parents=True, exist_ok=True)
        matrix(options.workdir.resolve(), options)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            matrix(Path(tmp), options)
