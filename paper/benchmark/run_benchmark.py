#!/usr/bin/env python3
"""Run the benchmark of the RapidMACS paper in its container image.

A line is one program on one configuration with one number of threads. Its
command is taken from the run records in ../results, so a run here is the
command of the paper's run. After every run the MD5 sums of the output files
are compared with those of the records; the summary gives the median time and
memory of each line beside the recorded ones, and which programs wrote the
same files.

  run_benchmark.py --small --out DIR             the small set on the fixtures in tests/fixtures
  run_benchmark.py --inputs DIR --list           the lines of the records, and which have their inputs in DIR
  run_benchmark.py --inputs DIR --out DIR        every line whose inputs are in DIR

Needs Python 3.8 or later, Docker, and the image of ../container. README.md
has the rest.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import re
import shlex
import shutil
import statistics
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
RECORDS = HERE.parent / 'results' / '20261211T120946Z_container_sessions'
SMALL = HERE / 'small'
IMAGE = 'macs-all-numpy1:rapidmacs-v1.3.0'

KEY = ('kind', 'config', 'program', 'mode', 'genome_size', 'threads')
SUMS = ('narrowPeak_md5', 'summits_md5', 'treat_pileup_md5', 'control_lambda_md5')
DISCARD_FIRST = ('bedpe', 'se', 'cs')      # kinds whose lines had one run made first and discarded
INDEXES = ('.bai', '.csi', '.tbi')
RECORD_FILES = ('time', 'peak', 'events', 'cpu.stat', 'memory.working.tsv', 'log.txt', 'docker-command.txt',
                'measurement.json')
RUN_COLUMNS = KEY + ('rep', 'counted', 'start_utc', 'exit', 'wall_s', 'user_s', 'sys_s', 'max_rss_kib',
                     'working_net_bytes', 'memory_peak_bytes', 'read_gb', 'written_gb', 'narrowPeak_rows',
                     'narrowPeak_md5', 'summits_rows', 'summits_md5', 'treat_pileup_md5', 'control_lambda_md5',
                     'same_as_record', 'command')
SUMMARY_COLUMNS = KEY + ('runs', 'wall_median_s', 'wall_min_s', 'wall_max_s', 'working_median_GiB',
                         'recorded_wall_median_s', 'recorded_working_median_GiB', 'narrowPeak_rows',
                         'narrowPeak_md5', 'summits_md5', 'runs_agree', 'same_as_record', 'same_files_as')


def tsv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def rows(path):
    n = 0
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 22), b''):
            n += block.count(b'\n')
    return n


# ---- the lines ------------------------------------------------------------------------------------------------------
def lines_of_records(records):
    """The current lines of the run records: the command, the sums of the output files and the recorded medians."""
    current = {}
    for r in tsv(records / 'medians.tsv'):
        if r['superseded'] == 'no':
            current[(r['session'],) + tuple(r[k] for k in KEY)] = r
    lines = {}
    for r in tsv(records / 'runs.tsv'):
        med = current.get((r['session'],) + tuple(r[k] for k in KEY))
        if med is None or r['counted'] != 'yes':
            continue
        key = tuple(r[k] for k in KEY)
        line = lines.get(key)
        if line is None:
            line = lines[key] = dict({k: r[k] for k in KEY}, command=r['command'],
                                     narrowPeak_rows=r['narrowPeak_rows'], summits_rows=r['summits_rows'],
                                     recorded_wall_median_s=med['wall_median_s'],
                                     recorded_working_median_GiB=med['working_median_GiB'], session=r['session'],
                                     **{s: r[s] for s in SUMS})
        elif line['session'] != r['session'] or line['command'] != r['command'] or any(line[s] != r[s] for s in SUMS):
            sys.exit(f'the records have two commands or two sets of sums for one line: {" ".join(key)}')
    if len(lines) != len(current):
        sys.exit(f'{len(current)} current lines in medians.tsv, {len(lines)} with runs in runs.tsv')
    names = {r['file'] for r in tsv(records / 'inputs.tsv')}
    return list(lines.values()), names


def lines_of_small():
    lines = tsv(SMALL / 'lines.tsv')
    for line in lines:
        line.setdefault('recorded_wall_median_s', '')
        line.setdefault('recorded_working_median_GiB', '')
    return lines, {r['file'] for r in tsv(SMALL / 'inputs.tsv')}


def prepare_small(dest):
    """Copy the fixtures of the small set into DEST, the compressed ones decompressed, and check their MD5 sums."""
    dest.mkdir(parents=True, exist_ok=True)
    for r in tsv(SMALL / 'inputs.tsv'):
        src, dst = REPO / r['fixture'], dest / r['file']
        if not src.exists():
            sys.exit(f'{src} is missing: the small set needs the fixtures of the repository')
        if not dst.exists():
            opener = gzip.open if src.name.endswith('.gz') and not r['file'].endswith('.gz') else open
            with opener(src, 'rb') as i, open(dst, 'wb') as o:
                shutil.copyfileobj(i, o)
        if md5(dst) != r['md5']:
            sys.exit(f'{dst}: its MD5 sum is not the {r["md5"]} of small/inputs.tsv')


def select(lines, args):
    def keep(line):
        return ((not args.kind or line['kind'] in args.kind)
                and (not args.config or line['config'] in args.config)
                and (not args.program or any(p.lower() in line['program'].lower() for p in args.program))
                and (not args.mode or line['mode'] in args.mode)
                and (not args.threads or line['threads'] in args.threads))
    return [line for line in lines if keep(line)]


def inputs_of(line, names):
    return [t for t in shlex.split(line['command']) if t in names]


def label(line):
    mode = '' if line['mode'] == '-' else ' ' + line['mode']
    return f"{line['kind']}/{line['config']}  {line['program']}{mode}  -g {line['genome_size']}  {line['threads']} thr"


def slug(line):
    return re.sub(r'[^A-Za-z0-9.+-]+', '_', '__'.join(line[k] for k in KEY[1:])).strip('_')


# ---- one run --------------------------------------------------------------------------------------------------------
def docker_command(args, line, names, dest, tmp):
    mounts, tokens = [], []
    for t in shlex.split(line['command']):
        if t in names:
            src = (args.inputs / t).resolve()
            mounts += ['-v', f'{src}:/inputs/{t}:ro']
            beside = [t + e for e in INDEXES] + ([t[:-4] + '.bai'] if t.endswith('.bam') else [])
            for name in beside:
                if (args.inputs / name).exists():
                    mounts += ['-v', f'{(args.inputs / name).resolve()}:/inputs/{name}:ro']
            tokens.append(f'/inputs/{t}')
        else:
            tokens.append(t.replace('@OUT@', '/out'))
    timer = '/usr/bin/time'
    if args.gnu_time:
        mounts += ['-v', f'{args.gnu_time.resolve()}:/opt/bench/gnu-time:ro']
        timer = '/opt/bench/gnu-time'
    pin = ['taskset', '-c', args.pin] if args.pin and line['threads'] == '1' else []
    return (['docker', 'run', '--rm', '--network', 'none', '--ipc', 'host', '-u', f'{os.getuid()}:{os.getgid()}',
             '-e', 'HOME=/tmp', '-v', f'{dest}:/out', '-v', f'{tmp}:/tmp',
             '-v', f'{HERE / "inside.sh"}:/opt/bench/inside.sh:ro',
             '-v', f'{HERE / "memstat_sampler.py"}:/opt/bench/memstat_sampler.py:ro'] + mounts
            + ['-w', '/out', args.image, 'bash', '/opt/bench/inside.sh', '/out',
               timer, '-f', '%e %M %U %S %I %O', '-o', '/out/time'] + pin + tokens)


def measure(dest, m):
    """Read the records that the run left in DEST, and the output files, into m."""
    try:
        wall, rss, user, sys_, blocks_in, blocks_out = (dest / 'time').read_text().strip().splitlines()[-1].split()
        m.update(wall_s=float(wall), max_rss_kib=int(rss), user_s=float(user), sys_s=float(sys_),
                 read_gb=round(int(blocks_in) * 512 / 1e9, 3), written_gb=round(int(blocks_out) * 512 / 1e9, 3))
    except (OSError, ValueError, IndexError):
        pass
    if (dest / 'peak').exists():
        m['memory_peak_bytes'] = int((dest / 'peak').read_text())
    if (dest / 'memory.working.tsv').exists():
        w = dict(x.split('\t') for x in (dest / 'memory.working.tsv').read_text().splitlines()[1:] if '\t' in x)
        if 'working_net' in w:
            m['working_net_bytes'] = int(float(w['working_net']))
    if m['exit'] != 0:
        return
    files = sorted(os.listdir(dest))
    peaks = [f for f in files if re.search(r'(narrowPeak|\.np)$', f)]
    summits = [f for f in files if re.search(r'(summits\.bed|\.sm)$', f)]
    if len(peaks) == 1 and len(summits) == 1:
        m.update(narrowPeak_md5=md5(dest / peaks[0]), narrowPeak_rows=rows(dest / peaks[0]),
                 summits_md5=md5(dest / summits[0]), summits_rows=rows(dest / summits[0]))
    for f in files:
        if f.endswith('.bdg'):
            track = 'treat_pileup' if 'treat_pileup' in f else 'control_lambda' if 'control_lambda' in f else None
            if track:
                m[track + '_md5'] = md5(dest / f)


def same_as_record(line, m):
    """yes, no, or - where the records have no sum for this line."""
    expected = [(s, line.get(s)) for s in SUMS if line.get(s)]
    if not expected:
        return '-'
    return 'yes' if all(m.get(s) == v for s, v in expected) else 'no'


def one_run(args, line, names, rep, counted, tmp):
    dest = args.out / 'runs' / line['kind'] / slug(line) / f'rep{rep}'
    dest.mkdir(parents=True)
    tmp.mkdir(parents=True, exist_ok=True)
    cmd = docker_command(args, line, names, dest, tmp)
    (dest / 'docker-command.txt').write_text(' '.join(shlex.quote(c) for c in cmd) + '\n')
    m = dict({k: line[k] for k in KEY}, rep=rep, counted='yes' if counted else 'no', command=line['command'],
             start_utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    with open(dest / 'log.txt', 'wb') as log:
        m['exit'] = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
    measure(dest, m)
    m['same_as_record'] = same_as_record(line, m) if m['exit'] == 0 else '-'
    (dest / 'measurement.json').write_text(json.dumps(m, indent=1) + '\n')
    if not args.keep_outputs:
        for f in os.listdir(dest):
            if f not in RECORD_FILES and (dest / f).is_file():
                os.remove(dest / f)
    shutil.rmtree(tmp, ignore_errors=True)
    return m


def warm(paths):
    """Read the files once, so that a run finds them in the page cache."""
    for p in paths:
        with open(p, 'rb', buffering=0) as f:
            while f.read(1 << 24):
                pass


# ---- the summary ----------------------------------------------------------------------------------------------------
def summarise(lines, runs):
    by_line = {}
    for m in runs:
        by_line.setdefault(tuple(m[k] for k in KEY), []).append(m)
    out = []
    for line in lines:
        key = tuple(line[k] for k in KEY)
        ms = by_line.get(key)
        if not ms:
            continue
        good = [m for m in ms if m['exit'] == 0]
        kept = [m for m in good if m['counted'] == 'yes' and 'wall_s' in m]
        s = dict({k: line[k] for k in KEY}, runs=len(kept),
                 recorded_wall_median_s=line['recorded_wall_median_s'],
                 recorded_working_median_GiB=line['recorded_working_median_GiB'])
        if kept:
            walls = [m['wall_s'] for m in kept]
            s.update(wall_median_s=round(statistics.median(walls), 2), wall_min_s=min(walls), wall_max_s=max(walls))
            work = [m['working_net_bytes'] for m in kept if 'working_net_bytes' in m]
            if work:
                s['working_median_GiB'] = round(statistics.median(work) / 2**30, 3)
        sums = {tuple(m.get(x, '') for x in SUMS) for m in good}
        failed = len(good) < len(ms)
        s['runs_agree'] = 'a run failed' if failed else 'yes' if len(sums) == 1 else 'no'
        s['same_as_record'] = ('-' if failed or not good
                               else 'yes' if all(m['same_as_record'] == 'yes' for m in good)
                               else '-' if all(m['same_as_record'] == '-' for m in good) else 'no')
        if len(sums) == 1 and good and 'narrowPeak_md5' in good[0]:
            s.update(narrowPeak_rows=good[0]['narrowPeak_rows'], narrowPeak_md5=good[0]['narrowPeak_md5'],
                     summits_md5=good[0]['summits_md5'])
        out.append(s)
    # which other programs wrote the same narrowPeak and summits files on this configuration
    for s in out:
        if not s.get('narrowPeak_md5'):
            s['same_files_as'] = ''
            continue
        own = (s['program'], s['mode'])
        same = []
        for o in out:
            name = o['program'] + ('' if o['mode'] == '-' else ' ' + o['mode'])
            if ((o['kind'], o['config']) == (s['kind'], s['config']) and (o['program'], o['mode']) != own
                    and (o.get('narrowPeak_md5'), o.get('summits_md5')) == (s['narrowPeak_md5'], s['summits_md5'])
                    and name not in same):
                same.append(name)
        s['same_files_as'] = '; '.join(same)
    return out


def write_tsv(path, columns, records):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(columns)
        for r in records:
            w.writerow([r.get(c, '') for c in columns])


def print_summary(summary):
    print()
    for s in summary:
        line = label(s)
        if 'wall_median_s' in s:
            t = f"{s['wall_median_s']} s ({s['wall_min_s']} to {s['wall_max_s']}, {s['runs']} runs)"
            if s['recorded_wall_median_s']:
                t += f", recorded {s['recorded_wall_median_s']} s"
            if 'working_median_GiB' in s:
                t += f"; {s['working_median_GiB']} GiB"
                if s['recorded_working_median_GiB']:
                    t += f", recorded {s['recorded_working_median_GiB']}"
        else:
            t = 'no run finished'
        files = {'yes': 'the files of the record', 'no': 'NOT the files of the record', '-': 'no record'}
        f = 'the runs wrote different files' if s['runs_agree'] == 'no' else files[s['same_as_record']]
        if s['runs_agree'] == 'a run failed':
            f = 'A RUN FAILED'
        print(line)
        print(f"    {t}")
        print(f"    {f}" + (f"; the same files as {s['same_files_as']}" if s.get('same_files_as') else ''))


# ---- the session ----------------------------------------------------------------------------------------------------
def host_record(args):
    rec = dict(started_utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), image=args.image,
               machine=platform.machine(), kernel=platform.release(), hardware_threads=os.cpu_count(),
               repeats=args.repeats, pin=args.pin or '', gnu_time=str(args.gnu_time or ''))
    r = subprocess.run(['docker', 'image', 'inspect', '--format', '{{.Id}}', args.image], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f'Docker has no image {args.image}: build it with ../container/build.sh, or name one with --image')
    rec['image_id'] = r.stdout.strip()
    try:
        info = Path('/proc/cpuinfo').read_text()
        rec['processor'] = re.search(r'model name\s*:\s*(.+)', info).group(1)
        rec['memory_kib'] = int(re.search(r'MemTotal:\s*(\d+)', Path('/proc/meminfo').read_text()).group(1))
    except (OSError, AttributeError):
        pass
    versions = ('/usr/local/bin/rapidmacs --version; /usr/local/bin/macs2 --version; '
                '/opt/macs3-3.0.3/bin/macs3 --version; /opt/macs3-3.1.0/bin/macs3 --version')
    r = subprocess.run(['docker', 'run', '--rm', '--network', 'none', args.image, 'sh', '-c', versions],
                       capture_output=True, text=True)
    rec['programs'] = (r.stdout + r.stderr).split('\n')[:-1]
    return rec


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--small', action='store_true', help='the small set: the lines of small/lines.tsv on the fixtures of tests/fixtures')
    p.add_argument('--inputs', type=Path, help='the directory of the input files, by the names of inputs.tsv in the records')
    p.add_argument('--out', type=Path, help='a new directory for the records of this session')
    p.add_argument('--image', default=IMAGE, help=f'the image (default {IMAGE})')
    p.add_argument('--records', type=Path, default=RECORDS, help='the run records to take the lines from')
    p.add_argument('--list', action='store_true', help='list the selected lines and their inputs, and run nothing')
    p.add_argument('--kind', action='append', help='only lines of this kind: pe, bedpe, se or cs (may be repeated)')
    p.add_argument('--config', action='append', help='only lines of this configuration (may be repeated)')
    p.add_argument('--program', action='append', help='only programs whose name contains this, such as rapidmacs or "macs3 3.1.0" (may be repeated)')
    p.add_argument('--mode', action='append', help='only RapidMACS lines of this mode, such as default or --macs3 (may be repeated; write --mode=--macs3)')
    p.add_argument('--threads', action='append', help='only lines with this number of threads: 1 or 24 (may be repeated)')
    p.add_argument('--repeats', type=int, default=3, help='timed runs of each line (default 3)')
    p.add_argument('--pin', metavar='CPU', help='pin every run at one thread to this hardware thread (taskset -c CPU)')
    p.add_argument('--gnu-time', type=Path, metavar='PATH', help="time the runs with this GNU time executable of the host, in place of the image's time")
    p.add_argument('--tmp', type=Path, help="where the container's /tmp is kept during a run (default: in --out)")
    p.add_argument('--keep-outputs', action='store_true', help='keep the output files of every run (they can be large)')
    args = p.parse_args()

    if args.small:
        lines, names = lines_of_small()
    else:
        lines, names = lines_of_records(args.records)
    lines = select(lines, args)
    if not lines:
        sys.exit('no line is selected')

    if args.small and not args.list:
        if not args.out:
            sys.exit('--out DIR is needed')
        args.out = args.out.resolve()
        args.inputs = args.out / 'inputs'
        if (args.out / 'runs').exists():
            sys.exit(f'{args.out} has the records of a session: name a new directory')
        prepare_small(args.inputs)
    elif not args.small:
        if not args.inputs:
            sys.exit('--inputs DIR is needed (or --small)')
        args.inputs = args.inputs.resolve()

    def missing(line):
        if args.small and args.list:
            return []
        return [t for t in inputs_of(line, names) if not (args.inputs / t).exists()]

    if args.list:
        for line in lines:
            lack = missing(line)
            print(label(line) + ('' if not lack else '    MISSING: ' + ' '.join(lack)))
            print('    ' + line['command'])
        ready = sum(1 for line in lines if not missing(line))
        print(f'\n{len(lines)} lines, {ready} with their inputs')
        return 0

    if not args.out:
        sys.exit('--out DIR is needed')
    args.out = args.out.resolve()
    if (args.out / 'runs').exists():
        sys.exit(f'{args.out} has the records of a session: name a new directory')
    if shutil.which('docker') is None:
        sys.exit('docker is not on the PATH')
    if args.gnu_time and not args.gnu_time.exists():
        sys.exit(f'{args.gnu_time} does not exist')
    ready = [line for line in lines if not missing(line)]
    skipped = len(lines) - len(ready)
    if not ready:
        sys.exit(f'no selected line has its inputs in {args.inputs}')
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / 'session.json').write_text(json.dumps(host_record(args), indent=1) + '\n')
    tmp = (args.tmp.resolve() if args.tmp else args.out) / f'tmp-{os.getpid()}'
    most = max(int(line['threads']) for line in ready)
    if most > (os.cpu_count() or 1):
        print(f'note: lines with {most} threads will run on the {os.cpu_count()} hardware threads of this host', flush=True)

    runs, done = [], 0
    total = sum(args.repeats + (line['kind'] in DISCARD_FIRST) for line in ready)
    groups = {}
    for line in ready:
        groups.setdefault((line['kind'], line['config']), []).append(line)
    for (kind, config), group in groups.items():
        files = sorted({t for line in group for t in inputs_of(line, names)})
        print(f'{kind}/{config}: reading {", ".join(files)}', flush=True)
        warm([args.inputs / f for f in files])
        for line in group:
            first = 0 if kind in DISCARD_FIRST else 1
            for rep in range(first, args.repeats + 1):
                m = one_run(args, line, names, rep, counted=rep > 0, tmp=tmp)
                runs.append(m)
                done += 1
                write_tsv(args.out / 'runs.tsv', RUN_COLUMNS, runs)
                state = f"exit {m['exit']}" if m['exit'] != 0 else f"{m.get('wall_s', '?')} s"
                note = {'yes': '', 'no': '  NOT the files of the record', '-': ''}[m['same_as_record']]
                print(f"[{done}/{total}] {label(line)}  run {rep}{'' if rep > 0 else ' (not counted)'}: {state}{note}",
                      flush=True)

    summary = summarise(ready, runs)
    write_tsv(args.out / 'summary.tsv', SUMMARY_COLUMNS, summary)
    print_summary(summary)
    failed = sum(1 for m in runs if m['exit'] != 0)
    differ = sum(1 for s in summary if s['same_as_record'] == 'no' or s['runs_agree'] == 'no')
    same = sum(1 for s in summary if s['same_as_record'] == 'yes')
    print(f'\n{len(summary)} lines, {len(runs)} runs: {failed} runs failed; {same} lines wrote the files of the record, '
          f'{differ} did not' + (f'; {skipped} lines were left out for want of their inputs' if skipped else ''))
    print(f'records: {args.out}/runs.tsv and {args.out}/summary.tsv')
    return 1 if failed or differ else 0


if __name__ == '__main__':
    sys.exit(main())
