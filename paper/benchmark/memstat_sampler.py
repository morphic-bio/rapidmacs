"""Record the peak working memory of a cgroup by sampling its memory.stat.

Usage: memstat_sampler.py CGROUP_DIR OUT_TSV [INTERVAL_S]

Samples until SIGTERM or SIGINT (or until the cgroup disappears), takes one
last sample, and writes OUT_TSV. Working memory is anon + shmem: memory that
cannot be dropped without swap. The cgroup's memory.peak also counts the page
cache of files the processes read or write, which the kernel can reclaim, so it
overstates the memory a caller needs when that caller writes temporary files.

The sampler runs inside the measured cgroup; its own resident anonymous memory
is reported and subtracted in the *_net rows.
"""
import os
import signal
import sys
import time

cgroup, out = sys.argv[1], sys.argv[2]
interval = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
fields = ('anon', 'shmem', 'anon_thp', 'kernel', 'file', 'file_dirty',
          'file_writeback')
peak = dict.fromkeys(fields + ('working',), 0)
peak_swap = 0
samples = 0
stop = False


def request_stop(signum, frame):
    global stop
    stop = True


signal.signal(signal.SIGTERM, request_stop)
signal.signal(signal.SIGINT, request_stop)


def own_anon_bytes():
    with open('/proc/self/status') as f:
        for line in f:
            if line.startswith('RssAnon:'):
                return int(line.split()[1]) * 1024
    return 0


stat_path = os.path.join(cgroup, 'memory.stat')
swap_path = os.path.join(cgroup, 'memory.swap.current')
start = time.monotonic()
while True:
    try:
        with open(stat_path) as f:
            values = dict(line.split() for line in f)
    except OSError:
        break
    sample = {k: int(values.get(k, 0)) for k in fields}
    sample['working'] = sample['anon'] + sample['shmem']
    for k, v in sample.items():
        if v > peak[k]:
            peak[k] = v
    try:
        with open(swap_path) as f:
            peak_swap = max(peak_swap, int(f.read()))
    except (OSError, ValueError):
        pass
    samples += 1
    if stop:
        break
    time.sleep(interval)

own = own_anon_bytes()
with open(out, 'w') as f:
    f.write('field\tpeak_bytes\n')
    for k in ('working',) + fields:
        f.write(f'{k}\t{peak[k]}\n')
    f.write(f'working_net\t{max(0, peak["working"] - own)}\n')
    f.write(f'anon_net\t{max(0, peak["anon"] - own)}\n')
    f.write(f'swap\t{peak_swap}\n')
    f.write(f'sampler_anon\t{own}\n')
    f.write(f'samples\t{samples}\n')
    f.write(f'interval_s\t{interval}\n')
    f.write(f'duration_s\t{time.monotonic() - start:.3f}\n')
