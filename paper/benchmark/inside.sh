#!/bin/bash
# Runs inside the benchmark container, around one timed command. run_benchmark.py starts it; it is not called by hand.
# Usage: inside.sh DEST COMMAND...
#
# Every run has a container of its own, so the container's cgroup holds this run and nothing else. Written to DEST:
#   memory.working.tsv  the peak of anon + shmem of the cgroup, sampled every 20 ms (memstat_sampler.py)
#   peak                memory.peak of the cgroup, which also counts the page cache of the files read and written
#   events              memory.events of the cgroup (oom, oom_kill)
#   cpu.stat            the processor time of everything in the container
# COMMAND is `time` around the program, so the times and the maximum resident set size are written by it.
# On a host without cgroup v2 the four files are not written and the run has times only. memory.peak is in Linux
# 5.19 and later; on an earlier kernel `peak` is not written.
out=$1
shift
base=/sys/fs/cgroup
spid=
if [ -r "$base/memory.stat" ]; then
    python3 /opt/bench/memstat_sampler.py "$base" "$out/memory.working.tsv" 0.02 &
    spid=$!
fi
"$@"
rc=$?
if [ -n "$spid" ]; then
    kill -TERM "$spid" 2>/dev/null; wait "$spid" 2>/dev/null
    [ -r "$base/memory.peak" ] && cat "$base/memory.peak" > "$out/peak"
    cat "$base/memory.events" > "$out/events"
    cat "$base/cpu.stat" > "$out/cpu.stat"
fi
exit "$rc"
