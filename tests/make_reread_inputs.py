#!/usr/bin/env python3
"""Inputs that force the two single-end re-reads (SPEC_SINGLE_END.md, 2026-11-30 15:55 UTC).

long.bed, long.bam   minus reads of 9 to 20 kb, with exact duplicates of their 5' ends, so that some
                     lie across every reader cut while a finite duplicate cap is in force.
decoy.bam            ordinary short reads whose auxiliary data holds well-formed BAM records. The
                     cut scan takes records at face value, so it finds a decoy before a real record.
Writes SAM-free BAM and BGZF directly; no dependency. Fixed seed. Usage: make_reread_inputs.py OUTDIR
"""
import os
import random
import struct
import sys
import zlib

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(1130)
REF = ("chr21", 46709983)


def reg2bin(b, e):
    e -= 1
    for shift, off in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if b >> shift == e >> shift:
            return off + (b >> shift)
    return 0


def record(name, pos, length, minus, aux=b""):
    n = name.encode() + b"\0"
    seq = 36
    body = struct.pack("<iiBBHHHiiii", 0, pos, len(n), 30, reg2bin(pos, pos + length), 1,
                       16 if minus else 0, seq, -1, -1, 0)
    # one M operation; a long read's span is carried by an N (skip) so the sequence stays short
    if length > seq:
        body = struct.pack("<iiBBHHHiiii", 0, pos, len(n), 30, reg2bin(pos, pos + length), 2,
                           16 if minus else 0, seq, -1, -1, 0)
        cigar = struct.pack("<II", seq << 4, (length - seq) << 4 | 3)
    else:
        cigar = struct.pack("<I", length << 4)
    body += n + cigar + b"\x11" * ((seq + 1) // 2) + b"\x1e" * seq + aux
    return struct.pack("<i", len(body)) + body


def write_bam(path, records):
    text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:%s\tLN:%d\n" % (REF[0].encode(), REF[1])
    head = b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", 1)
    head += struct.pack("<i", len(REF[0]) + 1) + REF[0].encode() + b"\0" + struct.pack("<i", REF[1])
    data = head + b"".join(records)
    with open(path, "wb") as f:
        for i in range(0, len(data), 65280):
            z = zlib.compressobj(6, zlib.DEFLATED, -15)
            c = z.compress(data[i:i + 65280]) + z.flush()
            f.write(b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(c) + 25) + c
                    + struct.pack("<II", zlib.crc32(data[i:i + 65280]), len(data[i:i + 65280])))
        f.write(bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))


short = []
for _ in range(40000):
    centre = rng.choice((21000000, 23500000, 26000000, 28500000))
    p = int(rng.gauss(centre, 90)) if rng.random() < 0.02 else rng.randrange(20000000, 30000000)
    short.append((p, 36, rng.random() < 0.5))
reads = list(short)
for p in range(20001000, 29990000, 1500):
    length = rng.randrange(9000, 20000)
    for k in range(rng.randint(1, 4)):         # same 5' end, different starts: one cap group
        cut = rng.randrange(0, 4000)
        reads.append((p + cut, length - cut, True))
reads.sort()
with open(os.path.join(out, "long.bed"), "w") as f:
    for i, (p, n, m) in enumerate(reads):
        f.write("chr21\t%d\t%d\tr%d\t0\t%s\n" % (p, p + n, i, "-" if m else "+"))
write_bam(os.path.join(out, "long.bam"), [record("r%d" % i, p, n, m) for i, (p, n, m) in enumerate(reads)])

short.sort()
recs = []
for i, (p, n, m) in enumerate(short):
    fake = b"".join(record("decoy%d" % k, p + 7 * k, 36, False) for k in range(6))
    aux = b"XXBC" + struct.pack("<i", len(fake)) + fake
    recs.append(record("s%d" % i, p, n, m, aux))
write_bam(os.path.join(out, "decoy.bam"), recs)
