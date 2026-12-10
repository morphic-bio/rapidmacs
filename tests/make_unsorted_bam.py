#!/usr/bin/env python3
"""Write a copy of a BAM file with its records in a shuffled order (fixed seed).

Used by run_single_end_parity.sh for the in-memory sort of unsorted single-end BAM.
The header is kept, with SO:coordinate changed to SO:unsorted. Reads BGZF with the
gzip module and writes BGZF blocks directly; no dependency.
Usage: make_unsorted_bam.py IN.bam OUT.bam
"""
import gzip
import random
import struct
import sys
import zlib

src, dst = sys.argv[1], sys.argv[2]
with gzip.open(src, "rb") as f:
    data = f.read()
if data[:4] != b"BAM\1":
    sys.exit(src + ": not a BAM file")
l_text = struct.unpack_from("<i", data, 4)[0]
text = data[8:8 + l_text].replace(b"SO:coordinate", b"SO:unsorted")
p = 8 + l_text
n_ref = struct.unpack_from("<i", data, p)[0]
p += 4
for _ in range(n_ref):
    l_name = struct.unpack_from("<i", data, p)[0]
    p += 4 + l_name + 4
refs = data[8 + l_text:p]
records = []
while p < len(data):
    size = struct.unpack_from("<i", data, p)[0]
    records.append(data[p:p + 4 + size])
    p += 4 + size
random.Random(1210).shuffle(records)
body = b"BAM\1" + struct.pack("<i", len(text)) + text + refs + b"".join(records)


def block(chunk):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    payload = c.compress(chunk) + c.flush()
    header = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
    total = len(header) + 2 + len(payload) + 8
    return (header + struct.pack("<H", total - 1) + payload +
            struct.pack("<II", zlib.crc32(chunk) & 0xFFFFFFFF, len(chunk)))


with open(dst, "wb") as out:
    for i in range(0, len(body), 65280):
        out.write(block(body[i:i + 65280]))
    out.write(block(b""))
print(f"{dst}: {len(records)} records shuffled")
