#!/usr/bin/env python3
"""Print the seeding parameters stored in a strobealign index (.sti) header.

STI header (format version 8): magic, version, 8+8 bytes, then u32 fields
filter_cutoff bits profile k s w_min w_max q max_dist, u64 main_hash_mask,
u32 adna_mode ry_len.

Usage: sti_header.py INDEX.sti
"""
import struct
import sys

b = open(sys.argv[1], "rb").read(80)
assert b[:4] == b"STI\x01", "not an STI file"
ver = struct.unpack_from("<I", b, 4)[0]
f = struct.unpack_from("<9I", b, 24)
mask = struct.unpack_from("<Q", b, 60)[0]
adna, ry = struct.unpack_from("<2I", b, 68)
aux = (mask & -mask).bit_length() - 1 - 9
names = ["filter_cutoff", "bits", "profile", "k", "s", "w_min", "w_max", "q", "max_dist"]
print(f"format_version\t{ver}")
for n, v in zip(names, f):
    print(f"{n}\t{v}")
print(f"aux_len\t{aux}\nadna_mode\t{adna}\nry_len\t{ry}")
