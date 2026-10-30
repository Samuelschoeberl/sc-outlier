"""Which allele frequencies do the open OneK1K genotypes contain? Decides whether rare variants (MAF < 1 %) can validate outliers.

The VCF (Zenodo 7619796, 12.7 GB, minimac4-imputed) is bgzip-compressed: independent gzip blocks, so byte ranges
from across the file can be decompressed without downloading it. Samples N ranges, parses the INFO field (MAF, R2)
of every complete record, and prints the MAF distribution, overall and for well-imputed records (R2 >= 0.8).

Usage: python scripts/00_genotype_check.py [n_ranges]
"""
import re
import struct
import sys
import urllib.request
import zlib

import numpy as np

URL = "https://zenodo.org/records/7619796/files/OneK1K.noGP.vcf.gz?download=1"
SIZE = 12_670_000_000  # approximate; ranges stay well inside
CHUNK = 1_500_000
BGZF = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"


def fetch(start):
    req = urllib.request.Request(URL, headers={"Range": f"bytes={start}-{start + CHUNK - 1}"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def blocks(buf):
    """Decompress the complete bgzf blocks of a byte range."""
    i, out = buf.find(BGZF), []
    while i >= 0 and i + 18 <= len(buf):
        bsize = struct.unpack("<H", buf[i + 16:i + 18])[0] + 1
        if i + bsize > len(buf):
            break
        out.append(zlib.decompress(buf[i + 18:i + bsize - 8], -15))
        i += bsize
    return b"".join(out)


def main(n):
    maf, r2, chrom = [], [], []
    for k, start in enumerate(np.linspace(1e8, SIZE - 2e8, n).astype(int)):
        lines = blocks(fetch(int(start))).split(b"\n")[1:-1]  # first and last line may be partial
        for line in lines:
            f = line.split(b"\t", 8)
            if len(f) < 8 or f[0].startswith(b"#"):
                continue
            m = re.search(rb"MAF=([0-9.e-]+);R2=([0-9.e-]+)", f[7])
            if m:
                chrom.append(f[0].decode())
                maf.append(float(m.group(1)))
                r2.append(float(m.group(2)))
        print(f"range {k + 1}/{n}: chr{chrom[-1] if chrom else '?'}, {len(maf)} records so far", file=sys.stderr)
    maf, r2 = np.array(maf), np.array(r2)
    bins = [0, 0.001, 0.005, 0.01, 0.05, 0.5]
    print(f"{len(maf)} records from {n} ranges, chromosomes {sorted(set(chrom), key=lambda c: (len(c), c))}")
    print(f"min MAF {maf.min():.5f}; min R2 {r2.min():.3f}")
    for name, sel in [("all", np.ones_like(maf, bool)), ("R2 >= 0.8", r2 >= 0.8)]:
        h = np.histogram(maf[sel], bins)[0]
        print(name.ljust(10), "  ".join(f"[{a}, {b}): {c / sel.sum():.1%}" for a, b, c in zip(bins, bins[1:], h)))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 30)
