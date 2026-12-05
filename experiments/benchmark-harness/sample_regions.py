#!/usr/bin/env python3
"""Sample fixed-size regions from a FASTA index, with a fixed seed.

Two rules make the samples comparable across runs:

* the seed is explicit and required, so two people can draw the same regions;
* a region never runs past the end of its sequence, so the sampler cannot
  quietly produce a shorter window.

Usage:
    sample_regions.py assembly.fa.fai --length 2000 --count 20 --seed 7 > regions.bed

Output is BED4: `name \t start \t end \t region_name`, one region per line,
sorted by sequence and start so the output is byte-identical across Python
versions.
"""

import argparse
import random
import sys


def read_fai(path):
    """Return [(name, length)] in file order."""
    entries = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                sys.exit(f"error: {path}: not a .fai line: {line!r}")
            entries.append((fields[0], int(fields[1])))
    if not entries:
        sys.exit(f"error: {path}: no sequences")
    return entries


def sample(entries, length, count, seed, min_length):
    """Draw `count` non-overlapping regions, spread over the sequences."""
    eligible = [(name, size) for name, size in entries if size >= length]
    if not eligible:
        sys.exit(
            f"error: no sequence is at least {length} bp, so no region can be drawn"
        )
    if length < min_length:
        sys.exit(f"error: --length {length} is below --min-length {min_length}")

    rng = random.Random(seed)
    regions = []
    # Round-robin over the sequences, so one long chromosome cannot take every
    # region when the caller asked for a diverse sample.
    order = list(eligible)
    drawn = 0
    while drawn < count:
        for name, size in order:
            if drawn >= count:
                break
            start = rng.randrange(0, size - length + 1)
            regions.append((name, start, start + length, f"{name}:{start}-{start + length}"))
            drawn += 1

    regions.sort()
    return regions


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("fai", help="FASTA index (.fai)")
    parser.add_argument("--length", type=int, default=2000, help="region length in bp")
    parser.add_argument("--count", type=int, default=20, help="number of regions")
    parser.add_argument("--seed", type=int, required=True, help="random seed")
    parser.add_argument(
        "--min-length",
        type=int,
        default=101,
        help="refuse a region shorter than this, because impg refuses it too "
        "(default --min-transitive-len is 101)",
    )
    args = parser.parse_args(argv)

    if args.count < 1:
        parser.error("--count must be at least 1")

    entries = read_fai(args.fai)
    for name, start, end, label in sample(entries, args.length, args.count, args.seed, args.min_length):
        print(f"{name}\t{start}\t{end}\t{label}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
