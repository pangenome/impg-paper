#!/usr/bin/env python3
"""Check that a partition BED covers every base of every sequence exactly once.

`impg partition` promises one owner per base. A coverage audit is the cheapest
way to catch a projection that silently drops or doubles a range, and it is a
number the paper can state ("uncovered bp: 0, double-owned bp: 0").

Usage:
    audit_exactly_once.py assembly.fa.fai partitions.bed

`partitions.bed` is name/start/end/partition (the format `impg partition -o bed`
writes). With `--per-partition`, the report also gives the size of each
partition, which is what a partition-balance figure needs.

Exit status: 0 when the cover is exact, 1 when it is not, 2 on bad input.
"""

import argparse
import sys
from collections import defaultdict


def read_fai(path):
    lengths = {}
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                return None, f"{path}: not a .fai line: {line!r}"
            lengths[fields[0]] = int(fields[1])
    if not lengths:
        return None, f"{path}: no sequences"
    return lengths, None


def read_bed(path):
    """Return ([(name, start, end, label)], error)."""
    rows = []
    with open(path) as handle:
        for number, line in enumerate(handle, 1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                return None, f"{path}:{number}: fewer than 3 columns"
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                return None, f"{path}:{number}: start and end must be integers"
            if end < start:
                start, end = end, start
            label = fields[3] if len(fields) > 3 else "."
            rows.append((fields[0], start, end, label))
    if not rows:
        return None, f"{path}: no rows"
    return rows, None


def audit(lengths, rows):
    """Return a report dictionary."""
    events = defaultdict(list)
    unknown = set()
    partition_sizes = defaultdict(int)

    for name, start, end, label in rows:
        if name not in lengths:
            unknown.add(name)
            continue
        events[name].append((start, 1))
        events[name].append((end, -1))
        partition_sizes[label] += end - start

    per_sequence = {}
    total_uncovered = 0
    total_double = 0
    for name, size in lengths.items():
        points = sorted(events.get(name, []))
        depth = 0
        previous = 0
        uncovered = 0
        double = 0
        for position, delta in points:
            if position > previous:
                if depth == 0:
                    uncovered += position - previous
                elif depth > 1:
                    double += position - previous
            depth += delta
            previous = max(previous, position)
        if previous < size:
            if depth == 0:
                uncovered += size - previous
            elif depth > 1:
                double += size - previous
        per_sequence[name] = {
            "length": size,
            "uncovered_bp": uncovered,
            "double_owned_bp": double,
        }
        total_uncovered += uncovered
        total_double += double

    return {
        "sequences": len(lengths),
        "total_bp": sum(lengths.values()),
        "uncovered_bp": total_uncovered,
        "double_owned_bp": total_double,
        "unknown_sequences": sorted(unknown),
        "per_sequence": per_sequence,
        "partition_sizes": dict(partition_sizes),
    }


def report(result, per_partition, out=sys.stdout):
    print(f"sequences:            {result['sequences']}", file=out)
    print(f"total bp:             {result['total_bp']}", file=out)
    print(f"uncovered bp:         {result['uncovered_bp']}", file=out)
    print(f"double-owned bp:      {result['double_owned_bp']}", file=out)
    if result["unknown_sequences"]:
        print(
            f"unknown sequences:    {', '.join(result['unknown_sequences'])}",
            file=out,
        )

    for name, row in sorted(result["per_sequence"].items()):
        if row["uncovered_bp"] or row["double_owned_bp"]:
            print(
                f"  {name}: {row['uncovered_bp']} uncovered, "
                f"{row['double_owned_bp']} double-owned of {row['length']} bp",
                file=out,
            )

    if per_partition:
        sizes = sorted(result["partition_sizes"].items(), key=lambda kv: -kv[1])
        print(f"partitions:           {len(sizes)}", file=out)
        for label, size in sizes[:10]:
            print(f"  {label}: {size} bp", file=out)
        if len(sizes) > 10:
            print(f"  ... and {len(sizes) - 10} more", file=out)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("fai", help="FASTA index (.fai)")
    parser.add_argument("bed", help="partition BED: name, start, end, partition")
    parser.add_argument(
        "--per-partition", action="store_true", help="also report the largest partitions"
    )
    parser.add_argument("--json", help="write the full report to this file")
    args = parser.parse_args(argv)

    lengths, error = read_fai(args.fai)
    if error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    rows, error = read_bed(args.bed)
    if error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    result = audit(lengths, rows)
    report(result, args.per_partition)

    if args.json:
        import json

        with open(args.json, "w") as handle:
            json.dump(result, handle, indent=2, sort_keys=True)
            handle.write("\n")

    if result["uncovered_bp"] or result["double_owned_bp"] or result["unknown_sequences"]:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
