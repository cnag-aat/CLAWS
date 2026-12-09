#!/usr/bin/env python3
"""
red_rpt2bg.py -- repeat-density bedgraph from Red's repeat locations
=====================================================================
Reads the repeat file written by Red (-rpt) and writes a bedgraph of repeat
density in fixed windows, ready for PretextGraph (track name "repeat_density").

Input formats (both accepted, one interval per line, 0-based, end exclusive):
  -frm 1 (.rpt):  >name[ description]:start-end
  -frm 2 (.bed):  name<TAB>start<TAB>end

Each window's value is the repeat-masked fraction of the window scaled to
0-1000 (integer), so 1000 = window fully repeat. The last window of a
sequence is scored on its real length. Windows without repeats are written
as 0 so the track covers every sequence.

Usage:
  red_rpt2bg.py -r genome.rpt -f genome.fa [-w 10000] -o genome.repeats.bg
"""

import argparse
import gzip
import sys


def seq_lengths(path):
    """Sequence lengths, in file order, from a FASTA (plain or gzipped)."""
    opener = gzip.open if path.endswith(".gz") else open
    lengths, name, n = {}, None, 0
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.rstrip("\r\n"))
    if name is not None:
        lengths[name] = n
    return lengths


def read_intervals(path):
    """Yield (name, start, end) from a Red .rpt (frm 1) or .bed (frm 2) file."""
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">") or ("\t" not in line and ":" in line):
                head, coords = line.lstrip(">").rsplit(":", 1)
                start, end = coords.split("-")
                name = head.split()[0]
            else:
                f = line.split()
                name, start, end = f[0].lstrip(">"), f[1], f[2]
            yield name, int(start), int(end)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-r", "--rpt", required=True, help="Red repeat file (.rpt or .bed)")
    ap.add_argument("-f", "--fasta", required=True, help="Assembly FASTA (for sequence lengths)")
    ap.add_argument("-w", "--window", type=int, default=10000, help="Window size in bp (default 10000)")
    ap.add_argument("-o", "--output", required=True, help="Output bedgraph")
    args = ap.parse_args()
    if args.window < 1:
        ap.error("--window must be >= 1")

    lengths = seq_lengths(args.fasta)
    w = args.window
    masked = {name: [0] * ((ln + w - 1) // w) for name, ln in lengths.items()}

    # Red's intervals do not overlap within a sequence, but merge to be safe.
    per_seq = {}
    unknown = set()
    for name, s, e in read_intervals(args.rpt):
        if name not in lengths:
            unknown.add(name)
            continue
        s, e = max(0, s), min(e, lengths[name])
        if e > s:
            per_seq.setdefault(name, []).append((s, e))
    if unknown:
        print(f"[warn] {len(unknown)} sequence name(s) in {args.rpt} not in {args.fasta}, "
              f"e.g. {sorted(unknown)[0]}", file=sys.stderr)

    total = 0
    for name, ivs in per_seq.items():
        ivs.sort()
        merged = [list(ivs[0])]
        for s, e in ivs[1:]:
            if s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        bins = masked[name]
        for s, e in merged:
            total += e - s
            while s < e:
                b = s // w
                stop = min(e, (b + 1) * w)
                bins[b] += stop - s
                s = stop

    with open(args.output, "w") as out:
        for name, ln in lengths.items():
            for b, bp in enumerate(masked[name]):
                start = b * w
                end = min(start + w, ln)
                out.write(f"{name}\t{start}\t{end}\t{round(1000 * bp / (end - start))}\n")

    glen = sum(lengths.values())
    pct = 100 * total / glen if glen else 0
    print(f"[info] {total:,} of {glen:,} bp repeat ({pct:.2f}%); wrote {args.output}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
