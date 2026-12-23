#!/usr/bin/env python3
# CNAG version of get_qc_preseq.py (Dovetail Hi-C QC): Hi-C library stats table plus the
# preseq lc_extrap estimate of unique pairs at 300M read pairs. The estimate is only reported
# if the preseq curve is usable up to 300M, and its 3rd column says how it was obtained
# (preseq mode, 95% CI) or why it is NA.

import argparse
import math
import os
import sys
from tabulate import tabulate

parser = argparse.ArgumentParser()
parser.add_argument('-p', help="Pairtools stat output")
parser.add_argument('-d', help="preseq report output")
parser.add_argument('-m', default="default", choices=["default", "defects", "defects_retry"],
                    help="How preseq was run: default; defects (-D given by the user); "
                         "defects_retry (default run failed, retried with -D). Default: default")

args = parser.parse_args()

output_dict = {}
with open(args.p,'r') as f:
    for line in f:
        attrs = line.split()
        output_dict[attrs[0]] = attrs[1]

table = []
total_reads = int(output_dict["total"])
total_reads_str = format(total_reads, ",d")
table.append(["Total Read Pairs", total_reads_str, "100%"])
unmapped_reads = int(output_dict["total_unmapped"])
percent_unmapped = round(unmapped_reads*100.0/total_reads,2)
unmapped_reads = format(unmapped_reads,",d")
table.append(["Unmapped Read Pairs", unmapped_reads, f"{percent_unmapped}%"])
mapped_reads = int(output_dict["total_mapped"])
percent_mapped = round(mapped_reads*100.0/total_reads,2)
mapped_reads_str = format(mapped_reads,",d")
table.append(["Mapped Read Pairs", mapped_reads_str, f"{percent_mapped}%"])
dup_reads = int(output_dict["total_dups"])
percent_dups = round(dup_reads*100.0/total_reads,2)
dup_reads = format(dup_reads,",d")
table.append(["PCR Dup Read Pairs", dup_reads, f"{percent_dups}%"])
nodup_reads = int(output_dict["total_nodups"])
percent_nodups = round(nodup_reads*100.0/total_reads,2)
nodup_reads_str = format(nodup_reads,",d")
table.append(["No-Dup Read Pairs", nodup_reads_str, f"{percent_nodups}%"])
cis_reads = int(output_dict["cis"])
percent_cis = round(cis_reads*100.0/nodup_reads,2)
cis_reads_str = format(cis_reads,",d")
table.append(["No-Dup Cis Read Pairs", cis_reads_str, f"{percent_cis}%"])
trans_reads = int(output_dict["trans"])
percent_trans = round(trans_reads*100.0/nodup_reads,2)
trans_reads = format(trans_reads,",d")
table.append(["No-Dup Trans Read Pairs", trans_reads, f"{percent_trans}%"])
cis_gt1kb = int(output_dict["cis_1kb+"])
cis_lt1kb = cis_reads - cis_gt1kb
percent_cis_lt1kb = round(cis_lt1kb*100.0/nodup_reads,2)
percent_cis_gt1kb = round(cis_gt1kb*100.0/nodup_reads,2)
cis_gt1kb = format(cis_gt1kb,",d")
cis_lt1kb = format(cis_lt1kb,",d")
valid_read_pairs = int(output_dict["trans"]) + int(output_dict["cis_1kb+"])
percent_valid_read_pairs = round(valid_read_pairs*100.0/nodup_reads, 2)
valid_read_pairs = format(valid_read_pairs,",d")
table.append(["No-Dup Valid Read Pairs (cis >= 1kb + trans)", valid_read_pairs, f"{percent_valid_read_pairs}%"])
table.append(["No-Dup Cis Read Pairs < 1kb", cis_lt1kb, f"{percent_cis_lt1kb}%"])
table.append(["No-Dup Cis Read Pairs >= 1kb", cis_gt1kb, f"{percent_cis_gt1kb}%"])
cis_gt10kb = int(output_dict["cis_10kb+"])
percent_cis_gt10kb = round(cis_gt10kb*100.0/nodup_reads,2)
cis_gt10kb = format(cis_gt10kb,",d")
table.append(["No-Dup Cis Read Pairs >= 10kb", cis_gt10kb, f"{percent_cis_gt10kb}%"])
TARGET = 300000000.0
ROW = "Expected unique pairs at 300M sequencing"
MODE_LABEL = {"default": "preseq", "defects": "preseq -D", "defects_retry": "preseq -D (retry)"}

def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")

def read_curve(path):
    """Rows of (total_reads, expected, lower_ci, upper_ci) from a preseq lc_extrap file, header skipped."""
    curve = []
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return curve
    with open(path) as f:
        for line in f:
            attrs = line.split()
            if not attrs or attrs[0] == "TOTAL_READS":
                continue
            vals = [to_float(a) for a in attrs[:4]] + [float("nan")] * (4 - len(attrs[:4]))
            curve.append(tuple(vals))
    return curve

def fmt(x):
    return format(int(round(x)), ",d")

def preseq_estimate(curve, mode):
    """Returns (value, note) for the table row and a reason for stderr if it is NA."""
    label = MODE_LABEL[mode]
    if not curve:
        return "NA", "preseq failed", "no preseq output"
    up_to_target = [r for r in curve if r[0] <= TARGET]
    at_target = [r for r in up_to_target if r[0] == TARGET]
    if not at_target or not math.isfinite(at_target[0][1]):
        return "NA", f"{label}: no estimate at 300M", "no finite value at 300M"
    # a valid curve can't have more distinct pairs than reads, and can't go down
    prev = 0.0
    for total, expected, _, _ in up_to_target:
        if not math.isfinite(expected):
            return "NA", f"{label}: unreliable curve", f"nan before 300M (at {fmt(total)} reads)"
        if expected > total:
            return "NA", f"{label}: unreliable curve", f"{fmt(expected)} distinct > {fmt(total)} reads"
        if expected < prev:
            return "NA", f"{label}: unreliable curve", f"curve decreases at {fmt(total)} reads"
        prev = expected
    _, expected, lower, upper = at_target[0]
    if math.isfinite(lower) and math.isfinite(upper) and lower <= expected <= upper:
        ci = f"95% CI {fmt(lower)}-{fmt(upper)}"
    else:
        ci = "no CI"
    note = ci if mode == "default" else f"{label}, {ci}"
    return fmt(expected), note, None

uniq, note, reason = preseq_estimate(read_curve(args.d), args.m)
if reason:
    print(f"WARNING: preseq estimate at 300M reported as NA ({reason}) in {args.d}", file=sys.stderr)
table.append([ROW, uniq, note])

print(tabulate(table,  tablefmt="plain"))
