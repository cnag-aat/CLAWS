#!/usr/bin/env python3
"""
telo_scan.py — Telomeric tandem repeat scanner
================================================
Scans genome assemblies for telomeric motifs with strand separation,
tandem-specificity filtering, softmask awareness, 0-1000 bedgraph
normalisation, and chromosome-end classification.

Outputs (per motif):
  <prefix>.<motif>.5p_telomere.bg      — forward-strand normalised scores
  <prefix>.<motif>.3p_telomere.bg      — reverse-complement normalised scores
  <prefix>.<motif>.5p+3p_telomere.bg   — combined scores
  <prefix>.<motif>.hits.tsv            — every tandem run with coords/copies

Classification outputs (scaffolds >= --min-chr-size):
  <prefix>.classification.tsv          — per-chromosome table + summary stats
  <prefix>.karyogram.strict.png        — graphic, strict classification
  <prefix>.karyogram.loose.png         — graphic, loose classification (orange = loose-only)
  <prefix>.internal.tsv                — interstitial telomeric runs (--internal)
  <prefix>.gaps.bed                    — assembly gaps, N runs >= --min-gap (--gaps)

Karyogram: blue = telomere in the terminal window, orange = within --terminal-bp
only (loose plot), grey = no signal; pale -> dark = score near threshold -> 1000.
Colours are Okabe-Ito (colour-blind safe).  Tips are drawn outside the sequence
coordinates.  --internal adds interstitial runs to the loose plot; --repeat-bands
stripes chromosomes by repeat density (soft-mask, or --repeats-bed); --gaps
marks assembly gaps as black lines.

Scores are normalised 0-1000 where 1000 = window 100% filled with the motif.
Track names follow PretextGraph convention (5/3 keyboard shortcuts).

Usage:
  python telo_scan.py -i assembly.fasta -m TTAGGG [TTAGGG ...]
      [--window 10000] [--min-tandem 2] [--max-gap 0]
      [--min-chr-size 5000000] [--score-threshold 100] [--terminal-bp 100000]
      [-o prefix] [--threads N] [--no-hits] [--no-karyogram]
      [--internal [--internal-threshold N]] [--repeat-bands] [--repeats-bed BED]
      [--gaps [--min-gap N]]

  python telo_scan.py -i assembly.fasta --discover      # suggest a motif

Requirements:
  Python >= 3.6, standard library only for scanning, tables and --discover.
  Karyograms additionally need matplotlib (which brings numpy); without it the
  script still writes all tables and skips the plots with a warning.
    conda create -n telo -c conda-forge python matplotlib
  On SLURM nodes with a shared/network TMPDIR, set TMPDIR=/tmp (or other local
  scratch) to avoid a harmless multiprocessing cleanup error at exit.

"""

import argparse
import gzip
import math
import multiprocessing
import os
import re
import sys


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def revcomp(seq: str) -> str:
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(comp)[::-1]


def open_fasta(path: str):
    """Yield (name, sequence) — original case preserved for softmask support."""
    opener = gzip.open if path.endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts)


def find_tandem_runs(seq: str, motif: str, min_tandem: int, max_gap: int):
    """
    Return list of (start, end, n_copies) for all tandem runs of motif
    that contain >= min_tandem copies, allowing up to max_gap inter-copy bp.
    Matching is case-insensitive; motif must already be uppercase.
    """
    if max_gap == 0:
        pattern = re.compile(
            f"(?:{re.escape(motif)}){{{min_tandem},}}", re.IGNORECASE)
    else:
        spacer = f".{{0,{max_gap}}}"
        pattern = re.compile(
            f"(?:(?:{re.escape(motif)}){spacer}){{{min_tandem - 1},}}{re.escape(motif)}",
            re.IGNORECASE)

    runs, pos = [], 0
    while pos < len(seq):
        m = pattern.search(seq, pos)
        if m is None:
            break
        start, end = m.start(), m.end()
        n_copies = seq[start:end].upper().count(motif)
        if n_copies < min_tandem:
            pos = start + 1
            continue
        runs.append((start, end, n_copies))
        pos = end
    return runs


def build_windows(seq_len: int, window: int):
    for start in range(0, seq_len, window):
        yield start, min(start + window, seq_len)


# ---------------------------------------------------------------------------
# Per-window counting — normalised to 0-1000
# ---------------------------------------------------------------------------

def count_in_windows(runs, seq_len, window, motif_len):
    """
    Sum n_copies per window (apportioning by bp overlap at boundaries) then
    normalise each window to 0-1000, where 1000 = window 100% filled with
    the motif.  The terminal window uses its actual size so it is not
    penalised for being shorter than the nominal window.
    """
    wins = list(build_windows(seq_len, window))
    raw = [0.0] * len(wins)

    for (rstart, rend, ncopies) in runs:
        run_len = rend - rstart
        if run_len == 0:
            continue
        for wi, (ws, we) in enumerate(wins):
            overlap = min(rend, we) - max(rstart, ws)
            if overlap <= 0:
                continue
            raw[wi] += ncopies * overlap / run_len

    scores = []
    for (ws, we), r in zip(wins, raw):
        max_copies = (we - ws) / motif_len
        scores.append(round(r / max_copies * 1000) if max_copies > 0 else 0)

    return wins, scores


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------

def write_bedgraph(path, scaffold_windows):
    with open(path, "w") as fh:
        for scaffold, wins, counts in scaffold_windows:
            for (ws, we), cnt in zip(wins, counts):
                fh.write(f"{scaffold}\t{ws}\t{we}\t{cnt}\n")


def write_hits_tsv(path, all_hits):
    with open(path, "w") as fh:
        fh.write("scaffold\tstart\tend\tstrand\tn_copies\tsequence\n")
        for row in all_hits:
            fh.write("\t".join(str(x) for x in row) + "\n")


# ---------------------------------------------------------------------------
# Classification — presence/absence at each chromosome end
# ---------------------------------------------------------------------------

def is_sex_chr(name: str) -> bool:
    """Heuristic: True when the scaffold name looks like a sex chromosome."""
    stripped = re.sub(r"^(?:CHR(?:OMOSOME)?_?|LG_?|SUPER_?|SCAFFOLD_?)", "",
                      name.upper())
    return bool(re.match(r"^[XYZW](\d*|_\d+)?$", stripped))


def _terminal_max_score(wins, counts, terminal_bp: int, from_start: bool) -> int:
    """
    Return the highest window score in the terminal region of one end.

    from_start=True  → first terminal_bp of the scaffold (5' / coord start)
    from_start=False → last  terminal_bp of the scaffold (3' / coord end)
    """
    if not wins or not counts:
        return 0
    scaffold_end = wins[-1][1]
    if from_start:
        scores = [c for (ws, _), c in zip(wins, counts) if ws < terminal_bp]
    else:
        scores = [c for (_, we), c in zip(wins, counts)
                  if we > scaffold_end - terminal_bp]
    return max(scores) if scores else 0


def internal_runs(wins, counts, length, terminal_bp, threshold):
    """
    Interstitial telomeric runs: windows scoring >= threshold that lie wholly
    more than terminal_bp from both scaffold ends.  Touching windows are merged.

    Returns a list of dicts: start, end, max_score, motif_bp, where motif_bp is
    the estimated amount of telomeric sequence (score/1000 * window bp, summed).
    """
    runs = []
    for (ws, we), sc in zip(wins, counts):
        if sc < threshold or ws < terminal_bp or we > length - terminal_bp:
            continue
        bp = sc / 1000 * (we - ws)
        if runs and runs[-1]["end"] == ws:
            r = runs[-1]
            r["end"] = we
            r["max_score"] = max(r["max_score"], sc)
            r["motif_bp"] += bp
        else:
            runs.append(dict(start=ws, end=we, max_score=sc, motif_bp=bp))
    for r in runs:
        r["motif_bp"] = round(r["motif_bp"])
    return runs


def classify_chromosomes(comb_data, scaffold_lengths,
                          min_chr_size, threshold, terminal_bp,
                          internal_threshold=None):
    """
    Classify the 5' (coord start) and 3' (coord end) of every scaffold
    >= min_chr_size.  Uses the combined (fwd+rev) track, taking the
    per-window maximum across all motifs.

    Returns a list of result dicts sorted longest-first.

    Strict: only the outermost single window must exceed threshold.
    Loose:  any window within terminal_bp of the end must exceed threshold.
    """
    # Aggregate: per-window maximum across all motifs
    scaf_wins   = {}
    scaf_counts = {}
    for _motif, entries in comb_data.items():
        for scaffold, wins, counts in entries:
            if scaffold not in scaf_wins:
                scaf_wins[scaffold]   = wins
                scaf_counts[scaffold] = list(counts)
            else:
                scaf_counts[scaffold] = [
                    max(a, b)
                    for a, b in zip(scaf_counts[scaffold], counts)
                ]

    def _pres(score): return score >= threshold

    def _class(s, e):
        if s and e:  return "both"
        if s:        return "5p_only"
        if e:        return "3p_only"
        return "none"

    results = []
    for scaffold, length in scaffold_lengths.items():
        if length < min_chr_size:
            continue
        wins   = scaf_wins.get(scaffold, [])
        counts = scaf_counts.get(scaffold, [])

        ss = counts[0]  if counts else 0   # strict start (first window)
        es = counts[-1] if counts else 0   # strict end   (last window)
        sl = _terminal_max_score(wins, counts, terminal_bp, True)
        el = _terminal_max_score(wins, counts, terminal_bp, False)

        results.append(dict(
            name               = scaffold,
            length             = length,
            length_mb          = length / 1e6,
            # strict
            start_score_strict = ss,
            end_score_strict   = es,
            start_strict       = _pres(ss),
            end_strict         = _pres(es),
            class_strict       = _class(_pres(ss), _pres(es)),
            # loose
            start_score_loose  = sl,
            end_score_loose    = el,
            start_loose        = _pres(sl),
            end_loose          = _pres(el),
            class_loose        = _class(_pres(sl), _pres(el)),
            # interstitial runs (only drawn/written when requested)
            internal           = internal_runs(
                wins, counts, length, terminal_bp,
                threshold if internal_threshold is None else internal_threshold),
        ))

    results.sort(key=lambda r: -r["length"])
    return results


def write_classification_tsv(path, results, min_chr_size, threshold, terminal_bp):
    """TSV with one row per chromosome and inline summary statistics."""
    n = len(results)

    def pct(k, total):
        return f"{100*k/total:.1f}%" if total else "N/A"

    def summary(mode):
        cats = {"both": 0, "5p_only": 0, "3p_only": 0, "none": 0}
        for r in results:
            cats[r[f"class_{mode}"]] += 1
        return cats

    with open(path, "w") as fh:
        fh.write("# telo_scan telomere classification\n")
        fh.write(f"# min_chr_size={min_chr_size:,} bp  "
                 f"score_threshold={threshold}/1000  "
                 f"terminal_bp={terminal_bp:,}\n")
        fh.write("# 5p = coordinate start of scaffold; "
                 "3p = coordinate end (orient. not guaranteed)\n")
        fh.write("# strict = terminal single window only; "
                 f"loose = any window within {terminal_bp//1000} kb of end\n#\n")

        fh.write("\t".join([
            "scaffold", "length_bp", "length_mb",
            "5p_score_strict", "5p_strict",
            "3p_score_strict", "3p_strict", "class_strict",
            "5p_score_loose",  "5p_loose",
            "3p_score_loose",  "3p_loose",  "class_loose",
        ]) + "\n")

        for r in results:
            fh.write("\t".join([
                r["name"],
                str(r["length"]),
                f"{r['length_mb']:.2f}",
                str(r["start_score_strict"]),
                "Y" if r["start_strict"] else "N",
                str(r["end_score_strict"]),
                "Y" if r["end_strict"]   else "N",
                r["class_strict"],
                str(r["start_score_loose"]),
                "Y" if r["start_loose"]  else "N",
                str(r["end_score_loose"]),
                "Y" if r["end_loose"]    else "N",
                r["class_loose"],
            ]) + "\n")

        for mode, label in [("strict", "terminal window only"),
                             ("loose",  f"terminal {terminal_bp//1000} kb")]:
            c = summary(mode)
            telo = c["both"] + c["5p_only"] + c["3p_only"]
            fh.write(f"#\n# --- SUMMARY ({mode}: {label}) ---\n")
            fh.write(f"# chromosomes analysed (>= {min_chr_size//1_000_000} Mb): {n}\n")
            fh.write(f"# both telomeres : {c['both']:4d}  ({pct(c['both'],   n)})\n")
            fh.write(f"# 5p only        : {c['5p_only']:4d}  ({pct(c['5p_only'], n)})\n")
            fh.write(f"# 3p only        : {c['3p_only']:4d}  ({pct(c['3p_only'], n)})\n")
            fh.write(f"# none           : {c['none']:4d}  ({pct(c['none'],   n)})\n")
            fh.write(f"# >= 1 end       : {telo:4d}  ({pct(telo,         n)})\n")


def write_internal_tsv(path, results, terminal_bp, threshold):
    with open(path, "w") as fh:
        fh.write("# telo_scan interstitial telomeric runs (combined strands, all motifs)\n")
        fh.write(f"# windows >= {threshold}/1000, more than {terminal_bp:,} bp from both ends; "
                 "touching windows merged\n")
        fh.write("# motif_bp = estimated telomeric sequence = sum(score/1000 * window_bp)\n")
        fh.write("scaffold\tstart\tend\tspan_bp\tmax_score\tmotif_bp\n")
        for r in results:
            for run in r["internal"]:
                fh.write(f"{r['name']}\t{run['start']}\t{run['end']}\t"
                         f"{run['end'] - run['start']}\t{run['max_score']}\t"
                         f"{run['motif_bp']}\n")


def repeat_windows_from_bed(path, scaffold_lengths, window, wanted):
    """
    Per-window (repeat_bp, window_bp) from a repeat BED (e.g. Red -rpt output,
    RepeatMasker converted to BED).  Overlapping intervals are merged first.
    Only scaffolds in `wanted` are kept.
    """
    ivs = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t") if "\t" in line else line.split()
            if f[0] not in wanted:
                continue
            ivs.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    out = {}
    for scaffold in wanted:
        length = scaffold_lengths[scaffold]
        wins = list(build_windows(length, window))
        cov = [0] * len(wins)
        merged = []
        for a, b in sorted(ivs.get(scaffold, [])):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        for a, b in merged:
            a, b = max(a, 0), min(b, length)
            for wi in range(a // window, (b - 1) // window + 1 if b > a else a // window):
                ws, we = wins[wi]
                cov[wi] += min(b, we) - max(a, ws)
        out[scaffold] = [(c, we - ws) for c, (ws, we) in zip(cov, wins)]
    return out


def have_matplotlib() -> bool:
    try:
        import matplotlib  # noqa: F401
        return True
    except ImportError:
        return False


# Karyogram palette — Okabe-Ito blue/orange (colour-blind safe)
_COL_STRONG = "#0072B2"   # telomere in the terminal window (strict)
_COL_WEAK   = "#E69F00"   # within terminal_bp only (loose) + interstitial runs
_COL_BODY   = "#D4D4D4"   # chromosome body / end with no telomere signal
_COL_EDGE   = "#6E6E6E"
# Repeat-density stripes, light -> dark (kept light so pale orange stays visible)
_REPEAT_GRAYS = ["#E6E6E6", "#D6D6D6", "#C7C7C7", "#B7B7B7", "#A8A8A8"]

# Interstitial line thickness (px) by amount of telomeric sequence in the run
_INTERNAL_TIERS = [(10_000, 9.0, "≥ 10 kb"), (2_000, 5.0, "2–10 kb"), (0, 2.5, "< 2 kb")]

_GAP_PX = 2.5             # assembly-gap line height
_TIP_PX = 9.0             # telomere tip height, drawn outside 0..length
_BAND_PX = 2.5            # target height of one repeat-density stripe


def _score_color(base, score, threshold):
    """Pale at the threshold, darker toward 1000 (log scale), same hue."""
    lo = max(threshold, 1)
    t = (math.log(max(score, lo)) - math.log(lo)) / max(math.log(1000) - math.log(lo), 1e-9)
    t = min(max(t, 0.0), 1.0)
    from matplotlib.colors import to_rgb
    b = [c for c in to_rgb(base)]
    light = [c + (1 - c) * 0.55 for c in b]
    dark = [c * 0.82 for c in b]
    return tuple(l + (d - l) * t for l, d in zip(light, dark))


def _tier_px(motif_bp):
    for lim, px, _ in _INTERNAL_TIERS:
        if motif_bp >= lim:
            return px
    return _INTERNAL_TIERS[-1][1]


def _rounded_rect(x, w, y0, y1, rx, ry, n=10):
    from matplotlib.path import Path
    left, right = x - w / 2, x + w / 2
    pts = []

    def arc(cx, cy, a0, a1):
        for j in range(n + 1):
            t = a0 + (a1 - a0) * j / n
            pts.append((cx + rx * math.cos(t), cy + ry * math.sin(t)))
    arc(right - rx, y1 - ry, 0, math.pi / 2)
    arc(left + rx, y1 - ry, math.pi / 2, math.pi)
    arc(left + rx, y0 + ry, math.pi, 1.5 * math.pi)
    arc(right - rx, y0 + ry, 1.5 * math.pi, 2 * math.pi)
    pts.append(pts[0])
    return Path(pts, [Path.MOVETO] + [Path.LINETO] * (len(pts) - 2) + [Path.CLOSEPOLY])


def _bin_density(rep, per_bin):
    """Collapse per-window (masked, called) into per_bin-window densities."""
    out = []
    for i in range(0, len(rep), per_bin):
        m = sum(a for a, _ in rep[i:i + per_bin])
        c = sum(b for _, b in rep[i:i + per_bin])
        out.append(m / c if c else None)
    return out


def _percentile(vals, q):
    v = sorted(vals)
    if not v:
        return 0.0
    k = (len(v) - 1) * q
    f = math.floor(k)
    return v[f] + (v[min(f + 1, len(v) - 1)] - v[f]) * (k - f)


def draw_karyogram(path, results, mode, title, threshold, terminal_bp,
                   window, show_internal=False, repeat_label=None, gap_min=None):
    """
    Karyogram, longest -> shortest (autosomes, then sex chromosomes).

    Ends: telomere tips are drawn *beyond* the sequence (outside 0..length)
    so near-end hits never sit under them.  The 5' (coordinate start) is on top.
      strict — blue if the terminal window passes threshold, else body grey
      loose  — blue (strict), orange (within terminal_bp only), else grey
    Shade: pale near threshold -> darker toward 1000.
    show_internal (loose only): interstitial runs as orange lines, thickness by
    estimated telomeric bp, shade by max window score.
    repeat_label: when set, each result carries r["repeat"] (per-window
    (masked_bp, called_bp)) and the body is striped by repeat density.
    """
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.colors import to_rgb
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D

    autos = sorted([r for r in results if not is_sex_chr(r["name"])],
                   key=lambda r: -r["length"])
    sex   = sorted([r for r in results if is_sex_chr(r["name"])],
                   key=lambda r: -r["length"])
    ordered = autos + sex
    n = len(ordered)
    if n == 0:
        return
    show_internal = show_internal and mode == "loose"

    max_mb = max(r["length_mb"] for r in ordered)
    pill_w, x_step = 0.50, 0.78
    fig, ax = plt.subplots(figsize=(max(5.0, n * 0.42 + 1.6), 8.0))
    ax.set_xlim(-x_step * 0.8, (n - 0.4) * x_step)
    ax.set_ylim(-max_mb * 0.06, max_mb * 1.05)
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.20, top=0.93)
    fig.canvas.draw()

    o = ax.transData.transform((0, 0))
    x_px = ax.transData.transform((1, 0))[0] - o[0]       # px per x unit
    mb_px = ax.transData.transform((0, 1))[1] - o[1]      # px per Mb
    corner_px = 0.6 * pill_w / 2 * x_px
    rx, ry = corner_px / x_px, corner_px / mb_px
    tip = _TIP_PX / mb_px

    # Cylindrical shading across the width (no centromere implied)
    xs = np.linspace(-1, 1, 64)
    shade = 1.04 - 0.13 * xs ** 2 + 0.04 * xs

    def shaded(rgb_rows):
        """rows (k,3) -> image (k,64,3) with side shading."""
        return np.clip(np.asarray(rgb_rows)[:, None, :] * shade[None, :, None], 0, 1)

    # Repeat-density stripes: bin size from the rendered scale, levels from
    # this genome's own spread (2nd-98th percentile of bin densities).
    stripes = {}
    dens_range = None
    if repeat_label:
        per_bin = max(1, round(_BAND_PX / mb_px * 1e6 / window))
        binned = {r["name"]: _bin_density(r.get("repeat") or [], per_bin) for r in ordered}
        allv = [v for d in binned.values() for v in d if v is not None]
        lo, hi = _percentile(allv, 0.02), _percentile(allv, 0.98)
        dens_range = (lo, hi)
        k = len(_REPEAT_GRAYS)
        grays = [to_rgb(g) for g in _REPEAT_GRAYS]
        for name, d in binned.items():
            rows = []
            for v in d:
                if v is None:
                    rows.append(to_rgb(_COL_BODY))
                    continue
                t = 0.0 if hi <= lo else (v - lo) / (hi - lo)
                rows.append(grays[min(k - 1, max(0, int(t * k)))])
            stripes[name] = rows

    def end_col(strict, loose, s_strict, s_loose):
        if strict:
            return _score_color(_COL_STRONG, s_strict, threshold)
        if mode == "loose" and loose:
            return _score_color(_COL_WEAK, s_loose, threshold)
        return None

    for i, r in enumerate(ordered):
        x, h = i * x_step, r["length_mb"]
        outline = _rounded_rect(x, pill_w, -tip, h + tip, rx, ry)
        clip = mpatches.PathPatch(outline, facecolor="none", edgecolor="none")
        ax.add_patch(clip)

        base = ax.imshow(shaded([to_rgb(_COL_BODY)]),
                         extent=(x - pill_w / 2, x + pill_w / 2, -tip, h + tip),
                         aspect="auto", zorder=2, interpolation="bicubic")
        base.set_clip_path(clip)
        if stripes.get(r["name"]):
            rows = stripes[r["name"]]
            # last bin may be partial: scale the image so bins keep true size
            per_bin_mb = window * max(1, round(_BAND_PX / mb_px * 1e6 / window)) / 1e6
            img_h = len(rows) * per_bin_mb
            im = ax.imshow(shaded(rows),
                           extent=(x - pill_w / 2, x + pill_w / 2, h - img_h, h),
                           aspect="auto", zorder=2.2, interpolation="nearest")
            band_clip = mpatches.Rectangle((x - pill_w / 2, 0), pill_w, h,
                                           transform=ax.transData)
            im.set_clip_path(band_clip)

        # Tips — 5' (coordinate start) on top, 3' (end) at the bottom
        for col, y0 in (
            (end_col(r["start_strict"], r["start_loose"],
                     r["start_score_strict"], r["start_score_loose"]), h),
            (end_col(r["end_strict"], r["end_loose"],
                     r["end_score_strict"], r["end_score_loose"]), -tip)):
            if col is None:
                continue
            p = ax.add_patch(mpatches.Rectangle((x - pill_w / 2, y0), pill_w, tip,
                                                facecolor=col, edgecolor="none",
                                                zorder=3))
            p.set_clip_path(clip)

        if show_internal:
            for run in r["internal"]:
                ytop, ybot = h - run["start"] / 1e6, h - run["end"] / 1e6
                band = max(ytop - ybot, _tier_px(run["motif_bp"]) / mb_px)
                mid = (ytop + ybot) / 2
                p = ax.add_patch(mpatches.Rectangle(
                    (x - pill_w / 2, mid - band / 2), pill_w, band,
                    facecolor=_score_color(_COL_WEAK, run["max_score"], threshold),
                    edgecolor="white" if repeat_label else "none",
                    linewidth=0.5, zorder=3.5))
                p.set_clip_path(clip)

        if gap_min is not None:
            # merge gaps closer than one line height so dense regions stay clean
            gmin = _GAP_PX / mb_px
            merged = []
            for gs, ge in r.get("gaps", []):
                ytop, ybot = h - gs / 1e6, h - ge / 1e6
                if merged and merged[-1][1] - ytop < gmin:
                    merged[-1][1] = ybot
                else:
                    merged.append([ytop, ybot])
            for ytop, ybot in merged:
                band = max(ytop - ybot, gmin)
                mid = (ytop + ybot) / 2
                p = ax.add_patch(mpatches.Rectangle(
                    (x - pill_w / 2, mid - band / 2), pill_w, band,
                    facecolor="#111111", edgecolor="none", zorder=3.6))
                p.set_clip_path(clip)

        ax.add_patch(mpatches.PathPatch(outline, facecolor="none", edgecolor=_COL_EDGE,
                                        linewidth=0.7, zorder=4))
        ax.text(x + 0.1, -tip - max_mb * 0.012, r["name"], ha="right", va="top",
                fontsize=9, rotation=55, rotation_mode="anchor")

    ax.text(-0.30, max_mb + tip / 2, "5′", ha="right", va="center", fontsize=11, color="#444")
    ax.text(-0.30, -tip / 2, "3′", ha="right", va="center", fontsize=11, color="#444")
    ax.set_ylabel("Length (Mb)", fontsize=11)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}"))
    ax.set_yticks([v for v in ax.get_yticks() if 0 <= v <= max_mb])
    ax.set_xticks([])
    for sp in ("top", "right", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_bounds(0, max_mb)

    # Legend (below the plot so it never covers a chromosome)
    ramp = (threshold + 10, 300, 1000)
    groups = [tuple(mpatches.Patch(facecolor=_score_color(_COL_STRONG, v, threshold),
                                   edgecolor="none") for v in ramp)]
    labels = [f"Telomere in terminal window (pale → dark = score {threshold} → 1000)"]
    if mode == "loose":
        groups.append(tuple(mpatches.Patch(facecolor=_score_color(_COL_WEAK, v, threshold),
                                           edgecolor="none") for v in ramp))
        labels.append(f"Telomere within {terminal_bp // 1000} kb only"
                      + (" / interstitial run" if show_internal else ""))
    groups.append(mpatches.Patch(facecolor=_COL_BODY, edgecolor=_COL_EDGE, linewidth=0.6))
    labels.append("No telomere signal")
    if repeat_label:
        groups.append(tuple(mpatches.Patch(facecolor=g, edgecolor="none")
                            for g in _REPEAT_GRAYS))
        lo, hi = dens_range
        labels.append(f"Repeat density ({repeat_label}), "
                      f"{100 * lo:.0f}% → {100 * hi:.0f}%")
    to_pt = 72 / fig.dpi
    if gap_min is not None:
        groups.append(Line2D([], [], color="#111111", linewidth=_GAP_PX * to_pt,
                             solid_capstyle="butt"))
        labels.append(f"Assembly gap (≥ {gap_min} N)")
    if show_internal:
        for _lim, px, lab in _INTERNAL_TIERS[::-1]:
            groups.append(Line2D([], [], color=_score_color(_COL_WEAK, 500, threshold),
                                 linewidth=px * to_pt, solid_capstyle="butt"))
            labels.append(f"Interstitial run, {lab} telomeric sequence")
    ax.legend(groups, labels, handler_map={tuple: HandlerTuple(ndivide=None, pad=0)},
              loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2,
              frameon=False, fontsize=8.5, handlelength=3.2)

    ax.set_title(title, fontsize=12, pad=10)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[out] {path}", file=sys.stderr)


# ---------------------------------------------------------------------------
# Multiprocessing worker
# ---------------------------------------------------------------------------

def softmask_windows(seq: str, window: int):
    """
    Per-window soft-mask counts: list of (masked_bp, called_bp), where
    called_bp excludes N/n gaps and masked_bp counts lowercase acgt.
    Uses str.count (C speed) rather than per-base Python loops.
    """
    out = []
    for ws, we in build_windows(len(seq), window):
        w = seq[ws:we]
        n = w.count("N") + w.count("n")
        masked = w.count("a") + w.count("c") + w.count("g") + w.count("t")
        out.append((masked, (we - ws) - n))
    return out


def find_gaps(seq: str, min_gap: int):
    """Assembly gaps: (start, end) of every run of >= min_gap N/n."""
    return [(m.start(), m.end())
            for m in re.finditer(r"[Nn]{%d,}" % min_gap, seq)]


def _scan_scaffold(args_tuple):
    """Worker: scan one scaffold for all motifs. Returns structured results."""
    (scaffold, seq, canonical, min_tandem, max_gap, window, no_hits,
     want_softmask, min_gap) = args_tuple
    seq_len = len(seq)
    result  = {}
    for fwd_motif, rev_motif in canonical.items():
        motif_len = len(fwd_motif)
        fwd_runs  = find_tandem_runs(seq, fwd_motif, min_tandem, max_gap)
        rev_runs  = find_tandem_runs(seq, rev_motif, min_tandem, max_gap)

        wins_f, cnts_f = count_in_windows(fwd_runs, seq_len, window, motif_len)
        wins_r, cnts_r = count_in_windows(rev_runs, seq_len, window, motif_len)
        cnts_c = [a + b for a, b in zip(cnts_f, cnts_r)]

        hits = []
        if not no_hits:
            for start, end, nc in fwd_runs:
                hits.append((scaffold, start, end, "+", nc, seq[start:end]))
            for start, end, nc in rev_runs:
                hits.append((scaffold, start, end, "-", nc, seq[start:end]))

        result[fwd_motif] = {
            "fwd":  (scaffold, wins_f, cnts_f),
            "rev":  (scaffold, wins_r, cnts_r),
            "comb": (scaffold, wins_f, cnts_c),
            "hits": hits,
        }
    softmask = softmask_windows(seq, window) if want_softmask else None
    gaps = find_gaps(seq, min_gap) if min_gap else None
    return scaffold, seq_len, result, softmask, gaps


# ---------------------------------------------------------------------------
# Motif discovery (--discover)
# ---------------------------------------------------------------------------

def _is_primitive(u: str) -> bool:
    """False when u is a repeat of a shorter unit (e.g. ATAT, TTAGGCTTAGGC)."""
    k = len(u)
    return all(u != u[:p] * (k // p) for p in range(1, k) if k % p == 0)


def _canonical_unit(u: str):
    """
    Canonical form of a repeat unit over all rotations of the unit and of its
    reverse complement.  Returns (canonical, orientation) where orientation is
    '+' when u itself (some rotation) is the canonical strand, else '-'.
    """
    rots = [u[i:] + u[:i] for i in range(len(u))]
    rc = revcomp(u)
    rc_rots = [rc[i:] + rc[:i] for i in range(len(rc))]
    a, b = min(rots), min(rc_rots)
    return (a, "+") if a <= b else (b, "-")


def _conventional_rotation(u: str) -> str:
    """Rotate so the unit starts at its longest T run (TTAGGG, TTAGGC, TTTAGGG)."""
    best, best_len = 0, -1
    for i in range(len(u)):
        r = u[i:] + u[:i]
        if r[0] != "T" or u[i - 1] == "T":   # must start a T run
            continue
        run = len(r) - len(r.lstrip("T"))
        if run > best_len:
            best, best_len = i, run
    return u[best:] + u[:best]


def _tandem_bp(seq: str, kmin: int, kmax: int, min_copies: int, min_len: int):
    """
    {(canonical, orientation): bp} for tandem arrays of primitive units of
    length kmin..kmax with >= min_copies copies and >= min_len bp.
    """
    out = {}
    s = seq.upper()
    for k in range(kmin, kmax + 1):
        pat = re.compile(r"([ACGT]{%d})\1{%d,}" % (k, min_copies - 1))
        for m in pat.finditer(s):
            if m.end() - m.start() < min_len:
                continue
            u = m.group(1)
            if not _is_primitive(u):
                continue
            key = _canonical_unit(u)
            out[key] = out.get(key, 0) + m.end() - m.start()
    return out


def _discover_worker(args_tuple):
    scaffold, seq, end_bp, kmin, kmax, min_copies, min_len = args_tuple
    L = len(seq)
    five = _tandem_bp(seq[:end_bp], kmin, kmax, min_copies, min_len)
    three = _tandem_bp(seq[max(0, L - end_bp):], kmin, kmax, min_copies, min_len)
    mid0 = max(end_bp, L // 2 - end_bp)
    interior_seq = seq[mid0:min(L - end_bp, mid0 + 2 * end_bp)]
    interior = _tandem_bp(interior_seq, kmin, kmax, min_copies, min_len)
    return scaffold, L, five, three, interior, len(interior_seq)


def discover_motifs(fasta, min_chr_size, end_bp, kmin, kmax, threads,
                    min_end_bp=100, min_copies=3, min_len=24, top=10):
    """
    Rank candidate telomeric repeat units by:
      ends     — chromosome ends carrying >= min_end_bp of the unit,
      oriented — of those, the fraction in telomeric orientation (one strand
                 form at 3' ends, its reverse complement at 5' ends),
      enrich   — per-bp density at ends vs. chromosome interiors.
    Returns (rows, n_chrom); rows are dicts sorted best-first.
    """
    def tasks():
        for name, seq in open_fasta(fasta):
            if len(seq) >= max(min_chr_size, 4 * end_bp):
                yield (name, seq, end_bp, kmin, kmax, min_copies, min_len)

    stats = {}   # canon -> dict
    n_chrom = term_len = int_len = 0
    with multiprocessing.Pool(processes=threads) as pool:
        for name, L, five, three, interior, ilen in pool.imap_unordered(
                _discover_worker, tasks()):
            n_chrom += 1
            term_len += 2 * end_bp
            int_len += ilen
            canons = {c for c, _ in list(five) + list(three) + list(interior)}
            for c in canons:
                st = stats.setdefault(c, dict(term=0, interior=0, ends=0,
                                              three_plus=0, three_minus=0,
                                              five_plus=0, five_minus=0))
                st["interior"] += interior.get((c, "+"), 0) + interior.get((c, "-"), 0)
                for end, d in (("three", three), ("five", five)):
                    p, m = d.get((c, "+"), 0), d.get((c, "-"), 0)
                    st["term"] += p + m
                    if p + m >= min_end_bp:
                        st["ends"] += 1
                        st[f"{end}_{'plus' if p >= m else 'minus'}"] += 1

    rows = []
    for c, st in stats.items():
        if st["ends"] == 0:
            continue
        # telomeric orientation: X at 3' ends, revcomp(X) at 5' ends
        fwd = st["three_plus"] + st["five_minus"]   # X = canonical strand
        rev = st["three_minus"] + st["five_plus"]   # X = its revcomp
        motif = c if fwd >= rev else revcomp(c)
        enrich = ((st["term"] / term_len) /
                  ((st["interior"] + 1) / max(int_len, 1)))
        rows.append(dict(motif=_conventional_rotation(motif), k=len(c),
                         ends=st["ends"], consistent=max(fwd, rev),
                         oriented=max(fwd, rev) / st["ends"],
                         term_bp=st["term"], interior_bp=st["interior"],
                         enrich=enrich))
    # Rank by ends in telomeric orientation: a subtelomeric satellite can sit
    # at every end, but in random orientation; a telomere is strand-consistent.
    rows.sort(key=lambda r: (-r["consistent"], -r["oriented"], -r["enrich"]))
    return rows[:top], n_chrom


def write_discover(path, rows, n_chrom, end_bp):
    hdr = ["rank", "motif", "unit_len", "ends_with_array", "ends_total",
           "oriented_frac", "terminal_bp", "interior_bp", "enrichment"]
    with open(path, "w") as fh:
        fh.write(f"# telo_scan --discover: tandem units in the terminal {end_bp:,} bp "
                 f"of {n_chrom} chromosomes vs. their interiors\n")
        fh.write("# motif is written as read on the top strand at 3' ends "
                 "(G-rich strand convention); oriented_frac = ends in telomeric "
                 "orientation\n")
        fh.write("\t".join(hdr) + "\n")
        for i, r in enumerate(rows, 1):
            fh.write(f"{i}\t{r['motif']}\t{r['k']}\t{r['ends']}\t{2 * n_chrom}\t"
                     f"{r['oriented']:.2f}\t{r['term_bp']}\t{r['interior_bp']}\t"
                     f"{r['enrich']:.1f}\n")


def report_discover(rows, n_chrom):
    print(f"[discover] {n_chrom} chromosomes, {2 * n_chrom} ends", file=sys.stderr)
    print(f"[discover] {'rank':>4}  {'motif':<12} {'ends':>9}  {'oriented':>8}  "
          f"{'term_bp':>9}  {'enrich':>8}", file=sys.stderr)
    for i, r in enumerate(rows, 1):
        print(f"[discover] {i:>4}  {r['motif']:<12} {r['ends']:>4}/{2 * n_chrom:<4}  "
              f"{r['oriented']:>8.2f}  {r['term_bp']:>9,}  {r['enrich']:>8.1f}",
              file=sys.stderr)
    if rows:
        best = rows[0]
        if best["ends"] >= max(2, n_chrom // 2) and best["oriented"] >= 0.8:
            print(f"[discover] suggested: -m {best['motif']}", file=sys.stderr)
        else:
            print("[discover] no clear telomeric motif (best candidate is at few ends "
                  "or not consistently oriented)", file=sys.stderr)
    else:
        print("[discover] no tandem arrays found at chromosome ends", file=sys.stderr)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description="Telomeric tandem repeat scanner — strand-aware, parallel, "
                    "with end classification and karyogram",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    # --- scanning ---
    ap.add_argument("-i", "--input",  required=True,
                    help="Input FASTA (plain or gzipped)")
    ap.add_argument("-m", "--motifs", nargs="+",
                    help="Telomeric motif(s), 5'→3' forward strand (e.g. TTAGGG)")
    ap.add_argument("--window",     type=int, default=10_000,
                    help="Window size bp (default 10000)")
    ap.add_argument("--min-tandem", type=int, default=2,
                    help="Min consecutive copies to qualify (default 2)")
    ap.add_argument("--max-gap",    type=int, default=0,
                    help="Max extra bases between copies (default 0 = strict tandem)")
    ap.add_argument("-o", "--output", default="telo_out",
                    help="Output prefix (default: telo_out)")
    ap.add_argument("--no-hits",    action="store_true",
                    help="Skip per-run hits TSV")
    ap.add_argument("--threads",    type=int, default=os.cpu_count(),
                    help=f"Worker processes (default: all cores)")

    # --- classification ---
    ap.add_argument("--min-chr-size",    type=int, default=5_000_000,
                    help="Min scaffold length for classification (default: 5,000,000 bp)")
    ap.add_argument("--score-threshold", type=int, default=100,
                    help="Min window score (0-1000) to call telomere present (default: 100)")
    ap.add_argument("--terminal-bp",     type=int, default=100_000,
                    help="Bp from each end for loose classification (default: 100,000)")
    ap.add_argument("--no-karyogram",    action="store_true",
                    help="Skip karyogram PNG output (requires matplotlib)")

    # --- karyogram extras ---
    ap.add_argument("--internal", action="store_true",
                    help="Report interstitial telomeric runs (> --terminal-bp from both "
                         "ends) to <prefix>.internal.tsv and draw them on the loose "
                         "karyogram; line thickness = estimated telomeric bp "
                         "(<2 kb, 2-10 kb, >=10 kb)")
    ap.add_argument("--internal-threshold", type=int, default=None,
                    help="Min window score (0-1000) for interstitial runs "
                         "(default: --score-threshold)")
    ap.add_argument("--repeat-bands", action="store_true",
                    help="Stripe chromosome bodies by repeat density, read from the "
                         "FASTA soft-masking (lowercase) unless --repeats-bed is given")
    ap.add_argument("--gaps", action="store_true",
                    help="Write assembly gaps (N runs) to <prefix>.gaps.bed and mark "
                         "them on the karyograms as black lines")
    ap.add_argument("--min-gap", type=int, default=10,
                    help="Min N-run length counted as a gap by --gaps (default: 10)")
    ap.add_argument("--repeats-bed", metavar="BED",
                    help="Repeat intervals BED (e.g. Red -rpt, RepeatMasker->BED); "
                         "used for --repeat-bands instead of soft-masking (implies it)")

    # --- discovery ---
    ap.add_argument("--discover", action="store_true",
                    help="Rank candidate telomeric repeat units from tandem arrays at "
                         "chromosome ends (scaffolds >= --min-chr-size); writes "
                         "<prefix>.discover.tsv.  Without -m, stops after discovery")
    ap.add_argument("--discover-bp", type=int, default=20_000,
                    help="Bp at each end searched by --discover (default: 20,000)")
    ap.add_argument("--discover-k", type=int, nargs=2, default=[5, 25],
                    metavar=("MIN", "MAX"),
                    help="Repeat unit lengths considered by --discover (default: 5 25; "
                         "5 nt = TTAGG of many arthropods, up to ~25 nt in some "
                         "budding yeasts)")

    args = ap.parse_args()
    if not args.motifs and not args.discover:
        ap.error("give -m/--motifs, or --discover to find candidates")

    if args.discover:
        print(f"[discover] input={args.input}  end_bp={args.discover_bp:,}  "
              f"k={args.discover_k[0]}-{args.discover_k[1]}  "
              f"min_chr_size={args.min_chr_size:,}", file=sys.stderr)
        rows, n_chrom = discover_motifs(
            args.input, args.min_chr_size, args.discover_bp,
            args.discover_k[0], args.discover_k[1], args.threads)
        dpath = f"{args.output}.discover.tsv"
        write_discover(dpath, rows, n_chrom, args.discover_bp)
        report_discover(rows, n_chrom)
        print(f"[out] {dpath}", file=sys.stderr)
        if not args.motifs:
            print("[done]", file=sys.stderr)
            return
    if args.repeats_bed:
        args.repeat_bands = True
    draw_plots = not args.no_karyogram
    if draw_plots and not have_matplotlib():
        print("[warn] matplotlib not found — skipping karyograms. "
              "Install with: pip install matplotlib", file=sys.stderr)
        draw_plots = False
    want_softmask = draw_plots and args.repeat_bands and not args.repeats_bed

    # ------------------------------------------------------------------
    # Canonicalise motifs
    # ------------------------------------------------------------------
    canonical, seen = {}, set()
    for m in [x.upper() for x in args.motifs]:
        rc = revcomp(m)
        if m in seen or rc in seen:
            print(f"[info] Skipping {m} — revcomp already registered",
                  file=sys.stderr)
            continue
        seen.update({m, rc})
        canonical[m] = rc
        print(f"[info] Motif: {m}  revcomp: {rc}", file=sys.stderr)

    fwd_data  = {m: [] for m in canonical}
    rev_data  = {m: [] for m in canonical}
    comb_data = {m: [] for m in canonical}
    hit_data  = {m: [] for m in canonical}

    print(f"[info] input={args.input}  window={args.window}  "
          f"min_tandem={args.min_tandem}  max_gap={args.max_gap}  "
          f"threads={args.threads}", file=sys.stderr)

    def task_iter():
        for scaffold, seq in open_fasta(args.input):
            yield (scaffold, seq, canonical,
                   args.min_tandem, args.max_gap, args.window, args.no_hits,
                   want_softmask and len(seq) >= args.min_chr_size,
                   args.min_gap if args.gaps else 0)

    scaffold_lengths = {}
    softmask_data = {}
    gap_data = {}

    with multiprocessing.Pool(processes=args.threads) as pool:
        for scaffold, seq_len, result, softmask, gaps in pool.imap(
                _scan_scaffold, task_iter()):
            print(f"  scaffold {scaffold}  len={seq_len:,}", file=sys.stderr)
            scaffold_lengths[scaffold] = seq_len
            if softmask is not None:
                softmask_data[scaffold] = softmask
            if gaps is not None:
                gap_data[scaffold] = gaps
            for fwd_motif, data in result.items():
                fwd_data[fwd_motif].append(data["fwd"])
                rev_data[fwd_motif].append(data["rev"])
                comb_data[fwd_motif].append(data["comb"])
                hit_data[fwd_motif].extend(data["hits"])

    # ------------------------------------------------------------------
    # Heuristic: label fwd/rev as 5p or 3p
    # ------------------------------------------------------------------
    TERM_WINS = 5
    MIN_WINS  = 10
    motif_labels = {}
    for fwd_motif in canonical:
        start_score = end_score = 0
        for scaffold, wins, counts in fwd_data[fwd_motif]:
            if len(wins) < MIN_WINS:
                continue
            start_score += sum(counts[:TERM_WINS])
            end_score   += sum(counts[-TERM_WINS:])
        if start_score > end_score:
            fwd_label, rev_label = "5p", "3p"
            reason = f"fwd skews to starts ({start_score} vs {end_score})"
        else:
            fwd_label, rev_label = "3p", "5p"
            reason = (f"fwd skews to ends ({end_score} vs {start_score})"
                      if end_score > start_score
                      else f"tie/no data — using default")
        motif_labels[fwd_motif] = (fwd_label, rev_label)
        print(f"[info] {fwd_motif}: fwd→{fwd_label}_telomere  "
              f"rev→{rev_label}_telomere  ({reason})", file=sys.stderr)

    # ------------------------------------------------------------------
    # Write bedgraphs
    # ------------------------------------------------------------------
    prefix = args.output
    for fwd_motif in canonical:
        tag = fwd_motif
        fwd_label, rev_label = motif_labels[fwd_motif]

        fwd_path  = f"{prefix}.{tag}.{fwd_label}_telomere.bg"
        rev_path  = f"{prefix}.{tag}.{rev_label}_telomere.bg"
        comb_path = f"{prefix}.{tag}.5p+3p_telomere.bg"
        hits_path = f"{prefix}.{tag}.hits.tsv"

        write_bedgraph(fwd_path,  fwd_data[fwd_motif])
        write_bedgraph(rev_path,  rev_data[fwd_motif])
        write_bedgraph(comb_path, comb_data[fwd_motif])
        print(f"[out] {fwd_path}",  file=sys.stderr)
        print(f"[out] {rev_path}",  file=sys.stderr)
        print(f"[out] {comb_path}", file=sys.stderr)

        if not args.no_hits:
            hit_data[fwd_motif].sort(key=lambda x: (x[0], x[1]))
            write_hits_tsv(hits_path, hit_data[fwd_motif])
            print(f"[out] {hits_path}", file=sys.stderr)

    if args.gaps:
        gaps_path = f"{prefix}.gaps.bed"
        with open(gaps_path, "w") as fh:
            for scaffold in scaffold_lengths:          # input order
                for gs, ge in gap_data.get(scaffold, []):
                    fh.write(f"{scaffold}\t{gs}\t{ge}\t{ge - gs}\n")
        n_gaps = sum(len(v) for v in gap_data.values())
        print(f"[out] {gaps_path}  ({n_gaps:,} gaps >= {args.min_gap} bp)",
              file=sys.stderr)

    # ------------------------------------------------------------------
    # Classification
    # ------------------------------------------------------------------
    print(f"[info] Classifying ends  min_chr_size={args.min_chr_size:,}  "
          f"threshold={args.score_threshold}  terminal_bp={args.terminal_bp:,}",
          file=sys.stderr)

    cls_results = classify_chromosomes(
        comb_data, scaffold_lengths,
        args.min_chr_size, args.score_threshold, args.terminal_bp,
        internal_threshold=args.internal_threshold,
    )

    if not cls_results:
        print(f"[info] No scaffolds >= {args.min_chr_size:,} bp — "
              "skipping classification outputs.", file=sys.stderr)
    else:
        tsv_path = f"{prefix}.classification.tsv"
        write_classification_tsv(
            tsv_path, cls_results,
            args.min_chr_size, args.score_threshold, args.terminal_bp)
        print(f"[out] {tsv_path}", file=sys.stderr)

        if args.internal:
            int_thr = (args.score_threshold if args.internal_threshold is None
                       else args.internal_threshold)
            int_path = f"{prefix}.internal.tsv"
            write_internal_tsv(int_path, cls_results, args.terminal_bp, int_thr)
            n_runs = sum(len(r["internal"]) for r in cls_results)
            print(f"[out] {int_path}  ({n_runs} interstitial runs)", file=sys.stderr)

        repeat_label = None
        if draw_plots and args.repeat_bands:
            if args.repeats_bed:
                rep = repeat_windows_from_bed(
                    args.repeats_bed, scaffold_lengths, args.window,
                    {r["name"] for r in cls_results})
                repeat_label = "BED"
            else:
                rep = softmask_data
                repeat_label = "soft-mask"
            if not any(m for r in cls_results for m, _ in rep.get(r["name"], [])):
                print(f"[warn] --repeat-bands: no repeats found ({repeat_label} "
                      "empty for all chromosomes) — drawing plain bodies",
                      file=sys.stderr)
                repeat_label = None
            for r in cls_results:
                r["repeat"] = rep.get(r["name"], [])

        for r in cls_results:
            r["gaps"] = gap_data.get(r["name"], [])

        if draw_plots:
            for mode in ("strict", "loose"):
                if mode == "strict":
                    detail = "terminal window only"
                else:
                    detail = f"terminal {args.terminal_bp // 1000} kb"
                title = (f"{'+'.join(canonical)} telomeres — {mode}  "
                         f"(threshold={args.score_threshold}/1000,  {detail})")
                draw_karyogram(
                    f"{prefix}.karyogram.{mode}.png",
                    cls_results, mode, title,
                    threshold=args.score_threshold,
                    terminal_bp=args.terminal_bp,
                    window=args.window,
                    show_internal=args.internal,
                    repeat_label=repeat_label,
                    gap_min=args.min_gap if args.gaps else None)

    print("[done]", file=sys.stderr)


if __name__ == "__main__":
    main()
