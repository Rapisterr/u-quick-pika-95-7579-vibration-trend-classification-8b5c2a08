"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input),
writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output).

Method (all work in log10 amplitude space, where multiplicative level
changes become additive shifts):
  1. Split off inactive "floor" readings (a tight low cluster separated
     by a large value gap) for counting; <15 active readings or an active
     span <14 days is insufficient_data (rules A/B).
  2. Drop isolated glitches (a reading far from its neighbours while the
     neighbours agree with each other).
  3. Split off a second operating level for level tracking only, when two
     clusters interleave in time (a plain median would fake a step when
     the mix of levels shifts).
  4. Reading-level spike check: a dense, brief, tall run of elevated
     readings with a recovery to baseline afterwards (and no second run
     of comparable height, which would be a cycle).
  5. Rule C: 2-5 elevated readings only at the very end, with the tail
     starting <7 days before the last active reading, is insufficient_data
     (unless it is a decaying transient or a return to an earlier level).
  6. Two-segment fit over window levels (3-window moving median, so daily
     / weekly cycles do not drag the breakpoint): a rising second segment
     is a sustained rise (onset from the line intersection), otherwise a
     step (onset from a least-squares changepoint over the readings near
     the breakpoint).
"""

import json
import math
import os
import statistics
import sys


def med(a):
    return statistics.median(a)


def q(a, p):
    s = sorted(a)
    i = (len(s) - 1) * p
    f = int(i)
    c = min(f + 1, len(s) - 1)
    return s[f] + (s[c] - s[f]) * (i - f)


def classify(t, v):
    """Return (label, onset_time_or_None, reason)."""
    l = [math.log10(x) for x in v]

    # ---- floor split for COUNTING: candidate value gaps, largest first.
    # A floor cluster is tight, low (median < -0.85) and separated by >=0.4 dex,
    # and the upper group must look like a real active level (>=~0.18),
    # otherwise the "floor" is just a low baseline and the gap is a step.
    ls = sorted(l)
    gaps = sorted(((ls[j + 1] - ls[j], j) for j in range(len(ls) - 1)),
                  reverse=True)
    floor_thr = None
    for g, j in gaps:
        if g < 0.4:
            break
        low = ls[:j + 1]
        if len(low) < 3:
            continue
        if med(low) >= -0.85:
            continue
        if sum(1 for x in low if abs(x - med(low)) <= 0.25) < 0.6 * len(low):
            continue
        if med(ls[j + 1:]) < -0.75:
            continue
        floor_thr = ls[j]
        break
    # A single tight low cluster with no upper group at all: no active
    # readings, the sensor only ever logged floor.
    if floor_thr is None and med(l) < -1.0 and (max(l) - min(l)) < 0.3:
        return "insufficient_data", None, "A all-floor single low cluster"
    act = [(tt, ll) for tt, ll in zip(t, l)
           if floor_thr is None or ll > floor_thr]
    at = [x[0] for x in act]
    al = [x[1] for x in act]
    if len(act) < 15:
        return "insufficient_data", None, "A active=%d" % len(act)
    if at[-1] - at[0] < 14:
        return "insufficient_data", None, "B span=%.1f" % (at[-1] - at[0])

    # ---- glitch flag (on active readings): a reading far from the median
    # of its +-2 neighbours while those neighbours agree is an isolated
    # glitch, not a level.
    shape = []
    for k in range(len(al)):
        nb = [al[j] for j in range(max(0, k - 2), min(len(al), k + 3))
              if j != k]
        if nb and abs(al[k] - med(nb)) > 0.4 and (max(nb) - min(nb)) < 0.3:
            continue
        shape.append((at[k], al[k]))
    st = [x[0] for x in shape]
    sl = [x[1] for x in shape]

    # ---- operating-level split for LEVEL tracking only: largest value gap
    # >=0.12 dex, low group >=20% and dense, and the two clusters must
    # interleave in time (otherwise the gap is a real step, not a level).
    sv = sorted(sl)
    lg, li = 0.0, -1
    for j in range(len(sv) - 1):
        g = sv[j + 1] - sv[j]
        if g > lg:
            lg, li = g, j
    lvl = shape
    if lg >= 0.12 and li + 1 >= max(3, int(0.2 * len(sv))) \
            and len(sv) - li - 1 >= 3:
        low = sv[:li + 1]
        mode = med(low)
        dense = sum(1 for x in low if abs(x - mode) <= 0.25)
        if dense >= 0.6 * len(low):
            lt_low = [tt for tt, ll in shape if ll <= sv[li]]
            lt_high = [tt for tt, ll in shape if ll > sv[li]]
            lo_t = (min(lt_low), max(lt_low))
            hi_t = (min(lt_high), max(lt_high))
            inter = max(0.0, min(lo_t[1], hi_t[1]) - max(lo_t[0], hi_t[0]))
            union = max(lo_t[1], hi_t[1]) - min(lo_t[0], hi_t[0])
            if union > 0 and inter / union > 0.5:
                lvl = [(tt, ll) for tt, ll in shape if ll > sv[li]]
    nlv = len(lvl)

    # ---- windows: count-based (W readings), split at gaps >4 days and
    # capped at a 12-day span; a window's level is its median, or the
    # upper-group median when a >=0.2 dex gap splits the window.
    W = max(5, min(12, nlv // 10)) if nlv >= 30 else 5
    wins = []
    cur = []
    for pt in lvl:
        if cur and (len(cur) >= W or pt[0] - cur[0][0] > 12
                    or pt[0] - cur[-1][0] > 4):
            if len(cur) >= 3:
                wins.append(_window(cur))
            cur = []
        cur.append(pt)
    if len(cur) >= 3:
        wins.append(_window(cur))
    if len(wins) < 3:
        return "no_change", None, "few windows"
    levels = [w[1] for w in wins]
    mids = [w[0] for w in wins]
    sig = max(0.012,
              q([w[5] / math.sqrt(max(3, w[4])) for w in wins], 0.25))
    thr = max(0.05, 4 * sig)
    base_all = med(levels[:3])

    # ---- reading-level spike check. Runs of readings above base+thr;
    # readings near base close a run after 2 in a row; readings far below
    # base (the other operating level) are ignored, not run-breakers.
    base = base_all
    runs = []
    cur = []
    dips = 0
    for k, (tt, ll) in enumerate(shape):
        if ll > base + thr:
            if not cur and dips:
                dips = 0
            cur.append((tt, ll, k))
            dips = 0
        elif ll >= base - 0.15:
            if cur:
                dips += 1
                if dips >= 2:
                    runs.append(cur)
                    cur = []
                    dips = 0
        # else: far below base -> ignore
    if cur:
        runs.append(cur)
    # Trim run tails: recovered readings sit just above base+thr when base
    # is underestimated; keep only up to the last reading above the
    # midpoint between base and the run's peak.
    trimmed = []
    for r in runs:
        peak = max(x[1] for x in r)
        mid_thr = base + 0.5 * (peak - base)
        j = len(r) - 1
        while j >= 0 and r[j][1] <= mid_thr:
            j -= 1
        if j >= 0:
            trimmed.append(r[:j + 1])
    runs = trimmed
    for r in runs:
        # A spike is dense and multi-day, or short but tall. A restart
        # transient is brief, few readings AND small (dev transient:
        # 5 readings, 0.17 dex). A spike is also brief: cap span at 10 days.
        span = r[-1][0] - r[0][0]
        if span > 10:
            continue
        peak = max(x[1] for x in r)
        if not ((len(r) >= 8 and span >= 2.0)
                or (len(r) >= 5 and span >= 2.5)
                or (len(r) >= 5 and span >= 0.8 and peak - base >= 0.25)):
            continue
        if peak - base < max(0.15, 6 * sig):
            continue
        # Recovery REQUIRED: >=5 readings after the run, median near base.
        after = [x for x in shape if x[0] > r[-1][0]][:10]
        if len(after) < 5:
            continue
        if med([x[1] for x in after]) - base > 0.12:
            continue
        # Not a repeating cycle: no other run of comparable height.
        others = [o for o in runs if o is not r and len(o) >= 4
                  and max(x[1] for x in o) >= peak - 0.15
                  and max(x[1] for x in o) - base >= 0.5 * (peak - base)]
        if others:
            continue
        k0 = r[0][2]
        onset = (st[k0 - 1] + st[k0]) / 2 if k0 > 0 else r[0][0]
        return ("spike_recovery", onset,
                "peak=%.2f base=%.2f run_n=%d span=%.1f"
                % (peak, base, len(r), span))

    # ---- tail / rule C check (on LEVEL readings): 2-5 elevated readings
    # only at the very end, starting <7 days before the last active
    # reading, is insufficient_data -- unless the tail decays (transient),
    # starts after a >4-day gap, or matches an earlier level (a return).
    lt = [x[0] for x in lvl]
    ll = [x[1] for x in lvl]
    tail_base = med(levels[:-2]) if len(levels) > 2 else base_all
    cnt = 0
    j = len(lvl) - 1
    while j >= 0 and ll[j] > tail_base + thr:
        cnt += 1
        j -= 1
    if 2 <= cnt <= 5:
        first_e = lt[len(lvl) - cnt]
        pre_act = [x for x in at if x < first_e]
        last_pre = pre_act[-1] if pre_act else at[0]
        mid = (last_pre + first_e) / 2
        if at[-1] - mid < 7:
            decaying = ll[-1] < ll[len(lvl) - cnt] - 0.1
            gap_before = first_e - last_pre
            pre_lv = [x[1] for x in lvl if x[0] < first_e]
            ret = (abs(med([x[1] for x in lvl[len(lvl) - cnt:]])
                       - med(pre_lv)) < 0.1) if pre_lv else False
            if not decaying and gap_before <= 4 and not ret:
                return ("insufficient_data", None,
                        "C cnt=%d span=%.1f" % (cnt, at[-1] - mid))
            return ("no_change", None,
                    "tail transient/return cnt=%d" % cnt)

    # ---- two-segment fit over 3-window moving-median levels (cycle noise
    # must not drag the breakpoint); prefix sums make it O(W).
    xs = mids
    n = len(xs)
    ys = [med(levels[max(0, i - 1):i + 2]) for i in range(n)]
    px = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    pxx = [0.0] * (n + 1)
    pxy = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    for i in range(n):
        px[i + 1] = px[i] + xs[i]
        py[i + 1] = py[i] + ys[i]
        pxx[i + 1] = pxx[i] + xs[i] * xs[i]
        pxy[i + 1] = pxy[i] + xs[i] * ys[i]
        pyy[i + 1] = pyy[i] + ys[i] * ys[i]

    def seg_sse(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        sx = px[b] - px[a]
        sy = py[b] - py[a]
        sxx = pxx[b] - pxx[a]
        sxy = pxy[b] - pxy[a]
        syy = pyy[b] - pyy[a]
        den = m * sxx - sx * sx
        if den == 0:
            return max(0.0, syy - sy * sy / m)
        slp = (m * sxy - sx * sy) / den
        ic = (sy - slp * sx) / m
        return max(0.0, syy - 2 * ic * sy - 2 * slp * sxy
                   + m * ic * ic + 2 * ic * slp * sx + slp * slp * sxx)

    def seg_line(a, b):
        m = b - a
        sx = px[b] - px[a]
        sy = py[b] - py[a]
        sxx = pxx[b] - pxx[a]
        sxy = pxy[b] - pxy[a]
        den = m * sxx - sx * sx
        if den == 0:
            return 0.0, sy / m
        slp = (m * sxy - sx * sy) / den
        return slp, (sy - slp * sx) / m

    sse0 = seg_sse(0, n)
    best = None
    for bp in range(2, n):
        s = seg_sse(0, bp) + seg_sse(bp, n)
        if best is None or s < best[0]:
            best = (s, bp)
    sse, bp = best
    lvl1 = med(ys[:bp])
    lvl2 = med(ys[bp:])
    diff = abs(lvl2 - lvl1)
    b1, a1 = seg_line(0, bp)
    b2, a2 = seg_line(bp, n)
    if diff < thr:
        return ("no_change", None,
                "two-seg diff=%.3f thr=%.3f sse %.4f/%.4f"
                % (diff, thr, sse, sse0))
    if lvl2 < lvl1:
        return "no_change", None, "downward shift %.3f" % diff
    base = lvl1
    # A rising second segment that keeps climbing is a sustained rise.
    if b2 > 0.004 and (a2 + b2 * mids[-1]) - (a2 + b2 * mids[bp]) > 0.15:
        if abs(b2 - b1) > 1e-9:
            onset = (a1 - a2) / (b2 - b1)
            onset = max(mids[bp - 1], min(mids[bp], onset))
        else:
            onset = (mids[bp - 1] + mids[bp]) / 2
        return ("sustained_rise", onset,
                "bp=%d slope2=%.4f base=%.2f" % (bp, b2, base))
    # Otherwise a step: sharp split near the breakpoint, else the
    # boundary midpoint between the breakpoint window pair.
    onset = _refine_onset(shape, wins, bp, base, diff)
    if onset is None:
        onset = (mids[bp - 1] + mids[bp]) / 2
    return ("step_stable", onset,
            "bp=%d slope2=%.4f base=%.2f lvl2=%.2f" % (bp, b2, base, lvl2))


def _window(cur):
    """One window: (median time, level, t_start, t_end, n, spread)."""
    tt = [x[0] for x in cur]
    vals = sorted(x[1] for x in cur)
    wg, wi = 0.0, -1
    for j in range(len(vals) - 1):
        g = vals[j + 1] - vals[j]
        if g > wg:
            wg, wi = g, j
    if wg >= 0.2 and wi + 1 >= 2 and len(vals) - wi - 1 >= 2:
        lev = med(vals[wi + 1:])
    else:
        lev = med(vals)
    spread = (1.4826 * med([abs(x - lev) for x in vals])
              if len(vals) > 1 else 0.02)
    return (med(tt), lev, tt[0], tt[-1], len(cur), spread)


def _refine_onset(shape, wins, bp, base, ref_diff):
    """Least-squares changepoint over the readings near the breakpoint.

    Minimising within-group SSE (rather than maximising a median jump)
    keeps dense post-step sampling from pulling the split early. The
    level jump at the split must still confirm the step.
    """
    t_lo = wins[max(0, bp - 2)][2]
    t_hi = wins[min(len(wins) - 1, bp + 2)][3]
    pts = [(tt, ll) for tt, ll in shape if t_lo <= tt <= t_hi]
    # If a big value gap splits the neighbourhood and the two groups
    # interleave in time, the low group is another operating level: drop
    # it before scanning.
    if len(pts) >= 6:
        sv = sorted(x[1] for x in pts)
        lg, li = 0.0, -1
        for j in range(len(sv) - 1):
            g = sv[j + 1] - sv[j]
            if g > lg:
                lg, li = g, j
        if lg >= 0.2 and li + 1 >= 2 and len(sv) - li - 1 >= 3:
            lo_t = [x[0] for x in pts if x[1] <= sv[li]]
            hi_t = [x[0] for x in pts if x[1] > sv[li]]
            inter = max(0.0, min(max(lo_t), max(hi_t))
                        - max(min(lo_t), min(hi_t)))
            union = max(max(lo_t), max(hi_t)) - min(min(lo_t), min(hi_t))
            if union > 0 and inter / union > 0.3:
                pts = [x for x in pts if x[1] > sv[li]]
    vals = [x[1] for x in pts]
    ps = [0.0] * (len(vals) + 1)
    ps2 = [0.0] * (len(vals) + 1)
    for i, vv in enumerate(vals):
        ps[i + 1] = ps[i] + vv
        ps2[i + 1] = ps2[i] + vv * vv

    def sse2(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        s = ps[b] - ps[a]
        return (ps2[b] - ps2[a]) - s * s / m

    best_k = None
    best_s = None
    for ii in range(3, len(pts) - 2):
        s = sse2(0, ii) + sse2(ii, len(pts))
        if best_s is None or s < best_s:
            best_s, best_k = s, ii
    if best_k is not None:
        d = med(vals[best_k:]) - med(vals[:best_k])
        if d >= 0.7 * ref_diff:
            return (pts[best_k - 1][0] + pts[best_k][0]) / 2
    return None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                case = json.loads(f.readline())
            t = [float(x) for x in case["timestamps"]]
            v = [float(x) for x in case["values"]]
            label, onset, _why = classify(t, v)
        except Exception:
            label, onset = "no_change", None
            t = []
        if onset is not None and t:
            if not math.isfinite(onset):
                onset = None
            else:
                onset = min(max(onset, t[0]), t[-1])
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset},
                               ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
