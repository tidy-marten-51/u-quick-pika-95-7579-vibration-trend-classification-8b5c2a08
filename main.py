#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} per .in file in
MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": <one of 5>, "onset_time": <number or null>} per .out file in
MAKEFUN_OUTPUT_DIR (default /output), same stem. Python 3.13 stdlib only.

Method (level shifts are ratios, so most analysis is in log space):
  1. Split off inactive "floor" readings: a tight low value cluster well
     below the main level, interleaved with it in time (or separated by
     a ratio >= 5), is floor, not signal. A step's low part instead sits
     entirely before its high part, so it is never split off.
  2. Drop isolated glitches: single readings far from a rolling median.
  3. Rules A/B on the active readings (glitches kept as timestamps).
  4. Change-point fits: a step fit in log space and a flat-plus-linear
     rise fit in linear space (prefix sums, O(n) per candidate). A change
     is real when the post/pre median ratio clears 1.15, or a tall brief
     peak clears 1.8x (spike candidate).
  5. Shape from post-onset segment medians (spike vs rise vs step);
     onset per shape (rise: fitted-line crossing of the baseline;
     step/spike: smoothed mid-level crossing near the fitted change).
  6. Rule C for tail-only departures; confirmation counts/spans.
"""

import json
import math
import os
import statistics

LABELS = ("sustained_rise", "step_stable", "spike_recovery", "no_change",
          "insufficient_data")


def median(xs):
    return statistics.median(xs)


def rolling_median(ys, win=5):
    """Centered rolling median; edges use the available window."""
    n = len(ys)
    half = win // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(ys[lo:hi]))
    return out


def split_floor(ts, vs):
    """Return (active_ts, active_vs, n_floor). See module docstring."""
    n = len(vs)
    if n < 4:
        return ts, vs, 0
    order = sorted(range(n), key=lambda i: vs[i])
    sv = [vs[i] for i in order]
    logs = [math.log(x) for x in sv]
    gaps = sorted(((logs[k] - logs[k - 1], k) for k in range(1, n)),
                  reverse=True)
    for gap, k in gaps:
        if gap < math.log(1.5) or k < 2:
            break
        low = order[:k]
        high = order[k:]
        lv = [vs[i] for i in low]
        hv = [vs[i] for i in high]
        sl = sorted(math.log(x) for x in lv)
        spread = sl[int(0.9 * (len(sl) - 1))] - sl[int(0.1 * (len(sl) - 1))]
        mratio = median(hv) / median(lv)
        lt = [ts[i] for i in low]
        ht = [ts[i] for i in high]
        both = min(lt) < median(ht) < max(lt)
        inside = min(lt) > min(ht) and max(lt) < max(ht)
        if spread <= 0.7 and mratio >= 1.8 and (both or inside
                                                or mratio >= 5.0):
            low_set = set(low)
            ats = [t for t, i in zip(ts, range(n)) if i not in low_set]
            avs = [v for v, i in zip(vs, range(n)) if i not in low_set]
            return ats, avs, k
    return ts, vs, 0


def remove_glitches(ts, ys):
    """Drop isolated points far from the rolling median (log space).

    Returns (clean_ts, clean_ys, glitch_flags aligned with input).
    """
    n = len(ys)
    if n < 5:
        return ts, ys, [False] * n
    sm = rolling_median(ys, 5)
    res = [y - s for y, s in zip(ys, sm)]
    mad = median([abs(r - median(res)) for r in res])
    sigma = 1.4826 * mad
    thresh = max(0.7, 6.0 * sigma)
    flags = [abs(r) > thresh for r in res]
    cts = [t for t, f in zip(ts, flags) if not f]
    cys = [y for y, f in zip(ys, flags) if not f]
    return cts, cys, flags


def _prefix(ys):
    """Prefix sums of y and y^2 for O(1) segment SSE."""
    s1 = [0.0]
    s2 = [0.0]
    for y in ys:
        s1.append(s1[-1] + y)
        s2.append(s2[-1] + y * y)
    return s1, s2


def _seg_sse(s1, s2, a, b):
    n = b - a
    if n <= 0:
        return 0.0
    tot = s1[b] - s1[a]
    tot2 = s2[b] - s2[a]
    return tot2 - tot * tot / n


def step_fit(cts, cys):
    """Best single step (log space). Returns (sse, split_index)."""
    n = len(cys)
    s1, s2 = _prefix(cys)
    total = _seg_sse(s1, s2, 0, n)
    cands = range(6, n - 6)
    if n > 400:
        step = max(1, n // 400)
        cands = range(6, n - 6, step)
    best = (total, 6)
    for j in cands:
        sse = _seg_sse(s1, s2, 0, j) + _seg_sse(s1, s2, j, n)
        if sse < best[0]:
            best = (sse, j)
    return best


def rise_fit(cts, vals):
    """Best flat-then-linear fit (linear space).

    Returns (sse, split_index, slope, intercept). The post segment is a
    straight line; the pre segment is its median.
    """
    n = len(vals)
    s1, s2 = _prefix(vals)
    st1 = [0.0]
    st2 = [0.0]
    sty = [0.0]
    for t, y in zip(cts, vals):
        st1.append(st1[-1] + t)
        st2.append(st2[-1] + t * t)
        sty.append(sty[-1] + t * y)
    pre_med = median(vals[:max(6, n // 7)])
    total = sum((y - pre_med) ** 2 for y in vals)
    cands = range(6, n - 6)
    if n > 400:
        step = max(1, n // 400)
        cands = range(6, n - 6, step)
    best = (total, 6, 0.0, pre_med)
    for j in cands:
        # Pre SSE around the pre median (approx: use pre mean via sums).
        m = n - j
        sy = s1[n] - s1[j]
        syy = s2[n] - s2[j]
        st_ = st1[n] - st1[j]
        stt = st2[n] - st2[j]
        sty_ = sty[n] - sty[j]
        den = m * stt - st_ * st_
        if den <= 0:
            continue
        slope = (m * sty_ - st_ * sy) / den
        icept = (sy - slope * st_) / m
        post_sse = syy - 2 * icept * sy - 2 * slope * sty_ \
            + m * icept * icept + 2 * icept * slope * st_ \
            + slope * slope * stt
        pre_sse = _seg_sse(s1, s2, 0, j)
        sse = pre_sse + post_sse
        if sse < best[0]:
            best = (sse, j, slope, icept)
    return best


def refine_onset_window(sm, ts, mid, tau, half_win=25.0):
    """First smoothed crossing of mid inside [tau-half_win, tau+5]."""
    lo = tau - half_win
    hi = tau + 5.0
    for k in range(1, len(sm)):
        if ts[k] < lo or ts[k] > hi:
            continue
        if sm[k - 1] <= mid < sm[k] or sm[k - 1] < mid <= sm[k]:
            t0, t1 = ts[k - 1], ts[k]
            s0, s1 = sm[k - 1], sm[k]
            if s1 == s0 or t1 == t0:
                return t1
            frac = (mid - s0) / (s1 - s0)
            return t0 + max(0.0, min(1.0, frac)) * (t1 - t0)
    return tau


def classify(ts, vs):
    """Return (label, onset_time_or_None)."""
    n = len(ts)
    if n == 0:
        return "insufficient_data", None
    ats, avs, _nf = split_floor(ts, vs)
    # Rules A/B use full active readings (glitches kept as timestamps).
    if len(ats) < 15:
        return "insufficient_data", None
    if ats[-1] - ats[0] < 14.0:
        return "insufficient_data", None
    ys = [math.log(v) for v in avs]
    cts, cys, _gl = remove_glitches(ats, ys)
    if len(cts) < 10:
        return "no_change", None
    vals = [math.exp(y) for y in cys]
    sm = rolling_median(cys, 5)
    # --- Detection: step fit (log) and rise fit (linear). ---
    _sse_s, js = step_fit(cts, cys)
    pre_med = median(cys[:js])
    post_med = median(cys[js:])
    ratio = math.exp(post_med - pre_med)
    post_sorted = sorted(cys[js:])
    peak = post_sorted[int(0.9 * (len(post_sorted) - 1))]
    peak_ratio = math.exp(peak - pre_med)
    _sse_r, jr, slope, icept = rise_fit(cts, vals)
    rise_pre = median(vals[:jr])
    rise_end = icept + slope * cts[-1] if slope > 0 else rise_pre
    rise_ratio = rise_end / rise_pre if rise_pre > 0 else 1.0
    changed = ratio >= 1.15 or peak_ratio >= 1.8 or (
        slope > 0 and rise_ratio >= 1.5)
    if not changed:
        return "no_change", None
    tau_s = cts[js]
    # --- Shape from post-onset clean readings (step-fit split). ---
    post_ys = cys[js:]
    post_ts = cts[js:]
    third = max(1, len(post_ys) // 3)
    first_med = median(post_ys[:third])
    last_med = median(post_ys[-third:])
    base_log = pre_med
    elev = [(t, y) for t, y in zip(post_ts, post_ys)
            if y > base_log + math.log(1.25)]
    elev_span = elev[-1][0] - elev[0][0] if elev else 0.0
    is_spike = (peak_ratio >= 1.8 and last_med - base_log <= 0.41
                and peak - last_med >= 0.30
                and len(elev) >= 4 and elev_span >= 1.5)
    is_rise = (last_med - first_med >= 0.22
               and not is_spike)
    # --- Onset per shape. ---
    if is_rise and slope > 0:
        # Rise onset: fit a line to the first few post-onset readings
        # (where a convex ramp is still nearly linear) and take where it
        # crosses the pre-onset level. A line fitted to the whole ramp
        # overshoots on convex rises.
        tau_r = cts[jr]
        early = [(t, y) for t, y in zip(cts, vals) if t >= tau_r][:10]
        onset = None
        if len(early) >= 3:
            mt = median([p[0] for p in early])
            my = median([p[1] for p in early])
            den = sum((p[0] - mt) ** 2 for p in early)
            if den > 0:
                sl = sum((p[0] - mt) * (p[1] - my)
                         for p in early) / den
                if sl > 0:
                    ic = my - sl * mt
                    cand = (rise_pre - ic) / sl
                    if tau_r - 30.0 <= cand <= tau_r + 5.0:
                        onset = cand
        if onset is None:
            onset = (rise_pre - icept) / slope
            if not (cts[0] <= onset <= tau_s + 5.0):
                onset = tau_s
    else:
        # Smoothed mid-level crossing near the fitted change.
        post_first = cys[js:js + 5]
        post_log = median(post_first) if post_first else post_med
        mid = base_log + 0.5 * (post_log - base_log)
        onset = refine_onset_window(sm, cts, mid, tau_s)
    onset = max(ts[0], min(ts[-1], onset))
    # --- Rule C: tail-only departure with 2-5 elevated readings. ---
    tail_count = sum(1 for t in cts if t >= onset)
    if 2 <= tail_count <= 5:
        pre_active = [t for t in ats if t < onset]
        if pre_active:
            mid_t = 0.5 * (pre_active[-1] + onset)
            if ats[-1] - mid_t < 7.0:
                return "insufficient_data", None
    # --- Confirmation: >=6 pre spanning >=10d, >=7 post spanning >=14d. ---
    pre = [t for t in ats if t < onset]
    post = [t for t in ats if t >= onset]
    confirmed = (len(pre) >= 6 and len(post) >= 7
                 and (pre[-1] - pre[0]) >= 10.0
                 and (post[-1] - post[0]) >= 14.0)
    if not confirmed:
        return "no_change", None
    if is_spike:
        return "spike_recovery", round(onset, 4)
    if is_rise:
        return "sustained_rise", round(onset, 4)
    # Step: a return to an earlier high regime is not a step.
    k_base = max(6, len(cys) // 7)
    early_log = median(cys[:k_base])
    middle = [y for t, y in zip(cts, cys)
              if t >= cts[k_base] and t < onset]
    if middle:
        mid_med = median(middle)
        if (abs(last_med - early_log) < 0.20
                and mid_med < min(early_log, last_med) - 0.15):
            return "no_change", None
    return "step_stable", round(onset, 4)


def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.loads(f.read())
    ts = [float(t) for t in data["timestamps"]]
    vs = [float(v) for v in data["values"]]
    label, onset = classify(ts, vs)
    out = {"label": label, "onset_time": onset}
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps(out) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        process_file(os.path.join(in_dir, name),
                     os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
