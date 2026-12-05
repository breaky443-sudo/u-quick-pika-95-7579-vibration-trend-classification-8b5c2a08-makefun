#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...days...], "values": [...positive amplitudes...]}
and writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output)
with the same stem: {"label": <one of five>, "onset_time": <days|null>}.

Method (stdlib only, fully deterministic):
  1. Drop low "floor" readings logged while the sensor is inactive:
     values below 0.35x the median are inactive, not the baseline.
  2. Drop isolated single-reading glitches (log-value far from both
     neighbours while the neighbours agree).
  3. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data whatever the shape.
  4. Work in log space (amplitudes are multiplicative). A departure is
     a trailing 5-reading median that beats every sustained level seen
     before it (the max over finished 12-reading sliding-window
     medians) by more than 0.10 in log. Operating levels that switch
     back and forth are already in that running max, and brief restart
     transients are smoothed out by the medians.
  5. Onset is the midpoint between the last baseline reading and the
     first departed reading (a departure may fall in a sampling gap).
  6. Shape after onset: if the tail returns most of the way to the
     baseline after a clear peak it is spike_recovery; else if the level
     keeps climbing through the end it is sustained_rise; else it is a
     step to a persistent plateau (step_stable). No departure at all is
     no_change.
  7. Rule C: a departure seen only in the last 2-5 elevated readings,
     less than 7 days from the midpoint to the end, is insufficient_data
     (unless it is a decaying restart transient or a return to an earlier
     high regime, which are no_change).
  8. A change is only confirmed with >=7 readings at/after onset
     spanning >=14 days; otherwise insufficient_data.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")
LOG_STEP = 0.15          # log departure that counts as a real change (~16%)
FLOOR_FRAC = 0.35        # inactive floor readings are below this x median
MIN_ACTIVE = 15
MIN_SPAN_DAYS = 14.0
MIN_PRE_COUNT = 6
MIN_PRE_SPAN_DAYS = 10.0
MIN_POST_COUNT = 7
MIN_POST_SPAN_DAYS = 14.0
RULE_C_MAX_TAIL = 5
RULE_C_MAX_DAYS = 7.0


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def trailing_median(vals, win):
    """Trailing median ending at each index (shorter window at the start)."""
    out = []
    for i in range(len(vals)):
        lo = max(0, i - win + 1)
        out.append(median(vals[lo:i + 1]))
    return out


def classify(ts, vs):
    """ts, vs: full input lists. Returns (label, onset_time|None)."""
    n = len(ts)
    if n == 0:
        return "insufficient_data", None
    # --- 1. active readings: drop the low inactive floor ---------------
    med_all = median(vs)
    thr = FLOOR_FRAC * med_all
    act = [(t, v) for t, v in zip(ts, vs) if v >= thr]
    if len(act) < MIN_ACTIVE:
        # The median itself may have been floor-contaminated; retry with
        # every reading active before giving up on the count.
        act = list(zip(ts, vs))
    # --- Rules A / B (glitches still count, floor excluded) ------------
    if len(act) < MIN_ACTIVE:
        return "insufficient_data", None
    if act[-1][0] - act[0][0] < MIN_SPAN_DAYS:
        return "insufficient_data", None
    at = [t for t, _ in act]
    av = [max(v, 1e-12) for _, v in act]

    # --- 2. drop isolated glitches (analysis only) ----------------------
    ly = [math.log(v) for v in av]
    keep = [True] * len(ly)
    for i in range(len(ly)):
        neigh = []
        for j in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= j < len(ly) and j != i:
                neigh.append(ly[j])
        if len(neigh) >= 2:
            m = median(neigh)
            spread = max(neigh) - min(neigh)
            if abs(ly[i] - m) > math.log(2.5) and spread < math.log(1.8):
                keep[i] = False
    ct = [t for t, k in zip(at, keep) if k]
    cy = [y for y, k in zip(ly, keep) if k]
    if len(ct) < MIN_ACTIVE:
        ct, cy = at, ly

    # --- 3. baseline from the first quarter, departure scan -------------
    # A departure must beat every sustained level seen before it: block
    # medians (12 readings) absorb operating-level switches and brief
    # restart transients, which a fixed band around the early median
    # cannot tell apart from a real step.
    m = len(ct)
    early_n = max(MIN_PRE_COUNT, m // 4)
    block = 12
    block_med = []
    for s in range(0, m - block + 1, block):
        block_med.append((s, s + block - 1, median(cy[s:s + block])))
    # Sliding windows were tried for the running max and rejected: a
    # brief restart transient (a few readings) inflates the median of
    # every 12-window covering it, which hides a real step of the same
    # size, while fixed 12-blocks keep the transient inside one block
    # whose median stays at the baseline. Fixed blocks it is.
    slide_med = [(e, bm) for _, e, bm in block_med]
    early_blocks = [bm for s, _, bm in block_med
                    if s < early_n] or [median(cy[:early_n])]
    base = median(early_blocks)
    band_hi = base + LOG_STEP
    m5 = trailing_median(cy, 5)

    onset_idx = None
    bi = 0
    prior_max = None
    for i in range(m):
        while bi < len(slide_med) and slide_med[bi][0] < i:
            v = slide_med[bi][1]
            prior_max = v if prior_max is None else max(prior_max, v)
            bi += 1
        # The running-max rule needs at least two finished windows of
        # history; with only one, a low operating level would set the
        # bar too low, so fall back to the early-baseline band.
        thr = (prior_max + 0.10) if bi >= 2 else band_hi
        if m5[i] <= thr:
            continue
        # pre-onset confirmation: >=6 readings spanning >=10 days
        if i < MIN_PRE_COUNT or ct[i - 1] - ct[0] < MIN_PRE_SPAN_DAYS:
            continue
        # persistence: the next few readings must stay departed too
        nxt = cy[i:i + 5]
        if nxt and median(nxt) <= thr:
            continue
        onset_idx = i
        break
    if onset_idx is None:
        # No sustained departure: check rule C on the tail, else no change.
        label_c = tail_rule_c(ct, cy, base, band_hi, at)
        if label_c is not None:
            return label_c, None
        return "no_change", None

    # --- onset time: midpoint across the gap around the departure ------
    if onset_idx == 0:
        onset = ct[0]
    else:
        onset = 0.5 * (ct[onset_idx - 1] + ct[onset_idx])
    onset = min(max(onset, ts[0]), ts[-1])

    # --- confirmation: enough post-onset readings and span --------------
    post = cy[onset_idx:]
    post_span = ct[-1] - ct[onset_idx]
    if len(post) < MIN_POST_COUNT or post_span < MIN_POST_SPAN_DAYS:
        # Rule C: only 2-5 elevated tail readings within <7 days.
        if len(post) <= RULE_C_MAX_TAIL:
            mid = 0.5 * (ct[onset_idx - 1] + ct[onset_idx]) \
                if onset_idx > 0 else ct[0]
            if at[-1] - mid < RULE_C_MAX_DAYS:
                return "insufficient_data", None
        return "insufficient_data", None

    # --- 4. shape after onset -------------------------------------------
    base = median(cy[:onset_idx])
    peak = max(m5[onset_idx:]) if onset_idx < m else cy[-1]
    tail_n = max(8, len(post) // 3)
    endm = median(post[-tail_n:])
    if peak - base > LOG_STEP and endm - base < 0.45 * (peak - base):
        return "spike_recovery", round(onset, 4)
    third = max(1, len(post) // 3)
    early_post = median(post[:third])
    late_post = median(post[-third:])
    if late_post - early_post > max(LOG_STEP, 0.35 * (late_post - base)):
        return "sustained_rise", round(onset, 4)
    return "step_stable", round(onset, 4)


def tail_rule_c(ct, cy, base, band_hi, at_full):
    """Rule C when no sustained departure was found.

    Returns 'insufficient_data' for a clear tail-only departure of 2-5
    elevated readings within <7 days of the end, else None. A tail that
    decays back to the baseline (restart transient) or matches an
    earlier sustained level (return to an earlier high regime) is not C.
    """
    m5 = trailing_median(cy, 5)
    # elevated readings at the very end (after glitch removal)
    elev = [i for i in range(len(cy)) if cy[i] > band_hi]
    if not elev:
        return None
    first = elev[0]
    # only a tail departure: nothing elevated before the last few readings
    tail = elev[-RULE_C_MAX_TAIL:]
    if len(tail) < 2 or len(tail) > RULE_C_MAX_TAIL:
        return None
    if tail[0] < len(cy) - RULE_C_MAX_TAIL:
        return None
    # the elevated readings must be the tail, not scattered
    if any(cy[i] > band_hi for i in range(0, tail[0])):
        return None
    # decaying transient: last reading back near baseline
    if cy[-1] <= band_hi:
        return None
    # return to an earlier high regime: an earlier block of >=8 readings
    # already sat at this level
    tail_med = median([cy[i] for i in tail])
    for s in range(0, max(0, tail[0] - 7)):
        block = cy[s:s + 8]
        if len(block) >= 8 and abs(median(block) - tail_med) < 0.10:
            return None
    pre_t = ct[tail[0] - 1] if tail[0] > 0 else ct[0]
    mid = 0.5 * (pre_t + ct[tail[0]])
    if at_full[-1] - mid < RULE_C_MAX_DAYS:
        return "insufficient_data"
    return None


def run_case(data):
    ts = data.get("timestamps", [])
    vs = data.get("values", [])
    if len(ts) != len(vs) or len(ts) < 4:
        return {"label": "insufficient_data", "onset_time": None}
    pairs = sorted(zip(ts, vs))
    ts = [float(t) for t, _ in pairs]
    vs = [float(v) for _, v in pairs]
    label, onset = classify(ts, vs)
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.read())
        ans = run_case(data)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(ans, separators=(",", ":")) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
