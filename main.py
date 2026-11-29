"""Vibration trend classification + onset estimation. Stdlib only.

Reads one JSON line {timestamps, values} per .in file in MAKEFUN_INPUT_DIR,
writes {label, onset_time} per .out file in MAKEFUN_OUTPUT_DIR, same stem.
All levels are compared in log10 space (scale-invariant).

Output guarantee: every .out file is written with mode 0644, so the grader
(which runs this entry as a different user against a pre-created output
directory) can read it regardless of the process umask.
Malformed input (non-JSON, missing keys, wrong types) is rejected before
any output is written: the program prints "error: <file>: <reason>" to
stderr and exits 1 with no traceback and no .out file produced.
"""
import json, math, os, sys
from statistics import median

L10 = math.log10


def _fit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx if sxx else 0.0
    return my - b * mx, b


def classify(t, v):
    y = [L10(x) for x in v]
    n = len(t)
    # --- floor readings: largest gap in sorted log values ---
    # (the floor cluster sits far below the active level; the largest gap
    # is its boundary in every dev case, including dev-7's 0.19 dex gap)
    order = sorted(range(n), key=lambda i: y[i])
    ys = [y[i] for i in order]
    gap = None
    if n > 1:
        gap = max(range(1, n), key=lambda k: ys[k] - ys[k - 1])
        if ys[gap] - ys[gap - 1] <= 0.15:
            gap = None
    act = list(range(n))
    if gap is not None:
        low, high = order[:gap], order[gap:]
        lowmed = median([y[i] for i in low])
        lt = sorted(t[i] for i in low)
        span = t[-1] - t[0]
        # A low cluster is floor readings only when it sits at sensor-floor
        # level, is a minority of readings, and is structured as inactive
        # periods (several separated groups, or one block covering at most
        # half the span). A value gap between two persistent regimes is a
        # step, not a floor: never split that off. (Dev floors are 0.02-0.12
        # while genuine baselines are >=0.21, and reach 46% of readings, so
        # a pure fraction cap would break real floor cases.)
        groups = 1 + sum(1 for a, b in zip(lt, lt[1:]) if b - a > 3.0)
        if (lowmed <= L10(0.2) and len(low) * 2 < n
                and (groups >= 2 or lt[-1] - lt[0] <= 0.5 * span)):
            act = high
    act = sorted(act, key=lambda i: t[i])  # time order (not value order)
    at = [t[i] for i in act]
    # --- rules A / B (glitches count as active: timestamps kept) ---
    if len(act) < 15 or at[-1] - at[0] < 14:
        return "insufficient_data", None
    # --- isolated glitches: values only, timestamps kept ---
    ay = [y[i] for i in act]
    keep = []
    for j in range(len(act)):
        w = [ay[k] for k in range(max(0, j - 2), min(len(act), j + 3))
             if k != j]
        m = median(w)
        nb = [ay[k] for k in (j - 1, j + 1) if 0 <= k < len(act)]
        if abs(ay[j] - m) > 0.4 and all(abs(z - m) <= 0.3 for z in nb):
            continue
        keep.append(j)
    ct = [at[j] for j in keep]
    cy = [ay[j] for j in keep]
    # --- binned medians (kills daily cycles, uneven density) ---
    span = ct[-1] - ct[0]
    w = max(1.5, span / 45.0)
    bins = {}
    for tt, yy in zip(ct, cy):
        bins.setdefault(int((tt - ct[0]) // w), []).append((tt, yy))
    ks = sorted(bins)
    tb = [ct[0] + (k + 0.5) * w for k in ks]
    yb = [median([p[1] for p in bins[k]]) for k in ks]
    fb = [min(p[0] for p in bins[k]) for k in ks]
    lb = [max(p[0] for p in bins[k]) for k in ks]
    bc = [len(bins[k]) for k in ks]
    nb = len(tb)
    pc = [0] * (nb + 1)
    for i in range(nb):
        pc[i + 1] = pc[i] + bc[i]

    def seg_ok(i, j):
        # cleaned readings in bins [i, j): count and span
        if j <= i:
            return 0, 0.0
        return pc[j] - pc[i], lb[j - 1] - fb[i]

    # Noise scale: two estimators, take the smaller -- 2-day bin diffs are
    # inflated by a weekly cycle (they alias its slope), 7-day bin diffs
    # are inflated by a trend (they measure slope x 7d). Each bin averages
    # a full weekly cycle out, so the 7-day diffs measure noise, not cycle
    # slope; the 2-day diffs are the fallback for short series.
    diffs = sorted(abs(yb[i + 1] - yb[i]) for i in range(nb - 1))
    s2 = 1.4826 * median(diffs) / math.sqrt(2) if diffs else 0.0
    b7 = {}
    for tt, yy in zip(ct, cy):
        b7.setdefault(int((tt - ct[0]) // 7.0), []).append(yy)
    y7 = [median(b7[k]) for k in sorted(b7)]
    d7 = sorted(abs(y7[i + 1] - y7[i]) for i in range(len(y7) - 1))
    s7 = 1.4826 * median(d7) / math.sqrt(2) if len(d7) >= 3 else s2
    s = min(s2, s7)
    thr = max(0.07, 3.5 * s)  # significant level shift (dex)

    # --- best single upward split (confirmation constraints enforced) ---
    best = None
    for k in range(1, nb):
        npc, nps = seg_ok(0, k)
        qpc, qps = seg_ok(k, nb)
        if npc < 6 or qpc < 7 or nps < 10 or qps < 14:
            continue
        pm, qm = median(yb[:k]), median(yb[k:])
        if qm <= pm:
            continue
        d = qm - pm
        if best is None or d > best[0]:
            best = (d, k, pm, qm)
    # --- spike scan: bump above both its before and after levels ---
    spike = None
    for a in range(nb):
        for e in range(a + 1, nb):
            if tb[e] - tb[a] < 2.0:
                continue
            if a < 2 or e + 1 >= nb:
                continue
            pm, qm = median(yb[:a]), median(yb[e + 1:])
            base = max(pm, qm)
            bm = median(yb[a:e + 1])
            sc = bm - base
            if sc <= 0.15:
                continue
            # Recovery: fraction of the excursion (linear amplitude) given
            # back. An absolute 0.25 dex cut does not scale with peak
            # height: it rejects a 4x spike recovering to 1.9x while
            # accepting a 1.9x spike that barely recovers at all.
            pk, pr, po = 10 ** bm, 10 ** pm, 10 ** qm
            if pk <= pr or (pk - po) / (pk - pr) < 0.6:
                continue
            # A genuine spike holds near its peak: a bump whose median is
            # well below its peak bin is a decaying transient, not a spike.
            if bm < max(yb[a:e + 1]) - 0.1:
                continue
            # Restart transient: bump starts right after a long inactive
            # gap and decays from its first bin.
            j0 = next(j for j in range(len(ct)) if ct[j] >= fb[a])
            if (j0 > 0 and ct[j0] - ct[j0 - 1] >= 7.0
                    and yb[a] >= max(yb[a:e + 1]) and yb[e] <= yb[a] - 0.1):
                continue
            npc, nps = seg_ok(0, a)
            opc, ops = seg_ok(a, nb)      # post-onset group
            rpc, rps = seg_ok(e + 1, nb)  # recovery group
            if npc < 6 or nps < 10 or opc < 7 or ops < 14 or rpc < 3:
                continue
            elev = sum(1 for i in range(a, e + 1)
                       for p in bins[ks[i]] if p[1] > base + 0.15)
            if elev < 3:
                continue
            out = yb[:a] + yb[e + 1:]
            if sum(1 for z in out if z > base + 0.15) > 0.25 * len(out):
                continue  # recurring elevation: a cycle, not one spike
            if spike is None or sc > spike[0]:
                spike = (sc, a, e, bm, pm)

    def cross(pre, thresh, frac=0.8, tmin=None):
        # First reading at/above thresh whose next readings stay near it
        # (frac of the way from pre to thresh) AND whose binned medians
        # stay above thresh for ~7d: rejects lone glitches and brief
        # bumps (e.g. dev-4's 1.47/1.49/1.49 cluster that decays in 2d).
        # tmin anchors the search at/after a detected start, so the onset
        # is never the midpoint of a long pre-crossing gap.
        for j in range(len(ct)):
            if tmin is not None and ct[j] < tmin:
                continue
            if cy[j] >= thresh:
                nxt = cy[j + 1:j + 3]
                if not nxt or not all(z >= pre + frac * (thresh - pre)
                                      for z in nxt):
                    continue
                # persistence: binned medians AFTER the crossing bin must
                # stay above thresh for ~7d (excludes the crossing bin
                # itself, whose median the bump inflates; a short spike
                # has <2 such bins and falls back to the reading check)
                win = [yb[i] for i in range(nb)
                       if ct[j] + w / 2 < tb[i] <= ct[j] + 7]
                # slack scales with the margin: for a small rise margin the
                # fixed 0.02 slack would sit below the pre level and make
                # this check vacuous, letting noise trip an early crossing.
                slack = min(0.02, 0.5 * (thresh - pre))
                if len(win) >= 2 and median(win) < thresh - slack:
                    continue
                if j and (tmin is None or ct[j - 1] >= tmin
                          or ct[j] - ct[j - 1] < 4.0):
                    return (ct[j - 1] + ct[j]) / 2
                return ct[j]
        return None

    def spike_onset():
        # Onset at the first elevated reading of the bump: walk the chosen
        # window back over preceding elevated bins, since the max-score
        # window can start a bin into the plateau.
        _, a, _, bm, pm = spike
        base = bm - spike[0]
        while a > 0 and yb[a - 1] > base + 0.15:
            a -= 1
        return cross(pm, pm + 0.5 * (bm - pm), tmin=fb[a]) or tb[a]

    def two_line_onset():
        # Best breakpoint for two fitted lines; returns (onset, post slope,
        # post span). The breakpoint locates gradual rises better than the
        # max-median-difference split, whose post segment a ramp pollutes.
        bb = None
        for k in range(3, nb - 2):
            a1, b1 = _fit(tb[:k], yb[:k])
            a2, b2 = _fit(tb[k:], yb[k:])
            sse = (sum((yy - (a1 + b1 * xx)) ** 2
                       for xx, yy in zip(tb[:k], yb[:k]))
                   + sum((yy - (a2 + b2 * xx)) ** 2
                         for xx, yy in zip(tb[k:], yb[k:])))
            if bb is None or sse < bb[0]:
                bb = (sse, k, a1, b1, a2, b2)
        _, k, a1, b1, a2, b2 = bb
        if abs(b2 - b1) > 1e-4:
            x = (a1 - a2) / (b2 - b1)
            if tb[0] <= x <= tb[-1]:
                return x, b2, tb[-1] - tb[k], k
        return tb[k], b2, tb[-1] - tb[k], k

    def rise_onset():
        # Onset of a gradual rise: first sustained crossing of a small
        # margin above the pre-breakpoint level. The margin is
        # rate-adaptive: a fixed 0.08 dex margin lags a slow rise by
        # 0.08/slope days, so scale it to the fitted post slope (about
        # 3 days of rise), floored at 1*sigma so noise cannot trip it
        # early and capped at the old 0.08. The two-line intersection
        # lands early on accelerating rises, so take the later of it and
        # the crossing (it is the fallback when no crossing is found).
        on2, b2, _, k2 = two_line_onset()
        pre = median(yb[:k2])
        margin = max(s, min(0.08, 3 * b2)) if b2 > 0 else 0.08
        on = cross(pre, pre + margin)
        if on is None:
            return on2
        return max(on, on2)

    D = best[0] if best else 0.0
    if spike and spike[0] > D:
        return "spike_recovery", spike_onset()
    if best and D >= thr:
        d, k, pm, qm = best
        post = yb[k:]
        early = median(post[:max(1, len(post) // 3)])
        late = median(post[-max(1, len(post) // 4):])
        frac_above = (sum(1 for z in post if z - pm > 0.5 * d)
                      / len(post))
        if frac_above >= 0.6:
            _, b2, pspan, _ = two_line_onset()
            # spike: late level back near pre AND a real decline from the
            # early post level (a small step also has late near pre)
            if abs(late - pm) < 0.20 and (early - late) > 0.20:
                on = cross(pm, pm + 0.5 * d, tmin=fb[k]) or tb[k]
                return "spike_recovery", on
            # A rise must keep rising after the split, not merely across
            # it: a return to an earlier high regime fits two lines as a
            # long rise (breakpoint at the first drop) although the post
            # level is flat. Require the post-split segment itself to rise.
            _, b2p = _fit(tb[k:], yb[k:])
            if b2 * pspan > 0.15 and b2p * (tb[-1] - tb[k]) > 0.10:
                return "sustained_rise", rise_onset()
            on = cross(pm, pm + 0.5 * d) or tb[k]
            return "step_stable", on
    # --- no confirmed level shift: gradual rise, spike, or tail ---
    q = max(2, nb // 4)
    firstq, lastq = median(yb[:q]), median(yb[-q:])
    if lastq - firstq > 0.30:
        return "sustained_rise", rise_onset()
    if spike:
        return "spike_recovery", spike_onset()
    # --- rule C / ambiguity: tail-only departure ---
    B0 = median(yb[:max(2, (2 * nb) // 3)])
    below = [i for i in range(nb) if yb[i] <= B0 + 0.15]
    if below and below[-1] < nb - 1:
        tail = [(tt, yy) for tt, yy in zip(ct, cy)
                if tt > tb[below[-1]]]
        elev = [(tt, yy) for tt, yy in tail if yy > B0 + 0.25]
        if (len(elev) >= 2
                and median([yy for _, yy in tail[-3:]]) > B0 + 0.20):
            first_el = elev[0][0]
            pre_act = [x for x in at if x < first_el]
            mid = ((pre_act[-1] + first_el) / 2 if pre_act
                   else first_el)
            tail_span = elev[-1][0] - elev[0][0]
            if len(elev) <= 5 and at[-1] - mid < 7:
                return "insufficient_data", None  # rule C
            if len(elev) < 7 or tail_span < 14:
                return "insufficient_data", None  # ambiguous
            on = cross(B0, B0 + 0.5 * (median([yy for _, yy in elev])
                                       - B0)) or first_el
            return "step_stable", on
    return "no_change", None


def _load_input(path):
    """Parse and validate one .in file.

    Returns (timestamps, values): non-empty, equal-length lists of
    numbers. Raises ValueError/OSError on anything malformed, so the
    caller can fail cleanly before writing any output.
    """
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    if not isinstance(d, dict):
        raise ValueError("top-level value is not an object")
    for key in ("timestamps", "values"):
        if key not in d:
            raise ValueError(f"missing key {key!r}")
    t, v = d["timestamps"], d["values"]
    for key, seq in (("timestamps", t), ("values", v)):
        if not isinstance(seq, list) or not seq:
            raise ValueError(f"{key} is not a non-empty list")
        if any(isinstance(x, bool) or not isinstance(x, (int, float))
               for x in seq):
            raise ValueError(f"{key} contains a non-numeric value")
    if len(t) != len(v):
        raise ValueError("timestamps and values have different lengths")
    return t, v


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    # Validate every input before writing any output: a malformed file
    # fails cleanly with no .out file produced at all.
    jobs = []
    for f in sorted(os.listdir(ind)):
        if not f.endswith(".in"):
            continue
        try:
            t, v = _load_input(os.path.join(ind, f))
        except (OSError, ValueError) as exc:
            print(f"error: {f}: {exc}", file=sys.stderr)
            sys.exit(1)
        jobs.append((f, classify(t, v)))
    for f, (label, onset) in jobs:
        out = {"label": label, "onset_time": onset}
        path = os.path.join(outd, f[:-3] + ".out")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
        # The grader runs this entry as a different user against a
        # pre-created output directory: force mode 0644 so the outputs
        # are readable regardless of the process umask.
        os.chmod(path, 0o644)


if __name__ == "__main__":
    main()
