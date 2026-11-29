"""Vibration trend classification and onset estimation.

Method: log10 values; split off low inactive-floor readings by the largest
gap in sorted log values (only when floor-like: time-overlapping, or a huge
separation with sparse sampling); remove isolated glitches with a
two-sided median filter; bin medians; fit flat / step / flat-then-linear /
spike models and pick the valid one with the lowest error; enforce the
spec's confirmed-change gates and tail rule C. Stdlib only.
"""
import json, math, os
from statistics import median


def med(a):
    return median(a)


def linfit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 1e-12:
        return my, 0.0
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return my - b * mx, b


def _spacing(ts):
    if len(ts) < 2:
        return 0.0
    d = sorted(ts[j + 1] - ts[j] for j in range(len(ts) - 1))
    return med(d)


def _pct(a, q):
    s = sorted(a)
    return s[min(len(s) - 1, max(0, int(q * (len(s) - 1))))]


def _tail_info(kt, kl, sig):
    """Contiguous elevated readings at the end; (tail idx, base, tail median)."""
    if len(kl) <= 10:
        return [], None, None
    base = med(kl[:-5])
    delta = max(0.10, 3 * sig)
    tail = []
    i = len(kl) - 1
    while i >= 0 and kl[i] > base + delta:
        tail.append(i)
        i -= 1
    tail = tail[::-1]
    tmed = med([kl[j] for j in tail]) if tail else None
    return tail, base, tmed


def _tail_guards(kt, kl, tail, base, tmed):
    """True when a 2-5 tail does NOT trigger rule C (transient / return)."""
    ret = False
    for k in range(0, max(0, tail[0] - 4)):
        w = kl[k:k + 5]
        if len(w) == 5 and abs(med(w) - tmed) <= 0.06:
            ret = True
            break
    dec = kl[tail[-1]] <= kl[tail[0]] - 0.5 * (kl[tail[0]] - base)
    return ret or dec


def _twomeans(xs):
    s = sorted(xs)
    a, b = s[len(s) // 10], s[(9 * len(s)) // 10]
    for _ in range(50):
        la = [x for x in xs if abs(x - a) <= abs(x - b)]
        lb = [x for x in xs if abs(x - a) > abs(x - b)]
        if not la or not lb:
            break
        na = sum(la) / len(la)
        nb = sum(lb) / len(lb)
        if abs(na - a) < 1e-9 and abs(nb - b) < 1e-9:
            a, b = na, nb
            break
        a, b = na, nb
    if a > b:
        a, b = b, a
    return a, b


def classify(t, v, _top=True):
    n = len(t)
    lg = [math.log10(x) for x in v]
    # ---- floor split: 2-means on log values, needs a real valley, and the
    # lower cluster must look like floor (time-overlapping, or far below and
    # sparsely sampled), not a pre-step level or a spike cluster.
    lower, upper = [], list(range(n))
    sep = 0.0
    ca, cb = _twomeans(lg)
    lo = [i for i in range(n) if abs(lg[i] - ca) <= abs(lg[i] - cb)]
    up = [i for i in range(n) if abs(lg[i] - ca) > abs(lg[i] - cb)]
    if len(lo) >= 2 and len(up) >= 2 and cb - ca >= 0.35:
        lv = [lg[i] for i in lo]
        uv = [lg[i] for i in up]
        if _pct(uv, 0.10) - _pct(lv, 0.90) >= 0.15:
            sep = cb - ca
            lt = sorted(t[i] for i in lo)
            ut = sorted(t[i] for i in up)
            # robust overlap (percentiles: a stray glitch must not fake it)
            overlap = (_pct(lt, 0.90) > _pct(ut, 0.10)
                       and _pct(lt, 0.10) < _pct(ut, 0.90))
            spr = _spacing(lt) / max(_spacing(ut), 1e-9)
            floorlike = overlap or (sep >= 1.0 and spr >= 2.0)
            big_enough = (len(up) >= len(lo) or
                          (ut[-1] - ut[0] >= 0.5 * (t[-1] - t[0]) and len(up) >= 15))
            if floorlike and big_enough:
                lower, upper = lo, up
            else:
                sep = 0.0
    act = sorted(upper, key=lambda i: t[i])
    act_t = [t[i] for i in act]
    act_l = [lg[i] for i in act]
    # tiny low cluster = isolated glitches: count as active, drop from baseline
    glitch_t = []
    if lower and len(lower) <= max(3, 0.05 * n):
        glitch_t = sorted(t[i] for i in lower)
    all_t = sorted(act_t + glitch_t)
    if len(all_t) < 15 or all_t[-1] - all_t[0] < 14:
        return "insufficient_data", None
    # drop isolated glitches inside the active set (both neighbours agree)
    kt, kl = [], []
    m = len(act_l)
    for i in range(m):
        lm = med(act_l[max(0, i - 4):i]) if i >= 2 else None
        rm = med(act_l[i + 1:i + 5]) if m - i - 1 >= 2 else None
        bad = (lm is not None and rm is not None and abs(lm - rm) < 0.2
               and abs(act_l[i] - lm) > 0.45 and abs(act_l[i] - rm) > 0.45)
        if not bad:
            kt.append(act_t[i])
            kl.append(act_l[i])
    if len(kt) < 8:
        return "insufficient_data", None
    res = []
    for i in range(len(kl)):
        w = kl[max(0, i - 3):i] + kl[i + 1:i + 4]
        if w:
            res.append(abs(kl[i] - med(w)))
    sig = max(0.01, min(0.30, 1.4826 * med(res))) if res else 0.05
    # Rule C first: a tail-only departure is insufficient, unless the series
    # before the tail already holds a confirmed change.
    if _top:
        tail, base, tmed = _tail_info(kt, kl, sig)
        if tail and 2 <= len(tail) <= 5:
            t_first = kt[tail[0]]
            pre_all = [x for x in all_t if x < t_first]
            t_pre = pre_all[-1] if pre_all else t_first
            if all_t[-1] - (t_pre + t_first) / 2 < 7 and not _tail_guards(kt, kl, tail, base, tmed):
                t2 = [a for a, b in zip(t, v) if a < t_first]
                v2 = [b for a, b in zip(t, v) if a < t_first]
                if len(t2) >= 4:
                    lab2, on2 = classify(t2, v2, _top=False)
                    if lab2 in ("sustained_rise", "step_stable", "spike_recovery"):
                        return lab2, on2
                return "insufficient_data", None
    # equal-count binned medians
    nc = len(kt)
    nb = min(16, max(8, nc // 5))
    bx, by = [], []
    for b in range(nb):
        s = nc * b // nb
        e = nc * (b + 1) // nb
        if e > s:
            bx.append(med(kt[s:e]))
            by.append(med(kl[s:e]))
    mb = len(bx)
    if mb < 6:
        return _tail_rule(kt, kl, all_t, sig)
    ym = sum(by) / mb
    sse0 = sum((y - ym) ** 2 for y in by) or 1e-12
    imp = lambda sse: (sse0 - sse) / sse0
    # step fit
    st = None
    for s in range(2, mb - 1):
        pm = sum(by[:s]) / s
        qm = sum(by[s:]) / (mb - s)
        sse = sum((y - pm) ** 2 for y in by[:s]) + sum((y - qm) ** 2 for y in by[s:])
        if st is None or sse < st[0]:
            st = (sse, s, pm, qm)
    # rise fit: flat then linear
    ri = None
    for s in range(2, mb - 2):
        pm = sum(by[:s]) / s
        a, b = linfit(bx[s:], by[s:])
        sse = sum((y - pm) ** 2 for y in by[:s])
        sse += sum((y - (a + b * x)) ** 2 for x, y in zip(bx[s:], by[s:]))
        if ri is None or sse < ri[0]:
            ri = (sse, s, pm, a, b)
    # spike fit: flat, high, back near flat
    sp = None
    for s1 in range(1, mb - 2):
        for s2 in range(s1 + 2, mb):
            l0 = sum(by[:s1]) / s1
            l1 = sum(by[s1:s2]) / (s2 - s1)
            l2 = sum(by[s2:]) / (mb - s2)
            if l1 <= l0 or l1 <= l2:
                continue
            sse = (sum((y - l0) ** 2 for y in by[:s1])
                   + sum((y - l1) ** 2 for y in by[s1:s2])
                   + sum((y - l2) ** 2 for y in by[s2:]))
            if sp is None or sse < sp[0]:
                sp = (sse, s1, s2, l0, l1, l2)
    # accelerating rise: flat, then c*(t-t0)^2; t0 by grid search + refine.
    qu = None

    def _qfit(t0):
        pre = [y for x, y in zip(bx, by) if x < t0]
        post = [(x, y) for x, y in zip(bx, by) if x >= t0]
        if len(pre) < 2 or len(post) < 3:
            return None
        pmq = sum(pre) / len(pre)
        den = sum((x - t0) ** 4 for x, _ in post)
        if den <= 1e-12:
            return None
        c = sum((x - t0) ** 2 * (y - pmq) for x, y in post) / den
        if c <= 0:
            return None
        sse = sum((y - pmq) ** 2 for y in pre)
        sse += sum((y - pmq - c * (x - t0) ** 2) ** 2 for x, y in post)
        return (sse, pmq, c, t0)

    for ti in range(2, mb - 2):
        r = _qfit(bx[ti])
        if r is not None and (qu is None or r[0] < qu[0]):
            qu = r
    if qu:
        for dt in [x * 0.5 for x in range(-6, 7)]:
            r = _qfit(qu[3] + dt)
            if r is not None and r[0] < qu[0]:
                qu = r
    D = 0.06
    vstep = vri = vsp = None
    if st:
        sse, s, pm, qm = st
        _, bs = linfit(bx[s:], by[s:])
        post_rise = bs * (bx[-1] - bx[s])
        if qm - pm >= D and imp(sse) >= 0.30 and post_rise <= 0.5 * (qm - pm) + 0.03:
            vstep = ("step_stable", sse, s, pm, qm)
    if ri:
        sse, s, pm, a, b = ri
        post_rise = b * (bx[-1] - bx[s])
        # still rising at the end (last half of the post period), else it is
        # a step with a ramp, not a sustained rise.
        midp = bx[s] + 0.5 * (bx[-1] - bx[s])
        lastb = [(x, y) for x, y in zip(bx, by) if x >= midp]
        end_rise = 0.0
        if len(lastb) >= 2:
            _, sb = linfit([x for x, _ in lastb], [y for _, y in lastb])
            end_rise = sb * (lastb[-1][0] - lastb[0][0])
        if (b > 0 and post_rise >= D and (a + b * bx[-1]) - pm >= D
                and imp(sse) >= 0.30 and end_rise >= 0.03):
            vri = ("sustained_rise", sse, s, pm, a, b)
    if sp:
        sse, s1, s2, l0, l1, l2 = sp
        # robust segment levels (medians resist transient bins)
        l0m = med(by[:s1])
        l1m = med(by[s1:s2])
        l2m = med(by[s2:])
        exc = l1m - (l0m + l2m) / 2
        pk_n = nc * (s2 - s1) // mb
        pk_span = bx[s2 - 1] - bx[s1]
        rec_n = nc * (mb - s2) // mb
        if (exc >= 0.10 and abs(l2m - l0m) <= max(0.08, 0.6 * exc)
                and imp(sse) >= 0.30 and pk_n >= 3 and pk_span >= 1.0
                and rec_n >= 3):
            vsp = ("spike_recovery", sse, s1, s2, l0m, l1m, l2m)
    cand = None
    if vsp and (not vstep and not vri or vsp[1] <= min(x[1] for x in (vstep, vri) if x)):
        cand = vsp
    elif vri and vstep:
        cand = vri if vri[1] <= vstep[1] else vstep
    elif vri or vstep:
        cand = vri or vstep
    if cand is None:
        return _tail_rule(kt, kl, all_t, sig)
    kind = cand[0]
    if kind == "step_stable":
        _, _, s, pm, qm = cand
        thr = (pm + qm) / 2
        i0 = max(0, nc * (s - 1) // nb)
        onset = _cross(kt, kl, thr, i0)
        if onset is None:
            onset = bx[s]
    elif kind == "sustained_rise":
        _, _, s, pm, a, b = cand
        bin_start = kt[nc * s // nb]
        on = (pm - a) / b if b > 1e-12 else bx[s]
        inter = min(max(on, bin_start), bx[s] + 3.0)
        # departure crossing: robust for jump / two-stage rises, where the
        # fitted line meets the baseline well before the real departure.
        thr = pm + max(0.10, 2.5 * sig)
        i0 = max(0, nc * (s - 1) // nb)
        cr = _cross(kt, kl, thr, i0)
        onset = cr if cr is not None else inter
        if (cr is not None and qu and ri and qu[0] < 0.5 * ri[0]
                and qu[2] * (bx[-1] - qu[3]) ** 2 >= 0.15):
            # accelerating rise: the constrained quadratic's t0 is the onset
            onset = qu[3]
    else:
        _, _, s1, s2, l0, l1, l2 = cand
        thr = l0 + max(0.05, 2 * sig)
        i0 = max(0, nc * (s1 - 1) // nb)
        onset = _cross(kt, kl, thr, i0)
        if onset is None:
            onset = bx[s1]
    # operating-level mimic guard: low cluster flat across a step/rise
    if kind != "spike_recovery" and lower and sep < 0.9:
        lo = sorted(((t[i], lg[i]) for i in lower), key=lambda p: p[0])
        if len(lo) >= 13 and lo[-1][0] - lo[0][0] >= 0.7 * (all_t[-1] - all_t[0]):
            pre = [y for x, y in lo if x < onset]
            post = [y for x, y in lo if x >= onset]
            if len(pre) >= 5 and len(post) >= 8 and abs(med(post) - med(pre)) <= 0.06:
                return "no_change", None
    # confirmed-change gate
    pre = [x for x in all_t if x < onset]
    post = [x for x in all_t if x >= onset]
    if len(pre) < 6 or len(post) < 7 or pre[-1] - pre[0] < 10 or post[-1] - post[0] < 14:
        return "insufficient_data", None
    onset = min(max(onset, t[0]), t[-1])
    return kind, round(float(onset), 4)


def _cross(kt, kl, thr, i0):
    """First sustained crossing of thr at/after i0; onset = midpoint with prev.
    Sustained = median of next 4 readings >= thr and at least 3 of 4 >= thr."""
    for i in range(max(1, i0), len(kt)):
        if kl[i] >= thr:
            nxt = kl[i:i + 4]
            if len(nxt) >= 2 and med(nxt) >= thr and sum(1 for x in nxt if x >= thr) >= min(3, len(nxt)):
                return (kt[i] + kt[i - 1]) / 2
    return None


def _tail_rule(kt, kl, all_t, sig):
    """Rule C: only a 2-5 reading elevated tail at the very end."""
    tail, base, tmed = _tail_info(kt, kl, sig)
    if not tail:
        return "no_change", None
    if 2 <= len(tail) <= 5:
        t_first = kt[tail[0]]
        pre_all = [x for x in all_t if x < t_first]
        t_pre = pre_all[-1] if pre_all else t_first
        if all_t[-1] - (t_pre + t_first) / 2 < 7 and not _tail_guards(kt, kl, tail, base, tmed):
            return "insufficient_data", None
    if len(tail) >= 6:
        for k in range(0, max(0, tail[0] - 4)):
            w = kl[k:k + 5]
            if len(w) == 5 and abs(med(w) - tmed) <= 0.06:
                return "no_change", None  # return to an earlier high regime
        if tmed - base >= 0.15:
            return "insufficient_data", None
    return "no_change", None


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for fn in sorted(os.listdir(ind)):
        if not fn.endswith(".in"):
            continue
        stem = fn[:-3]
        try:
            with open(os.path.join(ind, fn), encoding="utf-8") as f:
                d = json.load(f)
            lab, onset = classify(d["timestamps"], d["values"])
        except Exception:
            lab, onset = "no_change", None
        with open(os.path.join(outd, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": lab, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
