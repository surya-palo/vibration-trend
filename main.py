import json, math, os, statistics

def med(xs):
    return statistics.median(xs) if xs else 0.0

def active_points(t, v):
    # Inactive periods log low floor readings; find the floor/active split.
    sv = sorted(v)
    thr = None
    for i in range(len(sv) - 1):
        if sv[i] <= 0.2 and sv[i + 1] > 2.2 * sv[i] and sv[i + 1] > 0.15:
            thr = math.sqrt(sv[i] * sv[i + 1])
            break
    if thr is None:
        thr = 0.15 if sv and sv[0] < 0.15 else -1.0
    return [(a, b) for a, b in zip(t, v) if b > thr]

def clean(y):
    # Replace isolated glitches (single points far from a rolling median).
    n = len(y)
    out = list(y)
    for i in range(n):
        lo = max(0, i - 2); hi = min(n, i + 3)
        m = med(y[lo:i] + y[i + 1:hi])
        if abs(y[i] - m) > 0.9:
            out[i] = m
    return out

def sigma_of(y):
    if len(y) < 3:
        return 0.05
    d = [y[i + 1] - y[i] for i in range(len(y) - 1)]
    md = med(d)
    s = 1.4826 * med([abs(x - md) for x in d]) / math.sqrt(2.0)
    return max(s, 0.02)

def best_split(t, y):
    # Least-squares single changepoint under confirmed-change constraints.
    n = len(y)
    pre_s = [0.0]; pre_q = [0.0]
    for val in y:
        pre_s.append(pre_s[-1] + val)
        pre_q.append(pre_q[-1] + val * val)
    def sse(a, b):
        m = b - a
        s = pre_s[b] - pre_s[a]
        return (pre_q[b] - pre_q[a]) - s * s / m
    total = sse(0, n)
    best = None
    for k in range(1, n):
        if k < 6 or n - k < 7:
            continue
        if t[k - 1] - t[0] < 10.0 or t[n - 1] - t[k] < 14.0:
            continue
        c = sse(0, k) + sse(k, n)
        if best is None or c < best[0]:
            best = (c, k)
    return total, best

def slope(t, y):
    n = len(y)
    mt = sum(t) / n; my = sum(y) / n
    den = sum((x - mt) ** 2 for x in t)
    if den <= 0:
        return 0.0
    return sum((t[i] - mt) * (y[i] - my) for i in range(n)) / den

def spike_search(at, y, sig):
    n = len(y)
    if n < 20:
        return None
    r = [med(y[max(0, i - 2):i + 3]) for i in range(n)]
    peak_i = max(range(n), key=lambda i: r[i])
    if peak_i < 6:
        return None
    pre = med(y[:peak_i])
    peak = r[peak_i]
    peak_effect = peak - pre
    if peak_effect <= max(0.25, 3.0 * sig):
        return None
    onset_i = peak_i
    while onset_i > 0 and r[onset_i - 1] > pre + 0.2 * peak_effect:
        onset_i -= 1
    if onset_i < 6 or at[onset_i - 1] - at[0] < 10.0:
        return None
    if n - onset_i < 7 or at[-1] - at[onset_i] < 14.0:
        return None
    elev = [i for i in range(onset_i, n) if y[i] > pre + 0.35 * peak_effect]
    if len(elev) < 3 or at[elev[-1]] - at[elev[0]] < 2.0:
        return None
    # A restart transient peaks at its first reading after an inactive gap and decays.
    if peak_i - onset_i < 2 and at[onset_i] - at[onset_i - 1] > 3.0:
        return None
    # Recurring operating levels produce several elevated episodes, not one spike.
    episodes = 1
    for a, b in zip(elev, elev[1:]):
        if b - a > 4:
            episodes += 1
    if episodes >= 2:
        return None
    tail = med(y[-max(5, n // 5):])
    if tail - pre >= max(0.15, 0.55 * peak_effect):
        return None
    if peak - tail <= max(0.18, 0.35 * peak_effect):
        return None
    return onset_i

def classify(t, v):
    act = active_points(t, v)
    if len(act) < 15:
        return "insufficient_data", None
    at = [a for a, _ in act]
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    y = clean([math.log(b) for _, b in act])
    sig = sigma_of(y)
    sp = spike_search(at, y, sig)
    if sp is not None:
        return "spike_recovery", at[sp]
    total, best = best_split(at, y)
    n = len(y)
    change = None
    if best is not None:
        _, k = best
        pre = med(y[:k]); post = med(y[k:])
        effect = post - pre
        if effect > max(0.15, 2.2 * sig):
            change = (k, pre, post, effect)
    if change is None:
        # Rule C: clear upward departure only at the very end, 2-5 readings.
        base = med(y[:-6]) if n > 10 else med(y)
        thr = base + max(0.22, 4.0 * sig)
        first = None
        cnt = 0
        for i in range(n - 1, -1, -1):
            if y[i] > thr:
                first = i; cnt += 1
            else:
                break
        if first is not None and 2 <= cnt <= 5 and first > 0:
            mid = (at[first - 1] + at[first]) / 2.0
            tail_med = med(y[first:])
            earlier_peak = max(med(y[max(0, i - 2):i + 3]) for i in range(first))
            earlier_high = earlier_peak >= tail_med - 0.1
            gap = at[first] - at[first - 1]
            decaying = y[-1] < y[first] - 0.5 * (y[first] - base)
            if at[-1] - mid < 7.0 and not earlier_high and not (gap > 7.0 and decaying):
                return "insufficient_data", None
        return "no_change", None
    k, pre, post, effect = change
    post_y = y[k:]; post_t = at[k:]
    # Peak (rolling median of 5) and tail level for spike detection.
    peak = post
    for i in range(len(post_y)):
        peak = max(peak, med(post_y[max(0, i - 2):i + 3]))
    tail_n = max(5, len(post_y) // 5)
    tail = med(post_y[-tail_n:])
    peak_effect = peak - pre
    if peak_effect > 0 and tail - pre < max(0.15, 0.55 * peak_effect) \
            and peak - tail > max(0.18, 0.35 * peak_effect):
        label = "spike_recovery"
        walk_thr = pre + 0.35 * peak_effect
    else:
        head_n = max(3, len(post_y) // 4)
        rise = med(post_y[-head_n:]) - med(post_y[:head_n])
        sl = slope(post_t, post_y)
        span = post_t[-1] - post_t[0]
        end_seg = [post_y[i] for i in range(len(post_y)) if post_t[i] >= post_t[-1] - 0.15 * span]
        prev_seg = [post_y[i] for i in range(len(post_y))
                    if post_t[-1] - 0.3 * span <= post_t[i] < post_t[-1] - 0.15 * span]
        end_rise = med(end_seg) - med(prev_seg) if prev_seg else 0.0
        if rise > max(0.25, 0.35 * effect) and sl > 0 and end_rise > max(0.04, 0.8 * sig):
            label = "sustained_rise"
            walk_thr = pre + max(0.06, 0.1 * effect)
        else:
            label = "step_stable"
            walk_thr = pre + max(0.08, 0.15 * effect)
    onset_idx = k
    while onset_idx > 0 and med(y[max(0, onset_idx - 3):onset_idx]) > walk_thr:
        onset_idx -= 1
    return label, at[onset_idx]

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outdir, exist_ok=True)
    for name in sorted(os.listdir(indir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(indir, name), encoding="utf-8") as f:
            data = json.loads(f.read().strip().splitlines()[0])
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(outdir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")

if __name__ == "__main__":
    main()
