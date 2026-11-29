import json, math, os, bisect

def med(a):
    s = sorted(a); n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2

def ols(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    dd = sum((x - mx) ** 2 for x in xs)
    if dd <= 0:
        return None
    s = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / dd
    a = my - s * mx
    ss = sum((y - (a + s * x)) ** 2 for x, y in zip(xs, ys))
    st = sum((y - my) ** 2 for y in ys)
    return s, a, ss / st if st > 0 else 0.0

def classify(t, v):
    n = len(v)
    sv = sorted(v)
    gaps = sorted(((sv[i + 1] / sv[i], i) for i in range(n - 1)
                   if sv[i] > 0), reverse=True)
    act = list(range(n))
    for r, i in gaps[:6]:
        if r < 1.45:
            break
        lo = sv[:i + 1]
        if r < 2.0 and max(lo) / min(lo) > 3.5:
            continue
        lt = [t[k] for k in range(n) if v[k] <= sv[i]]
        ut = [t[k] for k in range(n) if v[k] > sv[i]]
        if lt and ut and max(lt) >= min(ut) and min(lt) <= max(ut):
            act = [k for k in range(n) if v[k] > sv[i]]
            break
    ta = [t[k] for k in act]; va = [v[k] for k in act]
    if len(ta) < 15 or ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    la = [math.log10(max(x, 1e-12)) for x in va]
    m = len(ta)
    keep = [True] * m
    for i in range(m):
        nb = [la[k] for k in range(max(0, i - 5), min(m, i + 6)) if k != i]
        md = med(nb)
        if abs(la[i] - md) > 0.45:
            adj = [la[k] for k in (i - 1, i + 1) if 0 <= k < m]
            if all(abs(a - md) < 0.2 for a in adj):
                keep[i] = False
    tc = [ta[i] for i in range(m) if keep[i]]
    lc = [la[i] for i in range(m) if keep[i]]
    vc = [va[i] for i in range(m) if keep[i]]
    n = len(tc)
    df = [abs(lc[i + 1] - lc[i]) for i in range(n - 1)]
    sig = max(1.4826 * med(df) / math.sqrt(2), 0.008)
    gm = med(lc)
    cw = [min(max(x, gm - 0.75), gm + 0.75) for x in lc]
    P = [0.0]
    for x in cw:
        P.append(P[-1] + x)
    lo = hi = None
    for k in range(n):
        if k >= 6 and tc[k - 1] - tc[0] >= 10:
            lo = k; break
    for k in range(n - 1, -1, -1):
        if n - k >= 7 and tc[-1] - tc[k] >= 14:
            hi = k; break
    changed = False; kb = None
    if lo is not None and hi is not None and lo <= hi:
        bk = bd = None
        for k in range(lo, hi + 1):
            d = (P[n] - P[k]) / (n - k) - P[k] / k
            if bd is None or d > bd:
                bk, bd = k, d
        if med(lc[bk:]) - med(lc[:bk]) > max(0.05, 2.5 * sig):
            changed = True; kb = bk
        else:
            bp = None
            for k in range(lo, hi + 1):
                for w in (7, 10, 14):
                    if k + w <= n and tc[k + w - 1] - tc[k] >= 1.0:
                        s = (P[k + w] - P[k]) / w - P[k] / k
                        if bp is None or s > bp[1]:
                            bp = (k, s)
            if bp and bp[1] > max(0.12, 3 * sig):
                changed = True; kb = bp[0]
    lab = None; onset = None
    if changed:
        b0 = med(lc[:max(6, kb // 2)])
        b0l = 10 ** b0
        post = lc[kb:]; pt = tc[kb:]
        t0, t1 = pt[0], pt[-1]; span = t1 - t0
        e = [x for x, tt in zip(post, pt) if tt < t0 + span / 3]
        l = [x for x, tt in zip(post, pt) if tt > t1 - span / 3]
        e1, e2 = med(e), med(l)
        pk = max(med(post[i:i + 5]) for i in range(max(1, len(post) - 4)))
        et = max(0.06, 2 * sig)
        c = 0; cs = 0.0
        for i0 in range(max(0, kb - 5), n):
            if lc[i0] > b0 + et:
                j = i0
                while j < n and lc[j] > b0 + et:
                    c += 1; j += 1
                cs = tc[j - 1] - tc[i0] if c else 0.0
                break
        if e2 - b0 < max(0.12, 0.4 * (pk - b0)) and pk - b0 > 0.15 \
                and c >= 6 and cs >= 2.0:
            lab = "spike_recovery"
        elif med(post) - b0 <= 0.05 and c < 6:
            lab = None
        else:
            r = ols(pt, post)
            sl = r[0] if r else 0.0
            if e2 - e1 > 0.08 or sl * span > 0.10:
                lab = "sustained_rise"
            else:
                lab = "step_stable"
            e0 = med(lc[:max(6, n // 4)])
            if e0 - b0 > 0.15 and abs(e2 - e0) < 0.1:
                lab = None
        if lab == "sustained_rise":
            slev = 1.4826 * med([abs(x - b0) for x in lc[:max(6, kb // 2)]])
            thr = b0 + max(0.12, 2 * slev)
            j0 = None
            for i in range(n - 4):
                if med(lc[i:i + 5]) > thr:
                    j0 = i; break
            if j0 is None:
                thr = b0 + max(0.06, 1.5 * slev)
                for i in range(n - 4):
                    if med(lc[i:i + 5]) > thr:
                        j0 = i; break
            if j0 is None:
                j0 = kb
            xs = tc[j0:]; ys = vc[j0:]; ly = lc[j0:]
            tau1 = None
            W = []
            for i in range(j0, n):
                W.append((tc[i], vc[i]))
                if vc[i] > b0l * 1.41 and len(W) >= 5:
                    for k in range(i + 1, min(n, i + 9)):
                        W.append((tc[k], vc[k]))
                    break
                if len(W) >= 500 or tc[i] - tc[j0] > 365:
                    break
            if len(W) < 5:
                W = [(tc[i], vc[i]) for i in range(j0, min(n, j0 + 12))]
            f = ols([w[0] for w in W], [w[1] for w in W])
            if f and f[0] > 0:
                tau1 = (b0l - f[1]) / f[0]
            tau = tau1 if tau1 is not None else tc[j0]
            onset = min(max(tau, t[0]), t[-1])
        elif lab in ("step_stable", "spike_recovery"):
            bk2 = bs = None
            for k in range(max(lo, kb - 20), min(hi, kb + 10) + 1):
                if k > 0 and tc[k] - tc[k - 1] > 7:
                    continue
                pv = lc[max(0, k - 5):k]; nx = lc[k:k + 5]
                if len(pv) >= 3 and len(nx) >= 3:
                    s = med(nx) - med(pv)
                    if bs is None or s > bs:
                        bk2, bs = k, s
            j2 = bk2 if bk2 is not None else kb
            steps = 0
            while j2 > 0 and steps < 5 and lc[j2 - 1] > b0 + et:
                j2 -= 1; steps += 1
            ip = bisect.bisect_left(ta, tc[j2])
            prev = ta[ip - 1] if ip > 0 else tc[j2]
            onset = (prev + tc[j2]) / 2
    if lab is not None:
        return lab, onset
    # rule C: tail-only departure
    b0 = med(lc[:max(6, (7 * n) // 10)])
    et = max(0.07, 2.5 * sig)
    k = n - 1; cnt = 0
    while k >= 0 and lc[k] > b0 + et:
        cnt += 1; k -= 1
    if 2 <= cnt <= 5 and k >= 0:
        first = tc[k + 1]
        ip = bisect.bisect_left(ta, first)
        if ip > 0:
            mid = (ta[ip - 1] + first) / 2
            tail = med(lc[k + 1:])
            e0 = med(lc[:max(6, n // 4)])
            decaying = lc[-1] < lc[k + 1] - 0.1
            ret = abs(tail - e0) < 0.1 and e0 - b0 > 0.15
            if ta[-1] - mid < 7 and not decaying and not ret:
                return "insufficient_data", None
    return "no_change", None

def main():
    d = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    o = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    fs = [f for f in os.listdir(d) if f.endswith(".in")]
    if not fs:
        return
    stem = fs[0][:-3]
    with open(os.path.join(d, fs[0])) as f:
        j = json.load(f)
    t = [float(x) for x in j["timestamps"]]
    v = [float(x) for x in j["values"]]
    label, onset = classify(t, v)
    os.makedirs(o, exist_ok=True)
    with open(os.path.join(o, stem + ".out"), "w") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")

if __name__ == "__main__":
    main()
