from os import environ, listdir

_cap = {}
_lz = {}


def _load(name, src):
    f = _lz.get(name)
    if f is None:
        exec(src, globals())
        f = globals()[name]
        _lz[name] = f
    return f


_CAP = """
def dp_cap(ws, vs, W, tv):
    # DP row packed into one big integer, F bits per capacity field.
    # Field values stay below 2**(F-1), so the SWAR compare never
    # borrows across fields.
    F = tv.bit_length() + 1
    if F < 8:
        F = 8
    key = (W << 6) | F
    c = _cap.get(key)
    if c is None:
        tb = F * (W + 1)
        ONE = ((1 << tb) - 1) // ((1 << F) - 1)
        c = (ONE, ONE << (F - 1), (1 << tb) - 1, (1 << F) - 1)
        if len(_cap) < 128:
            _cap[key] = c
    ONE, H, full, MFULL = c
    s = F - 1
    dp = 0
    for w, v in zip(ws, vs):
        cand = ((dp + v * ONE) << (w * F)) & full
        t = ((dp | H) - cand) & H
        dp = cand ^ ((dp ^ cand) & ((t >> s) * MFULL))
    return (dp >> (W * F)) & MFULL
"""


_GW = """
from _heapq import heapify as _hf2, heapreplace as _hr2

def _nl2(k, g):
    h = g[:k]
    _hf2(h)
    top = h[0]
    for x in g[k:]:
        if x > top:
            _hr2(h, x)
            top = h[0]
    h.sort(reverse=True)
    return h

def group_weight(ws, vs, W):
    nws = []
    nvs = []
    if W <= 4096:
        groups = [[] for _ in range(W + 1)]
        [groups[w].append(v) for w, v in zip(ws, vs)]
        pairs = enumerate(groups)
    else:
        raw = {}
        for w, v in zip(ws, vs):
            g = raw.get(w)
            if g is None:
                raw[w] = [v]
            else:
                g.append(v)
        pairs = raw.items()
    for w, g in pairs:
        if not g:
            continue
        k = W // w
        if len(g) > k:
            if k * 3 < len(g):
                g = _nl2(k, g)
            else:
                g.sort(reverse=True)
                del g[k:]
        nws += [w] * len(g)
        nvs += g
    return nws, nvs
"""

_BB1 = """
from _bisect import bisect_right
from itertools import accumulate
from operator import truediv as _td

def _search(sw, sv, pw, pv, Wc, best, budget):
    m = len(sw)
    smin = [Wc + 1] * (m + 1)
    cur = Wc + 1
    for i in range(m - 1, -1, -1):
        if sw[i] < cur:
            cur = sw[i]
        smin[i] = cur
    pvm = pv[m]
    stack = [(0, 0, 0)]
    push = stack.append
    pop = stack.pop
    nodes = 0
    br = bisect_right
    while stack:
        idx, cw, cv = pop()
        nodes += 1
        if nodes > budget:
            return None
        if cv > best:
            best = cv
        rem = Wc - cw
        if smin[idx] > rem:
            continue
        while sw[idx] > rem:
            idx += 1
        base = pw[idx]
        k = br(pw, base + rem, idx, m + 1) - 1
        pvi = pv[idx]
        if k >= m:
            cand = cv + pvm - pvi
            if cand > best:
                best = cand
            continue
        d = cv + pv[k] - pvi - best - 1
        if d < 0 and d * sw[k] + (rem - pw[k] + base) * sv[k] < 0:
            continue
        push((idx + 1, cw, cv))
        push((idx + 1, cw + sw[idx], cv + sv[idx]))
    return best

def branch_bound(ws, vs, W, budget, exact=False):
    if exact:
        return _load("exact_bound", _BB2)(ws, vs, W, budget)
    effs = list(map(_td, vs, ws))
    order = sorted(range(len(ws)), key=effs.__getitem__, reverse=True)
    sw = list(map(ws.__getitem__, order))
    sv = list(map(vs.__getitem__, order))
    n = len(sw)
    pw = list(accumulate(sw, initial=0))
    pv = list(accumulate(sv, initial=0))
    k0 = bisect_right(pw, W) - 1
    if k0 >= n:
        return pv[n]
    best = pv[k0]
    rem = W - pw[k0]
    for j in range(k0, n):
        wj = sw[j]
        if wj <= rem:
            rem -= wj
            best += sv[j]
            if rem == 0:
                break
    top = max(sv)
    if top > best:
        best = top
    # In the capacity branch distinct efficiencies never round
    # to the same float, so the float order is the exact order
    # and the integer prune is valid. Most cases close in this
    # first search; the fixing pass runs only when it does not.
    ans = _search(sw, sv, pw, pv, W, best, 600)
    if ans is not None:
        return ans
    return _load("core_search", _BB2)(sw, sv, pw, pv, W, best, budget - 600)
"""

_BB2 = """
from _bisect import bisect_right
from itertools import accumulate

def exact_bound(ws, vs, W, budget):
    effs = [v / w for w, v in zip(ws, vs)]
    order = sorted(range(len(ws)), key=effs.__getitem__, reverse=True)
    sw = list(map(ws.__getitem__, order))
    sv = list(map(vs.__getitem__, order))
    n = len(sw)
    for i in range(1, n):
        j = i
        while j > 0 and sv[j] * sw[j - 1] > sv[j - 1] * sw[j]:
            sw[j], sw[j - 1] = sw[j - 1], sw[j]
            sv[j], sv[j - 1] = sv[j - 1], sv[j]
            j -= 1
    pw = list(accumulate(sw, initial=0))
    pv = list(accumulate(sv, initial=0))
    k0 = bisect_right(pw, W) - 1
    if k0 >= n:
        return pv[n]
    best = pv[k0]
    rem = W - pw[k0]
    for j in range(k0, n):
        wj = sw[j]
        if wj <= rem:
            rem -= wj
            best += sv[j]
            if rem == 0:
                break
    top = max(sv)
    if top > best:
        best = top
    return core_search(sw, sv, pw, pv, W, best, budget)

def core_search(sw, sv, pw, pv, W, best, budget):
    cv0 = 0
    Wc = W
    for _ in range(3):
        m = len(sw)
        b = bisect_right(pw, Wc) - 1
        if b >= m:
            return cv0 + pv[m]
        cand = cv0 + pv[b]
        rem = Wc - pw[b]
        for j in range(b, m):
            wj = sw[j]
            if wj <= rem:
                rem -= wj
                cand += sv[j]
                if rem == 0:
                    break
        if cand > best:
            best = cand
        base = pv[b] - best + cv0 - 1
        remb = Wc - pw[b]
        swb = sw[b]
        svb = sv[b]
        nsw = []
        nsv = []
        apw = nsw.append
        apv = nsv.append
        fixed = 0
        for i in range(m):
            if i < b:
                if (base - sv[i]) * swb + (remb + sw[i]) * svb < 0:
                    cv0 += sv[i]
                    Wc -= sw[i]
                    fixed += 1
                    continue
            elif i > b:
                if (base + sv[i]) * swb + (remb - sw[i]) * svb < 0:
                    fixed += 1
                    continue
            apw(sw[i])
            apv(sv[i])
        sw = nsw
        sv = nsv
        if not fixed:
            break
        pw = list(accumulate(sw, initial=0))
        pv = list(accumulate(sv, initial=0))
        if len(sw) <= 40:
            break
    if not sw:
        return best
    ans = _search(sw, sv, pw, pv, Wc, best - cv0, budget)
    if ans is None:
        return None
    return cv0 + ans

"""

_VALP = """
from sys import byteorder as _BO

def value_packed(ws, vs, W, tv, mw):
    INF = W + 1
    F = ((INF + mw).bit_length() + 8) // 8 * 8
    fields = tv + 1
    tb = F * fields
    ONE = ((1 << tb) - 1) // ((1 << F) - 1)
    H = ONE << (F - 1)
    full = (1 << tb) - 1
    s = F - 1
    ge = {}
    for v in set(vs):
        low = (1 << (v * F)) - 1
        ge[v] = (full ^ low, INF * (ONE & low), v * F)
    dp = INF * ONE ^ INF
    for w, v in zip(ws, vs):
        g0, g1, sh = ge[v]
        cand = (((dp << sh) + w * ONE) & g0) | g1
        t = ((dp | H) - cand) & H
        dp = dp ^ ((dp ^ cand) & (t | (t - (t >> s))))
    fb = F // 8
    data = dp.to_bytes(fb * fields, "little")
    if _BO == "little" and fb in (1, 2, 4, 8):
        a = memoryview(data).cast({1: "B", 2: "H", 4: "I", 8: "Q"}[fb])
        ans = 0
        for v, x in enumerate(a):
            if x <= W:
                ans = v
        return ans
    from_bytes = int.from_bytes
    mv = memoryview(data)
    ans = 0
    for v in range(fields):
        if from_bytes(mv[v * fb:(v + 1) * fb], "little") <= W:
            ans = v
    return ans
"""

_VALDC = """
def value_dc(groups, W, tv):
    INF = W + 1
    dp = [INF] * (tv + 1)
    dp[0] = 0
    cur = 0
    for v, prefix in groups:
        m = len(prefix) - 1
        nc = cur + v * m
        ndp = dp[:cur + 1] + [INF] * (nc - cur)
        for r in range(v if v <= nc else nc + 1):
            dpr = dp[r:cur + 1:v]
            if not dpr:
                continue
            jmax = len(dpr) - 1
            qmax = (nc - r) // v
            ndpr = [INF] * (qmax + 1)
            stack = [(0, qmax, 0, jmax)]
            push = stack.append
            pop = stack.pop
            big = INF + prefix[m]
            while stack:
                qlo, qhi, jlo, jhi = pop()
                qmid = (qlo + qhi) // 2
                lo = qmid - m
                if lo < jlo:
                    lo = jlo
                hi = qmid
                if hi > jhi:
                    hi = jhi
                best = big
                bj = lo
                for j in range(lo, hi + 1):
                    c = dpr[j] + prefix[qmid - j]
                    if c < best:
                        best = c
                        bj = j
                ndpr[qmid] = best
                if qlo < qmid:
                    push((qlo, qmid - 1, jlo, bj))
                if qmid < qhi:
                    push((qmid + 1, qhi, bj, jhi))
            ndp[r:nc + 1:v] = ndpr
        dp = ndp + [INF] * (tv - nc)
        cur = nc
    ans = tv
    while dp[ans] > W:
        ans -= 1
    return ans
"""

_VALS = """
def solve_value(ws, vs, W):
    raw = {}
    for w, v in zip(ws, vs):
        g = raw.get(v)
        if g is None:
            raw[v] = [w]
        else:
            g.append(w)
    groups = []
    fws = []
    fvs = []
    tv = 0
    mw = 0
    for v in sorted(raw):
        g = raw[v]
        g.sort()
        prefix = [0]
        acc = 0
        for w in g:
            acc += w
            if acc > W:
                break
            prefix.append(acc)
            fws.append(w)
            fvs.append(v)
            if w > mw:
                mw = w
        if len(prefix) > 1:
            groups.append((v, prefix))
            tv += v * (len(prefix) - 1)
    fv = ((W + 1 + mw).bit_length() + 8) // 8 * 8
    packed_cost = len(fws) * (tv * fv // 30 + 40)
    dc_cost = tv * len(groups) * 25
    if dc_cost < packed_cost:
        return _load("value_dc", _VALDC)(groups, W, tv)
    return _load("value_packed", _VALP)(fws, fvs, W, tv, mw)

"""

_MITM = """
from _bisect import bisect_right as _br

def _prune(subs):
    subs.sort()
    best = -1
    return [s for s in subs if (v := s & 0x7FFFFFFFF) > best and (best := v) >= 0]

def _subsets(hws, hvs, W):
    # Subsets stay sorted, so the fitting prefix for the next
    # item is one bisect and a slice. The prune threshold grows
    # when the frontier keeps nearly everything (correlated
    # values), where repeated pruning only re-sorts the frontier.
    LIM = ((W + 1) << 35) - 1
    subs = [0]
    thr = 128
    frontier = False
    for w, v in zip(hws, hvs):
        a = (w << 35) + v
        subs += [s + a for s in subs[:_br(subs, LIM - a)]]
        if len(subs) > thr:
            before = len(subs)
            subs = _prune(subs)
            frontier = True
            if len(subs) * 10 > before * 9:
                thr *= 8
        else:
            subs.sort()
            frontier = False
    if frontier:
        return subs
    best = -1
    return [s for s in subs if (v := s & 0x7FFFFFFFF) > best and (best := v) >= 0]

def solve_mitm(ws, vs, W):
    items = sorted(zip(ws, vs), reverse=True)
    left = _subsets([w for w, v in items[0::2]], [v for w, v in items[0::2]], W)
    right = _subsets([w for w, v in items[1::2]], [v for w, v in items[1::2]], W)
    rws = [s >> 35 for s in right]
    rvs = [s & 0x7FFFFFFFF for s in right]
    ans = 0
    p = 0
    nr = len(rws)
    for s in reversed(left):
        rem = W - (s >> 35)
        while p + 1 < nr and rws[p + 1] <= rem:
            p += 1
        cand = (s & 0x7FFFFFFFF) + rvs[p]
        if cand > ans:
            ans = cand
    return ans
"""

_SOLVE = """
def solve_case(ws, vs, W, tv, mv, mw):
    n = len(ws)
    cap_cost = n * ((W + 1) * max((tv + mv).bit_length() + 1, 8) // 30 + 1) if W <= 3000000 else None
    val_cost = n * ((tv + 1) * max((W + 1 + mw).bit_length() + 1, 8) // 30 + 1) if tv <= 3000000 else None
    mitm_cost = (1 << ((n + 1) // 2)) * 2 if n <= 36 else None
    if mitm_cost is not None and (cap_cost is None or mitm_cost < cap_cost) and (val_cost is None or mitm_cost < val_cost):
        method = "m"
    elif val_cost is not None and (cap_cost is None or val_cost < cap_cost):
        method = "v"
    elif cap_cost is not None:
        method = "c"
    else:
        return _load("branch_bound", _BB1)(ws, vs, W, 10 ** 9, True)
    if method == "m":
        # Exact branch-and-bound crushes random-efficiency cases in
        # a few dozen nodes; near-equal efficiencies (correlated
        # values) make it explode, so those go straight to MITM.
        effs = [v / w for w, v in zip(ws, vs)]
        if max(effs) >= 1.05 * min(effs):
            ans = _load("branch_bound", _BB1)(ws, vs, W, 2000, True)
            if ans is not None:
                return ans
        return _load("solve_mitm", _MITM)(ws, vs, W)
    if method == "v":
        return _load("solve_value", _VALS)(ws, vs, W)
    if n > 20 * (W + 1):
        ws, vs = _load("group_weight", _GW)(ws, vs, W)
        n = len(ws)
    if cap_cost > 6000 and n <= 600:
        # Node budget calibrated against the packed DP it
        # replaces: the DP costs roughly 22 ns per cap_cost
        # unit and a core-search node about 1.2 us, so a budget
        # of cap_cost // 75 lets the search run while it is
        # still cheaper than the DP it avoids, including hard
        # correlated cores near 10000 nodes. The 1500 floor
        # covers small-capacity cases whose core search needs
        # a few hundred nodes, which a 200 floor used to
        # starve into a DP fallback.
        budget = cap_cost // 75
        if budget < 1500:
            budget = 1500
        elif budget > 20000:
            budget = 20000
        ans = _load("branch_bound", _BB1)(ws, vs, W, budget)
        if ans is not None:
            return ans
    try:
        return dp_cap(ws, vs, W, tv)
    except NameError:
        return _load("dp_cap", _CAP)(ws, vs, W, tv)
"""

_W160 = """
from _heapq import heapify as _hf, heapreplace as _hr

def _nl(k, g):
    h = g[:k]
    _hf(h)
    top = h[0]
    for x in g[k:]:
        if x > top:
            _hr(h, x)
            top = h[0]
    h.sort(reverse=True)
    return h

def w160_case(ws, vs, W):
    groups = [[] for _ in range(W + 1)]
    ap = [g.append for g in groups]
    try:
        [ap[w](v) for w, v in zip(ws, vs)]
    except IndexError:
        groups = [[] for _ in range(W + 1)]
        ap = [g.append for g in groups]
        [ap[w](v) for w, v in zip(ws, vs) if w <= W and v > 0]
    sw = sum(w * len(g) for w, g in enumerate(groups))
    if sw <= W:
        return str(sum(map(sum, groups)))
    nws = []
    nvs = []
    tv = 0
    for w in range(1, W + 1):
        g = groups[w]
        if not g:
            continue
        k = W // w
        if len(g) > k:
            if k * 3 < len(g):
                g = _nl(k, g)
            else:
                g.sort(reverse=True)
                del g[k:]
        tv += sum(g)
        nws += [w] * len(g)
        nvs += g
    try:
        return str(dp_cap(nws, nvs, W, tv))
    except NameError:
        return str(_load("dp_cap", _CAP)(nws, nvs, W, tv))
"""

_BIG = """
def big_case(nums, idx, end, W):
    ws = nums[idx:end:2]
    vs = nums[idx + 1:end:2]
    if W <= 160:
        return _load("w160_case", _W160)(ws, vs, W)
    if W <= 100000:
        sw = 0
        c = 0
        for w in ws:
            sw += w
            c += 1
            if sw > W:
                break
            if c >= 1024:
                sw = sum(ws)
                break
    else:
        sw = sum(ws)
    if sw <= W:
        return str(sum(vs))
    mw = max(ws)
    if mw <= W and min(vs) > 0:
        return str(_load("solve_case", _SOLVE)(ws, vs, W, sum(vs), max(vs), mw))
    uws = []
    uvs = []
    apw = uws.append
    apv = uvs.append
    sw = 0
    tv = 0
    mw = 0
    mv = 0
    for w, v in zip(ws, vs):
        if w <= W and v > 0:
            apw(w)
            apv(v)
            sw += w
            tv += v
            if w > mw:
                mw = w
            if v > mv:
                mv = v
    if not uws:
        return "0"
    if sw <= W:
        return str(tv)
    return str(_load("solve_case", _SOLVE)(uws, uvs, W, tv, mv, mw))

"""

_SMALL = """
def small_case(nums, idx, end, W):
    uws = []
    uvs = []
    apw = uws.append
    apv = uvs.append
    sw = 0
    tv = 0
    for i in range(idx, end, 2):
        w = nums[i]
        v = nums[i + 1]
        if w <= W and v > 0:
            apw(w)
            apv(v)
            sw += w
            tv += v
    if sw <= W:
        return str(tv)
    if W <= 160:
        try:
            return str(dp_cap(uws, uvs, W, tv))
        except NameError:
            return str(_load("dp_cap", _CAP)(uws, uvs, W, tv))
    if len(uws) >= 22 or "branch_bound" in _lz:
        effs = [v / w for w, v in zip(uws, uvs)]
        if max(effs) >= 1.05 * min(effs):
            ans = _load("branch_bound", _BB1)(uws, uvs, W, 1000, True)
            if ans is not None:
                return str(ans)
    return str(_load("solve_mitm", _MITM)(uws, uvs, W))
"""

_JSON = """
from _json import make_scanner

class _Ctx:
    pass

_ctx = _Ctx()
_ctx.object_hook = None
_ctx.object_pairs_hook = None
_ctx.parse_int = int
_ctx.parse_float = int
_ctx.parse_constant = int
_ctx.strict = True
_ctx.memo = {}
_scan = make_scanner(_ctx)
_TAB = bytes.maketrans(b" \\n\\t\\r", b",,,,")

def json_nums(data):
    text = b"[" + data.strip().translate(_TAB) + b"]"
    nums, end = _scan(text.decode("ascii"), 0)
    if end != len(text):
        raise ValueError("trailing")
    return nums
"""


def parse_ints(data):
    if len(data) >= 40000:
        try:
            return _load("json_nums", _JSON)(data)
        except Exception:
            pass
    return list(map(int, data.split()))


def main():
    idir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    odir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = listdir(idir)
    name = names[0]
    for x in names:
        if x.endswith(".in"):
            name = x
            break
    with open(idir + "/" + name, "rb") as f:
        data = f.read()
    nums = parse_ints(data)
    out = []
    ap = out.append
    idx = 1
    big = None
    small = None
    for _ in range(nums[0]):
        ni = nums[idx]
        W = nums[idx + 1]
        idx += 2
        end = idx + 2 * ni
        if ni <= 24:
            if small is None:
                small = _load("small_case", _SMALL)
            ap(small(nums, idx, end, W))
            idx = end
            continue
        if big is None:
            big = _load("big_case", _BIG)
        ap(big(nums, idx, end, W))
        idx = end
    oname = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(odir + "/" + oname, "wb") as f:
        f.write(("\n".join(out) + "\n").encode())


main()
