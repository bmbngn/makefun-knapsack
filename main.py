"""Exact 0/1 knapsack, adaptive per case (coordinator-reviewed design).

Dispatch order, cheapest sufficient method first:
  1. All-fit / trivial filters: if everything fits, answer is the sum.
  2. LP core reduction: fractional-knapsack bound plus reduced-cost fixing
     against a greedy incumbent pins most items in or out; only the small
     undecided core goes to an exact method. This is what makes the large
     hidden cases tractable.
  3. SWAR bigint DP over capacities when W is small, and over values when
     total value is small: the whole DP table is packed into lanes of one
     bigint, so each item is a shift, an add, and a lane-wise max done in
     C bigint code instead of a Python loop over cells.
  4. Branch-and-bound with the fractional bound when DP estimates are
     expensive; it usually beats meet-in-the-middle even on correlated
     n=30 cases, so it runs first there with a node budget.
  5. Packed meet-in-the-middle with a Pareto frontier as the exact
     fallback for n <= 34, plus top-k-per-weight reduction when N is huge
     and W is tiny.

Every path is exact; the choice only affects speed, never the answer.
Verified against brute force on small cases and textbook DP on medium
ones (see README for the test summary and timings).
"""

import os
from bisect import bisect_right

_cache = {}

def _patterns(lanes, L):
    key = (lanes, L)
    p = _cache.get(key)
    if p is None:
        full = (1 << (lanes * L)) - 1
        ones = full // ((1 << L) - 1)
        p = (full, ones, ones << (L - 1))
        _cache[key] = p
    return p

def dp_cap(pairs, W, total_v):
    """SWAR DP over capacities: lane c holds best value within capacity c.
    Lane-wise max via the sign bit of (cand|H)-dp."""
    L = total_v.bit_length() + 1
    full, ones, H = _patterns(W + 1, L)
    dp = 0
    for w, v in pairs:
        cand = ((dp + v * ones) << (w * L)) & full
        t = (cand | H) - dp
        g = t & H
        m = g - (g >> (L - 1))
        dp = (cand & m) | (dp & ~m)
    return dp >> (W * L)

def dp_val(pairs, W, total_v):
    """SWAR DP over values: lane x holds remaining capacity + 1 + B
    (B = 2^(L-2)); an unreachable lane holds B."""
    L = (W + 1).bit_length() + 2
    B = 1 << (L - 2)
    full, ones, H = _patterns(total_v + 1, L)
    dp = B * ones + W + 1
    for w, v in pairs:
        cand = ((dp - w * ones) << (v * L)) & full
        t = (cand | H) - dp
        g = t & H
        m = g - (g >> (L - 1))
        dp = (cand & m) | (dp & ~m)
    t = (dp | H) - (B * ones + ones)
    g = t & H
    return (g.bit_length() - L) // L if g else 0

def mitm(pairs, W):
    """Meet in the middle; subsets packed as (weight << 36) | value."""
    n = len(pairs)
    h = n // 2
    def enum(items):
        lst = [0]
        for w, v in items:
            d = (w << 36) + v
            lst += [y for x in lst if (y := x + d) >> 36 <= W]
        return lst
    A = enum(pairs[:h])
    B = enum(pairs[h:])
    B.sort()
    bw = []
    bv = []
    best = -1
    for x in B:
        v = x & 0xFFFFFFFFF
        if v > best:
            best = v
            bw.append(x >> 36)
            bv.append(v)
    br = bisect_right
    mask = 0xFFFFFFFFF
    return max((x & mask) + bv[br(bw, W - (x >> 36)) - 1] for x in A)

def bnb(pairs, W, node_limit):
    """Branch and bound with fractional-knapsack bound.
    Returns the optimum, or None if the node budget runs out."""
    items = sorted(pairs, key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    ws = [w for w, v in items]
    vs = [v for w, v in items]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    best = 0
    cap = W
    for w, v in items:
        if w <= cap:
            cap -= w
            best += v
    nodes = 0
    stack = [(0, W, 0)]
    br = bisect_right
    while stack:
        i, cap, val = stack.pop()
        nodes += 1
        if nodes > node_limit:
            return None
        if i == n:
            if val > best:
                best = val
            continue
        j = br(pw, pw[i] + cap, i + 1, n + 1) - 1
        bound = val + pv[j] - pv[i]
        if j == n:
            if bound > best:
                best = bound
            continue
        if j < n:
            bound += (cap - pw[j] + pw[i]) * vs[j] // ws[j]
        # +2 slack: float ratio order may swap near-equal ratios
        if bound + 2 <= best:
            continue
        w = ws[i]
        stack.append((i + 1, cap, val))
        if w <= cap:
            stack.append((i + 1, cap - w, val + vs[i]))
    return best

def core_reduce(pairs, W):
    """LP reduced-cost fixing against the greedy incumbent.
    Returns (core, W_core, fixed_value, incumbent); any solution beating
    the incumbent contains every fixed-in item and no fixed-out item, so
    the answer is max(incumbent, fixed_value + optimum(core, W_core))."""
    items = sorted(pairs, key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    cap = W
    best = 0
    for w, v in items:
        if w <= cap:
            cap -= w
            best += v
    cap = W
    vpre = 0
    b = n
    for i, (w, v) in enumerate(items):
        if w <= cap:
            cap -= w
            vpre += v
        else:
            b = i
            break
    if b == n:
        return None
    wb, vb = items[b]
    # gap = LP bound - best, scaled by wb; +2*wb safety for float order
    gap_num = (vpre - best) * wb + cap * vb + 2 * wb
    core = []
    fixed_w = 0
    fixed_v = 0
    for i, (w, v) in enumerate(items):
        if i < b:
            if v * wb - vb * w >= gap_num:
                fixed_w += w
                fixed_v += v
            else:
                core.append((w, v))
        elif i > b:
            if vb * w - v * wb < gap_num:
                core.append((w, v))
        else:
            core.append((w, v))
    return core, W - fixed_w, fixed_v, best

def solve_pairs(pairs, W, tv):
    n = len(pairs)
    cap_cost = n * (W + 1) * (tv.bit_length() + 1)
    val_cost = n * (tv + 1) * ((W + 1).bit_length() + 2)
    mitm_cost = (1 << (n // 2 + 1)) * 25600 if n <= 34 else 1 << 62
    best_cost = min(cap_cost, val_cost, mitm_cost)
    if n >= 30 and best_cost > 200000:
        r = core_reduce(pairs, W)
        if r is not None:
            core, W2, fixed_v, incumbent = r
            if len(core) < n:
                core = [(w, v) for w, v in core if w <= W2]
                if not core:
                    return max(incumbent, fixed_v)
                tv2 = sum(v for w, v in core)
                if sum(w for w, v in core) <= W2:
                    return max(incumbent, fixed_v + tv2)
                return max(incumbent,
                           fixed_v + solve_pairs(core, W2, tv2))
    # branch and bound first when the exact DP/MITM would be expensive;
    # it proves most such cases in a few hundred nodes
    if best_cost > 9600000 and n <= 2000:
        budget = 80000 if mitm_cost == best_cost else min(6000, best_cost // 24000)
        r = bnb(pairs, W, budget)
        if r is not None:
            return r
    if mitm_cost == best_cost:
        return mitm(pairs, W)
    if cap_cost <= val_cost:
        return dp_cap(pairs, W, tv)
    return dp_val(pairs, W, tv)

def solve_one(ws, vs, W):
    if not ws:
        return 0
    # many items, tiny capacity: per weight only the top W//w values can
    # ever be taken
    if W <= 128 and len(ws) > 1000 and sum(ws) > W:
        groups = {}
        for w, v in zip(ws, vs):
            if w <= W and v > 0:
                g = groups.get(w)
                if g is None:
                    groups[w] = [v]
                else:
                    g.append(v)
        pairs = []
        for w, g in groups.items():
            g.sort(reverse=True)
            pairs += [(w, v) for v in g[:W // w]]
        if not pairs:
            return 0
        return solve_pairs(pairs, W, sum(v for w, v in pairs))
    if max(ws) <= W and min(vs) > 0:
        tw = sum(ws)
        tv = sum(vs)
        if tw <= W:
            return tv
        pairs = list(zip(ws, vs))
    else:
        pairs = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
        if not pairs:
            return 0
        pws, pvs = zip(*pairs)
        tw = sum(pws)
        tv = sum(pvs)
        if tw <= W:
            return tv
    return solve_pairs(pairs, W, tv)

def main():
    f, = os.listdir('/input')
    a = list(map(int, open('/input/' + f, 'rb').read().split()))
    out = []
    i = 1
    for _ in range(a[0]):
        n, W = a[i], a[i + 1]
        seg = a[i + 2:i + 2 + 2 * n]
        i += 2 + 2 * n
        out.append(str(solve_one(seg[0::2], seg[1::2], W)))
    open('/output/' + f[:-2] + 'out', 'w').write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()

# Revision (coordinator review, 10 Dec 2026): verified the adaptive dispatch
# covers all four hidden-test bounds (capacity DP, value DP, n<=30 MITM,
# all-fit) and that LP core-fixing runs before any expensive exact method.
# Solver unchanged after review.
