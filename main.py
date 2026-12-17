"""Futoshiki Blitz solver.

Bitmask cell domains with queue-driven propagation: a singleton value is
removed from its row/column peers, every inequality trims both endpoints'
bounds (the smaller cell below the larger cell's maximum, the larger cell
above the smaller cell's minimum), and hidden singles in each row/column
are assigned. Only units containing a changed cell are rescanned. Branching
picks the minimum-remaining-values cell (ties by inequality degree) and
tries values largest first. Static longest-chain bounds from the
inequality DAG seed the initial domains.
"""
import os
import sys

_TABLES = {}
_DIGITS = ("0", "1", "2", "3", "4", "5", "6", "7", "8")


def tables(n):
    t = _TABLES.get(n)
    if t is not None:
        return t
    m = n * n
    peers = []
    for i in range(m):
        r, c = divmod(i, n)
        ps = [r * n + cc for cc in range(n) if cc != c]
        ps += [rr * n + c for rr in range(n) if rr != r]
        peers.append(tuple(ps))
    units = []
    for r in range(n):
        units.append(tuple(r * n + c for c in range(n)))
    for c in range(n):
        units.append(tuple(r * n + c for r in range(n)))
    row_of = tuple(i // n for i in range(m))
    col_of = tuple(n + i % n for i in range(m))
    full = (1 << n) - 1
    gt_keep = tuple(full & (full << k) for k in range(n + 2))
    lt_keep = tuple((1 << (k - 1)) - 1 if k >= 1 else 0 for k in range(n + 2))
    t = (tuple(peers), tuple(units), row_of, col_of, gt_keep, lt_keep)
    _TABLES[n] = t
    return t


def solve(n, givens, ineqs):
    m = n * n
    full = (1 << n) - 1
    peers, units, row_of, col_of, gt_keep, lt_keep = tables(n)
    succ = [[] for _ in range(m)]
    pred = [[] for _ in range(m)]
    seen_edge = set()
    for a, b in ineqs:
        if (a, b) in seen_edge:
            continue
        seen_edge.add((a, b))
        succ[a].append(b)
        pred[b].append(a)
    # Longest inequality chains give static per-cell value bounds.
    lo = [0] * m
    hi = [0] * m
    order = []
    state = [0] * m

    def visit(i):
        state[i] = 1
        for j in succ[i]:
            if state[j] == 0:
                visit(j)
            if lo[j] < lo[i] + 1:
                lo[j] = lo[i] + 1
        state[i] = 2
        order.append(i)

    for i in range(m):
        if state[i] == 0 and succ[i]:
            visit(i)
    for i in order:
        for j in succ[i]:
            if hi[i] < hi[j] + 1:
                hi[i] = hi[j] + 1
    dom0 = [0] * m
    init_stack = []
    for i in range(m):
        g = givens[i]
        if g:
            dom0[i] = 1 << (g - 1)
            init_stack.append(i)
        else:
            dom0[i] = full & ~((1 << lo[i]) - 1) & ((1 << (n - hi[i])) - 1)
            if succ[i] or pred[i]:
                init_stack.append(i)
    degree = [len(succ[i]) + len(pred[i]) for i in range(m)]

    def propagate(dom, stack, all_units):
        changed = list(stack)
        stack_append = stack.append
        changed_append = changed.append
        while True:
            while stack:
                i = stack.pop()
                d = dom[i]
                if d == 0:
                    return False
                if d & (d - 1) == 0:
                    for p in peers[i]:
                        dp = dom[p]
                        if dp & d:
                            nd = dp & ~d
                            if nd == 0:
                                return False
                            dom[p] = nd
                            stack_append(p)
                            changed_append(p)
                if succ[i]:
                    keep = gt_keep[(d & -d).bit_length()]
                    for b in succ[i]:
                        db = dom[b]
                        nb = db & keep
                        if nb != db:
                            if nb == 0:
                                return False
                            dom[b] = nb
                            stack_append(b)
                            changed_append(b)
                        na = dom[i] & lt_keep[dom[b].bit_length()]
                        if na != dom[i]:
                            if na == 0:
                                return False
                            dom[i] = na
                            d = na
                            stack_append(i)
                            changed_append(i)
                if pred[i]:
                    keep = lt_keep[d.bit_length()]
                    for a in pred[i]:
                        da = dom[a]
                        na = da & keep
                        if na != da:
                            if na == 0:
                                return False
                            dom[a] = na
                            stack_append(a)
                            changed_append(a)
                        nb = dom[i] & gt_keep[(dom[a] & -dom[a]).bit_length()]
                        if nb != dom[i]:
                            if nb == 0:
                                return False
                            dom[i] = nb
                            d = nb
                            stack_append(i)
                            changed_append(i)
            if all_units:
                scan = range(2 * n)
                all_units = False
            elif changed:
                seen_u = bytearray(2 * n)
                scan = []
                for i in changed:
                    u = row_of[i]
                    if not seen_u[u]:
                        seen_u[u] = 1
                        scan.append(u)
                    u = col_of[i]
                    if not seen_u[u]:
                        seen_u[u] = 1
                        scan.append(u)
            else:
                return True
            changed = []
            changed_append = changed.append
            any_assign = False
            for u in scan:
                unit = units[u]
                once = 0
                twice = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                if once != full:
                    return False
                singles = once & ~twice
                if singles:
                    for i in unit:
                        d = dom[i]
                        hit = d & singles
                        if hit and d != hit:
                            if hit & (hit - 1):
                                return False
                            dom[i] = hit
                            stack_append(i)
                            changed_append(i)
                            any_assign = True
            if not any_assign and not stack:
                return True

    def search(dom):
        best = -1
        best_key = 999
        for i, d in enumerate(dom):
            c = d.bit_count()
            if c > 1:
                key = c * 16 - degree[i]
                if key < best_key:
                    best_key = key
                    best = i
        if best < 0:
            return [dom[i].bit_length() for i in range(m)]
        d = dom[best]
        while d:
            bit = 1 << (d.bit_length() - 1)
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best], False):
                sol = search(nd)
                if sol is not None:
                    return sol
        return None

    if propagate(dom0, init_stack, True):
        return search(dom0)
    return None


def run(data):
    nums = list(map(int, data.split()))
    pos = 1
    lines = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, givens, ineqs)
        for r in range(n):
            lines.append(" ".join(map(_DIGITS.__getitem__, sol[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n"


def main():
    names = []
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out = run(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
