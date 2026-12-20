"""Futoshiki solver.

Reads a batch of Futoshiki puzzles and writes one solution grid per puzzle.

Input format: first integer T (number of puzzles). Each puzzle is
``N K``, then N rows of N integers (0 = empty, 1..N = given), then K lines
``r1 c1 r2 c2`` (0-indexed) meaning grid[r1][c1] < grid[r2][c2].
Output: for each puzzle, N lines of space-separated values.

If /input contains *.in files, each is solved into /output/<id>.out;
otherwise the batch is read from stdin and written to stdout.

Algorithm: bitmask candidate domains (one small int per cell) with
  * singleton propagation across row/column peers,
  * inequality bound propagation (a < b prunes a >= max(b), b <= min(a),
    applied one-directionally from whichever endpoint just shrank),
  * hidden singles, rescanning only rows/columns whose cells changed
    since the last scan (dirty-unit tracking),
  * MRV branching (smallest domain, tie-break by inequality degree),
    trying values middle-out from the domain's [min, max] range,
    which suits inequality-heavy grids.
State is copied per branch (a short list of ints), so there is no trail
bookkeeping in the hot loop.
"""

import os
import sys

# Lookup tables for domain masks (bits 0..7 stand for values 1..8).
POP = [bin(i).count("1") for i in range(256)]            # domain size
LO = [(i & -i).bit_length() - 1 if i else 0 for i in range(256)]  # min value-1
HI = [i.bit_length() - 1 if i else 0 for i in range(256)]         # max value-1
KEEP_GT_MIN = [((~((1 << (LO[d] + 1)) - 1)) & 255) if d else 255
               for d in range(256)]  # bits strictly above min(d)
KEEP_LT_MAX = [((1 << HI[d]) - 1) if d else 0
               for d in range(256)]  # bits strictly below max(d)
# Value indices ordered middle-out for each possible doubled centre 0..14.
VAL_ORDER = [tuple(sorted(range(8), key=lambda v, c2=c2: abs(2 * v - c2)))
             for c2 in range(15)]
_ORDER_CACHE = {}

_STRUCT = {}


def _struct(n):
    """Peers, row/column units and per-cell unit masks for size n (cached)."""
    got = _STRUCT.get(n)
    if got is not None:
        return got
    peers = []
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + k for k in range(n) if k != c] +
                [k * n + c for k in range(n) if k != r]))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(n * n)]
    got = (peers, units, unit_mask)
    _STRUCT[n] = got
    return got


def solve_one(n, grid, ineq):
    """Return the solution as a flat list of n*n values, or None."""
    peers, units, unit_mask = _struct(n)
    m = n * n
    greater = [[] for _ in range(m)]   # greater[i]: cells that must exceed i
    lesser = [[] for _ in range(m)]    # lesser[i]: cells that must be below i
    deg = [0] * m
    for a, b in ineq:
        greater[a].append(b)
        lesser[b].append(a)
        deg[a] += 1
        deg[b] += 1
    order = sorted(range(m), key=deg.__getitem__, reverse=True)

    dom = [(1 << n) - 1] * m
    for i in range(m):
        if grid[i]:
            dom[i] = 1 << (grid[i] - 1)
    # Stack order: givens are popped (and fired) first, then high-degree cells.
    queue = [i for i in reversed(order) if not grid[i]]
    queue += [i for i in range(m) if grid[i]]

    pop, lo_t, hi_t = POP, LO, HI
    keep_gt, keep_lt = KEEP_GT_MIN, KEEP_LT_MAX

    def propagate(dom, fired, queue, dirty):
        """Apply singleton + inequality-bound propagation in place.

        ``fired`` is a bitmask of singleton cells whose value has already
        been removed from their peers. ``dirty`` accumulates the mask of
        rows/columns containing a cell that shrank. Returns
        (ok, fired, dirty). A cell is re-queued whenever its min/max may
        have moved or it became a singleton, which is exactly when its
        outgoing inequality bounds can tighten further.
        """
        while queue:
            i = queue.pop()
            d = dom[i]
            if d == 0:
                return False, fired, dirty
            keep = keep_gt[d]
            for j in greater[i]:
                dj = dom[j]
                nd = dj & keep
                if nd != dj:
                    if nd == 0:
                        return False, fired, dirty
                    dom[j] = nd
                    queue.append(j)
                    dirty |= unit_mask[j]
            keep = keep_lt[d]
            for j in lesser[i]:
                dj = dom[j]
                nd = dj & keep
                if nd != dj:
                    if nd == 0:
                        return False, fired, dirty
                    dom[j] = nd
                    queue.append(j)
                    dirty |= unit_mask[j]
            if d & (d - 1) == 0 and not (fired >> i) & 1:
                fired |= 1 << i
                below = d - 1
                v = lo_t[d]
                for p in peers[i]:
                    dp = dom[p]
                    if dp & d:
                        if dp == d:
                            return False, fired, dirty
                        nd = dp & ~d
                        dom[p] = nd
                        dirty |= unit_mask[p]
                        if nd & (nd - 1) == 0 or dp & below == 0 \
                                or dp >> (v + 1) == 0:
                            queue.append(p)
        return True, fired, dirty

    def hidden_singles(dom, dirty):
        """Assign hidden singles in dirty rows/columns.

        Returns (queue, new_dirty), or (None, 0) on contradiction.
        """
        queue = []
        new_dirty = 0
        for ui, unit in enumerate(units):
            if not (dirty >> ui) & 1:
                continue
            once = twice = singles = 0
            for i in unit:
                d = dom[i]
                twice |= once & d
                once |= d
                if d & (d - 1) == 0:
                    singles |= d
            hid = once & ~twice & ~singles
            if hid:
                for i in unit:
                    inter = dom[i] & hid
                    if inter and dom[i] != inter:
                        if inter & (inter - 1):
                            return None, 0
                        dom[i] = inter
                        queue.append(i)
                        new_dirty |= unit_mask[i]
        return queue, new_dirty

    def search(dom, fired, dirty):
        while True:
            best = -1
            best_c = 99
            best_deg = -1
            # Scan in inequality-degree order: the first domain of size 2
            # found is already a high-degree cell, so stop there instead
            # of scanning every cell for a marginally better tie-break.
            for i in order:
                c = pop[dom[i]]
                if c > 1 and (c < best_c or (c == best_c and deg[i] > best_deg)):
                    best, best_c, best_deg = i, c, deg[i]
                    if c == 2:
                        break
            if best < 0:
                return [hi_t[dom[i]] + 1 for i in range(m)]
            queue, new_dirty = hidden_singles(dom, dirty)
            if queue is None:
                return None
            if queue:
                ok, fired, dirty = propagate(dom, fired, queue, new_dirty)
                if not ok:
                    return None
                continue
            break
        d = dom[best]
        key = (d << 4) + lo_t[d] + hi_t[d]
        bits = _ORDER_CACHE.get(key)
        if bits is None:
            bits = tuple(1 << v for v in VAL_ORDER[lo_t[d] + hi_t[d]]
                         if d >> v & 1)
            _ORDER_CACHE[key] = bits
        for bit in bits:
            nd = dom.copy()
            nd[best] = bit
            ok, nf, ndirty = propagate(nd, fired, [best], unit_mask[best])
            if ok:
                res = search(nd, nf, ndirty)
                if res is not None:
                    return res
        return None

    ok, fired, dirty = propagate(dom, 0, queue, (1 << (2 * n)) - 1)
    if not ok:
        return None
    return search(dom, fired, dirty)


def solve_batch(data):
    """Solve a whole batch given as bytes; return the output text."""
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    t = ints[0]
    pos = 1
    out = []
    for _ in range(t):
        n, k = ints[pos], ints[pos + 1]
        pos += 2
        grid = ints[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = ints[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        sol = solve_one(n, grid, ineq) or grid
        for r in range(n):
            out.append(" ".join(map(str, sol[r * n:(r + 1) * n])))
    return "\n".join(out) + "\n"


def main():
    try:
        files = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    except OSError:
        files = []
    if files:
        os.makedirs("/output", exist_ok=True)
        for name in files:
            with open(os.path.join("/input", name), "rb") as fh:
                result = solve_batch(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
