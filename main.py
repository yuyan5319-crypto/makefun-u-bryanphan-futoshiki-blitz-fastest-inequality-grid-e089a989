"""Futoshiki Blitz solver.

Bitmask domains with queue-driven propagation:
  - a singleton cell removes its value from its row and column peers;
  - an inequality a < b trims a below b's largest possible value and
    b above a's smallest possible value, through empty cells too;
  - initial domains are trimmed by the longest inequality chains
    ending / starting at each cell.
When propagation stalls, hidden singles are applied to just the rows
and columns whose cells changed since their last scan,
then search branches on the cell with the fewest remaining values
(ties broken by static degree), copying the domain list.
"""

import os
import sys

# Tables over masks with bits 1..8 (bit v set means value v is possible).
POP = [bin(i).count("1") for i in range(512)]
MINV = [0] * 512
MAXV = [0] * 512
for _m in range(1, 512):
    MINV[_m] = (_m & -_m).bit_length() - 1
    MAXV[_m] = _m.bit_length() - 1

_STRUCT = {}


def structure(n):
    """Peers and units for an n x n grid, cached per size."""
    st = _STRUCT.get(n)
    if st is None:
        peers = []
        for r in range(n):
            for c in range(n):
                p = [r * n + cc for cc in range(n) if cc != c]
                p += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(p))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        st = (tuple(peers), tuple(units))
        _STRUCT[n] = st
    return st


def solve(n, grid, ineqs):
    """grid: list of n*n ints (0 = empty). ineqs: list of (a, b), a < b.
    Returns the solved list of n*n ints."""
    nn = n * n
    full = (1 << (n + 1)) - 2
    peers, units = structure(n)

    less = [[] for _ in range(nn)]    # less[a] = cells that must exceed a
    greater = [[] for _ in range(nn)]  # greater[b] = cells below b
    for a, b in ineqs:
        less[a].append(b)
        greater[b].append(a)
    degree = [len(less[i]) + len(greater[i]) for i in range(nn)]
    unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(nn)]
    all_units = (1 << (2 * n)) - 1

    # Longest inequality chains: lo[i] = 1 + longest chain below i,
    # hi[i] = n - longest chain above i. Kahn topological order.
    lo = [1] * nn
    hi = [n] * nn
    indeg = [len(greater[i]) for i in range(nn)]
    stack = [i for i in range(nn) if indeg[i] == 0]
    order = []
    while stack:
        x = stack.pop()
        order.append(x)
        for y in less[x]:
            if lo[y] < lo[x] + 1:
                lo[y] = lo[x] + 1
            indeg[y] -= 1
            if indeg[y] == 0:
                stack.append(y)
    if len(order) == nn:  # acyclic, as every valid puzzle is
        for x in reversed(order):
            for y in greater[x]:
                if hi[y] > hi[x] - 1:
                    hi[y] = hi[x] - 1
    else:
        lo = [1] * nn
        hi = [n] * nn

    dom0 = []
    for i in range(nn):
        g = grid[i]
        if g:
            dom0.append(1 << g)
        else:
            dom0.append(full & ((1 << (hi[i] + 1)) - 2) & ~((1 << lo[i]) - 2))

    pop = POP
    minv = MINV
    maxv = MAXV

    def propagate(dom, queue, dirty):
        """Drain queue of cells whose domain just shrank. False on clash."""
        inq = bytearray(nn)
        for q in queue:
            inq[q] = 1
        while queue:
            x = queue.pop()
            inq[x] = 0
            dx = dom[x]
            if dx == 0:
                return False
            if dx & (dx - 1) == 0:  # singleton: clear peers
                ndx = ~dx
                for p in peers[x]:
                    dp = dom[p]
                    if dp & dx:
                        ndp = dp & ndx
                        if ndp == 0:
                            return False
                        dom[p] = ndp
                        dirty[0] |= unit_mask[p]
                        if not inq[p] and (minv[ndp] != minv[dp] or maxv[ndp] != maxv[dp]):
                            inq[p] = 1
                            queue.append(p)
            # x < y  =>  y >= min(x) + 1
            above = ~((1 << (minv[dx] + 1)) - 1)
            for y in less[x]:
                dy = dom[y]
                if dy & ~above:
                    ndy = dy & above
                    if ndy == 0:
                        return False
                    dom[y] = ndy
                    dirty[0] |= unit_mask[y]
                    if not inq[y] and (minv[ndy] != minv[dy] or maxv[ndy] != maxv[dy]):
                        inq[y] = 1
                        queue.append(y)
            # y < x  =>  y <= max(x) - 1
            below = (1 << maxv[dx]) - 2
            for y in greater[x]:
                dy = dom[y]
                if dy & ~below:
                    ndy = dy & below
                    if ndy == 0:
                        return False
                    dom[y] = ndy
                    dirty[0] |= unit_mask[y]
                    if not inq[y] and (minv[ndy] != minv[dy] or maxv[ndy] != maxv[dy]):
                        inq[y] = 1
                        queue.append(y)
        return True

    def hidden_singles(dom, dirty_mask):
        """Assign values that fit in only one cell of a row/column.
        Returns list of newly assigned cells, or None on clash."""
        assigned = []
        for ui, unit in enumerate(units):
            if not (dirty_mask >> ui) & 1:
                continue
            once = 0
            twice = 0
            for cell in unit:
                m = dom[cell]
                twice |= once & m
                once |= m
            if once != full:
                return None  # some value fits nowhere in this unit
            hidden = once & ~twice
            while hidden:
                bit = hidden & -hidden
                hidden ^= bit
                for cell in unit:
                    if dom[cell] & bit:
                        if dom[cell] != bit:
                            dom[cell] = bit
                            assigned.append(cell)
                        break
        return assigned

    sys.setrecursionlimit(10000)

    def search(dom, queue, dirty_mask):
        while True:
            dirty = [dirty_mask]
            if not propagate(dom, queue, dirty):
                return None
            queue = hidden_singles(dom, dirty[0])
            if queue is None:
                return None
            if not queue:
                break
            dirty_mask = 0
            for cell in queue:
                dirty_mask |= unit_mask[cell]
        # Pick the open cell with fewest values, highest degree on ties.
        best = -1
        best_key = 1 << 30
        for i in range(nn):
            c = pop[dom[i]]
            if c > 1:
                key = c * 64 - degree[i]
                if key < best_key:
                    best_key = key
                    best = i
                    if c == 2 and degree[i] >= 6:
                        pass  # keep scanning; a better tie may exist
        if best < 0:
            return dom
        m = dom[best]
        while m:
            bit = m & -m
            m ^= bit
            child = dom[:]
            child[best] = bit
            got = search(child, [best], unit_mask[best])
            if got is not None:
                return got
        return None

    solved = search(dom0, list(range(nn)), all_units)
    return [maxv[d] for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        grid = nums[pos:pos + nn]
        pos += nn
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, grid, ineqs)
        for r in range(n):
            out_lines.append(" ".join(map(str, sol[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for f in os.listdir(in_dir):
            if f.endswith(".in"):
                name = f
                break
    except OSError:
        name = None
    if name is None:
        # Hand-run fallback: read the batch from stdin, print the grids.
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(run(data))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = run(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
