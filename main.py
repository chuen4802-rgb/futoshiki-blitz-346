"""Futoshiki solver: bitmask domains, queue-driven propagation, MRV search.

Propagation combines three deductions to a fixed point:
  * a settled cell removes its value from every row/column peer;
  * an inequality a < b trims a to values below b's largest remaining
    value and b to values above a's smallest remaining value (this is
    full arc consistency for "<", and chaining it through empty cells
    carries bounds along inequality chains);
  * hidden singles: in any row/column touched since the last check, a
    value that fits in exactly one cell is placed there, and a value
    that fits nowhere is a contradiction.
Search then branches on the unsettled cell with the fewest remaining
values (ties broken by inequality degree), copying the domain list.
Longest inequality chains also seed each cell's initial bounds.
"""

import os
import sys

# Domain-mask tables (masks hold values 1..8 as bits 0..7):
# largest value, population count, values below the largest, and
# values above the smallest.
_MAXV = [d.bit_length() for d in range(256)]
_POP = [d.bit_count() for d in range(256)]
_BELOW = [((1 << (d.bit_length() - 1)) - 1) if d else 0 for d in range(256)]
_ABOVE = [(0xFF & ~((1 << (d & -d).bit_length()) - 1)) if d else 0
          for d in range(256)]

# Per-size structure shared by every puzzle of that size:
# (peers, units, unit_mask). Peers share a row or column; units are
# the rows then the columns, for hidden singles; unit_mask[i] has
# the bits of i's row unit and column unit.
_TEMPLATES = {}


def _template(n):
    got = _TEMPLATES.get(n)
    if got is not None:
        return got
    m = n * n
    peers = []
    for i in range(m):
        r, c = divmod(i, n)
        row0 = r * n
        ps = [row0 + j for j in range(n) if j != c]
        ps += [j * n + c for j in range(n) if j != r]
        peers.append(tuple(ps))
    units = []
    for r in range(n):
        units.append(tuple(range(r * n, r * n + n)))
    for c in range(n):
        units.append(tuple(range(c, m, n)))
    unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(m)]
    got = (peers, units, unit_mask)
    _TEMPLATES[n] = got
    return got


def solve_puzzle(n, grid, edges):
    """grid: list of n*n ints (0 = empty). edges: list of (a, b), a < b.
    Returns the solved list of n*n ints."""
    m = n * n
    full = (1 << n) - 1
    peers, units, unit_mask = _template(n)
    MAXV = _MAXV
    BELOW = _BELOW
    ABOVE = _ABOVE
    POP = _POP

    smaller = [[] for _ in range(m)]  # cells that must be < i
    larger = [[] for _ in range(m)]   # cells that must be > i
    for a, b in edges:
        larger[a].append(b)
        smaller[b].append(a)
    smaller = [tuple(x) for x in smaller]
    larger = [tuple(x) for x in larger]
    degree = [len(smaller[i]) + len(larger[i]) for i in range(m)]

    # Initial bounds from longest inequality chains:
    # lo[i] = 1 + longest chain of "<" ending at i, hi likewise.
    lo = [1] * m
    hi = [n] * m
    for _ in range(n):
        changed = False
        for a, b in edges:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    dom0 = []
    for i in range(m):
        g = grid[i]
        if g:
            dom0.append(1 << (g - 1))
        else:
            dom0.append(full & ~((1 << (lo[i] - 1)) - 1)
                        & ((1 << hi[i]) - 1))

    # Propagation work items carry what changed about a cell, so only
    # the deductions that change can trigger are run: 1 = became a
    # single value, 2 = largest value dropped, 4 = smallest rose.
    # Losing only a middle value triggers nothing but a hidden-single
    # recheck of the cell's row and column.
    def propagate(dom, seeds):
        """Run deductions to a fixed point. dom is mutated.
        seeds holds (cell, change-flags) pairs. Returns False on
        contradiction."""
        pending = bytearray(m)
        stack = []
        for i, flags in seeds:
            if pending[i]:
                pending[i] |= flags
            else:
                pending[i] = flags
                stack.append(i)
        dirty = 0  # bitmask of units needing a hidden-single check
        while True:
            while stack:
                i = stack.pop()
                flags = pending[i]
                pending[i] = 0
                d = dom[i]
                if not d:
                    return False
                dirty |= unit_mask[i]
                if flags & 1 and d & (d - 1) == 0:
                    # Settled: value leaves row and column.
                    nd = ~d
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            if pd == d:
                                return False
                            npd = pd & nd
                            if not npd:
                                return False
                            dom[p] = npd
                            dirty |= unit_mask[p]
                            f = 0
                            if npd & (npd - 1) == 0:
                                f |= 1
                            if MAXV[npd] < MAXV[pd]:
                                f |= 2
                            if (npd & -npd) > (pd & -pd):
                                f |= 4
                            if f:
                                if pending[p]:
                                    pending[p] |= f
                                else:
                                    pending[p] = f
                                    stack.append(p)
                if flags & 2:
                    # Each smaller cell must stay below max(i).
                    keep = BELOW[d]
                    for p in smaller[i]:
                        pd = dom[p]
                        npd = pd & keep
                        if npd != pd:
                            if not npd:
                                return False
                            dom[p] = npd
                            dirty |= unit_mask[p]
                            f = 2  # its largest value certainly dropped
                            if npd & (npd - 1) == 0:
                                f |= 1
                            if (npd & -npd) > (pd & -pd):
                                f |= 4
                            if pending[p]:
                                pending[p] |= f
                            else:
                                pending[p] = f
                                stack.append(p)
                if flags & 4:
                    # Each larger cell must stay above min(i).
                    keep = full & ABOVE[d]
                    for p in larger[i]:
                        pd = dom[p]
                        npd = pd & keep
                        if npd != pd:
                            if not npd:
                                return False
                            dom[p] = npd
                            dirty |= unit_mask[p]
                            f = 4  # its smallest value certainly rose
                            if npd & (npd - 1) == 0:
                                f |= 1
                            if MAXV[npd] < MAXV[pd]:
                                f |= 2
                            if pending[p]:
                                pending[p] |= f
                            else:
                                pending[p] = f
                                stack.append(p)
            if not dirty:
                return True
            # Hidden singles in every unit touched since last check.
            check = dirty
            dirty = 0
            while check:
                bit = check & -check
                check ^= bit
                cells = units[bit.bit_length() - 1]
                once = 0
                twice = 0
                for i in cells:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                if once != full:
                    return False  # some value has no home in this unit
                hidden = once & ~twice
                while hidden:
                    hb = hidden & -hidden
                    hidden ^= hb
                    for i in cells:
                        if dom[i] & hb:
                            if dom[i] != hb:
                                dom[i] = hb
                                if pending[i]:
                                    pending[i] |= 7
                                else:
                                    pending[i] = 7
                                    stack.append(i)
                            break
            if not stack:
                return True

    def search(dom):
        # Branch on the unsettled cell with fewest values left.
        best = -1
        best_cnt = n + 1
        best_deg = -1
        for i in range(m):
            d = dom[i]
            cnt = POP[d]
            if cnt > 1 and (cnt < best_cnt
                            or (cnt == best_cnt and degree[i] > best_deg)):
                best = i
                best_cnt = cnt
                best_deg = degree[i]
                if cnt == 2 and degree[i] >= 4:
                    break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [(best, 7)]):
                got = search(nd)
                if got is not None:
                    return got
        return None

    if not propagate(dom0, [(i, 7) for i in range(m)]):
        return grid  # unsatisfiable input should not occur
    solved = search(dom0)
    if solved is None:
        return grid
    return [MAXV[d] for d in solved]


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out_lines = []
    digits = "12345678"
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        grid = nums[pos:pos + m]
        pos += m
        edges = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            edges.append((r1 * n + c1, r2 * n + c2))
        solved = solve_puzzle(n, grid, edges)
        for r in range(n):
            row = solved[r * n:r * n + n]
            out_lines.append(" ".join(digits[v - 1] for v in row))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # Local use: read the batch from stdin, write grids to stdout.
        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    result = solve_batch(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
        f.write(result)


if __name__ == "__main__":
    main()
