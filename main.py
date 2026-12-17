"""Futoshiki solver: bitmask domains, queue-driven propagation with
hidden singles, and MRV search with a degree tie-break.

Reads a batch of puzzles from the single file in the input directory
(MAKEFUN_INPUT_DIR, default /input) and writes the solved grids to the
matching .out file in the output directory (MAKEFUN_OUTPUT_DIR, default
/output).  When no input file is present it falls back to stdin/stdout so
the brief's sample command works by hand.
"""

import os
import sys

# Per-size caches: peers[i] = cells sharing a row or column with cell i;
# units = the rows and columns, for hidden-single sweeps; cell_units[i] =
# the (row, column) unit indices of cell i.
_LAYOUT = {}
_DIGITS = ("1", "2", "3", "4", "5", "6", "7", "8")
# Lookup tables over domain masks (values 1..8 as bits 0..7).
_LO = tuple((m & -m).bit_length() if m else 0 for m in range(256))
_HI = tuple(m.bit_length() for m in range(256))
_POP = tuple(m.bit_count() for m in range(256))
_ABOVE = tuple(~((1 << v) - 1) for v in range(9))        # values > v
_BELOW = tuple((1 << (v - 1)) - 1 if v else 0 for v in range(9))  # < v


def _layout(n):
    cached = _LAYOUT.get(n)
    if cached is not None:
        return cached
    peers = []
    for r in range(n):
        for c in range(n):
            cells = [r * n + cc for cc in range(n) if cc != c]
            cells += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(cells))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    cell_units = tuple((r, n + c) for r in range(n) for c in range(n))
    cached = (tuple(peers), tuple(units), cell_units)
    _LAYOUT[n] = cached
    return cached


def _propagate(dom, queue, peers, units, greater, smaller, cell_units):
    """Shrink domains in place to a fixed point; False on contradiction.

    A cell whose domain shrank is queued.  Processing a cell removes its
    value from row/column peers when it is decided, and pushes inequality
    bounds through neighbours: if a < b then b must exceed a's smallest
    remaining value and a must stay below b's largest remaining value.
    Once the queue drains, every row and column touched since the last
    sweep is checked for hidden singles (a value that fits in only one
    cell of the unit); any such assignment re-enters the queue.  Units
    untouched since the parent state reached this same fixed point need
    no re-check.
    """
    push = queue.append
    pop = queue.pop
    dirty_flags = bytearray(len(units))
    dirty = []
    for i in queue:
        u, v = cell_units[i]
        if not dirty_flags[u]:
            dirty_flags[u] = 1
            dirty.append(u)
        if not dirty_flags[v]:
            dirty_flags[v] = 1
            dirty.append(v)
    while True:
        while queue:
            i = pop()
            mask = dom[i]
            if mask == 0:
                return False
            if mask & (mask - 1) == 0:
                for p in peers[i]:
                    if dom[p] & mask:
                        dom[p] &= ~mask
                        if dom[p] == 0:
                            return False
                        push(p)
                        u, v = cell_units[p]
                        if not dirty_flags[u]:
                            dirty_flags[u] = 1
                            dirty.append(u)
                        if not dirty_flags[v]:
                            dirty_flags[v] = 1
                            dirty.append(v)
            keep_above = _ABOVE[_LO[mask]]
            for j in greater[i]:
                new = dom[j] & keep_above
                if new != dom[j]:
                    if new == 0:
                        return False
                    dom[j] = new
                    push(j)
                    u, v = cell_units[j]
                    if not dirty_flags[u]:
                        dirty_flags[u] = 1
                        dirty.append(u)
                    if not dirty_flags[v]:
                        dirty_flags[v] = 1
                        dirty.append(v)
            keep_below = _BELOW[_HI[mask]]
            for j in smaller[i]:
                new = dom[j] & keep_below
                if new != dom[j]:
                    if new == 0:
                        return False
                    dom[j] = new
                    push(j)
                    u, v = cell_units[j]
                    if not dirty_flags[u]:
                        dirty_flags[u] = 1
                        dirty.append(u)
                    if not dirty_flags[v]:
                        dirty_flags[v] = 1
                        dirty.append(v)
        assigned = False
        sweep = dirty[:]
        del dirty[:]
        for u in sweep:
            dirty_flags[u] = 0
        for u in sweep:
            unit = units[u]
            once = 0
            twice = 0
            sing = 0
            for i in unit:
                m = dom[i]
                twice |= once & m
                once |= m
                if m & (m - 1) == 0:
                    sing |= m
            hidden = once & ~twice & ~sing
            while hidden:
                bit = hidden & -hidden
                hidden ^= bit
                for i in unit:
                    if dom[i] & bit:
                        if dom[i] != bit:
                            if dom[i] & (dom[i] - 1) == 0:
                                return False
                            dom[i] = bit
                            push(i)
                            assigned = True
                            u2, v2 = cell_units[i]
                            if not dirty_flags[u2]:
                                dirty_flags[u2] = 1
                                dirty.append(u2)
                            if not dirty_flags[v2]:
                                dirty_flags[v2] = 1
                                dirty.append(v2)
                        break
        if not assigned and not dirty:
            return True


def _search(dom, peers, units, greater, smaller, degree, cell_units):
    """Branch on the undecided cell with the fewest remaining values,
    breaking ties toward the cell in the most inequalities."""
    best = -1
    best_count = 99
    best_degree = -1
    best_mask = 0
    for i, mask in enumerate(dom):
        count = _POP[mask]
        if count > 1 and (count < best_count or
                          (count == best_count and degree[i] > best_degree)):
            best = i
            best_count = count
            best_degree = degree[i]
            best_mask = mask
    if best < 0:
        return dom
    mask = best_mask
    while mask:
        bit = mask & -mask
        mask ^= bit
        trial = dom[:]
        trial[best] = bit
        if _propagate(trial, [best], peers, units, greater, smaller,
                      cell_units):
            solved = _search(trial, peers, units, greater, smaller, degree,
                             cell_units)
            if solved is not None:
                return solved
    return None


def _solve_puzzle(n, givens, edge_nums):
    peers, units, cell_units = _layout(n)
    cells = n * n
    dom = [(1 << n) - 1] * cells
    greater = [[] for _ in range(cells)]  # greater[a]: cells b with a < b
    smaller = [[] for _ in range(cells)]  # smaller[b]: cells a with a < b
    degree = [0] * cells
    queued = bytearray(cells)
    queue = []
    for t in range(0, len(edge_nums), 4):
        a = edge_nums[t] * n + edge_nums[t + 1]
        b = edge_nums[t + 2] * n + edge_nums[t + 3]
        greater[a].append(b)
        smaller[b].append(a)
        degree[a] += 1
        degree[b] += 1
        if not queued[a]:
            queued[a] = 1
            queue.append(a)
        if not queued[b]:
            queued[b] = 1
            queue.append(b)
    for i, value in enumerate(givens):
        if value:
            dom[i] = 1 << (value - 1)
            if not queued[i]:
                queued[i] = 1
                queue.append(i)
    if not _propagate(dom, queue, peers, units, greater, smaller,
                      cell_units):
        raise ValueError("puzzle has no solution")
    solved = _search(dom, peers, units, greater, smaller, degree,
                     cell_units)
    if solved is None:
        raise ValueError("puzzle has no solution")
    return [_HI[mask] for mask in solved]


def solve_batch(data):
    """Solve every puzzle in the input bytes; return the output text."""
    nums = list(map(int, data.split()))
    pos = 1
    out_lines = []
    append = out_lines.append
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        cells = n * n
        givens = nums[pos:pos + cells]
        pos += cells
        edge_nums = nums[pos:pos + 4 * k]
        pos += 4 * k
        grid = _solve_puzzle(n, givens, edge_nums)
        for r in range(n):
            append(" ".join(_DIGITS[v - 1] for v in grid[r * n:(r + 1) * n]))
    return "\n".join(out_lines) + "\n"


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in sorted(os.listdir(input_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_batch(data))
        return
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read()
    result = solve_batch(data)
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, name[:-3] + ".out"), "w") as handle:
        handle.write(result)


if __name__ == "__main__":
    main()
