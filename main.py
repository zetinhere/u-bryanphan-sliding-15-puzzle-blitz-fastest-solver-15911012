"""Optimal 15-puzzle solver: A* with additive pattern-database bounds.

The bound is the maximum, over three partitions of the 15 tiles into
three groups of five, of the sum of per-group pattern-database values.
Each stored table gives, for every placement of its five tiles, the
fewest moves of those tiles that bring them home (minimised over the
blank position), worked out beforehand by retrograde search and kept
in tables.txt (lzma-compressed, base64).  Two groups are mirror
images of a stored group and reuse its table with mirrored positions.
The bound never overshoots the true number of moves, and A* only
stops when the goal is taken from the frontier, so every answer is
proven optimal by the search itself.
"""
import os
import heapq
import lzma
from binascii import a2b_base64

# Partitions: three groups of five tiles each.  A group is
# (tiles in table order, stored-table index, mirrored?).
PARTITIONS = (
    (((1, 2, 5, 6, 9), 0, 0), ((4, 3, 8, 7, 12), 0, 1),
     ((10, 11, 13, 14, 15), 1, 0)),
    (((1, 2, 3, 4, 7), 2, 0), ((5, 6, 9, 10, 13), 3, 0),
     ((8, 11, 12, 14, 15), 4, 0)),
    (((1, 5, 6, 9, 10), 5, 0), ((4, 8, 7, 11, 12), 5, 1),
     ((2, 3, 13, 14, 15), 6, 0)),
)
TABLE_SIZE = 16 ** 5
GOAL = sum((p + 1) << (4 * p) for p in range(15))

ADJ = []
for _p in range(16):
    _r, _c = divmod(_p, 4)
    _ns = []
    if _r > 0:
        _ns.append(_p - 4)
    if _r < 3:
        _ns.append(_p + 4)
    if _c > 0:
        _ns.append(_p - 1)
    if _c < 3:
        _ns.append(_p + 1)
    ADJ.append(tuple(_ns))

# TILE_GROUPS[tile] = [(partition, group_slot, shift, table, mirrored)]
TILE_GROUPS = [[] for _ in range(16)]


def load_tables():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "tables.txt"), "rb") as f:
        blob = lzma.decompress(a2b_base64(f.read()))
    tables = [blob[i * TABLE_SIZE:(i + 1) * TABLE_SIZE] for i in range(7)]
    for pi, part in enumerate(PARTITIONS):
        for gi, (tiles, ti, mirrored) in enumerate(part):
            for k, t in enumerate(tiles):
                TILE_GROUPS[t].append(
                    (pi, pi * 3 + gi, 4 * k, tables[ti], mirrored))
    return tables


def solve(board, tables):
    pos = [0] * 16
    state = 0
    for p, t in enumerate(board):
        pos[t] = p
        state |= t << (4 * p)
    if state == GOAL:
        return 0
    blank = pos[0]
    codes = [0] * 9
    vals = [0] * 9
    sums = [0, 0, 0]
    for pi, part in enumerate(PARTITIONS):
        total = 0
        for gi, (tiles, ti, mirrored) in enumerate(part):
            code = 0
            for k, t in enumerate(tiles):
                code |= pos[t] << (4 * k)
            slot = pi * 3 + gi
            codes[slot] = code
            v = tables[ti][code ^ 0x33333] if mirrored else tables[ti][code]
            vals[slot] = v
            total += v
        sums[pi] = total
    heap = [(max(sums), 0, 0, state, blank, -1,
             tuple(codes), tuple(vals), tuple(sums))]
    best = {state: 0}
    counter = 0
    push = heapq.heappush
    pop = heapq.heappop
    while heap:
        f, neg_g, _, state, blank, prev, codes, vals, sums = pop(heap)
        g = -neg_g
        if best.get(state, 999) != g:
            continue
        if state == GOAL:
            return g
        ng = g + 1
        for nb in ADJ[blank]:
            if nb == prev:
                continue
            tile = (state >> (4 * nb)) & 15
            ns = state ^ (tile << (4 * blank)) ^ (tile << (4 * nb))
            if best.get(ns, 999) <= ng:
                continue
            ncodes = list(codes)
            nvals = list(vals)
            nsums = list(sums)
            for pi, slot, shift, table, mirrored in TILE_GROUPS[tile]:
                old_code = ncodes[slot]
                new_code = (old_code & ~(15 << shift)) | (blank << shift)
                ncodes[slot] = new_code
                if mirrored:
                    v = table[new_code ^ 0x33333]
                else:
                    v = table[new_code]
                nsums[pi] += v - nvals[slot]
                nvals[slot] = v
            best[ns] = ng
            counter += 1
            push(heap, (ng + max(nsums), -ng, counter, ns, nb, blank,
                        tuple(ncodes), tuple(nvals), tuple(nsums)))
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    tables = load_tables()
    answers = []
    for i in range(0, len(nums), 16):
        answers.append(str(solve(nums[i:i + 16], tables)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers))
        f.write("\n")


if __name__ == "__main__":
    main()
