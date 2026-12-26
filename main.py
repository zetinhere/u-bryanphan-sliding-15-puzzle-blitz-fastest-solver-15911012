"""Optimal 15-puzzle solver: A* with additive pattern-database bounds.

The bound is the maximum, over two partitions of the 15 tiles into
three groups of five, of the sum of per-group pattern-database
values.  Each group's value is the fewest moves of its five tiles
that bring them home, given the blank position, worked out
beforehand by retrograde search.  It is stored as a residual over
the group's Manhattan distance: a base residual minimised over the
blank position (one byte per placement of the five tiles) plus a
single correction bit per placement-and-blank saying whether the
actual blank position costs two moves more than that minimum.
Tables live in tables.txt (lzma-compressed, base64); one group is
the mirror image of a stored group and reuses its table with
mirrored positions.  The bound never overshoots the true number of
moves, and A* stops only when the goal is taken from the frontier,
so every answer is proven optimal by the search itself.
"""
import os
import lzma
from binascii import a2b_base64

# Partitions: three groups of five tiles each.  A group is
# (tiles in table order, stored-table index, mirrored?).
PARTITIONS = (
    (((1, 2, 5, 6, 9), 0, 0), ((4, 3, 8, 7, 12), 0, 1),
     ((10, 11, 13, 14, 15), 1, 0)),
    (((1, 2, 3, 4, 7), 2, 0), ((5, 6, 9, 10, 13), 3, 0),
     ((8, 11, 12, 14, 15), 4, 0)),
)
RES_SIZE = 16 ** 5
BITS_SIZE = (16 << 20) // 8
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
ADJ = tuple(ADJ)

# Manhattan distance of each tile from each cell.
MDIST = [[0] * 16 for _ in range(16)]
for _t in range(1, 16):
    _gr, _gc = divmod(_t - 1, 4)
    for _p in range(16):
        _r, _c = divmod(_p, 4)
        MDIST[_t][_p] = abs(_r - _gr) + abs(_c - _gc)
MDIST = tuple(tuple(row) for row in MDIST)

# Per-tile, per-partition update data, filled by load_tables:
# bit offset of the tile's position nibble inside its partition's
# packed codes, the group's residual table, and its mirror flag.
OFF = [[0] * 16, [0] * 16]
GOFF = [[0] * 16, [0] * 16]
RTAB = [[None] * 16, [None] * 16]
MIRR = [[0] * 16, [0] * 16]
BITS = [None] * 5
RES = [None] * 5


def load_tables():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "tables.txt"), "rb") as f:
        blob = lzma.decompress(a2b_base64(f.read()),
                                format=lzma.FORMAT_ALONE)
    off = 0
    for i in range(5):
        RES[i] = blob[off:off + RES_SIZE]
        off += RES_SIZE
        BITS[i] = blob[off:off + BITS_SIZE]
        off += BITS_SIZE
    for pi, part in enumerate(PARTITIONS):
        for gi, (tiles, ti, mirrored) in enumerate(part):
            for k, t in enumerate(tiles):
                OFF[pi][t] = gi * 20 + 4 * k
                GOFF[pi][t] = gi * 20
                RTAB[pi][t] = RES[ti]
                MIRR[pi][t] = mirrored


def solve(board):
    pos = [0] * 16
    state = 0
    manh = 0
    for p, t in enumerate(board):
        pos[t] = p
        state |= t << (4 * p)
        if t:
            manh += MDIST[t][p]
    if state == GOAL:
        return 0
    blank = pos[0]
    packs = [0, 0]
    res_sums = [0, 0]
    for pi, part in enumerate(PARTITIONS):
        pack = 0
        total = 0
        for gi, (tiles, ti, mirrored) in enumerate(part):
            code = 0
            for k, t in enumerate(tiles):
                code |= pos[t] << (4 * k)
            pack |= code << (20 * gi)
            table = RES[ti]
            total += table[code ^ 0x33333] if mirrored else table[code]
        packs[pi] = pack
        res_sums[pi] = total
    b0, b1, b2, b3, b4 = BITS
    off0, off1 = OFF
    rtab0, rtab1 = RTAB
    mirr0, mirr1 = MIRR

    def bound(pack0, pack1, res0, res1, manh, blank):
        idx = (blank << 20) | (pack0 & 0xFFFFF)
        corr0 = (b0[idx >> 3] >> (idx & 7)) & 1
        idx = ((blank ^ 3) << 20) | (((pack0 >> 20) & 0xFFFFF) ^ 0x33333)
        corr0 += (b0[idx >> 3] >> (idx & 7)) & 1
        idx = (blank << 20) | (pack0 >> 40)
        corr0 += (b1[idx >> 3] >> (idx & 7)) & 1
        idx = (blank << 20) | (pack1 & 0xFFFFF)
        corr1 = (b2[idx >> 3] >> (idx & 7)) & 1
        idx = (blank << 20) | ((pack1 >> 20) & 0xFFFFF)
        corr1 += (b3[idx >> 3] >> (idx & 7)) & 1
        idx = (blank << 20) | (pack1 >> 40)
        corr1 += (b4[idx >> 3] >> (idx & 7)) & 1
        a = res0 + corr0
        b = res1 + corr1
        return manh + 2 * (a if a > b else b)

    h = bound(packs[0], packs[1], res_sums[0], res_sums[1], manh, blank)
    # Bucket frontier by f, deepest g first inside each f: f and g
    # are small integers, so this beats a heap in Python.
    buckets = [[[] for _ in range(80)] for _ in range(160)]
    max_g = [-1] * 160
    buckets[h][0].append((state, blank, -1, 0, manh,
                           res_sums[0], res_sums[1], packs[0], packs[1]))
    max_g[h] = 0
    cur_f = h
    best = {state: 0}
    adj = ADJ
    mdist = MDIST
    goff0, goff1 = GOFF
    while True:
        while cur_f < 160 and max_g[cur_f] < 0:
            cur_f += 1
        if cur_f >= 160:
            return -1
        g = max_g[cur_f]
        bucket = buckets[cur_f][g]
        (state, blank, prev, g, manh,
         res0, res1, pack0, pack1) = bucket.pop()
        if not bucket:
            mg = g - 1
            row = buckets[cur_f]
            while mg >= 0 and not row[mg]:
                mg -= 1
            max_g[cur_f] = mg
        if best.get(state, 999) != g:
            continue
        if state == GOAL:
            return g
        ng = g + 1
        for nb in adj[blank]:
            if nb == prev:
                continue
            tile = (state >> (4 * nb)) & 15
            ns = state ^ (tile << (4 * blank)) ^ (tile << (4 * nb))
            if best.get(ns, 999) <= ng:
                continue
            # Partition 0: move the tile's nibble to the blank cell.
            o = off0[tile]
            go = goff0[tile]
            old_code = (pack0 >> go) & 0xFFFFF
            npack0 = (pack0 & ~(15 << o)) | (blank << o)
            new_code = (npack0 >> go) & 0xFFFFF
            table = rtab0[tile]
            if mirr0[tile]:
                nres0 = res0 + table[new_code ^ 0x33333] \
                    - table[old_code ^ 0x33333]
            else:
                nres0 = res0 + table[new_code] - table[old_code]
            # Partition 1, same update.
            o = off1[tile]
            go = goff1[tile]
            old_code = (pack1 >> go) & 0xFFFFF
            npack1 = (pack1 & ~(15 << o)) | (blank << o)
            new_code = (npack1 >> go) & 0xFFFFF
            table = rtab1[tile]
            if mirr1[tile]:
                nres1 = res1 + table[new_code ^ 0x33333] \
                    - table[old_code ^ 0x33333]
            else:
                nres1 = res1 + table[new_code] - table[old_code]
            nmanh = manh + mdist[tile][blank] - mdist[tile][nb]
            # Bound, inlined: correction bits of the six groups.
            idx = (nb << 20) | (npack0 & 0xFFFFF)
            corr0 = (b0[idx >> 3] >> (idx & 7)) & 1
            idx = ((nb ^ 3) << 20) | (((npack0 >> 20) & 0xFFFFF) ^ 0x33333)
            corr0 += (b0[idx >> 3] >> (idx & 7)) & 1
            idx = (nb << 20) | (npack0 >> 40)
            corr0 += (b1[idx >> 3] >> (idx & 7)) & 1
            idx = (nb << 20) | (npack1 & 0xFFFFF)
            corr1 = (b2[idx >> 3] >> (idx & 7)) & 1
            idx = (nb << 20) | ((npack1 >> 20) & 0xFFFFF)
            corr1 += (b3[idx >> 3] >> (idx & 7)) & 1
            idx = (nb << 20) | (npack1 >> 40)
            corr1 += (b4[idx >> 3] >> (idx & 7)) & 1
            a = nres0 + corr0
            b = nres1 + corr1
            hh = nmanh + 2 * (a if a > b else b)
            best[ns] = ng
            nf = ng + hh
            buckets[nf][ng].append((ns, nb, blank, ng, nmanh,
                                     nres0, nres1, npack0, npack1))
            if ng > max_g[nf]:
                max_g[nf] = ng
            if nf < cur_f:
                cur_f = nf


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    load_tables()
    answers = []
    for i in range(0, len(nums), 16):
        answers.append(str(solve(nums[i:i + 16])))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers))
        f.write("\n")


if __name__ == "__main__":
    main()
