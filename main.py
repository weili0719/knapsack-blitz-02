#!/usr/bin/env python3
"""Exact 0/1 knapsack solver for make.fun's Knapsack Blitz bounty.

Reads one batch of cases from /input/<id>.in (the only file in /input,
falling back to standard input for local runs) and writes one answer line
per case to /output/<id>.out (or standard output). Standard library only.

Per case the solver picks the cheapest exact method the case's shape
allows: everything fits (plain sum), a packed-field DP over capacities, a
packed-field DP over values, or meet-in-the-middle for n <= 30.

The packed DP is the speed core. A whole DP row is one Python integer:
field c holds dp[c] in B bits, B just wide enough for the largest value
the row can hold, with its top bit kept clear as a guard. One item's
transition is then a handful of big-integer operations instead of a
Python loop over W cells. The capacity row is stored reversed -- field c
at bits (W - c) * B, so the answer field is the lowest one -- which makes
the transition a shift right with no masking at all:

    cand = (dp + v * REP) >> (w * B)  # field c <- old dp[c - w] + v
    dp   = max(dp, cand)              # elementwise, via a SWAR comparison

Adding v * REP adds v to every field at once; the shift moves field c
to c + w, drops the fields that would exceed the capacity off the
bottom, and leaves zeroes in the fields below w, which cannot take the
item. The value DP is the mirror image (fields hold the minimum weight
that reaches each value) and shifts the other way.

The elementwise max uses the classic guard-bit comparison: with G the
integer that has the top bit of every field set, t = (dp | G) - cand has
its field top bits set exactly where dp >= cand (no borrow can cross a
field, because every field of dp | G is at least 2**(B-1) and every field
of cand is below it). Those bits are expanded to full-field masks with
one multiply by (2**B - 1), and the winner is selected per field.

The value DP is the mirror image: fields hold the minimum weight that
reaches each value, unreachable fields hold INF, and the same packed
comparison picks the elementwise minimum.
"""

import bisect
import os
import sys

# A case is guaranteed to meet at least one of the brief's four bounds;
# the two DP bounds below are the brief's own 2,000,000 cell limits.
DP_CELL_LIMIT = 2000000


def _packed_max(a, b, guard, width):
    """Per-field max of two packed rows. Every field stays below 2**(B-1),
    so every field's top bit is always clear in both rows.

    t = (a | G) - b has a field top bit set exactly where a >= b (no
    borrow can cross a field: each field of a | G is at least 2**(B-1)
    and each field of b is below it). Subtracting the shifted guard bits
    turns those top bits into 0b0111...1 masks per winning field, which
    is enough to select: the top bit of a ^ b is always 0 anyway.
    """
    t = (a | guard) - b
    ge = t & guard
    mask = ge - (ge >> (width - 1))
    return b ^ ((a ^ b) & mask)


def _packed_min(a, b, guard, width):
    """Per-field min of two packed rows, same guard-bit comparison."""
    t = (a | guard) - b
    ge = t & guard
    mask = ge - (ge >> (width - 1))
    return a ^ ((a ^ b) & mask)


def _pack_setup(nfields, width):
    """Shared packed-row constants for a row of nfields fields of width bits."""
    total_bits = nfields * width
    full = (1 << total_bits) - 1
    rep = full // ((1 << width) - 1)  # 1 in the lowest bit of every field
    guard = rep << (width - 1)        # top bit of every field
    return full, rep, guard


def _swar_capacity(items, cap, total_value):
    """Max value with weight at most cap.

    The row is stored REVERSED: field c lives at bits (cap - c) * B, so
    field cap -- the answer -- is the lowest field. One item's
    transition is then a shift right, with no masking at all: adding v
    to every field and shifting right by w * B moves field c to c + w,
    drops the fields that would exceed the capacity off the bottom, and
    leaves zeroes in the fields below w, which cannot take the item.
    """
    width = total_value.bit_length() + 1
    _full, rep, guard = _pack_setup(cap + 1, width)
    ones = (1 << width) - 1
    dp = 0
    for w, v in items:
        cand = (dp + v * rep) >> (w * width)
        dp = _packed_max(dp, cand, guard, width)
    return dp & ones


def _swar_value(items, cap, total_value, total_weight, max_weight):
    """Max value with weight at most cap; fields are values 0..total_value
    holding the minimum weight that reaches each value (INF if unreachable).
    """
    inf = total_weight + 1
    width = (inf + max_weight).bit_length() + 1
    full, rep, guard = _pack_setup(total_value + 1, width)
    ones = (1 << width) - 1
    # Field 0 starts at 0, every other field at INF.
    dp = inf * (rep - 1)
    himask = {}
    lowinf = {}
    for w, v in items:
        shift = v * width
        cand = (dp << shift) + w * rep
        mask = himask.get(v)
        if mask is None:
            mask = full ^ ((1 << shift) - 1)
            himask[v] = mask
            lowinf[v] = inf * (((1 << shift) - 1) // ones)
        # Fields below v cannot take this item: they stay unreachable.
        cand = (cand & mask) | lowinf[v]
        dp = _packed_min(dp, cand, guard, width)
    # Highest value whose field is at most cap: compare every field with
    # cap + 1 at once; the top bits that stay clear mark the good fields.
    # (cap < total_weight here, so cap + 1 fits inside a field.)
    ge = ((dp | guard) - (cap + 1) * rep) & guard
    good = guard ^ ge
    top = good.bit_length() - 1
    return (top - (width - 1)) // width


def _prune_merged(pairs):
    """Drop every (weight, value) pair that another pair beats or ties on
    both coordinates: sort by weight ascending, value descending, then
    keep only the pairs whose value beats every lighter pair's."""
    merged = sorted(pairs, key=lambda p: (p[0], -p[1]))
    pruned = []
    best = -1
    for pw, pv in merged:
        if pv > best:
            pruned.append((pw, pv))
            best = pv
    return pruned


def _pruned_subsets(items, cap):
    """Pareto-optimal (weight, value) pairs of a half's subsets: sorted by
    weight with strictly increasing values, so no pair is beaten or tied
    on both coordinates by another."""
    frontier = [(0, 0)]
    for w, v in items:
        extra = [(pw + w, pv + v) for pw, pv in frontier if pw + w <= cap]
        if not extra:
            continue
        frontier = _prune_merged(frontier + extra)
    return frontier


def _meet_in_middle(items, cap):
    """Exact meet-in-the-middle for n <= 30."""
    half = len(items) // 2
    left = _pruned_subsets(items[:half], cap)
    right = _pruned_subsets(items[half:], cap)
    right_w = [p[0] for p in right]
    right_v = [p[1] for p in right]
    best = 0
    for lw, lv in left:
        i = bisect.bisect_right(right_w, cap - lw) - 1
        if i >= 0:
            total = lv + right_v[i]
            if total > best:
                best = total
    return best


def _frontier_all(items, cap):
    """Pareto-frontier DP over all items. Only a safety net: every case
    the brief allows is answered faster by one of the methods above."""
    frontier = [(0, 0)]
    for w, v in items:
        extra = [(pw + w, pv + v) for pw, pv in frontier if pw + w <= cap]
        if not extra:
            continue
        frontier = _prune_merged(frontier + extra)
    return frontier[-1][1]


def solve_case(items, cap, total_weight, total_value):
    """items: usable (weight <= cap), positive-value (weight, value) pairs."""
    n = len(items)
    if n == 0 or cap == 0:
        return 0
    if total_weight <= cap:
        return total_value
    # Same weight, several copies: at most cap // w of them can ever be
    # taken, so keep only the most valuable ones of each weight. The sort
    # only pays for itself once there are enough items for duplicates to
    # matter; small cases skip it.
    if n > 1000:
        items.sort()
        kept = []
        i = 0
        while i < n:
            w = items[i][0]
            j = i + 1
            while j < n and items[j][0] == w:
                j += 1
            room = cap // w
            if j - i > room:
                kept.extend(items[j - room:j])
            else:
                kept.extend(items[i:j])
            i = j
        items = kept
        n = len(items)
        total_value = 0
        max_weight = 0
        for w, v in items:
            total_value += v
            if w > max_weight:
                max_weight = w
    else:
        max_weight = 0
        for w, _ in items:
            if w > max_weight:
                max_weight = w
    cap_cells = n * (cap + 1)
    val_cells = n * (total_value + 1)
    if n <= 30 and cap_cells > DP_CELL_LIMIT and val_cells > DP_CELL_LIMIT:
        return _meet_in_middle(items, cap)
    width_cap = total_value.bit_length() + 1
    width_val = (total_weight + 1 + max_weight).bit_length() + 1
    if cap_cells * width_cap <= val_cells * width_val:
        return _swar_capacity(items, cap, total_value)
    if val_cells <= DP_CELL_LIMIT:
        return _swar_value(items, cap, total_value, total_weight, max_weight)
    if cap_cells <= DP_CELL_LIMIT:
        return _swar_capacity(items, cap, total_value)
    if n <= 30:
        return _meet_in_middle(items, cap)
    return _frontier_all(items, cap)


def main():
    in_path = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        in_path = "/input/" + name
        stem = os.path.splitext(name)[0]
        out_path = "/output/" + stem + ".out"
        with open(in_path, "rb") as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        out = b""
    else:
        pos = 0
        cases = nums[0]
        pos = 1
        answers = []
        for _ in range(cases):
            n_items = nums[pos]
            cap = nums[pos + 1]
            pos += 2
            if n_items == 0 or cap == 0:
                pos += 2 * n_items
                answers.append("0")
                continue
            seg = nums[pos:pos + 2 * n_items]
            pos += 2 * n_items
            ws = seg[0::2]
            vs = seg[1::2]
            # Fast path: every weight fits, so the answer is the value sum.
            # sum() over the slices runs in C and beats a per-item loop.
            if sum(ws) <= cap:
                answers.append(str(sum(vs)))
                continue
            items = [(w, v) for w, v in zip(ws, vs) if w <= cap and v]
            total_weight = sum(w for w, _ in items)
            if total_weight <= cap:
                answers.append(str(sum(v for _, v in items)))
                continue
            total_value = sum(v for _, v in items)
            answers.append(str(solve_case(items, cap, total_weight,
                                          total_value)))
        out = ("\n".join(answers) + "\n").encode()
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
