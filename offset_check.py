"""Exhaustive row-span validation of translated bipartite staircases.

Every actual coalition is checked. Dummy share rows are public and present
before the search. Each nonzero offset adds an independent Shamir mask. The
secret tested for recovery is the sum of the ring evaluation and those masks.
Uses only Python's standard library.
"""
from itertools import product
from math import prod

PRIME = 257


def add_row(echelon, values):
    row = list(values)
    for pivot, value in enumerate(row):
        value = row[pivot]
        if value == 0:
            continue
        old = echelon.get(pivot)
        if old is None:
            inv = pow(value, -1, PRIME)
            echelon[pivot] = [0] * pivot + [z * inv % PRIME for z in row[pivot:]]
            return True
        for j in range(pivot, len(row)):
            row[j] = (row[j] - value * old[j]) % PRIME
    return False


def check(w, h, u, v, L, nA, nB):
    widths, offsets, populations = (w, h), (u, v), (nA, nB)
    dummy = tuple((-offset) % step for offset, step in zip(offsets, widths))
    level = L + sum((offset + extra) // step
                    for offset, extra, step in zip(offsets, dummy, widths))
    monomials = list(product(range(level), range(w), range(h)))
    core_dim = len(monomials)
    dim = core_dim + u + v
    secret = [1] * core_dim
    for offset in offsets:
        secret.extend([1] + [0] * (offset - 1) if offset else [])

    used = {0, 1}
    public = {}
    blocks = []
    for g in range(2):
        selected = 0
        for x in range(2, PRIME):
            t = pow(x, widths[g], PRIME)
            if t in used:
                continue
            used.add(t)
            padlen = widths[1 - g]
            rows = []
            for c in range(padlen):
                row = [0] * dim
                for j, (k, i1, i2) in enumerate(monomials):
                    indices = (i1, i2)
                    if indices[1 - g] == c:
                        row[j] = pow(x, k * widths[g] + indices[g], PRIME)
                rows.append(row)
            if selected < dummy[g]:
                for row in rows:
                    add_row(public, row)
            else:
                if offsets[g]:
                    start = core_dim + (u if g else 0)
                    row = [0] * dim
                    row[start:start + offsets[g]] = [
                        pow(x, i, PRIME) for i in range(offsets[g])]
                    rows.append(row)
                blocks.append((g, rows))
            selected += 1
            if selected == populations[g] + dummy[g]:
                break
        assert selected == populations[g] + dummy[g]

    counts = [0, 0]
    overflow = 0
    virtual = (u + (L + 1) * w - 1, v + (L + 1) * h - 1)

    def visit(k, a, b, base):
        nonlocal overflow
        if k == len(blocks):
            expected = a >= u and b >= v and (a-u)//w + (b-v)//h >= L
            actual = not add_row(base.copy(), secret)
            assert actual == expected, (w, h, u, v, L, a, b, actual, expected)
            counts[actual] += 1
            overflow += int(a > virtual[0] or b > virtual[1])
            return
        group, rows = blocks[k]
        visit(k + 1, a, b, base)
        plus = base.copy()
        for row in rows:
            add_row(plus, row)
        visit(k + 1, a + int(group == 0), b + int(group == 1), plus)

    visit(0, 0, 0, public)
    print((w,h), (u,v), L, (nA,nB), dummy, level, (h+bool(u),w+bool(v)),
          counts[0], counts[1], overflow)
    return sum(counts)


if __name__ == '__main__':
    tests = [
        (2, 2, 1, 1, 1, 6, 6),
        (2, 3, 1, 0, 1, 6, 6),
        (2, 2, 0, 3, 1, 5, 7),
        (2, 3, 3, 2, 1, 6, 6),
        (2, 2, 1, 1, 2, 6, 6),
        (3, 2, 0, 0, 2, 6, 4),
        (1, 2, 2, 3, 1, 5, 6),
    ]
    print('Prime', PRIME)
    print('blocks offsets L populations dummies shifted_L share_sizes unauthorized authorized beyond_virtual_size')
    print('coalitions checked:', sum(check(*case) for case in tests))
