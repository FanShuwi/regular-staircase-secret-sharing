"""Check weighted coalition ranks and recovery by direct row reduction in F_p.

The share rows use only the elementary substitution at a participant. The
independently computed rank is checked against the closed formula for all
coalitions, including repeated-root quotients in characteristic five and seven.
"""
from functools import lru_cache
from itertools import product
from math import prod

def remainder(f, g, p):
    f = f.copy()
    unit = pow(g[-1], -1, p)
    while len(f) >= len(g):
        d = len(f)-len(g)
        leading = f[-1]*unit % p
        for j, g_j in enumerate(g):
            f[d+j] = (f[d+j]-leading*g_j) % p
        while f and not f[-1]:
            f.pop()
    return f

def coprime(f, g, p):
    while g:
        f, g = g, remainder(f, g, p)
    return len(f)==1

def extend(basis, row, p):
    row = row.copy()
    while True:
        i = next((i for i, x in enumerate(row) if x), None)
        if i is None:
            return False
        if i not in basis:
            inv = pow(row[i], -1, p)
            basis[i] = [x*inv % p for x in row]
            return True
        leading = row[i]
        row = [(x-leading*y) % p for x,y in zip(row,basis[i])]

def check(prime, widths, rewards, sizes, threshold):
    indices = list(product(*(range(s) for s in widths)))
    monomials = list(product(range(threshold), indices))
    secret = [1]*len(monomials)
    types, party_rows, assigned = [], [], []
    for i, (s,c,n) in enumerate(zip(widths, rewards, sizes)):
        accepted = []
        for x in range(prime):
            if x==1:
                continue
            q = [(-pow(x,s,prime)) % prime]+[0]*(c-1)+[1]
            if all(coprime(q,r,prime) for r in assigned):
                assigned.append(q)
                accepted.append(x)
            if len(accepted)==n:
                break
        assert len(accepted)==n, (prime,i,accepted)
        other_indices = sorted({e[:i]+e[i+1:] for e in indices})
        for x in accepted:
            t_c = pow(x,s,prime)
            rows = []
            for k,e_others in product(range(c),other_indices):
                row = []
                for j,e in monomials:
                    if j%c==k and e[:i]+e[i+1:]==e_others:
                        row.append(pow(x,e[i],prime)*pow(t_c,j//c,prime) % prime)
                    else:
                        row.append(0)
                rows.append(row)
            assert len(rows)==c*prod(widths)//s
            types.append(i)
            party_rows.append(rows)
    @lru_cache(None)
    def expected(counts):
        return sum(max(0,threshold-sum(c*((a+r)//s) for c,a,r,s in
                           zip(rewards,counts,e,widths))) for e in indices)
    hits=[0,0]
    def run(k, counts, basis):
        if k==len(party_rows):
            eligible = sum(c*(a//s) for c,a,s in zip(rewards,counts,widths))>=threshold
            recovers = not extend(basis.copy(),secret,prime)
            assert recovers==eligible, (counts,recovers,eligible)
            assert len(monomials)-len(basis)==expected(tuple(counts)),counts
            hits[int(eligible)] += 1
            return
        run(k+1,counts,basis)
        b=basis.copy()
        for row in party_rows[k]:
            extend(b,row,prime)
        counts[types[k]]+=1
        run(k+1,counts,b)
        counts[types[k]]-=1
    run(0,[0]*len(widths),{})
    print(f"prime={prime} widths={widths} rewards={rewards} sizes={sizes} threshold={threshold} unauthorized={hits[0]} authorized={hits[1]}")
    return sum(hits)

if __name__ == '__main__':
    cases=[
        (101,(2,3),(2,3),(4,5),4),
        (101,(2,3),(2,3),(4,5),5),
        (101,(2,3),(2,3),(4,5),6),
        (101,(2,2),(3,2),(5,4),6),
        (101,(2,3,1),(2,1,3),(3,3,2),5),
        (101,(2,2,2),(1,2,2),(3,3,3),4),
        (7,(2,1),(7,1),(2,2),7),
        (5,(1,1),(5,1),(2,2),6)
    ]
    print('total coalitions',sum(check(*args) for args in cases))
