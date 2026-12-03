"""Check the reconstruction row span for every coalition in several instances."""
from itertools import product
from math import prod

P = 257

def extend(basis, row):
    row = list(row)
    while True:
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is None:
            return False
        if pivot not in basis:
            inv = pow(row[pivot], -1, P)
            basis[pivot] = [x * inv % P for x in row]
            return True
        factor = row[pivot]
        row = [(x - factor * y) % P for x, y in zip(row, basis[pivot])]

def check(widths, sizes, length):
    basis_monomials = list(product(range(length), *(range(w) for w in widths)))
    secret = [1] * len(basis_monomials)
    labels, rows, powers = [], [], {1}
    for g, (w, n) in enumerate(zip(widths, sizes)):
        selected = []
        for x in range(2, P):
            t = pow(x, w, P)
            if t in powers:
                continue
            powers.add(t)
            selected.append(x)
            if len(selected) == n:
                break
        assert len(selected) == n
        others = [i for i in range(len(widths)) if i != g]
        for x in selected:
            labels.append(g)
            party_rows = []
            for indices in product(*(range(widths[i]) for i in others)):
                row = []
                for j, *exponents in basis_monomials:
                    coefficient = pow(x, w*j+exponents[g], P)
                    row.append(coefficient if tuple(exponents[i] for i in others)==indices else 0)
                party_rows.append(row)
            rows.append(party_rows)
    buckets=[0,0]
    def visit(k, counts, basis):
        if k==len(rows):
            authorized = sum(c//w for c,w in zip(counts,widths)) >= length
            can_recover = not extend(basis.copy(),secret)
            assert authorized == can_recover, (widths,sizes,length,counts,can_recover)
            buckets[int(authorized)] += 1
            return
        visit(k+1,counts,basis)
        b=basis.copy()
        for row in rows[k]:
            extend(b,row)
        cc=counts.copy()
        cc[labels[k]] +=1
        visit(k+1,cc,b)
    visit(0,[0]*len(widths),{})
    print(f"blocks={widths} parties={sizes} threshold={length} unauthorized={buckets[0]} authorized={buckets[1]} share lengths={tuple(prod(widths)//w for w in widths)}")
    return sum(buckets)

if __name__ == '__main__':
    instances = [((2,2),(5,5),2),((3,2),(5,5),2),((3,2),(6,4),2),((2,3),(6,4),3),((2,2),(6,5),3),((1,3),(4,4),3),((2,2,2),(3,3,3),2),((2,1,3),(3,2,4),3)]
    print("prime",P)
    print("total coalitions",sum(check(*settings) for settings in instances))
