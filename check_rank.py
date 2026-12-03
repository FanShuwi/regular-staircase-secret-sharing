"""Compare exact rank formula to modular elimination, exhaustively over coalitions."""
from collections import Counter
from itertools import accumulate, combinations, product
from math import prod

P = 257
def update(basis, row):
    r = list(row)
    while any(r):
        k = next(j for j,x in enumerate(r) if x)
        if k not in basis:
            inv = pow(r[k],-1,P)
            basis[k] = [x*inv % P for x in r]
            return
        a = r[k]
        r = [(x-a*y)%P for x,y in zip(r,basis[k])]
def run(widths, populations, length):
    powers = {1}
    dimensions = (length, *widths)
    monomials = list(product(*(range(d) for d in dimensions)))
    parties = []
    for i in sorted(range(len(widths)), key=lambda i:-widths[i]):
        for _ in range(populations[i]):
            x = next(x for x in range(1,P) if pow(x,widths[i],P) not in powers)
            powers.add(pow(x,widths[i],P))
            indices = [j for j in range(len(widths)) if j != i]
            rows = []
            for u in product(*(range(widths[j]) for j in indices)):
                rows.append([pow(x,l*widths[i]+v[i],P) if all(v[j]==a for a,j in zip(u,indices)) else 0 for l,*v in monomials])
            parties.append((i,rows))
    seen=Counter()
    def visit(j,counts,basis):
        if j ==len(parties):
            nullity=sum(max(0,length-sum((a+r)//w for a,r,w in zip(counts,u,widths))) for u in product(*(range(w) for w in widths)))
            assert len(monomials)-len(basis)==nullity,(counts,len(basis),nullity)
            seen[nullity]+=1
            return
        i,rows=parties[j]
        visit(j+1,counts,basis)
        augmented=dict(basis)
        for row in rows: update(augmented,row)
        newcounts=list(counts)
        newcounts[i]+=1
        visit(j+1,newcounts,augmented)
    visit(0,[0]*len(widths),{})
    print(widths, populations, length, 'verified', sum(seen.values()), 'coalitions')
for widths,pops,length in [((2,2),(4,4),2),((2,3),(4,5),2),((1,2,3),(2,3,4),3),((3,2,2),(3,3,3),2),((2,2,2,2),(2,2,2,2),2)]:
    run(widths,pops,length)
