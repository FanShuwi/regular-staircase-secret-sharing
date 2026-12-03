"""A reproducible transcript for the (2,2), L=3 example from the paper."""
from itertools import product
from random import Random

FIELD = 29
BASIS = list(product(range(3), range(2), range(2)))  # T^j X^e Y^f


def observation_rows(label, party_type):
    """Each share has one coefficient on 1 and one on the remaining variable."""
    rows = [[], []]
    for j, x_exp, y_exp in BASIS:
        own, other = (x_exp, y_exp) if party_type == "A" else (y_exp, x_exp)
        for k in range(2):
            rows[k].append(pow(label, 2 * j + own, FIELD) if k == other else 0)
    return rows


def observe(rows, dealer):
    return [sum(v*c for v, c in zip(row, dealer)) % FIELD for row in rows]


def eliminate(rows, values):
    """Return pivots and the reduced augmented equations."""
    eq = [row.copy() + [value] for row, value in zip(rows, values)]
    pivots = []
    for j in range(len(BASIS)):
        k = len(pivots)
        chosen = next((i for i in range(k, len(eq)) if eq[i][j]), None)
        if chosen is None:
            continue
        eq[k], eq[chosen] = eq[chosen], eq[k]
        inv = pow(eq[k][j], -1, FIELD)
        eq[k] = [(v * inv) % FIELD for v in eq[k]]
        for i in range(len(eq)):
            if i != k:
                mult = eq[i][j]
                eq[i] = [(a - mult*b) % FIELD for a,b in zip(eq[i],eq[k])]
        pivots.append(j)
    return pivots, eq


def main():
    rng = Random(20261126)  # Fixed only to reproduce this numerical transcript.
    secret = 17
    dealer = [rng.randrange(FIELD) for _ in range(len(BASIS)-1)]
    dealer.append((secret - sum(dealer)) % FIELD)
    labels = {"A": list(range(2, 8)), "B": list(range(8, 14))}
    used = {pow(x, 2, FIELD) for group in labels.values() for x in group}
    assert len(used) == 12 and 1 not in used
    print("Field F_29. Class labels A=2..7, B=8..13. Actual secret:", secret)
    for a, b in [(2,4), (3,3), (4,2)]:
        rows = []
        for party_type, count in [("A",a),("B",b)]:
            for label in labels[party_type][:count]:
                rows.extend(observation_rows(label,party_type))
        values = observe(rows,dealer)
        pivots, eq = eliminate(rows,values)
        if len(pivots) == len(BASIS):
            value = sum(eq[i][-1] for i in range(len(pivots))) % FIELD
            assert value == secret
            print(f"({a},{b}) rank {len(pivots)}, reconstructed secret {value}")
        else:
            free, = set(range(len(BASIS))) - set(pivots)
            secrets = set()
            for parameter in range(FIELD):
                solution = [0] * len(BASIS)
                solution[free] = parameter
                for i, j in enumerate(pivots):
                    solution[j] = (eq[i][-1] - eq[i][free]*parameter) % FIELD
                assert observe(rows,solution) == values
                secrets.add(sum(solution) % FIELD)
            assert len(secrets) == FIELD
            print(f"({a},{b}) rank {len(pivots)}, same shares allow all {len(secrets)} secrets")


if __name__ == "__main__":
    main()
