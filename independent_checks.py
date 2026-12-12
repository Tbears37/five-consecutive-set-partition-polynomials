"""Independent finite checks for joint-five.tex (Python 3.8+, no dependencies).

Use the differential recurrence rather than conditioning on block size.
Compute discriminants from Sylvester matrices over Z/p^a Z.  Do not use the
manuscript's verifier or infer discriminant valuations from cycle lengths.
"""

from math import comb, isqrt


def check(got, want):
    if got != want:
        raise ArithmeticError((got, want))


def rows_upto(limit):
    # F_z = (1 + z + z^2/2 + z^3/6 + t z^4/24) F + t F_t.
    rows = [[1]]
    for n in range(limit):
        new = [0] * (1 + (n+1)//5)
        for j, a in enumerate(rows[n]):
            new[j] = (1+j)*a
        for r in range(1, min(4, n)+1):
            for j, a in enumerate(rows[n-r]):
                new[j + (r == 4)] += comb(n, r)*a
        rows.append(new)
    return rows


def order(x, p, bound):
    if x == 0:
        return bound
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return min(v, bound)


def determinant(matrix, p, precision):
    # Pivot on a minimum valuation in the column.  Subtract multiples
    # of the pivot row, never divide a row by a nonunit.
    mod = p**precision
    n = len(matrix)
    result = 1
    for i in range(n):
        k = min(range(i, n), key=lambda j: order(matrix[j][i], p, precision))
        if k != i:
            matrix[i], matrix[k] = matrix[k], matrix[i]
            result = -result
        pivot = matrix[i][i]
        v = order(pivot, p, precision)
        if v == precision:
            return 0
        result = result*pivot % mod
        scale = p**v
        inv = pow(pivot//scale, -1, mod//scale)
        for j in range(i+1, n):
            if not matrix[j][i]:
                continue
            c = (matrix[j][i]//scale)*inv % (mod//scale)
            matrix[j][i:] = [(x-c*y) % mod for x, y in
                             zip(matrix[j][i:], matrix[i][i:])]
            check(matrix[j][i], 0)
    return result % mod


def resultant(f, g, p, precision=1):
    mod = p**precision
    d, e = len(f)-1, len(g)-1
    f = [x % mod for x in reversed(f)]
    g = [x % mod for x in reversed(g)]
    mat = [[0]*j+f+[0]*(e-1-j) for j in range(e)]
    mat += [[0]*j+g+[0]*(d-1-j) for j in range(d)]
    return determinant(mat, p, precision)


def discriminant(f, p, precision=1):
    # For fixed degree the discriminant is invariant under reversal.
    if f[-1] % p == 0:
        f = f[::-1]
    mod = p**precision
    d = len(f)-1
    der = [i*f[i] for i in range(1, d+1)]
    sign = (-1)**(d*(d-1)//2)
    return sign * resultant(f, der, p, precision) * pow(f[-1], -1, mod) % mod


def frobenius(f, p):
    """t**p modulo f, via multiplication by t in the quotient."""
    d = len(f)-1
    inv = pow(f[-1], -1, p)
    col = [-inv*a % p for a in f[:d]]
    x = [1] + [0]*(d-1)
    for _ in range(p):
        x = [(a + b*x[-1]) % p for a, b in zip([0]+x[:-1], col)]
    return x, col


def no_small_factors(f, p):
    x, col = frobenius(f, p)
    # Frobenius squared acts by composing t**p with itself.
    y = [0]*len(col)
    for a in x[::-1]:
        for _ in range(p):
            y = [(u + v*y[-1]) % p for u, v in zip([0]+y[:-1], col)]
        y[0] = (y[0]+a) % p
    y[1] = (y[1]-1) % p
    while y and y[-1] == 0:
        y.pop()
    check(bool(y) and resultant(f, y, p) != 0, True)


def main():
    witnesses = [359, 349, 521, 449, 331]
    local = [281, 277, 283, 269]
    small = [373, 307, 293, 293, 307]
    for p in set(witnesses+local+small+[54331, 751, 101]):
        check(all(p % k for k in range(2, isqrt(p)+1)), True)
    rows = rows_upto(289)
    for f in rows[25:30]:
        no_small_factors(f, 54331)
    print("Rows 25..29: no degree 1 or 2 factors at 54331.")
    # Evaluate the cubic via the actual reduction R_(101+b) mod 101.
    cubics = []
    for b in range(5, 10):
        n = 101+b
        g = rows[n]+[0]
        for i in range(n+1):
            for j, c in enumerate(rows[i]):
                g[j+1] += comb(n, i)*c
        check(all(a % 101 == 0 for a in g[4:]), True)
        check(g[3] % 101 != 0, True)
        cubics.append(discriminant(g[:4], 101))
    check(cubics, [32, 66, 37, 41, 55])
    print("Cubic discriminants mod 101:", cubics)
    fs = rows[285:290]
    for f, p in zip(fs, small):
        no_small_factors(f, p)
    print("Rows 285..289: excluded degree 1 and 2 at", small)
    # Full, unreduced discriminants computed modulo p**60, not mod p.
    expected = [[55, 54, 54, 54, 54], [54, 54, 53, 53, 53],
                [55, 55, 55, 54, 54], [52, 52, 52, 52, 51]]
    for p, target in zip(local, expected):
        vs = [order(discriminant(f, p, 60), p, 60) for f in fs]
        check(vs, target)
        print("v_%s of the five discriminants:" % p, vs)
    for i, p in enumerate(witnesses):
        ds = [discriminant(f, p) for f in fs]
        check([pow(a, (p-1)//2, p) for a in ds],
              [p-1 if j == i else 1 for j in range(5)])
        print("Discriminants mod", p, ds)
    # Count roots in the ground field vs. the full residual degree.
    counts = [sum(sum(a*pow(t, j, 283) for j, a in enumerate(f)) % 283 == 0
                  for t in range(283)) for f in fs]
    check(counts, [1, 1, 1, 2, 0])
    print("Numbers of roots in F_283:", counts)
    print("Finite checks passed. These checks do not test Lemma 5.1.")


if __name__ == "__main__":
    main()
