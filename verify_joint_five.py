"""Numerical certificates for the five consecutive large-block partition polynomials.

Run: python verify_joint_five.py     (Python 3.8 or newer; standard library)
Coefficients in a list are in ascending order of the power of t.
"""

from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod


def check(value, expected, label):
    if value != expected:
        raise ArithmeticError(f"{label}: expected {expected}, got {value}")


def partition_rows(threshold, limit):
    """Condition on the size b of the block containing label n."""
    rows = [[1]]
    for n in range(1, limit + 1):
        row = [0] * (1 + n // threshold)
        for b in range(1, n + 1):
            choices = comb(n - 1, b - 1)
            increment = int(b >= threshold)
            for k, count in enumerate(rows[n - b]):
                row[k + increment] += choices * count
        rows.append(row)
    return rows


def trim(coeffs):
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs


def remainder(dividend, divisor, p):
    result = trim([c % p for c in dividend])
    inverse = pow(divisor[-1], -1, p)
    while len(result) >= len(divisor):
        offset = len(result) - len(divisor)
        multiplier = result[-1] * inverse % p
        for j, coefficient in enumerate(divisor):
            result[offset + j] = (result[offset + j] - multiplier * coefficient) % p
        trim(result)
    return result


def gcd_degree(left, right, p):
    while right:
        left, right = right, remainder(left, right, p)
    return len(left) - 1


def multiply_mod(left, right, modulus, p):
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return remainder(result, modulus, p)


def power_mod(base, exponent, modulus, p):
    result = [1]
    while exponent:
        if exponent % 2:
            result = multiply_mod(result, base, modulus, p)
        base = multiply_mod(base, base, modulus, p)
        exponent //= 2
    return result


def seed_degrees(row, p):
    f = trim([a % p for a in row])
    check(len(f) - 1, 5, "degree after reduction")
    derivative = trim([i * f[i] % p for i in range(1, 6)])
    check(gcd_degree(f, derivative, p), 0, "squarefree reduction")
    x_power = [0, 1]
    degrees = []
    for _ in range(2):
        x_power = power_mod(x_power, p, f, p)
        difference = x_power + [0] * max(0, 2 - len(x_power))
        difference[1] = (difference[1] - 1) % p
        degrees.append(gcd_degree(f, trim(difference), p))
    return degrees


def discriminant_mod(row, p):
    """Return (-1)^(d(d-1)/2) Res(f,f')/lc(f) with d < p."""
    f = trim([a % p for a in row])
    check(len(f), len(row), "degree retained for discriminant")
    d = len(f)-1
    check(0 < d < p, True, "degree range for discriminant")
    factor = (-1)**(d*(d-1)//2) * pow(f[-1], -1, p)
    g = [i * f[i] % p for i in range(1, d+1)]
    while len(g) > 1:
        m, n = len(f) - 1, len(g) - 1
        rest = remainder(f, g, p)
        if not rest:
            return 0
        if (m * n) % 2:
            factor = -factor
        factor = factor * pow(g[-1], m - (len(rest) - 1), p) % p
        f, g = g, rest
    return factor * pow(g[0], len(f) - 1, p) % p


def top_at(rows, j, x):
    """Evaluate H_j via its values at 0,...,j and Newton interpolation."""
    values = [Fraction(rows[5 * m + j][-1] * 120**m * factorial(m), factorial(5 * m + j))
              for m in range(j + 1)]
    result, binomial = Fraction(0), Fraction(1)
    for k in range(j + 1):
        result += binomial * values[0]
        values = [b - a for a, b in zip(values, values[1:])]
        binomial *= (x - k) / (k + 1)
    return result


def residual_row(rows, r):
    result = list(rows[r]) + [0]
    for i in range(r + 1):
        for k, coefficient in enumerate(rows[i]):
            result[k + 1] += comb(r, i) * coefficient
    return result


def legendre(a, p):
    residue = pow(a, (p - 1) // 2, p)
    return -1 if residue == p - 1 else residue


def two_cycles(rows, u):
    """Two disjoint prime cycles, with u unmarked labels left over."""
    result = list(rows[u]) + [0, 0]
    for i in range(u + 1):
        for j, coeff in enumerate(rows[i]):
            term = comb(u, i) * coeff
            result[j + 1] += 3 * term
            result[j + 2] += 2**(u-i) * term
    return result


def verify_local_sign(q):
    """Arithmetic in the progression of Section 3, not the degree-57 example."""
    check(pow(q, 2*q, 40), 1, "40 divides N")
    # p = p0 + 40t, m = m0 + 8t, e = e0 + 8t.  Use the residue
    # representative only for identities that depend on these classes.
    p0 = 23
    m0, rem = divmod(p0 + 2, 5)
    check((rem, m0 % 8), (0, 5), "m modulo 8")
    e0 = m0 - 2
    check((e0 % 8, p0 - 5*e0), (3, 8), "odd cycle and p = 5e + 8")
    # The norm formula has odd e, even e-1, and sign (-1)^(e(e-1)/2).
    check((-1)**(e0*(e0-1)//2), -1, "discriminant sign for k=2")
    two = (-1)**((p0*p0-1)//8)
    five = legendre(p0, 5)  # (5/p) = (p/5)
    check((two, five, two**3 * five), (1, -1, -1),
          "characters of 2, 5 and -e = 8/5 modulo p")
    print("Section 3: p = 23 mod 40, k=2, -e = 8/5 mod p has character -1.")


def verify_joint(rows, q, top_values, residuals):
    cubics = [[51, 607, 676, 1], [196, 2599, 3283, 19],
              [827, 12110, 17135, 232], [3795, 60795, 95442, 2377],
              [18755, 326284, 564106, 22522]]
    for u, f in enumerate(cubics, 5):
        check(two_cycles(rows, u), f, f"two-cycle cubic at u={u}")
        check(len(trim([x % 101 for x in f])), 4, "cubic degree")
        check(gcd_degree([x % 101 for x in f],
                         [i*f[i] % 101 for i in range(1, 4)], 101), 0,
              f"cubic separability at u={u}")
    check([discriminant_mod(f, 101) for f in cubics], [32, 66, 37, 41, 55],
          "discriminants of the five cubics modulo 101")
    # Cross-check R_(ell+u) and its leading coefficient directly.
    # Use an independent distinguished-block recurrence, not the cubics.
    samples = partition_rows(5, 123)
    for ell in (101, 103, 107, 109, 113):
        for u, f in enumerate(cubics, 5):
            r = ell + u
            poly = residual_row(samples, r)
            check(trim([x % ell for x in poly]), [x % ell for x in f],
                  f"two-step reduction at ell={ell}, u={u}")
            check(gcd(poly[-1], ell**2), ell, "leading valuation")
    print("All five cubics separable modulo 101; 25 two-step checks passed.")

    vectors = []
    for s in range(1, 5):
        # m = u+v+1; w = 5v+s is odd and r_j = 5u-s+5+j.
        v = 100 + (1-s) % 2
        u = 20 + v % 2
        m = u + v + 1
        lengths = [m - (1 + (5*u-s+5+j)//5) for j in range(5)]
        check(lengths, [v-int(j >= s) for j in range(5)], "orbit lengths")
        vectors.append([int(e % 2 == 0) for e in lengths])
    check(vectors, [[1, 0, 0, 0, 0], [0, 0, 1, 1, 1],
                    [1, 1, 1, 0, 0], [0, 0, 0, 0, 1]], "ramification table")
    kernel = [mask for mask in range(32)
              if all(sum(bit*((mask >> j) & 1) for j, bit in enumerate(row)) % 2 == 0
                     for row in vectors)]
    check(kernel, [0, 0b01110], "possible discriminant relations")
    check(pow(q, 2*q, 751), 511, "CRT compatibility")
    ratio = 4 * top_values[2] / top_values[1] * Fraction(residuals[1][1], residuals[2][1])
    check(ratio, Fraction(9*751, 64*7*13), "E_2(0)/E_1(0) residue")
    check([legendre(3, 751), legendre(-2, 7), legendre(1, 13)],
          [-1, -1, 1], "three reciprocity factors")
    print("Ramification rank 4; sole possible nonempty relation: {1,2,3}.")
    print("E2/E1 residue:", ratio, "with square character for p = 3 mod 751.")


def verify_57():
    all_rows = partition_rows(5, 289)
    rows = all_rows[285:]
    check([3*95, 2*143, 7*41, 2*144, 17**2], list(range(285, 290)),
          "composite indices")
    aux = [373, 307, 293, 293, 307]
    inertia = [281, 277, 283, 269]
    degrees = [[1, 2, 2, 2, 2], [2, 2, 3, 3, 3],
               [1, 1, 1, 2, 2], [4, 4, 4, 4, 5]]
    parities = [[1, 0, 0, 0, 0], [0, 0, 1, 1, 1],
                [1, 1, 1, 0, 0], [0, 0, 0, 0, 1]]
    witnesses = [359, 349, 521, 449, 331]
    for p in set(aux + inertia + witnesses):
        check(all(p % k for k in range(2, isqrt(p)+1)), True, f"prime {p}")
    for j, (row, q, lc) in enumerate(zip(rows, aux, [12, 81, 178, 82, 304])):
        f = [a % q for a in row]
        check(len(f), 58, "degree 57")
        check(f[-1], lc, "leading term at auxiliary prime")
        diff = power_mod([0, 1], q**2, f, q) + [0, 0]
        diff[1] = (diff[1]-1) % q
        check(gcd_degree(f, trim(diff), q), 0, f"no small factors in row {285+j}")
    for s, w in enumerate(inertia, 1):
        check(w % 5, s, "residue for inertia")
        for j, row in enumerate(rows):
            f = trim([a % w for a in row])
            check(f, [a % w for a in residual_row(all_rows, 285+j-w)],
                  f"one-cycle formula for P_{285+j} modulo {w}")
            check(f[0] != 0, True, "constant term")
            check(gcd(row[-1], w*w), w, "leading valuation at inertia prime")
            check(len(f)-1, degrees[s-1][j], "residual degree in Section 8")
            derivative = [i*f[i] % w for i in range(1, len(f))]
            check(gcd_degree(f, derivative, w), 0, "separability at inertia prime")
            e = 57-(len(f)-1)
            check(e, w//5-int(j >= s), "cycle length")
            check((e-1) % 2, parities[s-1][j], "parity of discriminant valuation")
            if w == 283 and j in (3, 4):
                expected = {3: ([51, 203, 1], 253, [104, 259]),
                            4: ([196, 22, 13], 197, [])}
                coeffs, discr, roots = expected[j]
                check(f, coeffs, f"P_{285+j} modulo 283")
                check(discriminant_mod(f, w), discr, "quadratic discriminant")
                check(legendre(discr, w), 1 if roots else -1, "quadratic character")
                c, b, a = f
                check([x for x in range(w) if (a*x*x + b*x + c) % w == 0],
                      roots, f"roots of P_{285+j} modulo 283")
    for j, p in enumerate(witnesses):
        disc = [discriminant_mod(row, p) for row in rows]
        if p == 349:
            check(disc, [110, 199, 94, 29, 56], "discriminants modulo 349")
        check([legendre(x, p) for x in disc], [-1 if i == j else 1 for i in range(5)],
              f"independent characters at {p}")
    print("Degree 57: small factors excluded; 20 local reductions checked.")
    print("At 283: P_288 splits; P_289 = 196 + 22t + 13t^2 is separable and irreducible.")
    print("Degree 57: independent sign witnesses at", witnesses)


def verify():
    q = 54331
    second_primes = [31, 67, 29, 101, 31]
    crt_primes = [7, 13, 23, 59, 139, 6397]
    table = [
        (457, [368, 107, 306, 133, 338]),
        (107, [56, 32, 19, 49, 83]),
        (73,  [2, 67, 5, 6, 41]),
        (137, [1, 50, 32, 106, 136]),
        (293, [124, 137, 95, 90, 120]),
    ]
    primes = {3, 5, 101, 103, 107, 109, 113, 751, q, *second_primes,
              *crt_primes, *(p for p, _ in table)}
    for p in primes:
        check(all(p % k for k in range(2, isqrt(p) + 1)), True, f"primality of {p}")

    rows = partition_rows(5, 29)
    check([r[-1] % q for r in rows[25:]], [52065, 36870, 22738, 7332, 22632],
          "leading coefficients of the five seed rows modulo q")
    for n, p in zip(range(25, 30), second_primes):
        check(seed_degrees(rows[n], q), [0, 0], f"gcd degrees at row {n} modulo {q}")
        check(seed_degrees(rows[n], p), [0, 2], f"gcd degrees at row {n} modulo {p}")
    print("Seed quintics: type (5) at 54331; type (2,3) at", second_primes)

    residuals = [residual_row(rows, r) for r in range(2, 7)]
    check(residuals, [[2, 5], [5, 15], [15, 52], [51, 203, 1], [196, 871, 13]],
          "residual coefficient rows")
    for coeffs, factors in zip(residuals[3:], [(5, 59, 139), (3, 3, 13, 6397)]):
        a, b, c = coeffs
        check(b * b - 4 * a * c, prod(factors), "factorization of residual discriminant")
    print("R_2,...,R_6 (constant coefficient first):", residuals)

    # Pairwise coprimality at the supplementary moduli and at the residue 23.
    # Reduce q^(2q) directly, without constructing N = q^(2q)-1.
    reduced_powers = [pow(q, 2 * q, p) for p in crt_primes]
    check(reduced_powers, [2, 3, 4, 22, 29, 81], "powers q^(2q) at CRT primes")
    check(all(q % p and v != 1 for p, v in zip(crt_primes, reduced_powers)),
          True, "coprimality with qN")
    check(pow(q, 2 * q, 120), 1, "120 divides N")
    verify_local_sign(q)
    check(legendre(3, 5) * legendre(1, 59) * legendre(2, 139), 1,
          "first residual discriminant character after reciprocity")
    check(legendre(1, 13) * legendre(1, 6397), 1,
          "second residual discriminant character after reciprocity")

    top_values = [top_at(rows, j, Fraction(2, 5)) for j in range(5)]
    check(top_values, [1, Fraction(16, 15), Fraction(751, 700),
                       Fraction(171371, 189000), Fraction(27279751, 39690000)],
          "H_j(2/5)")
    print("H_j(2/5) for j=0,...,4:", ", ".join(map(str, top_values)))
    check(3 * top_values[1] / top_values[0] * Fraction(residuals[0][1], residuals[1][1]),
          Fraction(16, 15), "ratio of the first two Eisenstein constants modulo p")

    print("Seed discriminants modulo the five witness primes, in order of increasing row:")
    for i, (p, expected) in enumerate(table):
        residues = [discriminant_mod(row, p) for row in rows[25:]]
        check(residues, expected, f"discriminant residues modulo {p}")
        check([legendre(a, p) for a in residues], [-1 if j == i else 1 for j in range(5)],
              f"five discriminant characters modulo {p}")
        print(f"{p:3}  {residues}")
    verify_joint(rows, q, top_values, residuals)
    verify_57()
    print("All finite certificates passed.")


if __name__ == "__main__":
    verify()
