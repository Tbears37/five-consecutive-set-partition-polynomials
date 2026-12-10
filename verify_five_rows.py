"""Numerical certificates for the five consecutive large-block partition polynomials.

Run: python verify_five_rows.py     (Python 3.8 or newer; standard library)
Coefficients in a list are in ascending order of the power of t.
"""

from fractions import Fraction
from math import comb, factorial, isqrt, prod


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
    """The quintic discriminant is Res(f,f')/lc(f)."""
    f = trim([a % p for a in row])
    check(len(f), 6, "quintic length")
    factor = pow(f[-1], -1, p)
    g = [i * f[i] % p for i in range(1, 6)]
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
    primes = {3, 5, q, *second_primes, *crt_primes, *(p for p, _ in table)}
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
    print("All finite certificates passed.")


if __name__ == "__main__":
    verify()
