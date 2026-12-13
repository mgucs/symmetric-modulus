"""Exact, dependency-free arithmetic for the two polynomials and the path examples."""
from fractions import Fraction as F
from math import comb


def transformed(coeffs, a, b, c, d):
    """Coefficients of (c+d*y)^n f((a+b*y)/(c+d*y)), in ascending order."""
    n = len(coeffs) - 1
    result = [0] * (n + 1)
    for i, value in enumerate(coeffs):
        for j in range(i + 1):
            left = comb(i, j) * a**(i-j) * b**j
            for k in range(n-i + 1):
                right = comb(n-i, k) * c**(n-i-k) * d**k
                result[j+k] += value * left * right
    return result


def polynomials():
    # Build P and Q directly from their factored expressions by interpolation
    # at 15 integers. Both have degree at most 14.
    g, a, b = F(10, 9), F(1, 3), F(12, 25)
    delta = 1/(4*g) - a*a
    P, Q = [0]*15, [0]*15
    for x in range(15):
        u, v = x**4 + 1, x**4 - 1
        p = x**6*(a*a*u*u + 2*a*b*u*v - delta*v*v) + (g-x**3)*u*u
        q = (x**3-1)**2*u*u - (2*b*b+delta)*(x**6+1)*v*v - 2*a*b*(x**6-1)*u*v
        basis = [F(1)]
        for t in range(15):
            if t == x:
                continue
            basis = [(high - t*low)/(x-t) for high, low in
                     zip([0]+basis, basis+[0])]
        for i, z in enumerate(basis):
            P[i] += 1800*p*z
            Q[i] += 45000*q*z
    if not all(z.denominator == 1 for z in P+Q):
        raise ArithmeticError("nonintegral scaled coefficient")
    return list(map(int, P)), list(map(int, Q))


def path(weights):
    # x_0 = x_n = 0, t_i = x_i x_{n-i}, d_i = x_i^2 + x_{n+1-i}^2
    x = [0] + weights + [0]
    n = len(x) - 1
    t = [x[i]*x[n-i] for i in range(n+1)]
    d = [x[i]**2 + x[n+1-i]**2 for i in range(1, n+1)]
    return F(sum((t[i-1]+t[i])**2 for i in range(1, n+1)),
             sum(z*z for z in d))


def main():
    P, Q = polynomials()
    if Q != Q[::-1]:
        raise ArithmeticError("reciprocity")
    rows = [transformed(P, 0, 1, 1, 1), transformed(P, 1, 5, 1, 4),
            transformed(P, 5, 1, 4, 0), transformed(Q, 1, 1, 1, 0)]
    for i, row in enumerate(rows):
        print(("P1", "P2", "P3", "Q1")[i], row)
    minima = [min(r) for r in rows[:3]] + [min(rows[3][2:])]
    if rows[3][:2] != [0, 0] or minima != [1600, 1600, 571, 4739]:
        raise ArithmeticError("coefficient test failed")
    print("minimum coefficients:", minima)
    r4, r6 = path([5, 8, 3]), path([10, 33, 51, 20, 3])
    if (r4, r6) != (F(3233, 2977), F(11111121, 10221605)):
        raise ArithmeticError("path ratios")
    if not F(9, 8) < r4**2 < r6**2 < F(100, 81):
        raise ArithmeticError("ordering")
    print("squared ratios:", r4, r6)
    print("VERIFIED")


if __name__ == "__main__":
    main()
