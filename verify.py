#!/usr/bin/env python3
"""Checks for the paper "Graphs with few negative eigenvalues" (Python 3, no packages).

Part 1 is needed for the table of the paper: every row is proved by a comparison of whole numbers, without rounding.
Parts 2 to 5 test statements of the paper on examples. The proofs do not depend on them.
"""
import itertools
import math
import random
from fractions import Fraction

SCALE = 10**9


def fail(text):
    raise SystemExit("ERROR: " + text)


# ---------------------------------------------------------------- part 1: the table

def largest(condition, low, high):
    """The largest integer x with low <= x < high and condition(x), if the condition is true up to some point."""
    while high - low > 1:
        middle = (low + high) // 2
        if condition(middle):
            low = middle
        else:
            high = middle
    return low


def quantities(q, F, n, use_inequality=True):
    d, N, R = n - 1 - F, n - q - 1, (q + 1) * (q + 2) // 2
    m = min(N, R) if use_inequality else N
    if n < F + 2 or d * (q + 1) >= q * n:
        fail("the row is not of the right form")
    # p / SCALE is just below the root P0 of (d+P)^2 + (q/m) P^2 = q d (n-d), and (p+1) / SCALE is above it
    right = q * d * (n - d) * SCALE**2 * m
    p = largest(lambda x: (d * SCALE + x)**2 * m + q * x * x < right, 0, q * n * SCALE)
    # u / SCALE is at most a = 1/N + sqrt((1/m - 1/N)(N-1)/N), and (u+1) / SCALE is above it
    bound = (N - m) * (N - 1) * SCALE**2
    u = largest(lambda x: x * N <= SCALE or (x * N - SCALE)**2 * m <= bound, 0, SCALE)
    return d, N, m, p, u


def product_below_one(q, d, N, p, u):
    """Is d * P^N * a * ((1-a)/(N-1))^(N-1) * ((d+P)/q)^q < 1 for P = p/SCALE and a = u/SCALE?"""
    left = d * p**N * u * (SCALE - u)**(N - 1) * (d * SCALE + p)**q
    right = SCALE**(2 * N + q) * (N - 1)**(N - 1) * q**q
    return left < right


def slope_condition(q, n, d, N, m):
    """The first condition of the proposition, squared so that only fractions occur."""
    c, h = Fraction(q, m), max(0, q * (n - 2 * d))
    slope = N * (1 - Fraction(h, 2 * d)) - Fraction(q * h, 2 * d) - q * c
    return slope > 0 and slope**2 > (1 + c)**2 * Fraction(q * (n - d), d)


def row_is_proved(q, F, n, use_inequality=True):
    """The product grows with P and falls with a (for a >= 1/N), so P is rounded up and a is rounded down."""
    d, N, m, p, u = quantities(q, F, n, use_inequality)
    if not slope_condition(q, n, d, N, m):
        return False
    if m == N:                                  # then a = 1/N, and the bound for the product of the t_i is N^(-N)
        return d * (p + 1)**N * (d * SCALE + p + 1)**q < N**N * SCALE**(N + q) * q**q
    return u * N >= SCALE and product_below_one(q, d, N, p + 1, u)


def row_fails(q, F, n):
    """One of the two conditions is certainly false: now P is rounded down and a is rounded up."""
    d, N, m, p, u = quantities(q, F, n)
    return not slope_condition(q, n, d, N, m) or not product_below_one(q, d, N, p, u + 1)


CHAINS = {
    "from f(5) = 21": (5, 21, [50, 99, 186, 354, 711, 1545, 3672, 9582]),
    "from f(4) = 15": (4, 15, [34, 64, 115, 209, 385, 763, 1648, 3906, 10181]),
}


def part1():
    for name, (q, F, orders) in CHAINS.items():
        for n in orders:
            q += 1
            if not row_is_proved(q, F, n):
                fail("row q = %d, F = %d, n = %d" % (q, F, n))
            if not row_fails(q, F, n - 1):
                fail("n - 1 would work in row q = %d" % q)
            F = n - 1
        print("part 1:", name, "NPO(k) <=", ", ".join(str(n) for n in orders), "for k up to", q + 1)
    q, F = 5, 21
    weaker = [54, 123, 276, 641, 1585]
    for n in weaker:
        q += 1
        if not row_is_proved(q, F, n, use_inequality=False):
            fail("row q = %d without the inequality" % q)
        F = n - 1
    print("part 1: without the inequality, from f(5) = 21:", ", ".join(str(n) for n in weaker), "for k up to", q + 1)


# ---------------------------------------------------------------- tools for the tests

def graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        a = [[0] * n for _ in range(n)]
        for k, (i, j) in enumerate(pairs):
            if bits >> k & 1:
                a[i][j] = a[j][i] = 1
        yield a


def eigenvalues(matrix):
    """Jacobi's method, floating point."""
    a = [[float(x) for x in line] for line in matrix]
    n = len(a)
    for _ in range(60):
        if sum(a[i][j]**2 for i in range(n) for j in range(i)) < 1e-22:
            break
        for i in range(n):
            for j in range(i + 1, n):
                if abs(a[i][j]) < 1e-300:
                    continue
                theta = (a[j][j] - a[i][i]) / (2 * a[i][j])
                t = (1 if theta >= 0 else -1) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for line in a:
                    line[i], line[j] = c * line[i] - s * line[j], s * line[i] + c * line[j]
                x, y = a[i], a[j]
                a[i] = [c * v - s * w for v, w in zip(x, y)]
                a[j] = [s * v + c * w for v, w in zip(x, y)]
    return sorted((a[i][i] for i in range(n)), reverse=True)


def characteristic_polynomial(a):
    """Coefficients of det(xI - a), highest first, in whole numbers (Faddeev and LeVerrier)."""
    n = len(a)
    coefficients = [1]
    m = [[int(i == j) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        am = [[sum(a[i][l] * m[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c = -sum(am[i][i] for i in range(n)) // k
        coefficients.append(c)
        m = [[am[i][j] + (c if i == j else 0) for j in range(n)] for i in range(n)]
    return coefficients


def number_negative(a):
    """All zeros are real, so by Descartes the sign changes of p(-x) count the negative ones."""
    signs = [c * (-1)**k > 0 for k, c in enumerate(characteristic_polynomial(a)) if c]
    return sum(x != y for x, y in zip(signs, signs[1:]))


# ---------------------------------------------------------------- part 2: the inequality

def quotient(a):
    """Left side divided by right side of the inequality; it has to be at most 1."""
    values = eigenvalues(a)
    q = sum(v < -1e-9 for v in values)
    rest = [v for v in values[1:] if v > 1e-9]
    if not rest:
        return 0.0
    return sum(rest)**2 / (Fraction((q + 1) * (q + 2), 2) * sum(v * v for v in rest))


def kneser(m):
    pairs = list(itertools.combinations(range(m), 2))
    return [[int(not set(x) & set(y)) for y in pairs] for x in pairs]


def w_graph(k):
    things = [(i,) for i in range(k)] + list(itertools.combinations(range(k), 2))

    def adjacent(x, y):
        common = len(set(x) & set(y))
        if x == y:
            return 0
        return int(len(x) + len(y) == 2 or (len(x) + len(y) == 3 and common == 1) or (len(x) + len(y) == 4 and common == 0))
    return [[adjacent(x, y) for y in things] for x in things]


def part2():
    worst = 0
    count = 0
    for n in range(1, 6):
        for a in graphs(n):
            count += 1
            worst = max(worst, quotient(a))
    rng = random.Random(1)
    for _ in range(300):
        n = rng.randint(6, 12)
        density = rng.random()
        a = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i):
                a[i][j] = a[j][i] = int(rng.random() < density)
        count += 1
        worst = max(worst, quotient(a))
    if worst > 1 + 1e-9:
        fail("the inequality is violated")
    for m in range(5, 9):
        if abs(quotient(kneser(m)) - (m - 3) / (m + 1)) > 1e-9:
            fail("Kneser graph, m = %d" % m)
    print("part 2: inequality tested on %d graphs, largest quotient %.3f; Kneser graphs K(m,2) give (m-3)/(m+1); W(7) gives %.3f"
          % (count, worst, quotient(w_graph(7))))


# ---------------------------------------------------------------- part 3: the variance in the sampling lemma

def part3():
    """For every matrix C with diagonal 0 the variance of the sum of C_uw over ordered pairs in a random set S is
    (p^3-p^4) sum T_u^2 + p^2 (1-p)^2 D. The left side is computed from all subsets, in fractions."""
    rng = random.Random(2)
    for _ in range(40):
        n = rng.randint(2, 6)
        p = Fraction(rng.randint(1, 9), 10)
        c = [[0 if i == j else rng.randint(-4, 4) for j in range(n)] for i in range(n)]
        mean = square = Fraction(0)
        for bits in range(1 << n):
            s = [i for i in range(n) if bits >> i & 1]
            weight = p**len(s) * (1 - p)**(n - len(s))
            value = sum(c[u][w] for u in s for w in s)
            mean += weight * value
            square += weight * value * value
        t = [sum(c[u][w] + c[w][u] for w in range(n)) for u in range(n)]
        d = sum(c[u][w]**2 + c[u][w] * c[w][u] for u in range(n) for w in range(n))
        formula = (p**3 - p**4) * sum(x * x for x in t) + p**2 * (1 - p)**2 * d
        if square - mean**2 != formula:
            fail("variance formula")
    print("part 3: variance formula of the sampling lemma, 40 matrices, exact")


# ---------------------------------------------------------------- part 4: two halves, and the last step of the proof

def part4():
    small = [a for n in range(1, 5) for a in graphs(n)]
    rng = random.Random(3)
    pairs = [(rng.choice(small), rng.choice(small)) for _ in range(1500)]
    for a, b in pairs:
        need = number_negative(a) + number_negative(b) - 1
        for x in (0, 1):
            both = [line + [x] * len(b) for line in a] + [[x] * len(a) + line for line in b]
            if number_negative(both) < need:
                fail("lemma on two halves")
    k3 = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
    two_edges = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
    path = [[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]]
    if [number_negative(a) for a in (k3, two_edges, path)] != [2, 2, 2]:
        fail("K3, 2K2, P4")
    checked = 0
    for n in range(1, 6):
        for a in graphs(n):
            small_sets = [s for r in (3, 4) for s in itertools.combinations(range(n), r)]
            if any(number_negative([[a[i][j] for j in s] for i in s]) >= 2 for s in small_sets):
                continue
            checked += 1
            independent = max(len(s) for r in range(1, n + 1) for s in itertools.combinations(range(n), r)
                              if not any(a[i][j] for i in s for j in s))
            if 2 * independent < n:
                fail("independent set in the last step")
    print("part 4: 1500 pairs of graphs joined in both ways; last step tested on %d graphs with at most 5 vertices" % checked)


# ---------------------------------------------------------------- part 5: the numbers in the proof of the subexponential bound

def part5():
    for q in list(range(2, 3000)) + [10**4, 10**5 + 7, 10**6 + 3]:
        L = 0
        while 2**L < q:
            L += 1
        r = [q + 1]
        for _ in range(L):
            r.append((r[-1] + 2) // 2)          # the least integer that is at least (r+1)/2
        s = [2**(L - i) * 64 * (q + 1)**2 * q**4 for i in range(L + 1)]
        good = r[L] == 2 and all(2 * r[i + 1] - 1 >= r[i] and 2 * s[i + 1] == s[i] for i in range(L))
        good = good and all(s[i] >= 64 * r[i]**2 * q**4 and s[i] <= 2 * q * s[L] for i in range(L + 1))
        good = good and sum(math.sqrt(x - 1) for x in r[:L]) <= 3.5 * math.sqrt(q) + L
        if not good:
            fail("numbers for q = %d" % q)
    print("part 5: the numbers r_i and s_i for q = 2, ..., 2999 and three larger q")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
    print("CONFIRMED")
