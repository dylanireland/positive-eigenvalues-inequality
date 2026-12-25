#!/usr/bin/env python3
"""Second program for the paper "Graphs with few negative eigenvalues" (Python 3, no packages).

It shares no code with verify.py and uses other methods: decimal numbers with 50 digits for the table, and
elimination in fractions instead of polynomials and rotations for the signs of eigenvalues.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations
from random import Random

getcontext().prec = 50
MARGIN = Decimal("0.001")


def check(condition, text):
    if not condition:
        raise SystemExit("ERROR in " + text)


# ---------- the table, with logarithms

def logarithm_of_product(q, F, n, use_inequality=True):
    """The number g of the paper, and the difference of the two sides of the slope condition."""
    d, N = Decimal(n - 1 - F), Decimal(n - q - 1)
    m = Decimal((q + 1) * (q + 2) // 2) if use_inequality else N
    check(m <= N, "the size of N")
    Q, n = Decimal(q), Decimal(n)
    c = Q / m
    P = (((1 + c) * Q * d * (n - d) - c * d * d).sqrt() - d) / (1 + c)
    check(abs((d + P)**2 + c * P**2 - Q * d * (n - d)) < Decimal("1e-30") * n**3, "the quadratic equation")
    a = 1 / N + ((1 / m - 1 / N) * (N - 1) / N).sqrt()
    g = d.ln() + N * P.ln() + a.ln() + (N - 1) * ((1 - a) / (N - 1)).ln() + Q * ((d + P) / Q).ln()
    h = max(Decimal(0), Q * (n - 2 * d))
    slope = N * (1 - h / (2 * d)) - (1 + c) * (Q * (n - d) / d).sqrt() - Q * h / (2 * d) - Q * c
    return g, slope


def table():
    for q, F, bounds in ((6, 21, "50 99 186 354 711 1545 3672 9582"),
                         (5, 15, "34 64 115 209 385 763 1648 3906 10181")):
        line = []
        for n in map(int, bounds.split()):
            g, slope = logarithm_of_product(q, F, n)
            check(g < -MARGIN and slope > MARGIN, "row q = %d" % q)
            line.append("%d:%.4f" % (q, g))
            q, F = q + 1, n - 1
        print("table, q:g   ", " ".join(line))
    q, F = 6, 21
    for n in (54, 123, 276, 641, 1585):
        g, slope = logarithm_of_product(q, F, n, use_inequality=False)
        check(g < -MARGIN and slope > MARGIN, "row q = %d without the inequality" % q)
        q, F = q + 1, n - 1
    print("table without the inequality: 54, 123, 276, 641, 1585")


def w7():
    """The numbers in the comparison with W(7)."""
    small = (Decimal(29).sqrt() - 5) / 2
    left = (4 + 14 + 6 * small)**2
    right = 28 * (16 + 14 + 6 * small**2)
    check(12 + 4 + 14 + 6 * small == 6 * (small + 5), "the trace of W(7)")
    check(Decimal("366.9") < left < 367 and Decimal("846.2") < right < Decimal("846.3")
          and Decimal("0.433") < left / right < Decimal("0.434"), "the numbers for W(7)")
    print("W(7): %.3f against %.3f" % (left, right))


def pocket_calculator():
    """The numbers in the example NPO(7) <= 50, each one rounded upwards in the paper."""
    x = Decimal
    check(x("59.07")**2 + x(3) / 14 * x("31.07")**2 > 6 * 28 * 22, "example, P and s")
    a = (4 + x(360).sqrt()) / 172
    check(abs(86 * a * a - 4 * a - 1) < x("1e-40"), "example, a")
    terms = [(x(28).ln(), "3.3323"), (43 * x("31.07").ln(), "147.7585"),
             (a.ln() + 42 * ((1 - a) / 42).ln(), "-165.0168"), (6 * (x("59.07") / 6).ln(), "13.7218")]
    for value, bound in terms:
        check(value < x(bound) and x(bound) - value < x("0.001"), "example, " + bound)
    check(sum(x(bound) for _, bound in terms) == x("-0.2042"), "example, sum")
    check(x("1.215") * x("2.172") + x("1.286") < x("3.93") and x(17) / 14 < x("1.215")
          and (x(6 * 22) / 28).sqrt() < x("2.172") and x(18) / 14 < x("1.286"), "example, slope")
    print("example NPO(7) <= 50: all roundings are right, sum -0.2042")


# ---------- signs of eigenvalues by elimination in fractions

def inertia(matrix):
    """Numbers of positive, zero and negative eigenvalues of a symmetric matrix (Lagrange, Sylvester)."""
    a = [[Fraction(x) for x in line] for line in matrix]
    plus = minus = 0
    while a:
        n = len(a)
        k = next((i for i in range(n) if a[i][i]), None)
        if k is not None:
            pivot = a[k][k]
            plus, minus = plus + (pivot > 0), minus + (pivot < 0)
            rest = [i for i in range(n) if i != k]
            a = [[a[i][j] - a[i][k] * a[k][j] / pivot for j in rest] for i in rest]
            continue
        pair = next(((i, j) for i in range(n) for j in range(i) if a[i][j]), None)
        if pair is None:
            return plus, n, minus
        k, l = pair                                 # the block (0 x; x 0) has one positive and one negative eigenvalue
        x = a[k][l]
        plus, minus = plus + 1, minus + 1
        rest = [i for i in range(n) if i not in pair]
        a = [[a[i][j] - (a[i][k] * a[l][j] + a[i][l] * a[k][j]) / x for j in rest] for i in rest]
    return plus, 0, minus


def shifted(a, x):
    return [[v - x if i == j else v for j, v in enumerate(line)] for i, line in enumerate(a)]


def positive_eigenvalues(a, steps=14):
    """For every positive eigenvalue an interval that contains it, by counting signs of a - x."""
    n = len(a)
    found = []

    def split(low, high, above_low, above_high):
        if above_low == above_high:
            return
        if high - low <= Fraction(n, 2**steps):
            found.extend([(low, high)] * (above_low - above_high))
            return
        middle = (low + high) / 2
        above = inertia(shifted(a, middle))[0]
        split(middle, high, above, above_high)
        split(low, middle, above_low, above)
    split(Fraction(0), Fraction(n), inertia(a)[0], 0)
    return found                                    # from the largest to the smallest


def random_graph(rng, n):
    density = rng.random()
    a = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        a[i][j] = a[j][i] = int(rng.random() < density)
    return a


def lines_on_cubic_surface():
    """27 lines a_i, b_i, c_ij; two are adjacent if they meet. Strongly regular with eigenvalues 10, 1, -5."""
    things = [("a", {i}) for i in range(6)] + [("b", {i}) for i in range(6)] + [("c", set(s)) for s in combinations(range(6), 2)]

    def meet(x, y):
        (s, u), (t, v) = x, y
        if s == t:
            return int(s == "c" and not u & v)
        if "c" in (s, t):
            return int(bool(u & v))
        return int(u != v)
    return [[meet(x, y) for y in things] for x in things]


def inequality():
    rng = Random(11)
    count = 0
    while count < 120:
        a = random_graph(rng, rng.randint(3, 7))
        rest = inertia(a)[0] - 1
        if rest < 1:
            continue
        count += 1
        # very small eigenvalues need finer intervals than the test uses; then the test is repeated with them
        fine = 14
        while min(low for low, _ in positive_eigenvalues(a, fine)) == 0:
            fine += 4
        intervals = positive_eigenvalues(a, fine)[1:]
        q = inertia(a)[2]
        check(sum(high for _, high in intervals)**2
              <= Fraction((q + 1) * (q + 2), 2) * sum(low * low for low, _ in intervals), "the inequality")
    g = lines_on_cubic_surface()
    signs = [inertia(shifted(g, Fraction(x))) for x in (10, 1, -5)]
    check([s[1] for s in signs] == [1, 20, 6], "the spectrum of the 27 lines")
    print("inequality: 120 random graphs with interval bounds; 27 lines on a cubic surface: 20^2 against 28 * 20")


def count_of_positive_eigenvalues():
    """X = x_1 x_1^T + ... + x_q x_q^T - x_0 x_0^T: X o X + X has at most (q+1)(q+2)/2 positive eigenvalues."""
    rng = Random(12)
    most = {}
    for q, n in ((1, 7), (2, 10), (3, 14)):
        for _ in range(12):
            x = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(q + 1)]
            big = [[sum(v[i] * v[j] for v in x[1:]) - x[0][i] * x[0][j] for j in range(n)] for i in range(n)]
            plus = inertia([[y * y + y for y in line] for line in big])[0]
            check(plus <= (q + 1) * (q + 2) // 2, "the count for q = %d" % q)
            most[q] = max(most.get(q, 0), plus)
    print("count of positive eigenvalues of X o X + X: largest values", most, "allowed 3, 6, 10")


# ---------- the lemmas for the subexponential bound

def two_halves():
    rng = Random(13)
    for _ in range(300):
        a, b = random_graph(rng, rng.randint(1, 6)), random_graph(rng, rng.randint(1, 6))
        least = inertia(a)[2] + inertia(b)[2] - 1
        for x in (0, 1):
            joined = [line + [x] * len(b) for line in a] + [[x] * len(a) + line for line in b]
            check(inertia(joined)[2] >= least, "the lemma on two halves")
    print("two halves: 300 pairs of graphs, joined and not joined")


def sampling():
    """The random set S of the sampling lemma, for graphs with k classes of a vertices each and all edges between different
    classes. The smallest eigenvalue is -a, k-1 times, so c = 1/k and r = k-1. The set has to be good (negative definite form
    and at most s vertices) with probability at least 1/4."""
    rng = Random(14)
    for k, a in ((2, 1000), (3, 9000)):
        r, m = k - 1, k * a
        s = 64 * r * r * k**4
        check(m > s, "the size of the example")
        p = s / (2 * m)
        good = trials = 0
        while trials < 24:
            trials += 1
            sizes = [sum(rng.random() < p for _ in range(a)) for _ in range(k)]
            # the vectors e_i - e_(i+1) on the classes span the eigenspace; the form of A on S in this basis:
            basis = [[1 if j == i else -1 if j == i + 1 else 0 for j in range(k)] for i in range(r)]
            form = [[sum(x[i] * sizes[i] * y[j] * sizes[j] for i in range(k) for j in range(k) if i != j)
                     for y in basis] for x in basis]
            if inertia(form)[2] == r and sum(sizes) <= s:
                good += 1
        check(4 * good >= trials, "the sampling lemma")
        print("sampling lemma: %d classes, m = %d, s = %d, %d of %d random sets are good" % (k, m, s, good, trials))


def rounding():
    """The estimate for t in the rectangle lemma, for many g and K."""
    pi = Decimal("3.14159265358979323846264338327950288419716939937511")
    for g in (1, 2, 5, 9, 17, 100, 1000):
        for K in (1, 2, 37, 37 * 16, 10**6, 10**20):
            t = (pi * g / 4 * Decimal(2 * K).ln()).to_integral_value(rounding="ROUND_CEILING")
            e = 2 / (pi * g)
            check(t * ((1 - e) / (1 + e)).ln() <= -Decimal(2 * K).ln(), "the rectangle lemma")
    print("rectangle lemma: the estimate for t, 42 pairs g, K")


if __name__ == "__main__":
    table()
    w7()
    pocket_calculator()
    count_of_positive_eigenvalues()
    inequality()
    two_halves()
    sampling()
    rounding()
    print("CONFIRMED")
