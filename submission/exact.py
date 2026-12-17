"""Exact checks for the two horizon estimates. Python standard library."""

from fractions import Fraction as F
from math import comb


def werner(u, v):
    # Spectrum of u I - v F, dimensions of symmetric/antisymmetric sectors.
    x, y = 36 * (u - v), 28 * (u + v)
    assert min(x, y) > 0
    return F(y - x, x + y)


def relative():
    assert werner(23, 3) == F(1, 181)
    assert werner(6, 1) == F(2, 47) < werner(25000, 4427) == F(496, 9313)
    c = F(10, 13)
    assert c / 23 - (1 - c) / 3 == -F(1, 23)
    assert 8 * F(1, 362) < 1
    count = 0
    for q in (1, 2, 4, 7):
        for N in range(1, 21):
            den = 60 * N / c ** (q * N)
            root = -(-den.numerator // den.denominator)
            mu = F(15, root)
            assert root - 1 < den <= root
            assert 0 < mu < 1
            for n in range(1, N + 1):
                # All spectrum corners of the rescaled n-fold extra state.
                errors = [(1 + mu) ** k * (1 - mu) ** (n - k) - 1 for k in range(n + 1)]
                assert max(map(abs, errors)) <= c ** (q * n) / 2
                count += 1
    # Misreading the PPT threshold as adequate for the relative estimate fails.
    assert (1 + F(1)) ** 1 - 1 > c
    print(
        f"Werner parameters and {count} relative-error tests passed; boundary control detected."
    )


def dimension_four():
    g = F(1, 180000)
    a = 15 * g
    # Rational upper bound on the norm using sqrt(2)<17/12
    assert F(17, 12) ** 2 > 2
    assert F(5, 24) + g + 3 * a / 29 < F(1, 4)
    eps = 2 * a
    assert 6000 * F(68, 25) < 2**14  # e < 2.72
    assert (1 - eps) / 50 - eps - 28 * eps > F(1, 100)
    count = 0
    for N in range(1, 42):
        p = 29 * g * (4 * g) ** (N - 1) / (2 * N)
        assert 0 < p <= a
        assert p > g**N / (4 * N)
        for n in range(1, N + 1):
            # Sum only odd terms, keeping the stronger 2^(1-k) from (5).
            r = F(5, 24) + g + 2 * p / 29
            noise = sum(
                comb(n, k) * (p / 29) ** k * r ** (n - k) * F(2, 2**k)
                for k in range(1, n + 1, 2)
            )
            assert noise <= g**n / 2
            if n == N == 3:
                # Replacing r itself by 1/4 loses the slack in r + lambda.
                assert 3 * (p / 29) / 16 + (p / 29) ** 3 / 4 > g**3 / 2
            count += 1
    assert F(1, 2) == F(2, 4)
    print(f"Dimension-four odd-term tests passed: {count} (N,n) pairs.")


def swap_test():
    # Exact event vs both exponential tails via a lower-order rational bound.
    # exp(-x) <= 1/(1+x). Also test the correlated PPT alternative consisting
    # of a mixture of two deterministic product-state preparations per string.
    h = F(1, 181)
    for q in range(1, 80):
        threshold = (q * (1 + h / 2) / 2).__ceil__()

        def tail(p):
            return sum(
                comb(q, j) * p**j * (1 - p) ** (q - j) for j in range(threshold, q + 1)
            )

        s = tail((1 + h) / 2)
        ppt = (tail(F(1, 2)) + tail(F(0))) / 2
        assert ppt < s
        assert max(1 - s, ppt) <= 1 / (1 + q * h * h / 8)
    print(
        "79 swap-count event tests passed (rational relaxation of exponential tails)."
    )


if __name__ == "__main__":
    relative()
    dimension_four()
    swap_test()
