"""Supplementary check of Theorem 7.1 over the full convolution range.

Congruences modulo four for non-Rascoe partitions -- Online Resource 1.

prove_square_scaling_29.py proves Theorem 7.1 through Sturm's theorem: it
checks the weight-two form F of Section 7.4 modulo 2 through the Sturm
bound. This program checks the conclusion directly, without the modular
form. It computes the exact integers

    K5(N) = sum_{t=1}^{(N-1)/2} d5(N - 2t) d5(t)

for every odd N up to 29 * 46080 = 1336320, the whole range of the input
expansion in prove_square_scaling_29.py, and verifies

    K5(N) - K5(N / 29^2) = 2 (nu5(m) + d5(m))  (mod 4),   m = N / 29^v29(N),

at every odd N in that range divisible by 29 (with K5 of a nonintegral
argument equal to zero). It also checks that K5(N) - Q(N) is even for every
odd N coprime to five in the range (Proposition 6.3).

The convolution K5 is the coefficient sequence of D_o(q) D(q^2). It is
computed exactly by a number-theoretic transform modulo two NTT primes and
the Chinese remainder theorem. Every coefficient is a nonnegative integer
at most (sum_{n <= N} d5(n))^2, which the program checks is below half the
product of the two primes, so the reconstruction is exact. A third prime
gives an independent consistency check, and a direct summation verifies a
sample of coefficients. No floating-point arithmetic is used.

Run:  python3 verify_convolution_ntt.py
Requires Python 3 and NumPy.
"""
import time

import numpy as np

if not __debug__:
    raise SystemExit('Run without Python -O: this verifier uses assertions.')

P = 29
STURM_BOUND = 46080
N = P * STURM_BOUND                     # 1336320
SIZE = 1 << 22                          # transform length; exceeds degree 2N
assert 2 * N < SIZE

# NTT-friendly primes p = c * 2^k + 1 with primitive root 3.
PRIMES = (998244353, 469762049, 167772161)


# ---------------------------------------------------------------------------
# Arithmetic functions by sieving.

def divisor_sieve(limit, keep):
    """Number of divisors d of n with keep(d), for 0 <= n <= limit."""
    out = np.zeros(limit + 1, dtype=np.int64)
    for d in range(1, limit + 1):
        if keep(d):
            out[d::d] += 1
    return out


# ---------------------------------------------------------------------------
# Exact number-theoretic transform (iterative radix-2, vectorised).

def ntt(values, prime, inverse=False):
    a = np.array(values, dtype=np.uint64) % np.uint64(prime)
    n = a.size
    bits = n.bit_length() - 1
    rev = np.zeros(n, dtype=np.int64)
    for i in range(bits):
        rev |= ((np.arange(n) >> i) & 1) << (bits - 1 - i)
    a = a[rev]
    p = np.uint64(prime)
    root = pow(3, (prime - 1) // n, prime)
    if inverse:
        root = pow(root, prime - 2, prime)
    length = 2
    while length <= n:
        half = length // 2
        w = pow(root, n // length, prime)
        twiddle = np.empty(half, dtype=np.uint64)
        cur = 1
        for j in range(half):
            twiddle[j] = cur
            cur = cur * w % prime
        a = a.reshape(-1, length)
        lo = a[:, :half].copy()
        hi = a[:, half:] * twiddle % p
        a[:, :half] = (lo + hi) % p
        a[:, half:] = (lo + p - hi) % p
        a = a.reshape(-1)
        length *= 2
    if inverse:
        a = a * np.uint64(pow(n, prime - 2, prime)) % p
    return a


def convolve_mod(f, g, prime):
    fa = np.zeros(SIZE, dtype=np.uint64)
    ga = np.zeros(SIZE, dtype=np.uint64)
    fa[:f.size] = f
    ga[:g.size] = g
    prod = ntt(fa, prime) * ntt(ga, prime) % np.uint64(prime)
    return ntt(prod, prime, inverse=True)[:N + 1]


def self_test():
    """Check the transform against schoolbook multiplication."""
    rng = np.random.default_rng(1)
    f = rng.integers(0, 1000, 300)
    g = rng.integers(0, 1000, 300)
    exact = np.convolve(f, g)
    for prime in PRIMES:
        fa = np.zeros(1024, dtype=np.uint64)
        ga = np.zeros(1024, dtype=np.uint64)
        fa[:300] = f
        ga[:300] = g
        got = ntt(ntt(fa, prime) * ntt(ga, prime) % np.uint64(prime),
                  prime, inverse=True)[:exact.size]
        assert np.array_equal(got.astype(np.int64), exact % prime)


# ---------------------------------------------------------------------------

def main():
    start = time.time()
    self_test()

    d5 = divisor_sieve(N, lambda d: d % 5 != 0)
    nu5 = divisor_sieve(N, lambda d: d % 5 in (2, 3))

    # D_o(q) = sum over odd n of d5(n) q^n;  D(q^2) = sum d5(t) q^{2t}.
    f = np.zeros(N + 1, dtype=np.int64)
    f[1::2] = d5[1::2]
    g = np.zeros(N + 1, dtype=np.int64)
    g[2::2] = d5[1:N // 2 + 1]

    bound = int(d5[1:].sum()) ** 2
    p1, p2, p3 = PRIMES
    assert 2 * bound < p1 * p2, 'CRT range too small'

    r1 = convolve_mod(f, g, p1).astype(object)
    r2 = convolve_mod(f, g, p2).astype(object)
    r3 = convolve_mod(f, g, p3).astype(np.int64)
    inv = pow(p1, -1, p2)
    K = [int(a) + p1 * ((int(b) - int(a)) * inv % p2) for a, b in zip(r1, r2)]
    assert all(0 <= k <= bound for k in K)
    assert all(k % p3 == int(c) for k, c in zip(K, r3)), 'third prime mismatch'
    print(f'Exact convolution K5(N) for all N <= {N} by NTT modulo {p1} and '
          f'{p2}; consistent modulo {p3}.', flush=True)

    # Direct summation for a spread of indices, including the largest.
    sample = sorted(set(list(range(1, 2001, 2)) + list(range(N - 1999, N + 1, 2))
                        + list(range(29, N + 1, 29 * 2 * 997))))
    for n in sample:
        direct = sum(int(d5[n - 2 * t]) * int(d5[t])
                     for t in range(1, (n - 1) // 2 + 1))
        assert K[n] == direct, n
    print(f'Direct summation agrees at {len(sample)} sampled indices.',
          flush=True)

    # Theorem 7.1 at every odd multiple of 29 up to N.
    checked = 0
    for n in range(P, N + 1, 2 * P):
        m = n
        while m % P == 0:
            m //= P
        lower = K[n // (P * P)] if n % (P * P) == 0 else 0
        lhs = (K[n] - lower) % 4
        rhs = 2 * (int(nu5[m]) + int(d5[m])) % 4
        assert lhs == rhs, n
        checked += 1
    print(f'Theorem 7.1 holds at all {checked} odd multiples of 29 '
          f'up to {N}.', flush=True)

    # Proposition 6.3: K5(N) - Q(N) is even (N odd, coprime to five).
    q0 = np.zeros(N + 1, dtype=np.int64)
    d = np.arange(1, N + 1, 2)
    q0[1::2] = (d - 1) // 2 + 2 * (d // 5) - 3 * (d // 10)
    Q = np.zeros(N + 1, dtype=np.int64)
    for k in range(1, N + 1, 2):
        if k % 5:
            Q[k::2 * k] += q0[k]
    parity = 0
    for n in range(1, N + 1, 2):
        if n % 5:
            assert (K[n] - int(Q[n])) % 2 == 0, n
            parity += 1
    print(f'K5(N) - Q(N) is even at all {parity} odd N <= {N} coprime to 5.')
    print(f'Total time {time.time() - start:.1f} seconds.')


if __name__ == '__main__':
    main()
