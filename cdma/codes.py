"""Spreading codes (m-sequences, Gold, Walsh) and their correlation functions.

All codes are returned in bipolar form (+1/-1): bit 0 -> +1, bit 1 -> -1.
"""
import numpy as np
from scipy.linalg import hadamard

# Preferred pairs of primitive polynomials, given as exponents of x (top degree first).
# x^5 + x^2 + 1  and  x^5 + x^4 + x^3 + x^2 + 1   -> Gold length 31
# x^7 + x^3 + 1  and  x^7 + x^3 + x^2 + x + 1     -> Gold length 127
PREFERRED = {
    5: ([5, 2, 0], [5, 4, 3, 2, 0]),
    7: ([7, 3, 0], [7, 3, 2, 1, 0]),
}


def mseq_bits(poly, seed=None):
    """Maximal-length sequence (0/1) from a primitive polynomial.

    poly: exponents of the feedback polynomial, e.g. [5, 2, 0] for x^5 + x^2 + 1.
    Recurrence: a[n+m] = XOR of a[n+e] for every e in poly except m.
    Period = 2^m - 1.
    """
    m = max(poly)
    taps = [e for e in poly if e != m]
    N = 2 ** m - 1
    a = np.zeros(N + m, dtype=np.int8)
    a[:m] = 1 if seed is None else seed          # any non-zero initial state
    for n in range(N):
        a[n + m] = np.bitwise_xor.reduce(a[[n + e for e in taps]])
    return a[:N]


def bipolar(bits):
    return 1 - 2 * np.asarray(bits, dtype=float)


def mseq(poly):
    return bipolar(mseq_bits(poly))


def gold_codes(m):
    """Full Gold family for degree m: the two m-sequences plus their XOR at every shift (N + 2 codes)."""
    p1, p2 = PREFERRED[m]
    u, v = mseq_bits(p1), mseq_bits(p2)
    fam = [u, v] + [u ^ np.roll(v, -k) for k in range(len(u))]
    return bipolar(np.array(fam))


def walsh_codes(N):
    """Rows of the N x N Sylvester-Hadamard matrix (N a power of 2)."""
    return hadamard(N).astype(float)


def periodic_xcorr(a, b):
    """theta_ab[k] = sum_n a[n] b*[(n+k) mod N], computed with FFTs. Returns length-N array."""
    return np.real(np.fft.ifft(np.conj(np.fft.fft(a)) * np.fft.fft(b)))


def aperiodic_xcorr(a, b):
    """Full aperiodic (one-shot) cross-correlation, lags -(N-1)..(N-1)."""
    return np.correlate(b, a, mode="full")
