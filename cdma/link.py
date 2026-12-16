"""Baseband DS-CDMA link, one sample per chip, real BPSK."""
import numpy as np
from scipy.special import erfc


def qfunc(x):
    return 0.5 * erfc(x / np.sqrt(2))


def ber_bpsk(ebn0_db):
    return qfunc(np.sqrt(2 * 10 ** (np.asarray(ebn0_db) / 10)))


def ber_sga(K, N, ebn0_db, chip_async=False):
    """Standard Gaussian approximation (SGA) for DS-CDMA with random-like codes and equal powers.

    Chip-synchronous users (delays are whole chips, as simulated here):
        SINR = [ (K-1)/N + N0/(2Eb) ]^-1
    Fully asynchronous passband users (uniform sub-chip delays -> factor 2/3, and uniform
    random carrier phase -> factor 1/2) -> textbook (Pursley) result:
        SINR = [ (K-1)/(3N) + N0/(2Eb) ]^-1
    BER = Q(sqrt(SINR)).
    """
    g = 10 ** (np.asarray(ebn0_db) / 10)
    v = (np.asarray(K) - 1) / ((3 if chip_async else 1) * N)
    return qfunc(1 / np.sqrt(v + 1 / (2 * g)))


def spread(bits, code):
    """bits (0/1, length L) -> chip stream of length L*N: each BPSK symbol times the code."""
    sym = 1 - 2 * np.asarray(bits, dtype=float)
    return (sym[:, None] * code[None, :]).ravel()


def despread(rx, code, delay=0, n_bits=None):
    """Correlate rx with the code over each bit interval (starting at `delay` chips).
    Returns the soft decision statistics z[l]."""
    N = len(code)
    seg = rx[delay: delay + N * (n_bits if n_bits else (len(rx) - delay) // N)]
    return seg.reshape(-1, N) @ code


def noise_sigma(N, ebn0_db, amp=1.0):
    """Per-chip noise std so that the user with chip amplitude `amp` sees the given Eb/N0.
    Eb = amp^2 * N (bit spans N chips), N0/2 = sigma^2."""
    return np.sqrt(amp ** 2 * N / (2 * 10 ** (ebn0_db / 10)))


def multiuser_rx(codes, amps, delays, n_bits, ebn0_db, rng, ref=0):
    """Sum of K users' DS-SS signals with chip delays, plus AWGN referenced to user `ref`.

    Returns rx (chips), list of transmitted bits per user. Each user gets n_bits+1 bits
    so that delayed users still overlap every bit of the reference user.
    """
    K, N = codes.shape
    L = (n_bits + 1) * N
    rx = np.zeros(L + N)
    tx_bits = []
    for k in range(K):
        b = rng.integers(0, 2, n_bits + 1)
        s = amps[k] * spread(b, codes[k])
        d = delays[k]
        rx[d: d + len(s)] += s
        tx_bits.append(b)
    rx += noise_sigma(N, ebn0_db, amps[ref]) * rng.standard_normal(len(rx))
    return rx, tx_bits


def decorrelator(z, R):
    """Synchronous decorrelating detector: undo the code cross-correlation matrix R."""
    return np.linalg.solve(R, z)
