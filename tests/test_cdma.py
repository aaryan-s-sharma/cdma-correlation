import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import numpy as np
from cdma.codes import mseq, gold_codes, walsh_codes, periodic_xcorr, PREFERRED
from cdma.link import spread, despread, multiuser_rx, decorrelator, noise_sigma, ber_bpsk


def test_mseq_two_valued_autocorrelation():
    for m in (5, 7):
        c = mseq(PREFERRED[m][0])
        N = 2 ** m - 1
        a = np.round(periodic_xcorr(c, c)).astype(int)
        assert a[0] == N and set(a[1:]) == {-1}
        assert c.sum() == -1                      # balance: one more 1 than 0  (bit 1 -> -1)


def test_gold_three_valued_crosscorrelation():
    for m, t in ((5, 9), (7, 17)):                # t(m) = 1 + 2^((m+1)/2)
        G = gold_codes(m)
        vals = set()
        for i in range(len(G)):
            for j in range(i + 1, len(G)):
                vals |= set(np.round(periodic_xcorr(G[i], G[j])).astype(int))
        assert vals <= {-1, -t, t - 2}


def test_walsh_orthogonal():
    W = walsh_codes(32)
    assert np.allclose(W @ W.T, 32 * np.eye(32))


def test_single_user_matches_bpsk():
    rng = np.random.default_rng(0)
    c = mseq(PREFERRED[5][0])
    b = rng.integers(0, 2, 40000)
    rx = spread(b, c) + noise_sigma(31, 4) * rng.standard_normal(40000 * 31)
    ber = np.mean((despread(rx, c) < 0) != b)
    assert abs(ber - ber_bpsk(4)) < 0.25 * ber_bpsk(4)


def test_decorrelator_removes_mai_noiseless():
    rng = np.random.default_rng(1)
    C = gold_codes(5)[:6]
    amps = np.r_[1, np.full(5, 100.0)]            # interferers 40 dB stronger
    rx, bits = multiuser_rx(C, amps, np.zeros(6, int), 200, 300, rng)   # ~noise-free
    Z = np.stack([despread(rx, C[k], 0, 200) for k in range(6)])
    assert np.all((decorrelator(Z, C @ C.T)[0] < 0) == bits[0][:200])
