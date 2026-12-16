"""Step 2 — one user: spreading does nothing against white noise, a lot against a jammer."""
import numpy as np
from _common import plt, save
from cdma.codes import mseq, gold_codes, PREFERRED
from cdma.link import spread, despread, noise_sigma, ber_bpsk

rng = np.random.default_rng(1)
codes = {1: np.ones(1), 31: mseq(PREFERRED[5][0]), 127: mseq(PREFERRED[7][0])}

def run(code, ebn0, jsr_db=None, n_bits=60000):
    N = len(code)
    b = rng.integers(0, 2, n_bits)
    tx = spread(b, code)
    rx = tx + noise_sigma(N, ebn0) * rng.standard_normal(len(tx))
    if jsr_db is not None:     # narrowband (single-tone) jammer, power JSR relative to the signal
        t = np.arange(len(tx))
        rx += np.sqrt(2 * 10 ** (jsr_db / 10)) * np.cos(2 * np.pi * 0.013 * t + rng.random() * 6.28)
    bh = (despread(rx, code) < 0).astype(int)
    return np.mean(bh != b)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
eb = np.arange(0, 11)
for N, c in codes.items():
    ax[0].semilogy(eb, [run(c, e) for e in eb], "o", label=f"N = {N}" + (" (plain BPSK)" if N == 1 else ""))
ax[0].semilogy(np.linspace(0, 10), ber_bpsk(np.linspace(0, 10)), "k-", label="theory Q(sqrt(2Eb/N0))")
ax[0].set(xlabel="Eb/N0 [dB]", ylabel="BER", ylim=(1e-5, 0.5), title="(a) AWGN only: identical BER for every N")
ax[0].legend(fontsize=8)

jsr = np.arange(-10, 31, 2.5)
for N, c in codes.items():
    ax[1].semilogy(jsr, [max(run(c, 8, j), 1e-5) for j in jsr], "o-", label=f"N = {N}  (gain {10*np.log10(N):.0f} dB)")
ax[1].axhline(ber_bpsk(8), color="k", ls=":", label="no jammer, 8 dB")
ax[1].set(xlabel="jammer-to-signal power ratio [dB]", ylabel="BER", ylim=(1e-5, 0.6),
          title="(b) Eb/N0 = 8 dB + tone jammer: gain = 10log10(N)")
ax[1].legend(fontsize=8)
save(fig, "02_single_user.png")
