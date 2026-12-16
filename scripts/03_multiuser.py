"""Step 3 — K users on the same band: Walsh vs Gold, synchronous vs asynchronous."""
import numpy as np
from _common import plt, save
from cdma.codes import gold_codes, walsh_codes
from cdma.link import multiuser_rx, despread, ber_sga

rng = np.random.default_rng(2)
EBN0 = 8
families = {"Walsh-32": walsh_codes(32)[1:], "Gold-31": gold_codes(5)}   # drop the all-ones Walsh row

def ber(C, K, sync, trials=100, n_bits=1000):
    err = tot = 0
    N = C.shape[1]
    for _ in range(trials):
        idx = rng.choice(len(C), K, replace=False)
        delays = np.zeros(K, int) if sync else np.r_[0, rng.integers(0, N, K - 1)]
        rx, bits = multiuser_rx(C[idx], np.ones(K), delays, n_bits, EBN0, rng)
        bh = (despread(rx, C[idx][0], 0, n_bits) < 0).astype(int)
        err += np.sum(bh != bits[0][:n_bits]); tot += n_bits
    return max(err / tot, 1e-5)

Ks = [1, 2, 4, 6, 8, 10, 12, 16, 20, 25, 30]
fig, ax = plt.subplots(figsize=(8, 5))
res = {}
for name, C in families.items():
    for sync, ls in [(True, "o-"), (False, "s--")]:
        y = [ber(C, K, sync) for K in Ks]
        res[(name, sync)] = y
        ax.semilogy(Ks, y, ls, label=f"{name}, {'synchronous' if sync else 'asynchronous'}")
kf = np.linspace(1, 30, 100)
ax.semilogy(kf, ber_sga(kf, 31, EBN0), "k:", label="Gaussian approx., chip-sync random codes (K-1)/N")
ax.semilogy(kf, ber_sga(kf, 31, EBN0, chip_async=True), "k-.", lw=0.8, label="Gaussian approx., sub-chip async (K-1)/(3N)")
ax.set(xlabel="number of active users K", ylabel="BER of user 0", ylim=(1e-5, 0.3),
       title=f"Multiple-access interference, equal powers, Eb/N0 = {EBN0} dB")
ax.legend(fontsize=8)
save(fig, "03_multiuser.png")
for k, v in res.items():
    print(k, " ".join(f"{x:.1e}" for x in v))
