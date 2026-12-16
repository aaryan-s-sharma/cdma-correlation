"""Step 4 — near-far problem and two fixes: power control and the decorrelating detector."""
import numpy as np
from _common import plt, save
from cdma.codes import gold_codes
from cdma.link import multiuser_rx, despread, decorrelator, ber_bpsk

rng = np.random.default_rng(3)
EBN0, K, n_bits = 8, 6, 2000
C = gold_codes(5)[:K]
R = C @ C.T                                   # code cross-correlation matrix (N on the diagonal)

nf_db = np.arange(-10, 31, 2.5)               # interferer power relative to the desired (weak) user
out = {"conventional (async)": [], "conventional (sync)": [], "decorrelator (sync)": []}
for nf in nf_db:
    amps = np.r_[1.0, np.full(K - 1, 10 ** (nf / 20))]
    for sync in (True, False):
        e = 0
        for _ in range(10):
            d = np.zeros(K, int) if sync else np.r_[0, rng.integers(0, 31, K - 1)]
            rx, bits = multiuser_rx(C, amps, d, n_bits, EBN0, rng)
            if sync:
                Z = np.stack([despread(rx, C[k], 0, n_bits) for k in range(K)])   # bank of matched filters
                e_dec = np.sum((decorrelator(Z, R)[0] < 0) != bits[0][:n_bits])
                e_conv = np.sum((Z[0] < 0) != bits[0][:n_bits])
                out.setdefault("_dec", []).append(e_dec)
            else:
                e_conv = np.sum((despread(rx, C[0], 0, n_bits) < 0) != bits[0][:n_bits])
            e += e_conv
        if sync:
            out["conventional (sync)"].append(max(e / (10 * n_bits), 1e-6))
            out["decorrelator (sync)"].append(max(sum(out.pop("_dec")) / (10 * n_bits), 1e-6))
        else:
            out["conventional (async)"].append(max(e / (10 * n_bits), 1e-6))

fig, ax = plt.subplots(figsize=(8, 5))
for (k, v), ls in zip(out.items(), ["s--", "o-", "d-"]):
    ax.semilogy(nf_db, v, ls, label=k)
ax.axhline(ber_bpsk(EBN0), color="k", ls=":", label="single user (no MAI)")
ax.axvline(0, color="g", ls="-.", lw=1)
ax.text(0.5, 2e-6, "perfect power control", color="g", fontsize=8)
ax.set(xlabel="power of each of the 5 interferers relative to the desired user [dB]", ylabel="BER of weak user",
       ylim=(1e-6, 0.6), title=f"Near-far problem, K = {K} Gold-31 users, Eb/N0 = {EBN0} dB")
ax.legend(fontsize=8)
save(fig, "04_near_far.png")
dec_loss = 10 * np.log10(np.linalg.inv(R / 31)[0, 0])
print(f"decorrelator noise-enhancement for user 0: {dec_loss:.2f} dB")
for k, v in out.items():
    print(k, " ".join(f"{x:.1e}" for x in v))
