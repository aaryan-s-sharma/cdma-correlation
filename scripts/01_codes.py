"""Step 1 — spreading codes and why their correlation properties matter."""
import numpy as np
from _common import plt, save
from cdma.codes import mseq, gold_codes, walsh_codes, periodic_xcorr, PREFERRED

rng = np.random.default_rng(0)
m = mseq(PREFERRED[5][0])                      # N = 31
G = gold_codes(5)                              # 33 codes, N = 31
W = walsh_codes(32)                            # 32 codes, N = 32
Rnd = 1 - 2 * rng.integers(0, 2, (33, 31)).astype(float)
k31, k32 = np.arange(31), np.arange(32)

fig, ax = plt.subplots(2, 2, figsize=(10, 7.5))
ax[0, 0].stem(k31, periodic_xcorr(m, m), basefmt=" ")
ax[0, 0].set(title="(a) m-sequence autocorrelation (N=31): 31 at k=0, -1 elsewhere", xlabel="shift k [chips]", ylabel="theta(k)")

ax[0, 1].stem(k32, periodic_xcorr(W[5], W[5]), basefmt=" ")
ax[0, 1].set(title="(b) Walsh code #5 autocorrelation: big off-peak values", xlabel="shift k [chips]")

ax[1, 0].plot(k31, periodic_xcorr(G[3], G[10]), "o-", label="Gold #3 vs #10  {-9, -1, 7}")
# pick the Walsh pair that is orthogonal when aligned but worst when shifted
wi, wj = max(((i, j) for i in range(1, 32) for j in range(i + 1, 32)),
             key=lambda p: np.abs(periodic_xcorr(W[p[0]], W[p[1]])).max())
ax[1, 0].plot(k32, periodic_xcorr(W[wi], W[wj]), "s-", label=f"Walsh #{wi} vs #{wj}")
ax[1, 0].plot(k31, periodic_xcorr(Rnd[0], Rnd[1]), "^-", alpha=0.6, label="random +/-1")
ax[1, 0].set(title="(c) Cross-correlation vs relative delay", xlabel="shift k [chips]", ylabel="theta(k)")
ax[1, 0].legend(fontsize=8)

def stats(C):
    z, a = [], []
    for i in range(len(C)):
        for j in range(i + 1, len(C)):
            x = np.abs(periodic_xcorr(C[i], C[j]))
            z.append(x[0]); a.append(x.max())
    return max(z) / C.shape[1], max(a) / C.shape[1]

labels = ["Walsh-32", "Gold-31", "random-31"]
s = [stats(C) for C in (W, G, Rnd)]
x = np.arange(3)
ax[1, 1].bar(x - 0.2, [v[0] for v in s], 0.4, label="aligned (k = 0)")
ax[1, 1].bar(x + 0.2, [v[1] for v in s], 0.4, label="worst over all shifts")
ax[1, 1].set(xticks=x, xticklabels=labels, ylabel="max |theta| / N", title="(d) Worst-case cross-correlation in each family")
ax[1, 1].legend(fontsize=8)
for i, v in enumerate(s):
    ax[1, 1].text(i - 0.2, v[0] + 0.02, f"{v[0]:.2f}", ha="center", fontsize=8)
    ax[1, 1].text(i + 0.2, v[1] + 0.02, f"{v[1]:.2f}", ha="center", fontsize=8)
save(fig, "01_codes.png")
for l, v in zip(labels, s):
    print(f"{l:10s} aligned {v[0]:.3f}  any-shift {v[1]:.3f}")
