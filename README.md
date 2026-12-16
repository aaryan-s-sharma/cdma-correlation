# cdma-correlation — correlation as a multiple-access tool

Many users transmit at the same time in the same band, and each is separated by **correlating with its own spreading code**. This repo builds DS-CDMA up from the inner product in four short steps. Every result is checked against theory.

```
pip install -r requirements.txt
python run_all.py     # regenerates figures/01..04
pytest -q             # code properties, single-user BER, decorrelator
```

A full derivation-level study report is in [`report/cdma_study_report.pdf`](report/cdma_study_report.pdf).

| Step | Script | Question | Key result |
|---|---|---|---|
| 1 | `01_codes.py` | What makes a good spreading code? | m-seq autocorrelation is {N, −1}; Gold cross-correlation is {−9, −1, 7} at **every** shift; Walsh codes are perfectly orthogonal only when aligned |
| 2 | `02_single_user.py` | What does spreading buy you? | **Nothing** against white noise (BER = Q(√(2Eb/N0)) for any N); **10·log₁₀N** of gain against a jammer |
| 3 | `03_multiuser.py` | How many users fit? | Sync Walsh: zero MAI. Async: Walsh and Gold both follow the Gaussian approximation SINR = [(K−1)/N + N0/2Eb]⁻¹ |
| 4 | `04_near_far.py` | What if one user is much stronger? | The conventional correlator fails at about +10 dB. The decorrelator R⁻¹z holds single-user BER up to +30 dB at a 0.27 dB noise cost |

## Step 1 — Spreading codes
![](figures/01_codes.png)

## Step 2 — Single user: processing gain
![](figures/02_single_user.png)

## Step 3 — Multiple-access interference
![](figures/03_multiuser.png)

The textbook formula has (K−1)/(3N). The 1/3 is 2/3 from sub-chip timing times 1/2 from random carrier phase. This sim is real baseband with whole-chip delays, so (K−1)/N is the matching model. Both curves are plotted, and the report derives the difference.

## Step 4 — Near-far problem and the decorrelating detector
![](figures/04_near_far.png)

## Code map
```
cdma/codes.py   LFSR m-sequences, Gold families (preferred pairs m=5,7), Walsh-Hadamard, periodic/aperiodic correlation
cdma/link.py    spread/despread, multi-user channel (delays, powers, AWGN), BPSK + Gaussian-approx theory, decorrelator
scripts/        01–04, one per step
tests/          property and end-to-end tests
report/         LaTeX source + PDF study report
```

## Extensions
MMSE multi-user detector · RAKE receiver for multipath · random carrier phase (to verify the 1/3 factor) · GPS C/A acquisition (Gold-1023 codes, delay × Doppler search).

## References
R. Gold, IEEE Trans. IT, 1967 · D. Sarwate & M. Pursley, Proc. IEEE, 1980 · M. Pursley, IEEE Trans. Commun., 1977 · S. Verdú, *Multiuser Detection*, 1998 · Proakis & Salehi, *Digital Communications*.
