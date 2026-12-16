# cdma-correlation

Simulation of DS-CDMA in Python, starting from the correlation (inner product) of two code vectors. Several users transmit at the same time in the same band, and the receiver separates them by correlating with each user's spreading code. Every simulated curve is compared against the theoretical result.

```
pip install -r requirements.txt
python run_all.py     # regenerates figures/01..04
pytest -q             # code properties, single-user BER, decorrelator
```

The derivations behind each step are in [`report/cdma_study_report.pdf`](report/cdma_study_report.pdf).

| Step | Script | Question | Result |
|---|---|---|---|
| 1 | `01_codes.py` | What makes a good spreading code? | m-sequence autocorrelation takes only the values N and −1. Gold cross-correlation stays in {−9, −1, 7} at every shift. Walsh codes are orthogonal only when aligned. |
| 2 | `02_single_user.py` | What does spreading do for one user? | In AWGN the BER is Q(√(2Eb/N0)) for any N, so there is no gain. Against a tone jammer the gain is 10·log₁₀N. |
| 3 | `03_multiuser.py` | How many users fit? | Synchronous Walsh users see zero MAI. Asynchronous Walsh and Gold users both follow the Gaussian approximation SINR = [(K−1)/N + N0/2Eb]⁻¹. |
| 4 | `04_near_far.py` | What happens when the other users are much stronger? | The conventional correlator fails at about +10 dB. The decorrelator R⁻¹z keeps the single-user BER up to +30 dB and costs 0.27 dB of noise enhancement. |

## Step 1: spreading codes
![](figures/01_codes.png)

## Step 2: single user and processing gain
![](figures/02_single_user.png)

## Step 3: multiple-access interference
![](figures/03_multiuser.png)

Most textbooks give the interference term as (K−1)/(3N). The factor 1/3 is 2/3 from sub-chip timing offsets times 1/2 from a random carrier phase. This simulation is real baseband with whole-chip delays, so (K−1)/N is the right comparison. Both curves are plotted, and the report derives the difference.

## Step 4: near-far problem and the decorrelating detector
![](figures/04_near_far.png)

## Code layout
```
cdma/codes.py   LFSR m-sequences, Gold families (preferred pairs m=5,7), Walsh-Hadamard, periodic/aperiodic correlation
cdma/link.py    spread/despread, multi-user channel (delays, powers, AWGN), BPSK and Gaussian-approximation theory, decorrelator
scripts/        01–04, one per step
tests/          property and end-to-end tests
report/         LaTeX source and PDF of the report
```

## Possible extensions
- MMSE multi-user detector
- RAKE receiver for multipath
- Random carrier phase, to check the 1/3 factor
- GPS C/A acquisition with Gold-1023 codes and a delay × Doppler search

## References
1. R. Gold, "Optimal binary sequences for spread spectrum multiplexing," IEEE Trans. Inf. Theory, 1967.
2. D. V. Sarwate and M. B. Pursley, "Crosscorrelation properties of pseudorandom and related sequences," Proc. IEEE, 1980.
3. M. B. Pursley, "Performance evaluation for phase-coded spread-spectrum multiple-access communication, Part I," IEEE Trans. Commun., 1977.
4. S. Verdú, *Multiuser Detection*, Cambridge University Press, 1998.
5. J. G. Proakis and M. Salehi, *Digital Communications*, McGraw-Hill.
