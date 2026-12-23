# Prime density on the fixed elliptic grid

For the [fixed-point family](grid_sphere_autoec.md) at \(L=332192831\),
trial division through 16,381 leaves **22,526,459** of the 83,048,207
positions. A model based on random norms predicts **1.69 primes** in
that entire set. Treating the survivors as independent gives an
81.6% chance of at least one prime. Whether this specific grid contains
a prime remains open. [Replay](grid_sphere_ecodds.py)

On 34 previously untested smaller prime levels the model predicted
56.81 primes and the checks found 58. Each speed half contained 29.
Choosing the largest b first reduces the number of modular products.
Even at an optimistic five tests per year the modeled chance of
discovery is about **0.0000376%** in one year.

## Exact small-factor patterns

Use \(3\le b<L/2,\ b=0,3\bmod4,\ m=L-2b\). The labels are
\[
 N_L(b)=\mathrm{Norm}(1+\lambda^{L-b}\bar\lambda^b),
 \qquad \lambda=(1+\sqrt{-7})/2.
\]
For a split odd prime p take the two roots u,v of
\(x^2-x+2=0\bmod p\). Write \(d=\operatorname{ord}_p(v/u)\).
Starting at u, repeatedly multiply by \(v/u\) until the first
return. If position c equals \(-1\), the entire set of strikes is
\[
             b=Lc,\ L(1-c)\pmod d .
\]
Indeed \(p-1\) is coprime to this prime L throughout the tested range.
Raising \(u(v/u)^c=-1\) to L preserves the sign and permutes
nonzero residues. Conjugation replaces b by \(L-b\). The
[inert-prime argument](grid_sphere_autoec.md) excludes every other
odd prime below the cutoff, including the separate check at seven.

Of 940 split odd primes through 16,381, 537 have a strike class.
Of these, 118 miss both allowed classes modulo four, leaving 419
with eligible strikes. Periods share factors. The independent
column below multiplies the marginal survival proportions in each
class modulo four, then combines the two classes. The exact column
applies every mask to the same positions.

| Prime cutoff | Independent prediction | Exact survivors | Expected primes under the norm model |
|---:|---:|---:|---:|
| 11 | 66,438,566 | 66,438,565 | 1.608 |
| 23 | 54,358,826 | 54,358,826 | 1.456 |
| 47 | 44,374,552 | 44,004,765 | 1.402 |
| 101 | 44,374,552 | 44,004,765 | 1.586 |
| 401 | 34,394,107 | 33,677,010 | 1.585 |
| 1,021 | 31,369,582 | 30,657,761 | 1.658 |
| 4,093 | 26,899,735 | 26,160,098 | 1.689 |
| 16,381 | 23,123,899 | 22,526,459 | 1.694 |

The final independent estimate overstates survival by 597,440.
There are 11,263,437 survivors at \(b=0\bmod4\) and 11,263,024
with \(4b\ge L\). For comparison across implementations the mask
uses one byte per b from 0 through 166,096,415 inclusive. One
denotes an eligible survivor, zero every other position. SHA-256
is 838f5c5f71b00a5c76a1291f42e11831be64eb8b771fa0c48f1b5147581cafb5.

## Model and calibration

In \(\mathbf Z[\lambda]\) there are asymptotically
\(2\pi B/\sqrt7\) elements of positive norm up to B by disk area.
This norm-Euclidean ring has two units. Each split rational prime
accounts for four elements, from the two conjugates and the signs.
The prime number theorem in residue classes gives half the primes
split, so the random-element prime rate near B is
\(\sqrt7/(\pi\log B)\).

For a uniform residue in the ring modulo p the probability that
its norm is a unit is \((1-1/p)(1-\chi(p)/p)\), with
\(\chi(p)=(p/7)\). This follows by counting units in a product of
two fields, a quadratic extension or the ramified ring at seven.
After all primes through z the local-density model uses
\[
 C_z=\frac{\sqrt7}{\pi}
     \prod_{p\le z}\frac1{(1-1/p)(1-\chi(p)/p)},\qquad
        r_z(L)=\frac{C_z}{L\log2}.
\]
Here \(C_{401}=10.833685\) and \(C_{16381}=17.311410\).
The model assigns this rate only after the exact common sieve.
Its extrapolation assumes the remaining arithmetic restrictions on
these very sparse norms behave like those of screened random
elements. Independence between positions enters when converting
rates into a probability of one or more hits.

Before testing, the comparison set was fixed as every prime
\(L=23\bmod24\) from 359 through 2,255, above the earlier controls
ending at 335. The two comparisons were the speed halves
\(4b\ge L\) versus \(4b<L\), and the two classes of b modulo four.
The replay constructs all 10,418 norms and screens by actual
integer divisibility. FLINT's probable-prime test checks every
survivor through 16,381 and the elliptic test proves every positive.
FLINT's independent primality proof also checks all 217 survivors
through 401 at the five levels through 503.

| Group | Survivors through 401 | Through 16,381 | Prime estimate at 401 | Estimate at 16,381 | Verified primes |
|---|---:|---:|---:|---:|---:|
| All | 4,192 | 2,797 | 53.34 | 56.81 | 58 |
| Faster half | 2,097 | 1,424 | 26.55 | 28.60 | 29 |
| Slower half | 2,095 | 1,373 | 26.80 | 28.20 | 29 |
| \(b=0\bmod4\) | 2,069 | 1,395 | 26.46 | 28.58 | 32 |
| \(b=3\bmod4\) | 2,123 | 1,402 | 26.88 | 28.23 | 26 |

Six levels had zero primes, versus 7.00 predicted from the 401
screen. For level totals \(x_i\) and refined means \(\mu_i\),
the ratio \(r=\sum x_i/\sum\mu_i\) was 1.021. The descriptive
standard error across levels was 0.137, computed as
\(\sqrt{(34/33)\sum(x_i-r\mu_i)^2}/\sum\mu_i\). This small sample
leaves substantial uncertainty about extrapolation and any
advantage of one class modulo four.

The model also predicted \(4192 C_{401}/C_{16381}=2623.4\) survivors
of the deeper screen. The actual count was 6.62% higher. At the
production level the analogous prediction was 21,075,471 and the
actual count 6.88% higher. The exact deeper sieve captures this
difference in the final rate estimate.

## Cost and subfamilies

The projected per-survivor rate is \(7.51825\cdot10^{-8}\). A 50%
chance takes 9,219,529 independent tests under that assumption.
In decreasing b order the final test in that prefix is at
\(b=98118395,\ m=135956041\). Summing \(3L-b-7\) over the actual
prefix and charging each modular product the reference T4 Mersenne
step time of 6.689922 ms gives **1,690,727 T4-years**. One year
would allow **3.42 seconds per test**.
[Recorded Mersenne timings](../../broad-screen/cuda/summary.json)

That transfer of a Mersenne squaring time to a general modular
product is optimistic. The elliptic operations at prize size remain
unbenchmarked. The estimates omit setup and memory traffic beyond
what the reference timing already includes. Using 365 days, the
fast end gives 64.30 days per certificate and five complete tests.
The slow end gives 77.16 days and four. A preliminary base-two
Fermat screen at a projected one square per bit could cover 14
labels, for 0.0001053% modeled discovery probability before proof.

Small m makes the trace coefficient short. At \(m<2^{16}\) the
entire screened subset contains 4,417 labels and its modeled chance
of any prime is 0.0332%. Even \(m<2^{20}\) yields only 71,185
survivors and a 0.534% chance. As a separate optimistic scenario,
grant free trial division through \(2^{128}\) and replace the
multiplier by \(e^\gamma\log(2^{128})\). The model then predicts
2,467,791 remaining positions and a five-pick chance of 0.000343%.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_ecodds.py
~~~
