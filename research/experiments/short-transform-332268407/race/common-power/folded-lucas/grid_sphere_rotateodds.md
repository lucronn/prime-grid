# Prime odds under uniform rotated-band sampling

Choose one [rotated band](grid_sphere_bandrotate.md) uniformly among
the first \(H=2^{7406706}\). Screen its 12,266,645 labels through
759,250,124 and take up to 13 uniform draws from the survivors,
with or without replacement. The probability of finding any prime
is **below 0.01864%**. This upper bound requires no independence
assumption about primes. It applies to uniform choices. A particular
band or a rule ranking labels by additional information can have
different odds. [Replay](grid_sphere_rotateodds.py)

For \(R=166096393,\ Y=110000000,\ L=\prod_{p\le Y}p\), the
transfer selects \(C=C_0+kL\), \(0\le k<H\). At fixed j the new
numbers form \(A_j+kD\), where \(A_j=N_j+2+2^{R+60}C_0\)
and \(D=2^{R+60}L\). Since every candidate passes through Y,
\(\gcd(A_j,D)=1\). Apply Brun–Titchmarsh in the residue class
\(A_j\bmod D\) on \((A_j-1,A_j-1+HD]\). Dividing the count by H
and using Dusart's product bound gives
\[
 \Pr_k(A_j+kD\text{ prime})\le
 \frac{2D}{\varphi(D)\log H}\le
 \frac{2e^\gamma(\log Y+0.2/\log Y)}{\log H}
 <0.00001285468=:p_* .
\]
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)
· [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Let P count primes and S count deep-screen survivors in the band.
By linearity \(\mathbb E P\le12266645p_*\).
The [survivor bound](grid_sphere_bandrotate.md#how-many-positions-retain-the-deeper-screen)
gives \(\Pr(S<11000000)<2^{-188}\). On every other band the union
bound is \(13P/S\). Averaging yields at most
\(2^{-188}+13\cdot12266645p_*/11000000<0.0001864\).
Using the entire admissible C range with exact transfer gives the
same ceiling. The count of admissible coefficients is between H
and \(2H\) by the measured 158,689,626-bit L, so the logarithm
in the denominator gains less than one binary digit. The proof of
the survivor bound only needs an interval of at least H indices.

## Separate Mersenne comparison

For \(2^{337223773}-1\), two T4 intervals took 13.548828768 and
13.853093363 seconds over 4,096 steps in total. Linear extrapolation
gives 26.111121 days per probable-prime test. The TF84 and modeled
4.8373% P−1 credit give odds of one in 2,231,746.14 for that leader.
Granting those odds to independent trials gives 1,546,929 tests
for 50% and **110,663.15 T4-years** before final verification.
The rotated family has a different sieve, modulus and proof.
Its production-size throughput remains unmeasured.
[T4 timings](../../broad-screen/cuda/summary.json) · [Odds](../../broad-screen/ranking.json)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_rotateodds.py
~~~
