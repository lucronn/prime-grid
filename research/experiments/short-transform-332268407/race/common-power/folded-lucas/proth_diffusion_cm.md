# Reverse elliptic-curve search and a matched prime interval

**61 additional candidates have verified factors.** A search over
Gaussian divisors found 22. The same number of consecutive trial
primes found 39, on different eligible labels, in about a third of
the CPU time. Together they removed 0.0012712% of the
[previous eligible list](proth_diffusion_walk.md).
[Replay and reusable mask](proth_diffusion_cm.py)

| Quantity | Updated value |
|---|---:|
| Labels | 67,108,864 |
| Proven composite | 62,309,839 |
| Separate unresolved special cases | 440 |
| Eligible | 4,798,585 |
| Complete prime cutoff | 17,183,108,573 |

The Python function cm_mask() checks the explicit factors and returns
the updated low-bit-first selection in memory. STOP is the new
complete cutoff. The SHA-256 of the returned bytes is

~~~text
90b98da01aa24e640fa754bf1896b2ef566f3f5bd461d73d8fd1a6342e7e7e0a
~~~

## Search

Write \(n_t=1+(2+3t)2^m,\ m=332192807,\ 0\le t<2^{26}\).
Use the [earlier walk exponent](proth_diffusion_walk.md)
\[
   E=2^{26}\operatorname{oddpart}(m\,\operatorname{lcm}(1,\ldots,61)).
\]
In the Gaussian integers enumerate \(z=a+bi\mid E\) such that
\[
     q=N(1+z)=(a+1)^2+b^2\quad\text{is prime},\qquad
     17180787200<q\le2^{35}.
\]
The witness \(z\mid E\) is equivalent to both \(Ea,Eb\) divisible
by \(N(z)=a^2+b^2\). The projection onto the full search is one
short modular power per prime. The least residue
\(h=-2^{-m}\bmod q\) must be below \(3\cdot2^{26}\) and 2 modulo
three, yielding \(t=\lfloor h/3\rfloor\). Each prime can divide
at most one candidate since the multiplier interval is shorter
than \(q\).

For a rational prime power \(p^e\parallel E\), use these choices
for its part of \(z\), up to a unit.

* At 2 use \((1+i)^j,\ 1\le j\le2e\). An odd \(q\) requires
  \(1+i\mid z\).
* At \(p=3\bmod4\) use \(p^j,\ 0\le j\le e\).
* At \(p=1\bmod4\) find \(p=\pi\bar\pi\) and use
  \(\pi^j\bar\pi^k,\ 0\le j,k\le e\).

The code splits the rational factors into two lists, sorts partial
products by norm, and joins only when
\((\sqrt q-1)^2\le N(z)\le(\sqrt q+1)^2\) is possible with the
stated range of \(q\), allowing outward rounding. Conjugation
reverses the sign of \(\Im(z^4)\). Keeping its nonnegative side
preserves every possible norm from the four unit multiples,
\(N(z)+1+2r\) with \(r=a,-a,b,-b\). The join produced 327,129
shapes before the conjugation filter and 660,494 in-range tests
including repetitions. Prime values were deduplicated.

## Matched comparison

| Method | Distinct primes | Raw hits | Eligible hits | CPU seconds |
|---|---:|---:|---:|---:|
| Gaussian divisors | 98,322 | 283 | 22 | 0.2649 |
| Consecutive primes above 17,180,787,200 | 98,322 | 390 | 39 | 0.0783 |

The prime sets intersect in 22 primes. They share one raw hit
\((65638654,17181092281)\), already excluded. Neither scan has
a raw hit among the prior special labels. Removing the primes
covered by the earlier [\(q-1\)](proth_eta_artin.md) and
[\(q+1\)](proth_diffusion_walk.md) projections leaves 98,166
and 98,311 primes respectively. Truncating the latter to 98,166
previously untested primes ends at 17,183,104,889 and preserves
all 39 eligible hits.

All 61 factor records are distinct in both label and prime.
For each one the replay checks membership in the previous eligible
mask, trial-divides \(q\) through \(\lfloor\sqrt q\rfloor\), checks
\(q-1\nmid E,\ q+1\nmid E\), and computes
\[
    0<(1+(2+3t)2^m)\bmod q^2<q^2,\qquad q\mid n_t.
\]
Thus each factor occurs exactly once. A second enumeration by
individual primality tests and inverse powers independently
reproduces the entire consecutive prime list and its raw hits.
The ground for each exclusion is divisibility of the actual
candidate. The curve calculation selects which primes to try.

An independent replay multiplies all 61 displayed prime divisors
into a 2,084-bit product \(Q\), checks primality with FLINT,
and computes \(R=2^m\bmod Q^2\) once. For each entry it obtains
\(\gcd(1+(2+3t)R,Q^2)=q\). This verifies the association and
multiplicity of every factor. Flipping the 61 bits directly in
the previous selection reproduces the digest above.

## Cost at the updated complete cutoff

Under the [direct Proth model](proth_eta_labels.md),
\(p=e^\gamma\log_2(B)/m\) at the complete cutoff \(B\).
For independent equal-odds tests the number required for 50%
is \(\lceil\log(1/2)/\log(1-p)\rceil\). Use 2,256,001 seconds
per test on a T4 as in that model. The sparse extra divisors
above \(B\) receive no additional credit in this calculation.

| Cutoff | Tests for 50% | T4-years |
|---:|---:|---:|
| 17,180,787,200 | 3,802,369 | 272,011.30 |
| 17,183,108,573 | 3,802,347 | 272,009.72 |

At the new cutoff \(p\) is about one in 5,485,627. The
4,798,585 eligible labels give 58.30% modeled probability
if all are tested. The per-test rate is an extrapolation.
A successful Proth test is a proof. One independent replay
at the same speed adds 26.11 days. The table assumes free
screening and perfect utilization. Uncertainty in the model
exceeds the change implied by the new cutoff.

## Connection to complex multiplication

For \(q=1\bmod4\) consider the four quartic twists
\(C_d:y^2=x^3-dx\) over \(\mathbf F_q\).
Their Frobenius endomorphisms, with a choice of complex orientation,
are the four associates of a Gaussian prime of norm \(q\).
Indeed the order-four automorphism over \(\mathbf F_q\) supplies
\(i\) with \(i^2=-1\). Its centralizer in the rational endomorphism
algebra is \(\mathbf Q(i)\) by the elliptic endomorphism algebra
classification. Frobenius commutes with it and is integral, hence
lies in \(\mathbf Z[i]\), with norm \(q\). Scaling coordinates
by \((\lambda^2,\lambda^3)\) for \(\lambda^4=d\) changes the
Frobenius by a fourth root of unity, running through all four as
\(d^{(q-1)/4}\) varies.

Consequently one twist has Frobenius \(1+z\) or its conjugate.
On rational points Frobenius acts as the identity, so \(z\) or
its conjugate kills the whole group. Both divide \(E\). The group
order is \(N(z)\) since Frobenius minus the identity is separable.
This reverses the usual search over curves for a group with
convenient exponent.

The replay also verifies all 22 predicted **curve cardinalities**
independently. It tests the four twists using a nonsquare generator
modulo fourth powers. For a point with nonzero abscissa \(x_0\)
and nonzero square right side it checks annihilation by \(N(z)\),
then removes every possible prime factor from that scalar to obtain
the exact point order \(r\). The differential ladder uses
\[
 x(2P)=\frac{(x(P)^2+d)^2}{4x(P)(x(P)^2-d)},\qquad
 x(P+Q)x(P-Q)=\frac{(x(P)x(Q)+d)^2}{(x(P)-x(Q))^2}
\]
in projective coordinates. In every case a point has \(r\mid E\)
and \(r>4\sqrt q\). Hasse's interval contains \(N(z)\) and
has length \(4\sqrt q\), hence contains just one multiple of \(r\).
For the first row, \(d=2,\ x_0=1,\ r=459217175\).

## Limit of the entire Gaussian divisor family

Even removing the cap \(2^{35}\), the [independent trial-prime
model](proth_divisor_recurrence.md) gives a prime-density multiplier
below **1.000219×** from these Gaussian divisors above the old cutoff.
This model uses a removal probability at most \(1/(q-1)\) per
prime. The following reciprocal bound is unconditional.

Count every Gaussian divisor of even norm, including all units.
There are 282,662,535,168 choices. For each local norm \(p^j\),
record the integer
\(s_p=\lfloor64\log_2(p^j)\rfloor\) by the bit length of \(p^{64j}\).
Multiply the 19 generating polynomials for these integer weights
with multiplicities as in the enumeration, and include a factor
of four for units. Write \(c_s\) for the coefficient at \(s\).
Any \(q\) above the old cutoff has \(N(z)>2^{34}\), because
\((2^{17}+1)^2<17180787200\). Thus
\[
 s>64\cdot34-19,\quad
 N(z)\ge 2^{\max(34,\lfloor s/64\rfloor)},\quad
 q-2\ge N(z)-2\sqrt{N(z)}-1>\frac{32767}{32768}N(z).
\]
Including repetitions and ignoring primality in the upper bound gives
\[
 \sum_q\frac1{q-2}\le
 T=\frac{32768}{32767}
       \sum_{s>64\cdot34-19}\frac{c_s}{2^{\max(34,\lfloor s/64\rfloor)}}
 <0.000218695 .
\]
The modeled multiplier is at most
\(\prod_q(1+1/(q-2))\le e^T\le1/(1-T)<1.000219\).
This calculation concerns this fixed \(E\) and the stated divisor
family. The 61 measured exclusions use no density assumption.

## Verified factor records

### Gaussian divisors

| Label | Prime divisor \(q\) | \(a\) | \(b\) |
|---:|---:|---:|---:|
| 50,243,836 | 17,450,263,253 | 5,301 | 131,993 |
| 26,236,803 | 17,511,361,429 | 11,814 | 131,802 |
| 391,050 | 17,541,834,641 | -130,680 | 21,560 |
| 29,699,324 | 17,867,058,529 | -104,016 | 83,952 |
| 63,339,155 | 18,911,063,257 | 128,028 | 50,196 |
| 62,730,856 | 19,317,094,369 | 75,504 | 116,688 |
| 56,062,783 | 19,519,650,253 | -21,924 | 137,982 |
| 42,191,166 | 20,591,794,213 | 140,206 | 30,558 |
| 756,868 | 21,651,272,161 | -31,920 | 143,640 |
| 30,656,640 | 21,929,713,789 | 147,764 | 9,758 |
| 21,446,271 | 23,102,402,497 | -149,152 | 29,264 |
| 23,565,006 | 23,961,905,761 | -154,245 | 13,065 |
| 2,183,939 | 23,995,196,161 | -49,920 | 146,640 |
| 33,002,409 | 24,913,975,637 | 127,558 | 92,966 |
| 55,445,443 | 24,978,311,317 | -120,555 | 102,201 |
| 10,897,940 | 26,576,883,089 | 25,024 | 161,092 |
| 40,777,165 | 26,880,035,141 | -20,930 | 162,610 |
| 22,893,176 | 26,922,928,129 | -162,816 | 20,352 |
| 52,593,334 | 26,938,296,001 | -22,176 | 162,624 |
| 57,484,886 | 29,754,417,001 | 161,700 | 60,060 |
| 38,990,636 | 30,891,547,633 | 172,216 | 35,112 |
| 10,131,263 | 33,053,173,609 | 58,394 | 172,172 |

### Consecutive primes

| Label | Prime divisor \(q\) |
|---:|---:|
| 45,969,801 | 17,180,824,147 |
| 6,289,834 | 17,180,827,921 |
| 6,206,055 | 17,180,857,919 |
| 48,025,310 | 17,180,910,211 |
| 54,612,409 | 17,180,924,911 |
| 37,960,769 | 17,180,988,353 |
| 22,153,660 | 17,181,080,221 |
| 13,452,855 | 17,181,140,701 |
| 45,456,494 | 17,181,251,431 |
| 16,791,569 | 17,181,265,561 |
| 10,665,308 | 17,181,275,807 |
| 47,229,696 | 17,181,373,579 |
| 27,248,910 | 17,181,517,669 |
| 43,601,190 | 17,181,518,161 |
| 46,859,115 | 17,181,592,823 |
| 25,862,321 | 17,181,653,627 |
| 27,504,964 | 17,181,656,057 |
| 25,546,016 | 17,181,671,203 |
| 36,142,868 | 17,181,727,457 |
| 42,072,148 | 17,181,747,203 |
| 3,511,185 | 17,181,812,533 |
| 42,228,560 | 17,181,841,223 |
| 62,495,073 | 17,181,912,841 |
| 932,920 | 17,181,920,573 |
| 37,433,104 | 17,181,932,791 |
| 58,309,038 | 17,181,976,367 |
| 42,738,285 | 17,181,990,649 |
| 41,322,719 | 17,182,041,091 |
| 57,984,119 | 17,182,150,847 |
| 4,137,756 | 17,182,278,017 |
| 8,918,311 | 17,182,411,877 |
| 28,622,846 | 17,182,413,793 |
| 63,611,393 | 17,182,530,817 |
| 11,553,713 | 17,182,619,249 |
| 22,029,483 | 17,182,751,983 |
| 66,746,064 | 17,182,894,231 |
| 12,153,889 | 17,183,013,863 |
| 27,709,710 | 17,183,044,961 |
| 54,670,374 | 17,183,087,633 |

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_cm.py
~~~

The full replay including earlier mask reconstruction, factor and
curve checks, shared product, interval cross-check and the reciprocal
bound used 2.2319 CPU seconds inside the script, 2.53 seconds elapsed
and 112,803,840 bytes peak resident size. It used one low-priority
CPU thread and zero GPU or Colab time.
