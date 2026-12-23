# Counting primes by the first passing window

A single sum modulo **150,117,385,017,600** gives the exact number of
prime labels among the [6,805,915 positions in this snapshot](grid_parallel_sqreplicate.md).
Each input to the sum asks whether a product of at most 17 consecutive
integers is divisible by a label. The 48-bit result uses seven nested
window widths. Adding width 19 permits an exact singleton address in
the original grid.

I computed the product residue and the contributions through
\(x=10^{5882353}\) for width 17. Every contribution comes from the
initial windows containing zero. This prefix is the same under all
possible assignments of prime status to the open labels. The complete
sum remains open. A rank bound below rules out a small linear digit
representation of the shared summand.
[One-thread replay](grid_parallel_sqscalar.py)

## Linear count

Let \(P=\prod_i N_i\) on any chosen subset. For a positive width w
below every prime divisor of a label N put
\[
 G_{w,N}(x)=\left[N\mid\prod_{j=0}^{w-1}(x-j)\right],
 \qquad R_{w,N}=\sum_{x=0}^{N-1}G_{w,N}(x).
\]
For \(p^e\parallel N\) at most one term of the product is divisible
by p. Thus \(x\bmod p^e\) must be one of the w offsets. The Chinese
remainder theorem gives \(R_{w,N}=w^{\omega(N)}\) for the number
\(\omega(N)\) of distinct prime divisors. The [proper-power
exclusion](grid_parallel_sqselect.md) guarantees \(\omega(N)=1\)
exactly at primes. This gap supplies a direct alternative to the
multiplicity test on the determinant.

Use \(W=\{5,7,9,11,13,16,17\},\ M=\prod W=12252240\).
For each width w, let \(m_w=M/w\) and set
\[
 c_w=m_w^2(m_w^{-1}\bmod w^2)\pmod{M^2}.
\]
It is \(M/w\bmod w^2\) and zero modulo every other squared width.
Therefore \(\sum_w c_w R_{w,N}=M[N\text{ prime}]\bmod M^2\).
All windows are nested, so their weighted sum at x depends only on
the first width to pass, or on all failing.

For integer position weights \(a_i\), form the single sum
\[
 S(a)=\sum_{x=0}^{P-1}\sum_i a_i N_i\sum_{w\in W}c_w G_{w,N_i}(x)
                  \pmod{M^2}.
\]
Each period repeats \(P/N_i\) times even if labels share factors.
Since P is a unit, the least residue of \(P^{-1}S(a)\bmod M^2\)
divided by M gives \(\sum_{i:N_i\ \mathrm{prime}}a_i\bmod M\).
Taking weights one gives the exact count. For a singleton, its ordinal
in the frozen mask also fits. For its actual r use \(a_i=r_i\) and add
19 to W, giving \(M=232792560\).

For this particular CRT combination of count residues modulo individual
widths, the maximum widths 17 and 19 are minimal. The LCM through 16 is
720,720, and through 18 is 12,252,240. These are too small to encode all
counts or all grid addresses respectively. Other weightings or extra
precision per width can change this conclusion.

### A single wide window

Every survivor has \(N_i=1\bmod 2^{74}\), and every prime divisor exceeds
70 million. Thus \(K=2^{26}=67108864\) is admissible and \(P/N_i=1\bmod K^2\).
One unweighted sum \(\sum_{x<P}\sum_i G_{K,N_i}(x)\bmod K^2\) divided
by K gives the exact count. A second sum weighted by r recovers a
singleton directly, since \(52397582<K\).

## Computed portions of the full sums

For \(x\ge w\), a passing window implies \(N\mid\binom{x}{w}\)
because \(w!\) is a unit. Since \(\binom{x}{w}\le(ex/w)^w\),
a pass requires \(\log_{10} x>10^8/w+\log_{10}(w/e)\).
This lower bound decreases over the widths through 19. The initial
w positions all pass. Consequently the prefix of \(S(a)\) through
the indicated endpoint equals \(M\sum a_i N_i\bmod M^2\).

| Largest width | Endpoint | P modulo \(M^2\) | Prefix, weights 1 | Prefix, weights r |
|---:|---:|---:|---:|---:|
| 17 | \(10^{5882353}\) | 109874883670273 | 125202148671600 | 124676049738240 |
| 19 | \(10^{5263158}\) | 18724430625852673 | 10935531770763600 | 53708990621045760 |

The replay calculated the residues from the two exponent coordinates
of all selected labels. A separate pass went through all 52,397,582
positions in order, multiplying \(N_r-1\) by \(81/16\) or \(81/4096\)
on the part coprime to six. It matched all six entries.

For \(K=2^{26}\) the unweighted and r-weighted numerators through
\(T=4059000000\) are **456737224130560** and **4083400428224512**
respectively. To prove this, take \(K\le x\le T\). Each possible prime
factor p exceeds 70 million and is 1 modulo 12, and \(p^2>T\).
The window has at most one multiple \(ph\) of p, where \(h\le57\)
and \((x-K)/h<p\le x/h\). By the
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
the logarithm of the product of all possible prime divisors satisfies
\[
 \log_{10}\prod p
 \le\sum_{h=1}^{57}\frac{K\log(T/h)}{2h\log(K/(12h))\log 10}
 <99{,}999{,}316 .
\]
No such window contains enough eligible factors for a label.

## Width versus degree

For a single width \(L=2^b\), write \(Z=R_{L,N}/L=L^{\omega(N)-1}\).
The degree-d polynomial
\[
 W_d(Z)=Z\prod_{j=1}^{d-1}(Z-L^j)
\]
is odd at \(Z=1\), vanishes at the next \(d-1\) possibilities, and
is divisible by \(2^{bd(d+1)/2}\) at all larger ones. Summing and
normalizing by \(W_d(1)\) recovers the count at that precision.

| Width | Degree | Bits |
|---:|---:|---:|
| 67,108,864 | 1 | 26 |
| 8,388,608 | 1 | 23 |
| 256 | 2 | 24 |
| 16 | 3 | 24 |
| 8 | 4 | 30 |
| 2 | 7 | 28 |

For example at width 16, sum \(R(R-256)(R-4096)\) modulo \(2^{36}\),
divide by \(2^{12}\), then multiply by 3,351,057 modulo \(2^{24}\).
This precision is optimal among integer polynomials of degree at most d
with odd value at one and a uniform divisibility guarantee for all
\(L^i,\ i\ge1\). Interpolate at \(L^i,\ 1\le i\le d+1\). Each
denominator has binary valuation \(b\sum_{j\ne i}\min(i,j)\le bd(d+1)/2\).
If all values had larger valuation, the value at one would be even.

## Can a binary digit recurrence produce the shared summand?

Modulo two the unweighted count summand in \(S(1)\) is
\(\sum_i G_{16,N_i}(x)\), since only the coefficient at 16 is odd.
On the entire finite range \(0\le x<P\), a linear representation
reading the digits from either end needs **more than**
\(0.72067\sum_i N_i\) states at one cut. Subtracting the known
prime baseline \([x\bmod N_i<16]\) from every summand still requires
more than \(0.90277\sum_{\mathrm{composite}\ i}N_i\) states when
there is a composite.

Work over an algebraic closure of the binary field. All periods are odd.
Let \(H(X)=1+X+\cdots+X^{15}=(1+X)^{15}\).
Under CRT a frequency on a label N has components \(\xi_p\) on the
prime-power factors. The Fourier value of the root mask is
\(\prod_p H(\xi_p)\). Its support has size
\(\prod_{p^e\parallel N}(p^e-1)\), at least
\(N(1-\omega(N)/70000000)\). Each label is below \(2^{332192826}\),
so \(\omega(N)\le12746813\).

For the centered summand at a composite, fix all but one component,
with the remaining variable z of order dividing \(p^e\). The value is
\[
 C H(z)+H(yz),\qquad C=\prod_{q\ne p}H(\xi_q),\quad y=\prod_{q\ne p}\xi_q .
\]
An identity would require \(C=y=1\) from the first two coefficients.
But \(y=1\) forces every other component to be one by coprimality,
giving \(C=0\). Thus at most 15 choices of z cancel. This loses at
most \(15N/70000000\) frequencies. At a prime the centered mask vanishes.

Two distinct labels share at most \(\gcd(N_i,N_j)<N_i/70000000\)
frequencies. Their size ratio is below 256 and neither divides the other.
Discard all shared frequencies. The raw and centered support fractions
are bounded below by \(1-(d+6805914)/70000000\) with d equal to
12,746,813 and 15 respectively.

Let R denote the full support size of the aggregate after cancellation,
including any surviving shared frequencies. Choose a power of two B
between \(\sum N_i\) and twice that number. On this full selection
\(BR<P\). The matrix at \(x=u+Bh,\ 0\le u,h<R\), factors into
two square Vandermonde matrices and a nonsingular diagonal. Raising all
frequencies to B preserves distinctness. The rank is R. This constrains
algorithms that represent the individual summands by linear digit maps,
including reductions modulo two. Direct evaluation of the total could
avoid representing those summands.

## Controls

Direct window enumeration gave 48 populations and 24 count or address
checks. At \(N=3779137\) there were 256 roots at width 16, with the first
extra one at 51,769. The prime labels 2,917 and 746,497 each had 16.
On 128 reduced balanced labels across 15 heights, known factor counts
gave exactly the 12 primes identified by FLINT for all three readouts.
A repeated prime factor was included in the direct controls.

For the triple 323, 391 and 437, the finite binary cut rank was 1,036
before and after baseline subtraction. Adding 29 raised the raw rank to
1,064 and left the centered rank at 1,036. Independent elimination and
polynomial gcd calculations agreed. The full replay used 2.15 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqscalar.py
~~~
