# One four-square series at 62 centers with a fixed-list error bound

For the **8,979,609 survivors** of the [original walk](grid_radial_walk.md)
through [1,048,576](grid_radial_chi8.md), a single random 64-bit prime
gives a simultaneous error probability below **0.000230032**. Two
independent draws reduce it below **\(5.893\cdot10^{-15}\)**. These
bounds hold for the recorded integers with all search choices already
fixed. The randomness is in sampling the field after the list is fixed.
They concern spurious matches. The presence of a prime on the saved
list remains unknown.

The calculation uses one center in each of 62 rows. The earlier
[character calculation](grid_radial_chi8.md) used 6,944 centers for
different integers at the same surviving positions. The new score works
for every odd residue class of the original labels. An efficient way to
obtain the large-index coefficients remains open. [Replay](grid_radial_jacobi64.py)

## A score without division

Let \(W=\operatorname{lcm}(1,\ldots,70)\), \(a\mid W\), and
\[
 n=1+2qka,\qquad b=W/a,\qquad T=2qkW,\qquad m=T+b=bn.
\]
In a row only b varies. At a survivor \(\gcd(n,W)=1\). Of the saved
positions, 693,685 have odd b and 8,285,924 have even b.
The replay checks the surviving bits against the forbidden classes for
each prime of W, using the original 62 row residues.

For \(\theta(z)=\sum_{j\in\mathbb Z}z^{j^2}\) put
\(R(m)=[z^m]\theta(z)^4\). Let \(b_o\) be the odd part of b, write
\(\sigma(s)=\sum_{d\mid s}d\), and set
\(L(b)=8\sigma(b_o)\) for odd b or \(24\sigma(b_o)\) for even b.
[Jacobi's four-square identity](grid_radial_theta_norm.md#extracting-the-bit)
and multiplicativity give \(R(bn)=L(b)\sigma(n)\). Consequently
\[
 J(T,b)=bR(T+b)-L(b)(T+2b)
       =bL(b)\big(\sigma(n)-1-n\big).
\]
The last factor is the sum of the divisors strictly between 1 and n.
It vanishes exactly for a prime \(n>1\). Computing the field score from
a coefficient needs only \(T\bmod r\), b and \(L(b)\) modulo r. The
coefficient itself still refers to the full index \(T+b\).
Every prime factor of b is at most 67, and each odd prime power
\(p^e\mid W\) has \(\sigma(p^e)\le68\). Thus all normalization factors
are units in every field used here.

For a more general fixed center, take \(n=c+T/b>1\) odd with
\(b\mid T\) and \(\gcd(n,b)=1\). The same proof gives
\[
 bR(T+cb)-L(b)\big(T+(c+1)b\big)=bL(b)(\sigma(n)-1-n).
\]
The bounds below also apply at these indices when n obeys the same
size bound and all prime factors of \(bL(b)\) are below \(2^{63}\).
For unrestricted b one can bound the size of the entire integer
residual, including this factor.

## Sampling after the list is fixed

For each pass choose one uniform prime r in \([2^{63},2^{64})\) by
rejection from uniform odd integers. The function field() uses system
randomness by default. The replay supplies fixed seeds for its examples.
The [dyadic prime count](grid_circle_vaughan.md) applies at \(T_0=2^{63}\),
since both endpoints exceed \(8\cdot10^9\). Summing the explicit
modulus-120 prime-log estimates over all 32 reduced classes gives
\[
 \#\{r\}\ge \frac{T_0}{64\log2}\left(1-\frac{96}{840\log T_0}\right)
 >\frac{0.99T_0}{64\log2}>205835124482279363 .
\]

For every composite on the fixed list, put \(H=332192854\). Then
\[
 0<\sigma(n)-1-n<\sigma(n)
 =n\sum_{d\mid n}1/d\le n(1+\log n)<2^{H+28}.
\]
Each distinct 64-bit prime divisor costs at least 63 bits, so there
are at most \(\lfloor(H+27)/63\rfloor=5272902\) bad primes.
For that composite the chance that the score vanishes is at most
\(\delta=5272902\cdot64\log2/(0.99\cdot2^{63})<2.562\cdot10^{-11}\).

Use the same r across the entire grid. With s independently sampled
fields, each composite survives all passes with probability at most
\(\delta^s\). The union bound on M addresses is **\(M\delta^s\)**.
This also bounds the expected number of surviving composites, even
with repeated labels. The second field needs coefficients only for
first-pass zeros. Dependence among positions is allowed.

| List charged | M | One field, upper bound | Two fields, upper bound |
|---|---:|---:|---:|
| Saved survivors | 8,979,609 | 0.000230032 | \(5.893\cdot10^{-15}\) |
| Every original address | 57,074,844 | 0.001462093 | \(3.746\cdot10^{-14}\) |

A prime always has zero score. The [product and two derivatives](grid_radial_eisenstein.md#aggregating-and-producing-coefficients)
can locate a singleton zero within a set. Multiple zeros can be
separated by halving. Any proposed zero goes through the independent
[order and discriminant certificate](grid_radial_order_tree.md).
A composite passing a field test can cost an extra proof attempt.

For a **fresh walk** the [original presence bound](grid_radial_walk.md#why-these-short-moves-preserve-the-chance-of-a-hit)
exceeds 0.5026807781. Charge even the full address count for any
spurious hit and allow \(2\cdot2^{-492}\) for witness failure.
With exact readout and the proof check, the resulting success lower
bounds are **50.121868%** for one field and **50.268077809%** for two.
These are bounds over the original fresh draw and subsequent field
and witness randomness.

## Controls and cost

* At the [170 small positions](grid_radial_shift.md) with \(q=47\),
  \(W=120\) and \(5\le k\le18\), the replay formed \(\theta^4\)
  by polynomial multiplication through index 203,160 modulo each of
  14,344,791,754,493,168,303 and 16,470,452,148,745,270,177.
  There were 95 distinct labels. Direct enumeration of complementary
  divisors agreed at every address. In each field all 72 prime
  occurrences gave zero and every composite gave a nonzero score.
  FLINT independently tested each label. Base 2 certified all 72
  prime occurrences. Blocks of three gave ten empty, 25 singleton
  and 22 multiple results. A further 359 checks used \(c=-1,3,5\).
* A false hit is possible at full field width. Take
  \(q=(2^{31}-1)(2^{19}-1)\),
  \(r=1+8220q=9254879577621143581\) prime and \(n=r^2<q^3\).
  This fits the radial shape with \(a=1,\ k=(r^2-1)/(2q)\).
  The interior divisor sum is r, so r itself gives a zero score.
  The prime 10,740,434,988,257,483,807 rejects the square, and it
  fails the base-2 proof. This is a reduced label with a 64-bit field.
* The dense polynomial and scoring pass took 41.33 and 42.27 ms
  on one thread, medians of three. FLINT primality testing took
  0.01247 ms for the same 170 inputs, a median of five runs at 40
  passes each. Inputs were already constructed for both measurements.
* The saved list uses 920,365 distinct offsets over 62 centers.
  The inclusive row spans sum to
  1,268,830,230,141,364,322,489,745,162,152 cells. At 320 GB/s, merely
  writing one 64-bit word for every such cell would exceed a trillion
  years. The requested positions alone occupy 71,836,872 bytes per
  field. A practical method would need sparse coefficient extraction.
  The replay checks the saved layout and the numerical bounds. All
  coefficient evaluations use reduced labels.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_jacobi64.py
~~~
