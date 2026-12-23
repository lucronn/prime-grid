# A shortest common Euler exponent on 5,120,000 screened inputs

A single deterministic seed works for **every odd quotient** through
10,239,999, including multiples of three. With the entire row the
Euler exponent takes **332,192,832 bits**, the minimum possible when
each individual Euler exponent must divide it with odd quotient.
This sharpens the [shared exponent construction](grid_heritage_variants.md).

The modulus still requires over **212.603 TB** per dense state.
A direct multiplication chain writing the entire state each step
would take over **6,993.69 years** at 320 GB/s. A separate bound
below covers arbitrary regrouping and substantially larger exponents.

The [replay](grid_heritage_compact.py) computed the full-size wheel
and the bit bounds. On 32 smaller rows it compared the single gcd
to FLINT primality checks for all 256 inputs, including a row with
two primes. All nine primes were recovered. The full-size seed power,
the modular inverse to pick its exponent, and the primality of the
large inputs remain unevaluated.

## All odd quotients at once

Let \(X=10^{100000000},\ k=5120000,\ R=2k-1,\ Y=50000000,\ h=170000000\).
Define
\[
 P=\prod_{3\le p\le Y,\ p\text{ prime}}p,\quad
 L=\operatorname{lcm}(1,3,5,\ldots,R),\quad W=PL,\quad g=4P+1.
\]
Take the least positive odd u such that
\[
 C=2^hWu\ge RX,\qquad 2C=1\bmod g.
\]
The residue of u modulo g is unique since W has no prime factor
outside P. Odd representatives differ by \(2g\), so
\[
 RX\le C<RX+2^{h+1}Wg.
\]
The replay obtains L by multiplying the odd primorials through
\(\lfloor R^{1/a}\rfloor\) for all exponents \(1\le a<24\). This
counts a prime once per power through R. The respective bit lengths
of P, L, W and g are 72,125,688, 14,771,204, 86,896,892 and 72,125,690.
The relative excess above RX is less than \(2^{-3170249}\).

For each odd \(1\le d\le R\), take \(N_d=1+C/d\) and let \(E=C/2\).
These are distinct numbers with 100,000,001 through 100,000,008 digits.
They are one modulo every prime through Y since \(d\mid L\). A common
divisor of \(N_d,N_e\) divides \(dN_d-eN_e=d-e\), so distinct labels
are coprime.

For any k different odd integers above X whose Euler exponents divide
a common exponent E with odd quotients, the largest quotient must be
at least R. Thus \(2E\ge RX\). Here \(\log_2(RX)\) is between
332,192,832.7764 and 332,192,832.7765. Our upper bound achieves the
smallest possible **bit length**. This statement allows arbitrary
seeds and only concerns the given divisibility rule.

## A common quadratic nonresidue

For every odd prime \(p\le Y\), reciprocity gives
\((p/g)=(g/p)=1\), using Jacobi symbols since g can be composite.
But \((2/g)=-1\) since g is five modulo eight. Now
\[
 N_d\equiv(2d+1)/(2d)\pmod g,\qquad
 (g/N_d)=(N_d/g)=(2d+1\mid g)(2d\mid g)=-1.
\]
Both d and \(2d+1\) are odd and at most Y. This is why the choice
of g and the extra factor two in the congruence work for the entire row.

For any subset of the labels, put \(H=\prod N_d\). Then
\[
 \gcd(H,g^E+1)=\prod_{N_d\ \mathrm{prime}}N_d.
\]
At a prime, Euler's criterion gives the minus sign because
\(E=d(N_d-1)/2\). Conversely, a prime q dividing the gcd has
\(2^h\mid q-1\) by the order of g, since \(v_2(E)=h-1\).
If q divides a label its complement is also one modulo \(2^h\).
Two nontrivial factors would exceed \(2^{2h}>C+1\).
So q is the entire label, and coprimality ensures multiplicity one.
The reduced check uses \(R=15,\ Y=31,\ X=10^s,\ h=2s-3\)
for \(72\le s\le103\). The first row had primes at d equal to 1 and 9.

The [rough-integer model](grid_heritage_transform.md#what-a-one-year-search-would-require)
with independent probabilities \(e^\gamma\log Y/\log N_d\) would
give a median of 5,054,885 tests and about 50.44% for the full row.
Both numbers are heuristic. This deterministic row has no measured
prime density at large size.

## Why a short common modulus fails

* Suppose all labels exceed X, have no prime factor at most Y, and
  divide one integer \(0<M\le XY\). For each label N the quotient
  \(M/N<Y\) consists solely of small primes. Stripping all prime
  factors at most Y from M therefore recovers N itself. There can
  be only one distinct label.
* Even without a sieve, imposing \(N\mid C+1\) and \(N-1\mid C\)
  together forces \(N\mid C/(N-1)-1\). If \(N>X\) and \(0<C<X^2\),
  this gives \(N=C+1\).
* For screened labels with \(N-1\mid C\) and odd quotients, if
  \(C\le2XY\) then the quotient differences have absolute value
  below \(2Y\) and are even. Any common prime of two distinct
  labels divides half this difference, which is impossible.

## Cost of longer common exponents

For the constructed row, a direct chain from g to exponent E has at
least \(\lceil\log_2 E\rceil=332192832\) multiplications because each
can at most double the largest exponent. Its modulus has more than
\(k\log_2 X\) bits. Charging one full-width write per multiplication
gives the time above using a 365.25-day year.

More generally take **any** k distinct odd labels above X and partition
them into batches. In each batch let every \(N_i-1\) divide the local
\(C=2E\le X2^b\), allowing even quotients too. Use the LCM of the
batch labels as its dense modulus. Write \(A=\lfloor\log_2 X\rfloor\)
and let m be the batch size. Each pair gcd divides the difference of
the two positive quotients \(C/(N_i-1)\), hence has at most b bits in
its binary logarithm.

For each prime power \(z=p^a\), count its occurrences \(m_z\) in
the batch. Put \(S=\sum_z m_z\log_2 p\ge mA\). Counting pairs gives
\(\sum_z m_z^2\log_2 p\le S+m(m-1)b\). By Cauchy–Schwarz the LCM
has binary logarithm at least
\[
 \frac{S^2}{S+m(m-1)b}\ge\frac{mA^2}{A+(m-1)b}.
\]
Every direct chain has at least A products since \(E\ge X/2\).
Bounding each denominator by \(A+(k-1)b\) and summing gives at least
\[
                  \frac{k A^3}{A+(k-1)b}
\]
bits written. At k equal to 5,120,000 this exceeds a year of writes
for every \(b\le453695\), even without the sieve. At \(b=400000\)
it gives 1.1342 years. These estimates apply to dense modular powers
and leave open a direct method for a projection or a different test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_compact.py
~~~
