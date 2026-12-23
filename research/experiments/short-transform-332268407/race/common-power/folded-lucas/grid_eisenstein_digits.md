# Seven prime positions from 406 bytes of the ordinary gcd

On the original [75-million grid](grid_eisenstein_wheel.md), a single
3,247-bit residue identifies **all the prime positions if their count
is at most seven**. This uses only the ordinary integer gcd. The
previous [eight-byte locator](grid_eisenstein_wheel.md#an-eight-byte-result-for-up-to-two-primes)
uses an oriented Eisenstein gcd and covers up to two hits.

The new decoder passed 44 small batches, including one with three
independently verified primes, and 456 planted cases at full grid
coordinates. Computing the required residue cheaply at prize size
remains open. A prime and a composite below agree on all 27 small
projections of the raw operands.

[Replay](grid_eisenstein_digits.py) · [64-byte shortlist](grid_eisenstein_head.md) · [Presence test](grid_eisenstein_trit.md)

## Packing the answers

Keep \(B=65536,\ U=3^{70490349},\ K=A^2F,\ Z=UK,\ T=Z(Z+1)\).
The coordinates have \(a_i^2+3b_i^2=4d_i\) with \(d_i=r_i s_i\)
and distinct split primes \(r_i,s_i\le B\). For any chosen subset put
\[
 N_i=1+T a_i^2/d_i,\quad L=\prod N_i,\quad E=A^2T/3,\quad
 X=2^E\bmod L,\quad G=\gcd(L,X^2+X+1).
\]
The [proof of the common test](grid_eisenstein_monomial.md#why-one-power-works)
makes G exactly the product of prime labels. With at most seven hits,
write
\[
 P(x)=\prod_{i\ \mathrm{hit}}(1+x a_i^2/d_i)=1+\sum_{j=1}^7 c_jx^j,
 \qquad G=P(T).
\]
Each reduced denominator is below \(D=B^{14}=2^{224}\) because
it divides the product of the hit denominators, even when they have
common factors. The bound \(a_i^2/d_i<4\) gives
\(0\le c_j<\binom7j4^j\le28672\).

Let Q be the product of the **27 primes congruent to 1 modulo 3**
from 147,949 through 148,549 inclusive. Each occurs exactly once
in K and is coprime to the coordinate denominators. Then
\[
 T=QV,\quad \gcd(Q,V)=1,\quad
 2\cdot28672\,D^2<Q<2^{464}.
\]
The only data needed from G are
\[
 R=\frac{G-1}{Q}\bmod Q^7 .
\]
The bit lengths of \(Q^7\) and \(Q^8\) are 3,247 and 3,711. From
each residue \(G\bmod q^8\) recover R modulo \(q^7\) by subtracting
one, dividing by q and multiplying by the inverse of \(Q/q\).
Chinese remaindering gives R. The code checks this assembly against
one direct calculation modulo \(Q^8\). All 27 moduli come from
the existing F, so all prior exclusions apply.

## Reading each coefficient

Initially \(R=\sum_{j=1}^7 c_j V^j Q^{j-1}\bmod Q^7\). With
\(b\) digits still to read, multiply R by \(V^{-1}\) modulo \(Q^b\).
Its residue r modulo Q gives the next coefficient \(c_j=n/d\).
In fact \(rd=n+hQ\) for some integer h, and
\[
 \left|\frac rQ-\frac hd\right|=\frac{c_j}Q<\frac{1}{2D^2}.
\]
Distinct rational numbers with denominators below D differ by more
than \(1/D^2\). Thus the nearest fraction with denominator below D
recovers \(h/d\) uniquely and \(c_j=r-Qh/d\). Subtract this exact
coefficient modulo \(Q^b\) and divide the remainder by Q. This accounts
for carries from every digit. Zeros above the polynomial degree
recover the number of hits.

Clear denominators in P and factor the resulting integer polynomial
of degree at most seven. Its factors \(d_i+a_i^2 x\) are primitive
because \(\gcd(a_i,d_i)=1\). Gauss's lemma makes the product primitive
as well. Each factor gives a, d and \(b=\sqrt{(4d-a^2)/3}\) exactly.
The decoder checks the square roots, oddness and the two small split
primes of each d. More than seven hits can cause a rejection or an
ambiguous readout. Every proposed location requires a direct check.

## Verified batches

For \(B=19\), use \(A=\operatorname{lcm}\{n\le38:\gcd(n,6)=1\}\).
Take the 12 positions from 7, 13 and 19, set F to the product of
the eleven split primes from 43 through 151, and use \(Q=F\) with
capacity three. The 44 batches used \(204\le m\le247\). Each met
\(U>64K^2\). FLINT decided the primality of all 528 integers. The
common gcd and reconstructed positions agreed in every batch.

| Hits | Batches | Example positions \((a,b,d)\) |
|---|---:|---|
| 0 | 37 | |
| 1 | 5 | |
| 2 | 1 | \(m=236\), (23,1,133), (31,3,247) |
| 3 | 1 | \(m=247\), (13,11,133), (17,5,91), (25,11,247) |

The full-size replay computed the actual \(T\bmod Q^8\), as well
as \(T\bmod q^8\) independently for all q. The 456 known selections
included all lengths from zero through seven, seven positions sharing
a prime in their denominators, and 64 random examples for each
positive length. These supply the hit sets to test the readout.

## Why projecting the raw power loses information

Use the **same 27 primes and the same Q** as in the large grid.
For the smaller construction take \(A=185910725\), \(K=119A^2 Q\)
and coordinate \((17,5,91)\). Let H be \(Q^7\operatorname{lcm}_{q\mid Q}(q-1)\)
with every factor of 3 removed. Set f to the least positive residue
of \(3^{670-6000}\bmod H\), adding H once if necessary to avoid a
multiple of 3. Compare \((m,K)=(670,K)\) and \((6000,fK)\).
Both satisfy \(U>64K^2\) for their respective multiplier.

The choice of f makes Z agree modulo \(Q^8\) and modulo
\(3Q^7\operatorname{lcm}_{q\mid Q}(q-1)\), since both powers of
3 absorb the removed factors of 3. Therefore N, T and the raw
power \(2^E\) agree modulo \(Q^8\). The exponent difference is
divisible by each \(q^7(q-1)\).

* The first N has 3,177 bits and is prime. An independent
  Pocklington check used \(F_0=Z\cdot17^2/91>\sqrt N\) dividing
  \(N-1\). For each prime dividing \(F_0\) the replay checked the
  Fermat and gcd conditions, using base 3 at 5 and base 2 elsewhere.
* The second N has 27,152 bits and is divisible by 181. It also
  failed base-two Fermat.

The two actual gcds decode to one hit and zero hits. This rules out
a universal rule using only the displayed raw residues across these
multipliers. Additional information about the fixed wheel or the
reductions modulo L could change the calculation.

## Search budget

For comparison use the [illustrative independent rate](grid_eisenstein_wheel.md#costs-and-uncertainty)
\(p=1.4026144\cdot10^{-7}\) on the original positions before the
holdout. The probability of one through seven hits is
\[
 \sum_{j=1}^7 \binom nj p^j(1-p)^{n-j}.
\]
It first exceeds one half at **4,941,833** candidates. In this range
the increment from one more trial is \(p(\Pr(0)-\Pr(7))>0\).
The analogous two-hit bound used 5,628,696. The seven-hit count
is ten above the model's individual-test threshold. For the whole
grid the illustrative probability of one through seven is 93.77%.
This family has no calibrated prize-size prime rate.

At 4,941,833 positions, the [shared-divisor bound](grid_eisenstein_monomial.md#how-much-sharing-can-the-modulus-gain)
still requires over **205 TB per dense residue** and **6,750 years**
for writes at 320 GB/s in the ordinary shared powering method.
A smaller required batch under one decoder model gives no measured
improvement in the time to obtain a verified prime.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_digits.py
~~~
