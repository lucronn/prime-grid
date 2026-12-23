# Generalized Fermat bases in two word transforms

A pair of length-\(2^{23}\) channels supports **1,376,264 screened
candidates** with one 64-bit prime field guaranteed to suffice.
Checking the coefficient bound at each square and allowing a second
field when needed extends the pool to **4,600,717 distinct candidates**.
The largest pool has an estimated **53.68%** chance of containing
a prime under the independent local-density model below.

Throughput remains the obstacle. At 320 GB/s, charging only one
32-bit write per output digit per square permits **452 complete
tests per device-year**. Even granting every test the best modeled
rate, reaching 50% would take over 8,696 device-years at that cost.
The counts come from actual small-prime screens. All prize-size
primality decisions remain open.

[Screen, two-field arithmetic and reduced certificates](grid_affine_word_fermat.py)

| Radices | Ceiling in units of P | k values | Raw bases | Pass trial screen | After power exclusions | Expected primes | Independent chance |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(kb,b\) | 1 | 6 | 1,498,929 | 1,212,319 | 1,212,286 | 0.20535 | 18.56% |
| \(ub,vb\) | 1 | 10 | 1,688,970 | 1,376,304 | 1,376,264 | 0.23348 | 20.82% |
| \(kb,b\) | 2.7 | 17 | 4,357,434 | 3,567,757 | 3,567,675 | 0.59464 | 44.82% |
| \(ub,vb\) | 2.7 | 52 | 5,549,755 | 4,600,828 | 4,600,717 | 0.76963 | 53.68% |

The rows overlap. The largest row includes the others.
To get the largest pool as arrays of small parameters, use

~~~python
from grid_affine_word_fermat import T, screened_blocks

for u, v, bases, witnesses in screened_blocks(balanced=True, adaptive=True):
    b, a = int(bases[0]), int(witnesses[0])
    B = u*v*b*b
~~~

Each element in bases pairs with the same index in witnesses. The
default settings give the first row. No large integer is expanded.

## Family and exact guard

Let \(t=2^{23},\ P=2^{64}-2^{32}+1\). Choose squarefree k and
positive b giving even \(B=k b^2\). The label is
\[
                      n=B^t+1 .
\]
At \(k=1\) this gives \(b^{2^{24}}+1\). Odd B gives an even label.
The least B giving more than 100 million decimal digits is
833,544,816,389, by interval logs. A unique squarefree part makes
the labels distinct. They are disjoint from the
[earlier family](grid_affine_word_search.md), since equality would
imply \(B^t=A^t(A^t-1)\), hence \(A\mid B\) and
\((B/A)^t=A^t-1\), impossible for \(A>1\).

Take \(k=uv,\ u\ge v\). Use \(v=1\) for the direct layout and
the largest divisor of k through \(\sqrt k\) for the balanced layout.
Set \(a_0=ub,\ a_1=vb,\ M_j=\lceil a_j/2\rceil+3\),
\(W=vM_0^2+uM_1^2\). Include exactly the b satisfying the digit
threshold, parity and
\[
                    tW<\rho P,\qquad \rho=1\text{ or }2.7.
\]
Since \(4W\ge B(u+v)\), the wider guard gives \(u+v\le28\),
\(k\le196,\ B<2^{44}\). The replay enumerates all squarefree k
through this limit. The direct one-field intervals are

| k | First b | Last b | Step | Final survivors |
|---:|---:|---:|---:|---:|
| 1 | 912,988 | 2,097,144 | 2 | 467,470 |
| 2 | 645,580 | 1,210,786 | 1 | 446,121 |
| 3 | 527,114 | 856,154 | 2 | 147,848 |
| 5 | 408,302 | 541,480 | 2 | 54,299 |
| 6 | 372,726 | 457,634 | 1 | 76,302 |
| 7 | 345,078 | 396,322 | 2 | 20,246 |

## Two-channel square and the parity bit

Write the state as \(x=L(B)+a_0 H(B)\), using t coefficients of
each polynomial, bounded by \(M_0,M_1\), respectively. In the
polynomial ring modulo \(X^t+1\), form
\[
        F=vL^2+uXH^2,\qquad G=2LH .
\]
Then \(x^2=F(B)/v+a_0 G(B)\bmod n\), since \(B=a_0a_1\) and
\(a_0^2=uB/v\). Two forward transforms evaluate L and H at the
roots of \(X^t+1\). Two inverses recover F and G. This works even
when k is a nonsquare in the transform field.

Every coefficient has absolute value at most
\[
                 E=v\sum_i L_i^2+u\sum_i H_i^2\le tW
\]
by Cauchy–Schwarz. For G use \(2\|L\|\|H\|\le E/\sqrt{uv}\).
Every \(G_i\) is even. In F, pairing the off-diagonal terms gives
\[
 F_i\bmod2=
 \begin{cases}
 v(L_{i/2}+L_{(i+t)/2})\bmod2 & i\text{ even},\\
 u(H_{(i-1)/2}+H_{(i-1+t)/2})\bmod2 & i\text{ odd}.
 \end{cases}
\]
When \(E<P\) each field residue r has only the possibilities r and
\(r-P\), distinguished by parity. Thus a single odd field covers
twice the centered interval.

At the wider ceiling, evaluate E on the input digits. For \(E\ge P\)
repeat the four transforms modulo \(P'=2013265921\) and use centered
CRT. Both primes support \(2t\)-th roots of unity. The replay checks
generators of the required two-parts, seven and 31 respectively.
This gives exact recovery since \(2E<5.4P<PP'\). The fallback can
double the transform count at any update. The energy sum, signed
reconstruction and carry operations use wider temporary arithmetic.

For an indication of fallback frequency only, suppose the input
digits are independent uniform canonical balanced digits. Each
squared digit has mean at most \((a_j^2+2)/12\le M_j^2/3\).
The t independent pair contributions lie in \([0,W]\). At ceiling
2.7, Hoeffding gives
\(\Pr(E\ge P)\le\exp(-2t/27^2)<2^{-33000}\).
The actual power stream is deterministic. Correctness always uses
the energy check, even for unusually dense states.

## Removing the denominator and carrying

Write \(F_i=vQ_i+r_i,\ 0\le r_i<v\). Use \(Q_i\) as the new low
digit. For \(i>0\) add \(b r_i\) to high digit \(G_{i-1}\), since
\(B/v=a_0 b\). For \(i=0\) subtract \(b r_0\) from \(G_{t-1}\)
because \(B^t=-1\bmod n\). This removes the denominator by small
integer divisions.

Multiply the result by any integer of magnitude below \(2^{21}\).
The initial digit magnitudes are below \(2^{87}\), using
\(2.7P+\max a_j<2^{66}\) and \(a_j<2^{23}\) from the guard. Both
radices exceed 175,700 since \(a_1^2=Bv/u\ge B/27\).
In each parallel pass take the balanced remainder at each radix,
adding its quotient to the next digit and negating the cyclic wrap.
If the current magnitudes are bounded by \(a_j/2+Z\), the next
excess is at most \(1+Z/175700\). Since \(175700^5>2^{87}\),
five passes suffice for the \(M_j\) bounds.

## Screening and proof

Exclude \(B=w^d\) for odd primes d, since \(w^t+1\) then divides
n properly. With squarefree k these bases have
\(b=k^{(d-1)/2}j^d\). In the largest pool this excludes 157 inputs,
111 of which would survive trial division.

At every prime divisor p of n, B has exact order \(2t\).
Write \(p=1+2tj\). The condition on b becomes
\[
              b^{2t}=-k^{-t}\bmod p .
\]
Cyclicity gives \(2t\) solutions if \((k/p)=(-1)^j\) and zero
otherwise. The script computes this sign by reciprocity. It uses
24 word squarings modulo each eligible p through \(2^{32}\),
cross-checking selected hits and survivors by powering B directly.

For every survivor the replay found a prime witness candidate
\(a\le79\) with \((n/a)=-1\). Since \(n=1\bmod4\), primality requires
\[
 z=a^{B^{t-1}}\bmod n,\qquad z^{B/2}=-1\bmod n.
\]
This gives \(a^{n-1}=1\) and the order condition for two. For every
odd prime \(p\mid B\) check \(\gcd(z^{B/p}-1,n)=1\). Pocklington
applies because the known part \(B^t=n-1\) exceeds \(\sqrt n\).
A missing order can be supplied by a separate witness as in the
[earlier certificate](grid_affine_word_search.md#a-shared-power-for-the-certificate).
Only the small factors of k and b are needed.

## Yield and time

For each k, let \(H=2^{44}\). After the actual screen use the
[truncated local-density model](grid_affine_word_search.md#yield-model-and-finite-checks)
\[
 \rho_H(B)=\frac{e^\gamma\log H}{t\log B}
       \prod_{\substack{2^{32}<p\le H\\p=1+2tj\\(k/p)=(-1)^j}}
                         (1-2t/p).
\]
The replay enumerates 71,571 progression primes through H before
applying the sign condition. Additional primes beyond the actual
screen enter the model only. The expected count is the sum of the
rates, and the independent chance is one minus the product of their
complements. Mixing across residue classes and the uncomputed tail
are assumptions. The small base intervals span less than a complete
period of any eligible prime.

The largest model rate, even at the minimum digit threshold in
every class, is below \(1.761\cdot10^{-7}\). Using the unrounded
maximum for every draw gives at least 3,936,852 independent tests
for 50%. Ordinary binary powering of \(B^{t-1}\) takes at least
332,192,763 squares. Four radix-two transforms per square use
\(4(t/2)\log_2 t=385875968\) butterflies, or over
\(1.60\cdot10^{16}\) butterflies per second for a one-year search
at that test count. The write estimate at the top charges just
\(4(2t)\) bytes per square. Reads, transform traffic, extra witnesses
and second-field work are free in that estimate.

The reduced replay evaluated and interpolated both channels directly
at \(t=8\) for 48 signed squares, including 24 second-field cases.
All five-pass outputs agreed with integer modular arithmetic. At
\(t=4\), FLINT proved 28 primes among 117 labels. The initial Euler
witness supplied the full certificate for 20. Separate witnesses
filled the missing orders for the other eight.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_fermat.py
~~~
