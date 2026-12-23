# Recovering missed circle representations from the second strip

The [second closed strip](grid_parallel_sqjointclosed.md) has exactly
one restricted representation at each of its 19,683 positions.
A two-list search found **291 integral rotations at 289 distinct
positions**. Each of those 289 unrestricted circle parities is provably
zero, even after including every representation whose coordinates are
still unknown. The **19,394 remaining labels** pass trial division
through five million. Their primality remains open.

Dropping all but the largest prime in the certificate congruence does
not admit any additional representation. This holds for rotations of
arbitrary denominator and even allows the opposite order sign.
[Offline replay](grid_parallel_sqjointalign.py)

## Why the exchange cannot import a second representation

Write \(P=2^{136279841}-1,\ F=UP,\ T=2+(FL)^2\), with U, L from
the second strip. An address \(v^2+2j^2=L^2,\ v>0\) gives
\[
 t=1+Fj,\qquad N_j=T-t^2=(1-Fj)^2+(Fv)^2 .
\]
The construction has \(2UL<P\). Consider **any** other integral pair
\(x^2+y^2=N_j\), x odd. Exchanging t with x gives the label \(T-x^2\).
If this is \(-1\bmod P\), then \(x^2=3\bmod P\), impossible by
quadratic reciprocity since \(P=7\bmod12\).

If it is \(1\bmod P\), choose the sign of x so \(x=1+Pk\).
Now \(P\mid y\) by the sphere equation. Reduce the same equation
modulo \(P^2\) to get \(k+Uj=0\bmod P\). Since
\(|x|\le FL\), we have \(|k|\le UL\) and \(|Uj|<UL\), so \(k=-Uj\).
This forces the original representation up to signs. Thus any
selection of further CRT conditions still has only this pair if
every exchange must preserve an order congruence \(1\) or \(-1\)
modulo P. Paths allowing intermediate labels outside both congruences
would require a different argument.

## Searching all addresses using two short lists

The nine norm factors used to define L split into groups of four
and five. Generate the 81 and 243 elements
\[
 A=v+j\sqrt{-2},\quad B=w+b\sqrt{-2},\qquad
 A\bar A=L_1^2,\quad B\bar B=L_2^2,\quad L=L_1L_2 .
\]
Here each real component is positive. Products have address
\(a=vb+jw\) with real component \(u=vw-2jb\). Allow either sign
of u. Simultaneous conjugation negates a and leaves u fixed, so
the entire set of \((a,|u|)\) coincides with the original addresses.
The replay verifies all 19,683 pairs directly.

Every label has a primitive representation, so all its prime divisors
are one modulo four. For each such trial prime q above 4,000,081,
write \(f=F\bmod q\). If \(f=0\) every label is a unit at q.
Otherwise take both possible roots of
\(s^2=2+(fL)^2\bmod q\). If no root exists, q cannot divide a label.
For \(i^2=-1\bmod q\), the at most four target pairs are
\[
 a=(s-1)/f,\qquad u=\pm i(f^{-1}-a)\pmod q .
\]
The first formula enforces \(N_a=0\bmod q\) and the second follows
from \((1-fa)^2+(fu)^2=0\). All prime factors of \(L_1\) exceed
the trial limit. For each A and target, look up
\[
 B=(u+a\sqrt{-2})\,\bar A/L_1^2\bmod q
\]
in a table of the 243 right-hand elements. Keep every match even
when several addresses share residues. This takes at most 324
lookups per active q.

| New range | Primes 1 modulo 4 | With local targets | Distinct positions eliminated |
|---|---:|---:|---:|
| 4,000,082 to 5,000,000 | 32,689 | 16,397 | 289 |

Exactly 65 of these positions were already hit by 4,200,000. On the
first 48 active primes, a direct residue scan over all addresses and
the two-list method agreed. They took 226.65 ms and 6.03 ms of CPU
time respectively, using the same precomputed roots. The latter
took 2.00 seconds across all active primes. The complete replay
took 3.13 CPU seconds. This comparison measures the trial screen.
A final order test on an individual surviving label still uses the
full certificate calculation.

## From one factor to a parity of zero

The replay checks each hit independently by reducing the original
two squares modulo \(q^2\). In all 291 cases \(q\parallel N_j\).
It also finds an odd auxiliary prime \(r\le31,\ r\ne3\), with q
a nonsquare modulo r. Since \(r\mid U\), \(N_j=1\bmod r\).
Consequently \(N_j/q\) is a nonsquare modulo r and hence in the
integers.

In a Gaussian representation \(z=x+iy\), exactly one of the two
conjugate primes above q divides z, and only to the first power.
Switch it to its conjugate, then restore the signs with positive odd
first coordinate. This involution has no fixed point. Indeed, writing
\(z=\pi h\) at the chosen Gaussian prime, equality up to signs
after switching would require \(\pi=\pm\bar\pi\), or
\(h=\pm\bar h\). The former is impossible for a split odd prime
and the latter would make \(N_j/q\) a square. The swap pairs every
representation, including any with a common divisor. The primitive
representations pair separately since a common divisor cannot contain q.

The earliest hit is position **6,032** in zero-based increasing j
order. Its factor is \(q=4001117\), with auxiliary prime five.
For \(x=1-Fj,\ y=Fv\), an explicit partner is
\[
 \left(\frac{cx-dy}{q},\frac{dx+cy}{q}\right),
 \qquad c=-415275,\quad d=3979508 .
\]
The [rotation routine](grid_parallel_sqactual.py) checks
\(c^2+d^2=q^2\) and both integral divisions for every hit.

On the remaining positions, consider any rational rotation
\((c+id)/h\) in lowest terms. If it sends an integer representation
to another, taking their dot product shows \(h\mid cN_j\), hence
\(h\mid N_j\). Thus no additional representations can be reached
using only denominators whose prime factors are at most five million.
This includes compositions because their reduced denominator divides
the product of the original denominators.

The survivor SHA-256, one byte per address in increasing j order
with one for survival, is
bc7f03e838ccc7db91838a9515b06c6345650ec6339c25fa53df0aad0c133f77.
On smaller controls, 1,066 residue problems including 480 with
multiple matched addresses agreed with direct enumeration. On nine
smaller labels there were 36 positive representations, exactly nine
preserving either order sign. The replay verified 58 involution pairs
over all applicable pivots.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointalign.py
~~~
