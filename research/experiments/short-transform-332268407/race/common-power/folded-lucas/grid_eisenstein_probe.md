# A 27-bit probe for the presence of prime labels

For any fixed subset of the [75-million wheel](grid_eisenstein_wheel.md),
a uniform random probe detects at least one prime, if present, with
probability **at least 99.8763%**. A positive report is conclusive.
For a deterministic answer, 1,794 prescribed probes recover an exact
positive sum for every nonempty set of prime hits. The probabilities
are over the choice of probe, with no assumption about prime density.

Each probe reads a small residue after cancellation of the common
gcd. A pair of reduced grids below has identical raw projections and
different answers. Computing the residue after cancellation at prize
size remains open.

On this same wheel a [fixed batch of 217 composites](grid_eisenstein_bridge.md)
matches all raw product probes simultaneously for a batch containing any
prescribed survivor. There is also a [survivor-only result](grid_eisenstein_span.md)
for 1 to 11 hits. After selection a [45-bit decoder](grid_eisenstein_address.md)
locates up to two hits on 7,703,481 positions.

[Replay](grid_eisenstein_probe.py) · [Ternary readout and angular sum](grid_eisenstein_trit.py) · [Full wheel construction](grid_eisenstein_wheel.py)

## The readout

Let J be the product of the 3,259 small split primes, F the product of
the 2,190,730 split primes from 131,073 through 75,000,000, and
\[
 K=A^2 F,\quad U=3^{70490349},\quad Z=UK,\quad T=Z(Z+1).
\]
There are \(n=21,235,644\) labels of the form \(N_i=1+T a_i^2/d_i\)
with \(d_i\mid J\) and \(0<a_i^2/d_i<4\). For any subset take L to
be the product of its labels, and G the product of its prime labels.
Write
\[
 h=J\sum_{\text{prime hits }i}a_i^2/d_i .
\]
This is a nonnegative integer below \(4nJ\). It is zero exactly when
the subset has no prime.

Use the [common-power test](grid_eisenstein_wheel.md#construction-and-proof)
and set
\[
 E=A^2T/3,\quad r=2^E\bmod L,\quad
 B_*=1+(L-1)^2 r(r+1),\quad D=B_*/\gcd(L,B_*).
\]
Since \(B_*\equiv r^2+r+1\bmod L\), the gcd is G. Thus D is the
positive denominator of \(L/B_*\) in lowest terms. This includes
the empty subset, where \(L=G=D=1\).

Choose any prime \(q\mid F\). Every label is 1 modulo q, and
\(v_q(T)=1\) since F is squarefree and coprime to \(UA\). Thus
\(B_*\equiv1\bmod q^2\) and \(\beta_q=T/(qJ)\) is an integer prime to q.
Expanding products gives
\[
 G\equiv 1+q\beta_q h,\qquad D\equiv1-q\beta_q h\pmod{q^2}.
\]
Read just \(\rho_q=((D-1)/q)\bmod q\). It fits in 27 bits, and
even \(q^2<2^{53}\). A zero probe is equivalent to \(q\mid h\).
The same test can use G directly, with the sign reversed.

## Error bounds and deterministic recovery

J has 46,882 bits and \(4nJ\) has 46,908. The first 2,710 primes
of F have product exceeding \(4nJ\), so any positive h can be divisible
by at most 2,709 of the eligible primes. With uniform independent
sampling and a fixed nonempty hit set, the miss probabilities are
bounded by
\[
 2709/2190730 < 0.001237,\qquad
 (2709/2190730)^2 < 0.00000153
\]
for one and two draws. A single hit always registers, since
\(q>2B>a_i\) and \(q\nmid J\). Multiple hits can cancel.

A weighted draw further reduces the upper bound. Give q the integer
weight \(\lfloor\log_2 q\rfloor\). The weights sum to 52,883,368.
The [angular sum](grid_eisenstein_trit.py) over **all** coordinates
has 46,907 bits. It bounds h above because all summands are positive.
The weight of all primes dividing a positive h is at most
\(\lfloor\log_2 h\rfloor\le46906\). A draw proportional to these
weights therefore misses with probability below 0.000887.

For any chosen set of probes with product \(Q>4nJ\), the residues
\(-\rho_q \beta_q^{-1}\bmod q\) determine h by the Chinese remainder
theorem. Only one common multiplier is needed, since
\(\beta_q=V(Q/q)\) with \(V=T/(QJ)\equiv U K/(QJ)\bmod Q\).
The replay checked three sets.

| Selection from F | Probes | First q | Last q | Bits of Q |
|---|---:|---:|---:|---:|
| Ascending | 2,710 | 131,101 | 195,913 | 46,909 |
| Descending | 1,794 | 74,999,959 | 74,933,533 | 46,931 |
| Ascending, 7 modulo 12 | 2,673 | 131,143 | 261,823 | 46,916 |

The largest 1,793 have product below even the all-coordinate sum.
The 1,794 figure is sufficient and minimal for this product bound.
Other readout methods may use fewer probes.

## What the raw power loses

In the third row every q has \(q-1=2\cdot3^e u\) with u odd and
coprime to 3. Here \(u\le(q-1)/6<2B\), so \(u\mid A\). The exponent
E contains \(3^{m-1}\), a factor of 2 from \(Z+1\), and q itself.
Consequently \(q(q-1)\mid E\). Euler's theorem gives
\(2^E\equiv 2^{3E}\equiv1\bmod q^2\) at **every** one of these
2,673 probes. Moreover L is fixed and \(B_*\equiv1\bmod q^2\)
for either exponent at every eligible q.

Changing E to \(3E\) makes the selecting gcd 1. A contributing prime
divisor would need to be 1 modulo \(3^{m+1}\), which the wheel
discriminant argument and \(v_3(N_i-1)=m\) exclude. If the subset
contains a prime, at least one reduced probe must therefore change
even though all raw projections in the third row agree.

## A collision with both exponents chosen by the wheel formula

Take \(r=7,\ s=13,\ A=185910725,\ m=176,\ J=91\). Use
\(Q=61\cdot79=4819\), and compare the two squarefree multipliers
\(F=Q\) and \(F'=Q(1+12Q)\). The added factor 57,829 is a split
prime. Both satisfy \(U>64K^2\). The four coordinates have
\(a=1,11,17,19\). Since the two Z values agree modulo \(Q^2\),
all four label projections agree. The product L projects to
21,034,936 in both cases. Both raw powers are 1 modulo \(Q^2\).

| Multiplier | Prime positions by a | h | D mod 61² | D mod 79² |
|---|---|---:|---:|---:|
| 4,819 | 1 and 11 | 122 | 1 | 712 |
| 278,677,951 | None | 0 | 1 | 1 |

The first probe misses both primes because \(1^2+11^2=122\) is
divisible by 61. The second detects them. The reduced checks compare
FLINT primality, ordinary gcds, denominator residues and exact CRT
recovery on all 32 subsets across the two grids. They cover 20 empty
hit sets, eight single hits and four double hits.

On the full wheel the replay used the known coordinates
\((13,81,4963)\) and \((19,15,259)\) as a planted pair. Their sum
vanishes at 131,101 and is nonzero at 131,113. Direct multiplication
of their projected labels and reconstruction with each of the three
sets recovered the same h. This last check tests the projection formulas
using a supplied hit set. The entire replay took about three CPU seconds
on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_probe.py
~~~
