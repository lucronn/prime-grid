# One squaring chain for the Prime Grid midpoints

The [viewer overlap](grid_record_midpoints.md) at 8,076 columns right
and 500 rows down supplies 1,429,455 distinct midpoints. Retain the
same half-gap \(8,195,788\) and the same leading power. Move some
powers of two from the odd coefficient into the shift. For
\[
 p=110564921,\quad s=111062969,\quad D=2^p,\quad P=D-1,\quad
 H=2^s,\qquad N=Ha^2P^2-1
\]
there is a **deterministic primality test** using a chain of
\(s+2p-1=332192810\) modular squarings with subtraction of two,
a short startup and a constant number of extra products. The proof
uses the size and shape of \(P\) and works for composite \(P\) too.

The new labels have **100,000,015 to 100,000,018 digits**.
The [replay](grid_record_neighbor.py) read the visualizer's own
positions, checked the trial screen through 1,048,575 and selected
a valid trace seed for all **474,901** remaining labels.
An extended scan through 536,838,145 left **327,646 matched labels**.
The [arithmetic benchmark](grid_record_redc.md) checked a full-width
update. The full squaring chains on these labels remain unevaluated.

[Surviving pairs and coordinates](grid_record_neighbor.csv.gz) ·
[Extended scan](grid_record_horizon.py) ·
[Original parameters and factor count](grid_record_trace_proof.md)

## Trace relation

Set \(V_0(u)=2,\ V_1(u)=u,\ V_{j+1}(u)=uV_j(u)-V_{j-1}(u)\).
For \(z+z^{-1}=u\), one has \(V_j(u)=z^j+z^{-j}\).
This gives \(V_{2j}=V_j^2-2\) and \(V_i(V_j(u))=V_{ij}(u)\).

Choose an odd \(d\) with \(\gcd(d,N)=1\) and Jacobi symbol
\((\frac{d^2+4}{N})=-1\). Put \(u=d^2+2\).
Compute \(V_{a^2}(u)\) by the ordinary two-trace ladder, double its
index \(s-1\) times by squaring and subtracting two, and negate to
obtain \(A=-V_{a^2 2^{s-1}}(u)\).
Starting at \(A\), continue the same squaring recurrence for \(2p\)
steps. Save \(J\) at step \(p+1\) and \(E\) at step \(2p\).
Accept precisely when
\[
                    A^2+J^2+E^2-AJE=4\bmod N.                    \tag{1}
\]

**Necessity.** At a prime, \(u^2-4=d^2(d^2+4)\) is nonsquare,
so \(z^N=z^{-1}\). The identities
\((z+1)^2=z(u+2)\) and \((z+1)^{N+1}=u+2\) give
\(z^{(N+1)/2}=(\frac{u+2}{N})=-1\).
Thus \(w=-z^{a^2 2^{s-1}}\) satisfies \(w^{P^2}=1\).
The three values in (1) are the traces of
\(w,w^{2D},w^{D^2}\). Since \(D^2=2D-1+P^2\), the last is the
trace of \(w^{2D-1}\), which implies (1).

**Local consequences.** For any prime \(q\mid N\) use a root \(z\)
over \(\mathbf F_{q^2}\). Write \(T_j=w^j+w^{-j}\).
The left side of (1) less four factors as
\[
                        (E-T_{2D-1})(E-T_{2D+1}).
\]
Equality of two traces implies that the arguments agree or are
inverses. Thus \(w^k=1\) for at least one of the **odd** exponents
\[
                  P^2,\ (P+2)^2,\ P^2-2,\ (P+2)^2-2.
\]
Consequently \(z^{a^2 2^{s-1}k}=-1\). Since \(a\) is odd,
the order of \(z\) has two-part exactly \(H\).
Frobenius takes \(z\) to itself or its inverse. Every \(q\mid N\)
therefore satisfies \(q=\pm1\bmod H\), independently of which
of the four exponents occurs at that prime.

**Divisor exclusion.** Assume \(32a^2D\le H\le D^2\), as holds
throughout the shifted grid. Three prime factors, with multiplicity,
would give \(N\ge(H-1)^3>Ha^2P^2\). With two, write
\(q_i=\epsilon_i(1+Hv_i)\) for nonzero signed integers \(v_i\).
Their signs \(\epsilon_i\) are opposite because \(N=-1\bmod H\).
The \(v_i\) therefore have opposite signs too, and
\[
 v_1+v_2+Hv_1v_2=-a^2P^2,\qquad
 |v_1+v_2|\le|v_1v_2|\le\frac{a^2P^2}{H-1}<D/16.
\]
But \(H\mid D^2\), so \(v_1+v_2=a^2(2D-1)\bmod H\).
The positive representative exceeds \(D/16\) and is below \(H/16\).
This is impossible. Hence (1) proves primality.

## Reusing the visual alignment

The earlier exponents are \(p_0=136279841,\ s_0=59633129\).
Here \(p=p_0-121\cdot212520\) and \(s+2p=s_0+2p_0\).
At the eight aligned primes \(7,17,23,31,41,47,71,151\) the orders
of two divide 212,520, so the shift retains the same alignment.
The replay found three more aligned primes through 1,048,575,
namely **79, 97 and 8,849**. At any aligned prime \(q\),
\[
            q\mid N\quad\Longleftrightarrow\quad
            q\mid(a-8195788)(a+8195788).
\]
The smallest endpoint is above 8,849. Prime endpoints exclude all
eleven factors. For the remaining primes the roots were recomputed
from the shifted coefficient. The old labels had 454,198 survivors at
this same cutoff. The SHA-256 of the new surviving midpoints as
increasing little-endian uint32 values is
**8629c0fef50a1b95e6f874a45082d47884cd885c03b661a184da64df7e1de07f**.

For odd \(d\le43\), \(d^2+4=1\bmod4\), so the Jacobi test is
\((\frac{N\bmod(d^2+4)}{d^2+4})\). Trial screening already ensures
\(\gcd(d,N)=1\). The first **259,257** labels with \(d=3\) use
\(u=11\), and the remaining labels are covered by odd \(d\le43\).
For example the pair 16,451 and 16,408,027 has midpoint 8,212,239.
Its shifted candidate has residue seven modulo thirteen, so \(u=11\)
works. This sample passed trial division through 536,838,145.

## Extended grid comparison

The shifted exponents change the candidate at a given midpoint.
The exported CSV contains the two prime endpoints, their midpoint
\(a\) and zero-based coordinates in the lower half of the viewer.
The same complete rows and midpoint restrictions as in the
[first sweep](grid_record_midpoints.md) give the following counts.

| Trial cutoff | All eligible centers | Matched centers |
|---:|---:|---:|
| Initial | 65,361,193 | 1,429,455 |
| 16,777,216 | 8,161,486 | 395,773 |
| 67,108,864 | 7,534,053 | 365,388 |
| 268,435,456 | 6,996,336 | 339,338 |
| 536,838,145 | 6,755,802 | 327,646 |

Each of the 147,255 newly rejected matched centers had a first
factor above 1,048,575 verified independently by FLINT and the
expanded three-term residue. The eight surviving runs of three
consecutive matches at spacing six begin at 13,740,759, 26,442,399,
104,057,049, 104,097,039, 124,583,799, 464,082,189, 511,288,299 and
513,722,409. The SHA-256 of the sorted surviving matched labels as
little-endian unsigned 32-bit integers is
**07f6bb3f983e0349af8fe4f13979bbe64603122dd9366dcb39ec410ce68d00b5**.
The 2.22-fold increase in the pass fraction describes this sieve.
The prime status of these labels remains open.

## The earlier exponents and the P-order proof

For the original shift \(H\) is much smaller. There is still
an inexpensive discovery screen and an exact follow-up using
[the prime \(P\)](grid_record_minus.md). For this paragraph take
\(p=p_0,\ s=s_0,\ B=Ha^2\). Use \(u=6/5\bmod N\).
Five cannot divide \(N=2Y^2-1\), and the discriminant
\(-(8/5)^2\) has Jacobi symbol minus one because \(N=7\bmod8\).
Take \(A=V_B(u)\) and save \(L\) at step \(p\) in addition to
\(J,E\) above. At a prime \(w=z^B\) has \(w^{P^2}=1\), so (1)
is necessary. Since \(w\) has odd order, \(L\ne0\) and
\[
                T=(E+A)/L=V_{D-1}(A)=V_{BP}(u).
\]
Indeed \(T_{2D-1}+T_1=T_DT_{D-1}\).
This recovers a proposed witness without repeating the generation
power. Require \(\gcd(T-2,N)=1\) and \(V_P(T)=2\bmod N\).
These checks prove primality by the proper divisor exclusion.
A trivial witness at a prime needs another seed.

The four roots of the trace condition matter. At scaled
\(p=89,\ s=11,\ a=219\), the composite \(N\) has factor 2,521.
The replay uses a deliberately constructed trace with Jacobi
discriminant minus one. The two local projected orders are seven
and nine. It satisfies (1), \(\gcd(A-2,N)=1\) and
\(\gcd(T-2,N)=1\), but fails \(V_P(T)=2\).
In the shifted family the divisor exclusion handles all four roots.

## Complementary factors and performance

Writing \(Y=2^{(s-1)/2}aP\) gives \(N-1=2(Y-1)(Y+1)\) and
\(N+1=2Y^2\). At a prime the squares in \(\mathbf F_N^\times\)
form a cyclic group of order \((Y-1)(Y+1)\). For a uniform square
\(g\), the chance that \(g^b\) has order dividing \(Y-1\) is
\(\gcd(b,Y+1)/(Y+1)\). A constant success probability already
needs a positive \(b\) of size comparable to \(Y\), followed by
a \(Y-1\) power for verification. Taking both groups from one
\(z\) uniform in \(\mathbf F_{N^2}^\times\) gives
\[
 \Pr\{(z^{N+1})^i=(z^{N-1})^j=1\}
   =\frac{\gcd(N^2-1,(N+1)i,(N-1)j)}{N^2-1}.
\]
The image in the two groups has index two, so the joint chance
is at most twice the product of the separate chances.
At \(N=127,\ Y=8,\ i=7,\ j=16\), enumeration gave 224 hits
among 16,128 elements. These bounds concern uniform power-based starts.

The shifted replay checked 1,152 scaled labels against FLINT and
direct exponent-index traces, including 36 primes. The original
screen and witness recovery certified all 36 primes among 1,206
scaled labels with the fixed \(6/5\) seed.

For a baseline use the same seed and startup and compute
\(V_P(V_P(A))\) by maintaining the pair of indices
\(2^j-1,2^j\) with a multiplication and squaring per step. The
new test avoids about \(2p\) modular multiplications on each label.
Charging equally for products and squares gives a shifted long-chain
ratio of about **1.666×**. Six alternating one-thread runs gave
these median CPU timings in milliseconds on smaller numbers.

| Modulus bits | Trace relation | Two \(P\)-ladders | Ratio |
|---:|---:|---:|---:|
| 1,679 | 1.730 | 2.615 | 1.512× |
| 3,953 | 14.046 | 25.777 | 1.835× |

This comparison uses the indicated Lucas ladders. The full-size
GPU time and improvement over an optimized prime-search kernel
remain unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_neighbor.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_horizon.py --shifted --export
~~~
