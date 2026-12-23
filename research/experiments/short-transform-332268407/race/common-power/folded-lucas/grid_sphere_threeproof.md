# A common certificate for 54,450,274 prime candidates

The [ternary square count](grid_sphere_three.md) has a high-precision
class where each candidate admits the same order test. I constructed its
166,096,425-bit root, checked the digit range and excluded a possible
composite exception for every label by two floor sums. A supplied witness
uses a 110,731,082-bit verification exponent. Producing a witness also
takes a large modular power. No witness for a prize-size prime has yet
been produced.

The same construction settles the contribution of all square pairs
whose second coordinate is divisible by \(3^{52397599}\). This is a
small part of the total, even though it covers more than \(2^{83048221}\)
paths in the unrestricted tree. [Full-width calculation](grid_sphere_threeproof.py)

## One root defines the family

Let
\[
 k=104795193,\quad S=k-16=104795177,\quad D=3^S,\qquad M=5\cdot 9^k.
\]
Let r be the odd integer in \((0,D)\) with \(2r^2+1=0\bmod D\).
There are two opposite simple roots modulo three. Each lifts uniquely
at every step, and exactly one representative is odd. To move from
modulus d to \(d b\), with \(b\mid d\), write \(c=(2r^2+1)/d\).
The correction \(r\mapsto r+d z\) needs \(c+4rz=0\bmod b\).
Use \(z=rc/2\bmod b\). After reduction take the odd representative.
The replay independently verifies the final integer equality
\(2r^2+1=CD\), defining C.

All positive odd t with \(M-2t^2>0\) and \(M-2t^2=1\bmod D\)
are given exactly once by
\[
 t=|r+2Dj|,\qquad N_j=M-2t^2,\qquad -34031421\le j\le34031420.
\]
Indeed the sign identifies the root r, and the period with fixed
parity is \(2D\). For \(H=2^{96}\) the computed
\(\lfloor Hr/D\rfloor\) is 37103198957094819870984344621.
The endpoints follow by enclosing
\(|2j+r/D|<3^{16}\sqrt{5/2}\). The largest absolute endpoint gives
the smallest candidate. Directed rounding gives
\[
 100000020.85232572 < \log_{10}N_j < 100000028.64446838.
\]
The 68,062,842 positions have 100,000,021 to 100,000,029 digits.
Because \(r=2\bmod5,\ D=3\bmod5\), exactly 13,612,568 have \(5\mid t\)
and hence \(5\mid N_j\). This leaves **54,450,274** before any deeper
sieve. All candidates are 3 modulo 8. A multiple of five in this
family has exactly one factor of five, hence cannot be an odd mark
in the [representation count](grid_sphere_three.md#what-a-mark-means).

## An unconditional proof from one order

Put \(f=\lceil2k/3\rceil+8=69863470,\ G=3^f\). The shared calculation
below proves that a prime divisor \(p=1\bmod G\) forces \(N=N_j\)
to be prime. Thus accept a supplied w when
\[
        x=w^{3^{f-1}}\bmod N\ne1,\qquad x^{3^{65}}=1\bmod N.       \tag{1}
\]
For some prime power dividing N the first residue is different from
one. Its order is a power of three. This order is preserved modulo the
underlying prime p because \(3\nmid N\) and the kernel on units has
p-power size. The order of w modulo p is therefore divisible by G.

Prepare \(w=a^{(N-1)/3^{f+64}}\bmod N\). This is integral because
\(S\ge f+64\). For prime N a uniform nonzero a gives an inconclusive
result with probability \(3^{-65}\) by cyclicity. A failed order test
can require a new base. The passing proof itself has no randomness
assumption. Repeat any discovery independently.

The exponent in the two verification powers together is \(3^{f+64}\).
Its bit length is roughly one third of the candidate bit length. The
preparation exponent has most of the remaining bits. Their product
is \(N-1\). A shorter check of an existing witness gives no corresponding
reduction in the cost of creating it.

### Excluding composite exceptions over the whole grid

A composite with such a prime divisor would equal
\(N=(1+aG)(1+bG)\), with \(a,b>0\), since \(N=1\bmod G\).
Then
\[
 0<\frac{a+b}G\le\frac{ab+1}G<\frac{N}{G^3}+\frac1G
 <\frac6{3^{24}},\qquad
 \frac{a+b}G=\frac{N-1}{G^2}\pmod1 .
\]
Use \(3f-2k=24\) and
\[
 N-1=(5\cdot3^{32}-8j^2)D^2-(C+8rj)D.
\]
Consequently \((C+8rj)/3^{2f-S}\) must be within \(6/3^{24}\)
of an integer. Set \(B=3^{2f-S}\). The computed floors of
\(H(8r\bmod B)/B\) and \(H(C\bmod B)/B\) are respectively
\[
   u=41702566423462271830237506603,\qquad
   v=15619154960094366113247865473 .
\]
The joint rounding error is bounded by \(1+|j|\) in scaled units.
Including that allowance, the necessary inclusive radius is
**1,683,141,859,092,266,718** around zero modulo H.

For each j, the difference
\(\lfloor(uj+v+R)/H\rfloor-\lfloor(uj+v-R-1)/H\rfloor\)
counts hits within radius R for \(2R<H\). Summing by the Euclidean
[floor-sum algorithm](grid_inspector_mersenne_arcscan.py) gives zero.
Bisection gives minimum distance **231,623,483,539,193,412,859**,
attained at \(j=32232332\) on the negative side. An independent
recursive computation of both one-sided minima reproduced that
distance and the positive minimum 403388857034764846002.
This excludes every composite exception used in (1).

## Eliminating a complete part of the square sum

For \(N_j=x^2+2y^2\) suppose \(3^g\mid y,\ g=(S+21)/2=52397599\).
Then \(x^2=1\bmod D\). Choose the unique sign with \(x=1\bmod D\).
Since x is odd, write \(x=1+2Dv\); the size bound gives
\(|v|\le48127698\). Reducing modulo \(3^{2g}\) and dividing by D yields
\[
     v=-C/4-2rj=9005861412+2951797766j\pmod {3^{21}} .
\]
The modulus is 10,460,353,203. At most one v per j is possible.
The replay splits j into blocks of width just over the square root of
the number of positions. Sorting one block of residues lets each
translated block use interval searches for v. This yields **626,310**
pairs. Both the floor sum and a separate direct count across all
68,062,842 positions agreed. Testing
\[
              y^2=(5\cdot9^k-(1+2Dv)^2-2(r+2Dj)^2)/2
\]
for square residues at the primes from 7 through 103 eliminates every
pair. This establishes zero for this whole part of each prospective
query, including queries that refine the target class.

In the unrestricted [rotation tree](grid_sphere_three.md#three-children-and-one-parent)
a switch resets \(\nu_3(y)\) to one. A stay increases it by one.
At level k the eliminated condition corresponds to at least \(g-1\)
consecutive final stays. The unrestricted count of such paths is
\(3^{k-g}>2^{83048221}\), a fraction \(3^{1-g}\). The sieve shows
that none ends in the required class. The other paths still determine
the answer.

## Replay

The final run used 4.860648 CPU seconds to lift the root, 2.825682
to verify it, 2.058121 to check the grid and order condition, and
0.279808 for the square exclusions. Elapsed time was 10.66 seconds
and Python peak resident memory 708,198,400 bytes. A separate earlier
full lift and exploratory checks were additional. Small tests covered
49 lift depths, 117 interval comparisons and 113 order checks after
an exact small discriminant test, including nine primes and six
inconclusive prime bases. The replay used one low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_threeproof.py
~~~
