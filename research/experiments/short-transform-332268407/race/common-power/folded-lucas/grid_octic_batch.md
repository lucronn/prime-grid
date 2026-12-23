# Sharing a modular power across the octic grid

The first eligible prime past the [screen](grid_octic.md) is **1,048,609**.
It hits 65 surviving positions, in eight progressions containing
10, 7, 8, 8, 4, 11, 5 and 12 hits. Every one of the 2,080 pairs
has gcd **exactly 1,048,609**. This can be checked without writing
out a single 100-million-digit candidate. The same calculation proves
a uniform upper bound of 1,650 bits on any pairwise gcd.

That small bound limits savings from sharing full modular residues.
One 16 GB modulus covers at most **385 intact candidates**, even if
chosen to maximize overlap. For larger batches there is also a
bound from algebraic conjugates. [Replay](grid_octic_batch.py)

## Width and cost

Use the original 8,803,028 survivors with
\[
 D=2^{41524074},\quad v=134217731+14j,\quad
 0\le j\le W=28758601,\quad V=\max v=536838145,
 \qquad N_v=F(Dv).
\]
Here \(F(t)=28t^8-64t^7+88t^6-96t^5+58t^4-8t^3+1\).
For \(t=Dv\) we have \(F(t)>16t^8\) and \(v>2^{27}\), hence
\(N_v>2^T\) for \(T=332192809\).
Take any \(n\) survivors and write \(P=\prod N_v,\ L=\operatorname{lcm} N_v\).

If a state consists of residues modulo a collection of moduli from which
the residue of an arbitrary integer modulo every \(N_v\) can be recovered,
their lcm must be a multiple of \(L\). Adding the moduli's lcm to the
integer leaves its entire state fixed. Thus a full-width residue for each
modulus requires aggregate width at least \(\log_2 L\), including when
several moduli jointly cover a single candidate. If each \(N_v\) instead
divides at least one individual modulus, assigning each candidate to one
such modulus also gives per-group bounds.

The table uses \(n=6,462,746\), the lower median from the
[conditional local model](grid_octic.md#why-the-pattern-gives-little-gain-after-the-sieve).
It charges one explicit residue write per step at 320 billion bytes/s,
365.25 days/year. For \(b\) shared steps and a width lower bound \(U\),
the time in device-years is at least
\(b U/(8\cdot320\cdot10^9\cdot365.25\cdot86400)\).
The two example schedules use the direct binary Euler count
\(T-1\) and just the \(3\cdot41524074+2=124572224\) final squarings
common to the exponents \((N_v-1)/2\). The table rounds down.

| Coverage | Aggregate bits per step | Full years | Final squarings only, years |
|---|---:|---:|---:|
| Separate residues | 2,146,877,747,593,514 | 8,827 | 3,310 |
| Intact candidates, 16 GB per modulus | 2,144,830,349,660,714 | 8,819 | 3,307 |
| Intact candidates, 80 GB per modulus | 2,136,566,113,213,214 | 8,785 | 3,294 |
| Arbitrary moduli, conjugate bound | 296,644,125,721,219 | 1,219 | 457 |

For all 8,803,028 survivors, the arbitrary-moduli bound increases to
407,704,818,782,953 bits, costing over 1,676 or 628 device-years.
On an annual write budget the direct schedule can cover at most **733**
candidates. Charging only the final squarings gives at most **1,961**.
These estimates apply to the specified writes. Compressed states, on-chip
retention, computing a single aggregate predicate and different powering
algorithms each require a separate cost model.

## A small exact eliminant for any pair

Let \(Q(X)=X^8 F(1/X)=\prod_i(X-\lambda_i)\) and
\[
 R(v,w)=\frac{\operatorname{Res}_X(Q(vX),Q(wX))}{28(w-v)^8}
       =\prod_{i\ne j}(w\lambda_i-v\lambda_j).
\]
This is homogeneous of degree 56 over the integers. The eight roots
are a Galois orbit in the degree-eight subfield of the 48th cyclotomic
field [described here](grid_octic.md#the-only-possible-divisor-classes).
Thus the off-diagonal product consists of the seven norms
\(\operatorname{Norm}(w\lambda-v\sigma\lambda)\) for nonidentity
automorphisms \(\sigma\). Exact factorization of \(R(t,1)\)
gives seven distinct factors of degree eight.

For \(v<w\), any prime power \(p^a\) common to the two candidates
has \(p>7\). The roots of \(Q\) are distinct modulo \(p\) and
lift uniquely, since its discriminant is \(\Delta=2^{30}3^4 7^{12}\)
and the allowed prime classes split completely.
The inverses of \(Dv,Dw\) are roots modulo \(p^a\). If these roots
agree modulo \(p\), they agree modulo \(p^a\), so \(p^a\mid w-v\).
Otherwise one off-diagonal factor vanishes modulo \(p^a\).

With \(C=2^{30}7^{12}\), the content of \(R(1+14t,1)\) is \(C\).
Homogenizing this integer coefficient identity gives \(C\mid R(v,w)\)
whenever \(v=w\bmod14\). Removing factors at 2 and 7 therefore gives
\[
 H=\frac{w-v}{14}\frac{R(v,w)}{C},\qquad
 \gcd(N_v,N_w)=\gcd\big(H,F(vd),F(wd)\big),\quad d=D\bmod H .
\]
The replay interpolates \(R(t,1)\) at integers 2 through 58 by forward
differences. Put \(q(t)=(1-t)R(t,1)\) and
\[
 B_j=\sum_{i=0}^j [t^i]q(t)\binom{57-i}{j-i},\qquad
 q(t)=\sum_{j=0}^{57} B_j t^j(1-t)^{57-j}.
\]
Integer arithmetic verifies \(B_{57}=0\) and
\(0<B_j\le\binom{57}{j}\Delta/57\) for \(0\le j<57\).
The binomial theorem at \(t=v/w\) now proves
\[
 0<H\le \frac{81 V^{57}}{14\cdot57}<2^{1650}.
\]

At each prime-power layer of multiplicity \(m>0\), the product
counts \(m\) copies and the lcm counts one. The sum of pairwise gcd
logarithms accounts for \(\binom m2\ge m-1\) copies at that layer.
Thus
\[
 \log_2 L>U(n)=nT-1650\binom n2.
\]
The first \(k\) with \(U(k)\) at least the bit budget excludes every
group of size at least \(k\), by taking a subset of size \(k\).
Capacities are at most 385 for 16 decimal GB and 1,935 for 80 decimal GB.
With capacity \(c\), each group of size \(s\le c\) contributes more
than \(s(T-825(c-1))\) bits. Summing gives the table, allowing a
fresh partition at each step.

## When can all eight conjugates occur?

All prime factors exceed \(Z=1048575\) and are 1 or 7 modulo 48.
For each \(p^a\) there are eight root classes in the index \(j\),
each contributing at most \(1+\lfloor W/p^a\rfloor\) positions.
Since \(Z^2>W\), extra hits in a class cost at most \(8A\) bits
across all layers, where the replay sums
\[
 A=\sum_{\substack{Z<p\le W\\p=1,7\bmod48}}
       \lfloor W/p\rfloor\,\operatorname{bitlength}(p)=15420914 .
\]
This alone gives \(\log_2 L>\frac18 nT-A\).

A stronger bound follows from the small size of the input labels.
Suppose all eight root classes are present modulo \(p^a\).
Choose one \(v\) per class. Take \(\theta^2=2,\ z^2=-3\)
modulo \(p^a\) and group the labels in pairs by
\(r=\epsilon\theta(-1+\nu z)/2\) for signs \(\epsilon,\nu\).
For fixed \(r\) the two values of \(Dv\) solve
\((r-2)t^2-2rt+1=0\). Their label sum \(s_{\epsilon,\nu}\) satisfies
\[
 D s_{\epsilon,\nu}\equiv \frac{2r}{r-2}
 =\frac{8+4\nu z+2\epsilon\theta-6\epsilon\nu\theta z}{14}
 \pmod{p^a}.
\]
Let \(S_0,S_\nu,S_\epsilon,S_{\epsilon\nu}\) be the four sums
of these pair sums weighted by \(1,\nu,\epsilon,\epsilon\nu\).
Modulo \(p^a\) the last three become \(S_0\) times
\(z/2,\theta/4,-3\theta z/4\), respectively. Now form the element of
\(\mathbb Q(\sqrt{2},\sqrt{-3})\)
\[
 B=\frac{9S_0-6z S_\nu+18\theta S_\epsilon+
                  2z\theta S_{\epsilon\nu}}{2z}.
\]
It is an algebraic integer since all sums are even and \(3/z=-z\).
Its numerator is nonzero by basis independence and \(S_0>0\).
Under the four independent sign choices for the radicals, the
numerator reduces to \(9S_0(1\pm1)(1\pm1)\), so three conjugates
vanish modulo \(p^a\). This forces \(p^{3a}\mid \operatorname{Norm}(B)\).

The arithmetic mean of the four squared absolute values is
\[
 M/12=(81S_0^2+108S_\nu^2+648S_\epsilon^2+24S_{\epsilon\nu}^2)/12 .
\]
Convexity in each of the four pair sums bounds \(M\) by its largest
value at the 16 corners with each sum equal to twice the first or last
label. The maximum is 2,264,295,475,848,010,593,024. By AM–GM,
\(p^{3a}\le |\operatorname{Norm}(B)|\le(M/12)^2<2^{135}\).
Thus **eight distinct classes imply \(p^a<2^{45}\)**.

Charging seven classes per layer leaves at most one extra class
through \(X=2^{45}\), plus the repeated-class cost \(8A\).
For every dyadic interval \((h,2h]\), each prime power \(p^a\)
there contributes one factor \(p\) to \(\binom{2h}h\) by the
factorial valuation formula. Summing \(\log_2\binom{2h}h\le 2h\)
over these intervals gives \(\sum_{p^a\le X}\log_2p<2X\).
Consequently
\[
 \boxed{\displaystyle \log_2 L>\frac{nT-8A-2^{46}}7.}
\]

## Checks

The replay compared 6,048 exact eliminant gcds against direct integer
gcds for exponents 27, 42 and 63. Of these 119 were nontrivial.
It reproduced the production mask digest, checked all 2,080 pairs
above, and verified the three vanishing conjugates for one representative
per band modulo 1,048,609 and for independently lifted roots modulo its square.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_batch.py
~~~
