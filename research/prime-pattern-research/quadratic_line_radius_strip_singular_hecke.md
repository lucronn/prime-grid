# The singular dilation at three

## Protocol · 2026-12-19

For positive \(A=0\bmod8,\ A=1\bmod3\), consider the
positive odd \(u\) with \(3^b\mid u\), \(43\nmid u\)
and \(N=A-3u^2>0\). Use the full positive norm marker
\(f(N)=\tau(N)/2\bmod2\) and no size cut. When
\(A=1\bmod3^{2b}\) this is the exact target
\(N=1\bmod3^{2b}\).

* Test the existing screen \(v_{43}(A)=9\) at depths
  \(b=1,2,3\), splitting off the strata of exact valuation.
  Use the weight-seven Sturm test, with direct square
  tables as controls. Check the first target coefficient
  if a universal comparison fails. Reject an asserted
  identity on one nonzero coefficient. Look for other
  useful valuations or a smaller underlying space.
* Test whether a fixed screen can hold for unbounded
  depth. Seek a cheap exact counterexample at the required
  \(b=34931722\) if an unconstrained center helps. Keep
  the stronger target requirement explicit. Use one
  low-priority local thread and no production-sized powers.

## Exact result at the first three depths

Let \(H=3^b,\ Q=H^2,\ k=v_{43}(A)>0\), and write
\(A=8m\,43^k\) with \(43\nmid m,\ m=2\bmod3\).
Define
\[
 R_b(A)=\bigoplus_{\substack{u>0\ \mathrm{odd}\\H\mid u,\ 3u^2<A}}
 f(A-3u^2),\qquad
 S_b(A)=\bigoplus_{\substack{u>0\ \mathrm{odd}\\H\mid u,\ 43\nmid u,\ 3u^2<A}}
 f(A-3u^2).
\]
All the arguments are \(13\bmod24\). The
[positive norm identity](quadratic_line_radius_strip_other_forms.md)
gives \(f(N)=\tau(N)/2\bmod2\). When \(A=1\bmod Q\),
\(N=1\bmod Q\) is equivalent to \(H\mid u\), since
\(1+2v_3(u)\ge2b\) is equivalent to \(v_3(u)\ge b\).

For \(b=1,2,3\), the following three conditions are equivalent.

1. \(3^{b-1}\mid k\).
2. \(S_b(A)=0\) at every allowed center of exact valuation \(k\).
3. \(S_b(A)=0\) at every such center satisfying \(A=1\bmod Q\).

This is a statement about vanishing for **every** center.
Individual centers can give zero at other valuations.

### Removing the complete row

The [triangular collapse](quadratic_line_radius_strip_triangles.md)
gives \(R_0(A)=[A=16z^2,\ (z,6)=1]\). Indeed its generating
series is \(q^{16}E(q^{24})^{16}\) over the binary field.
At \(k=1\), a multiple of 43 in \(u\) forces \(v_{43}(N)=1\),
which cannot be marked since \(43=19\bmod24\). At \(k\ge2\)
scaling these parameters by 43 gives
\(f(43^2M)=f(M)\). Thus the screened complete row is zero
for every \(k\ge1\). At the first valuation it cannot be a
square, and at every higher valuation the two square terms
are identical.

The remaining series, with index \(n=A/8\), is
\[
 R_0(A)+R_b(A)=[q^n]F_b,\qquad
 F_b(z)=\sum_{j=0}^{b-1}\eta(3z)^{13}\eta(3^{2j+2}z),
 \qquad q=e^{2\pi iz}.
\]
For \(u=3^jt,\ (t,6)=1\), Euler's pentagonal formula gives
\(q^{3^{2j+1}}E(q^{24\cdot3^{2j+1}})\) before dividing the
exponents by eight. Multiply by the marker
\(q^{13}E(q^{24})^{13}\) and sum the strata. The eta
criterion puts the \(j\)-th summand at weight seven and
level \(3^{2j+3}\), character \(\chi_{-3}\). The two sums
of exponents weighted by the divisors and complementary
divisors are \(39+3^{2j+2}\) and \(13\cdot3^{2j+2}+3\),
both zero modulo 24. The products have positive cusp orders.
Thus \(F_b\) has level \(3^{2b+1}\) and Sturm bound
\(B=7\cdot3^{2b-1}\). Squaring any difference gives the
trivial-character comparison through \(2B\).

### Finite Hecke proof

Put \(t=T_{43}\), \(D_0=0,\ D_1=t\), and
\(D_k=tD_{k-1}+D_{k-2}\) modulo two. For \(k\ge2\),
this is \(T_{43^k}+T_{43^{k-2}}\). Since \(43\nmid m\)
the coefficient \([q^m]D_kF_b\) is exactly \(S_b(A)\).
There is no residue permutation to track inside \(H\mid u\)
because multiplication by 43 preserves the whole stratum.

Use the [binary span argument](quadratic_line_radius_strip_hecke_nine.md)
on the single integral form \(F_b\). For \(n=1\bmod3\)
each \(T_nF_b\) has support \(2\bmod3\). Its coefficient at
\(r=2\bmod3\) is
\[
 \sum_{\substack{d\mid(n,r)\\d\ {\rm odd}}}[q^{nr/d^2}]F_b .
\]
This is symmetric in \(n,r\). On the span of \(T_rF_b\) for
\(r\le B,\ r=2\bmod3\), the coefficient functionals at
\(n\le B,\ n=1\bmod3\) span the dual by Sturm. Thus every
\(T_nF_b\) with \(n=1\bmod3\) belongs to the corresponding
finite span by symmetry and a second Sturm comparison.
The [replay](quadratic_line_radius_strip_singular_hecke.py)
reduces this table and uses its independent coefficient
positions to recover \(T_{43}T_nF_b\) by
\(T_{43n}F_b+[43\mid n]T_{n/43}F_b\).

| \(b\) | Sturm bound | Rank | Largest basis index | Largest pivot index | First zero \(s\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 21 | 2 | 4 | 5 | 1 |
| 2 | 189 | 9 | 28 | 44 | 3 |
| 3 | 1,701 | 48 | 244 | 395 | 9 |

The recurrence checks \(D_jF_b\) through \(2s+1\).
The only zeros in \(1\le j\le2s\) are \(s,2s\), and
\(D_{2s+1}F_b=D_1F_b\), proving the asserted zero pattern
by periodicity. At \(b=1\) all terms vanish.
The implementation generates coefficients by the sparse
dilated series plus the square collapse. Both positive
square markers independently check the complementary strata
at all \(7+63+567=637\) eligible Sturm positions.

### Exact target converse

Combine the recurrence period with the period of \(43^k\)
modulo \(Q\), which divides \(Q/3\). In each nonvanishing
class of \(k\bmod L\), \(L=\operatorname{lcm}(2s,Q/3)\),
check coefficients of the already reduced operator at
\[
 m=(8\cdot43^k)^{-1}\bmod Q,\qquad 43\nmid m .
\]
Stop at the first one. The same \(m\) witnesses all positive
\(k\) in its class. For \(b=1,2,3\) the periods are
\(6,54,486\). All 36 nonzero classes at depth two and all
432 at depth three have target witnesses in the finite
table. The largest \(m\) needed is 824 and 7,961 respectively.
This proves the reverse implication even after the extra
congruence restriction.

As direct controls, at \(b=2,\ k=1\) the first three
compatible indices \(77,158,239\) gave \(0,0,6\) marks.
Index 320 gave three marks in 11 positions. At \(b=3,\ k=3\)
index 521 gave 35 marks in 190 positions. These checks
used integer divisor counts on the labels themselves.

## Failure at depth four

At \(b=4,\ k=9\) the first two raw indices gave

| \(m\) | \(A\bmod6561\) | Screened positions | Marks |
|---:|---:|---:|---:|
| 2 | 4,606 | 312,157 | 32,350 |
| 5 | 4,954 | 493,563 | 29,149 |

The second row rules out universal cancellation at the
ninth valuation. The sieve used \(u=81t\), odd \(t>0\),
and assigned \(N=A-3^9t^2\) to its first prime divisor
through a bound above \(\sqrt[3]A\). An exact single
factor requires a square complement. Repeated factors
use the divisor count. For an unassigned label, at most
two prime factors remain with multiplicity. A square is
impossible at \(13\bmod24\), so exact primality decides
the mark. The replay also checks evenly spaced individual
labels by direct divisor counts.

For the actual target at \(b=4,\ k=3\), index 2,708 gives
19 marks in 145 positions. At \(b=4,\ k=9\) the smallest
compatible \(m\) is 2,960. Its roughly 12.3 million odd
parameters before the 43-screen were left unevaluated.
The unrestricted counterexample does not settle this
particular target or the putative valuation 27.

## A necessary growth bound for unrestricted screens

There is an elementary witness for **every** \(k\ge1\)
and \(H=3^b>18\cdot43^k\). Solve
\[
 13z^2=-3H^2\bmod43^k,\qquad z=1\bmod6 .
\]
The first root follows from \(-39=4\bmod43\), starting
with \(13z=2H\bmod43\). Its derivative is a unit. Of the
first three positive choices spaced by \(6\cdot43^k\),
at most one has \(13\mid z\) and at most one lifts to
the next power of 43. Choose a remaining \(z<H\). Then
\[
 A=3H^2+13z^2,\qquad v_{43}(A)=k,\qquad A<16H^2 .
\]
The only possible parameter is \(u=H\), since the next
is \(3H\) and would require \(A>27H^2\). The label
\(13z^2\) is marked. In particular valuation nine fails
at every \(b\ge34\), and at \(b=34931722\) every
\(k\le10\,203\,236\) fails as a universal all-center rule.
The latter inequality uses rational bounds on
\(((b-2)\log3-\log2)/\log43\).
At that same depth the independent choice
\(A=3H^2+15\,559\,416\,191\,913\,397\) has exact valuation
nine and a single prime label certified by FLINT.

The actual target at that depth obeys a different lower
bound. Write \(A=1+hH^2\). The least admissible \(h>0\)
solves \(h=7\bmod8\) and \(h=-H^{-2}\bmod43^9\), avoiding
the unique next lift. The replay gives
\(h=2\,987\,713\,439\,247\,247\). There are already
15,412,024 screened positions at this first center, by
counting odd \(t\le\lfloor\sqrt{h/3}\rfloor\) prime to 43.
Thus the single-label argument above uses other classes.

## An in-band control in one fixed proof class

Now separate the parameter dilation from the required
proof precision. Take \(X=3^{209590328},\ D=3^{69863443}\),
\(b=104795163,\ H=\sqrt X/3,\ p=51\,200\,101\) prime,
and the product \(P\) of primes from five through \(2^{24}\).
Choose \(z\) in the interval
\[
             .52X<pz^2<.63X,\qquad z>0 ,
\]
in one CRT class satisfying
\[
 \begin{aligned}
 z&=3\bmod8,\qquad z=1\bmod p,\qquad
 z=1\bmod P^2/(7\cdot43)^2,\\
 z&=10\bmod49,\qquad pz^2=1\bmod3D,\qquad
 v_{43}(pz^2+3H^2)=9 .
 \end{aligned}
\]
At three a unit root exists since \(p=1\bmod3\).
At seven use \(p=1\bmod49\). At 43 start with
\(z=13H\bmod43\), since \(p=1\bmod43\) and \(13^2=-3\bmod43\).
Lift through the ninth power and fix a nonlifting next
digit. Each derivative needed here is a unit.

Using the [wheel bound](quadratic_line_radius_strip_projection_bound.md)
\(\log_2P<24\,286\,631\), the full modulus
\(8\cdot3D\cdot pP^2\,43^8\) is less than
\(2^{159304274}\). The interval length exceeds
\(.06\sqrt X/\sqrt p>2^{166096387}\) by the rational
logarithm checks. Thus this one class supplies more than
\(2^{6792112}\) choices, all with the same label residue
modulo \(24DP^2\). Each label is \(1\bmod3D\),
\(2\bmod49\), \(5\bmod8\), a unit at every wheel prime
and in the [cubic proof family](quadratic_line_radius_strip_third.md).

For each such \(z\), \(A=pz^2+X/3<X\) is \(8\bmod16\)
and \(1\bmod3\). At \(u=H\) the only label is the known
composite \(pz^2\), marked since \(p\nmid z\). It is
in-band and survives the entire wheel and the 43-screen.
The next parameter \(3H\) exceeds the positive range.
This gives one marked composite per distinct center,
with no prime discoveries in this constructed family.
The congruence fixed here is the actual \(1\bmod3D\)
at a larger dilation, distinct from imposing \(1\bmod H^2\).

## Reproduction and limits

Run the [single-process replay](quadratic_line_radius_strip_singular_hecke.py)
with Python 3.12 and python-flint 0.9.0.

```sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B quadratic_line_radius_strip_singular_hecke.py
```

The final Apple M4 run used 1.11 CPU seconds, 1.20 wall
seconds and 53,952,512 bytes peak RSS including the launcher.
Including exploration used 4.41 CPU seconds, 4.69 wall
seconds and 54,018,048 bytes peak RSS. The initial exploratory
table stopped at depth two because the projected product
index exceeded its allocation. The replay bounds this by
\(43\) times the two recorded maxima as well as \(B^2\).
No target-size powers, GPU, cloud, training or inference.

The exact identities and finite counterexamples give no
estimated prime enrichment. They supply no individual
primality proof or independent replay savings. The prior
[direct model](quadratic_line_deep.md) of 252,934–253,125
T4-years for half odds remains the comparison. A decisive
extension would bound the valuation needed on the actual
target as the depth grows, or evaluate a raw sum without
requiring its universal cancellation.
