# Simultaneous power symbols at generalized Fermat height

## Protocol · December 21, 2026

Can additional comparisons at the same marked input
remove the [formal product ambiguity](gfn_symbol_height.md)?
Use the original Y-smooth order projection through 68,299.
Give the test the full symbol product for every rational
prime through Y, all units away from two in a chosen
cyclotomic field and m additional integral elements.
Require a pair of distinct nondividing primes with the
same observations, leading h bits, trailing t bits and
small-prime residues. This tests feasibility of an
alternative set of local observations. It gives no
density estimate for actual generalized Fermat primes.

* Verify the conditional analytic bounds at the two
  physical strip endpoints, for the entire field and its
  index-two subfield. Set \(h\ge1,t\ge48\). Use
  \(h+t+24m\le65,070,000\) or \(115,400,000\)
  respectively. Allow each extra integral numerator
  absolute norm up to \(2^{2^{53}}\) and require
  coprimality at the marked ideal. Fail on any uncovered
  ramification, wrong smooth order or nonpositive
  interval margin. Check the recent two inventories
  separately, including one comparison per fixed other
  base, and both presentations per fixed other base
  for the two nominal quotas.
* Distinguish three presentations of each self-comparison.
  Count how many extra generators suffice, and how many
  are necessary in the particular Kummer construction.
  Verify the reduction using all even B from 2 through 16
  and a from 3 through 8. Test polynomial identities in
  the whole marked quotient. No factor labels are needed.
* Independent exploratory controls at \(A=8,\ Y=7\) found
  agreement on the four rational primes and seven
  \(1-\zeta^j\) at shifts 12 and 168, with a failure
  at 100. All three failed at the extra rational lift
  \(B^2-1\). Replay the exact three products with all
  generators for dyadic units and the rational lift.
  Keep the failed rows. Test all even anchors 2 through
  64 in orientation one for both the rational and
  algebraic versions. Report zero coordinates separately.
* For a fresh example fix \(B=35\cdot 2^{12}\). Choose
  the first prime \(q_1>7\) at 9 modulo 16,
  \(N/4\bmod9\), avoiding zero and one at five and
  seven with opposite quadratic signs. Descend up to
  350,000 positions from below \(N/q_1\), preserving
  the residue modulo \(3\cdot105\cdot2^{16}\) and
  relative error at most \(2^{-14}\). Require 12
  matching high bits, both smooth passes, all four
  rational axes, both nontorsion dyadic generators,
  **and** \(B^2-1\). Stop at the first complete
  match. Prove all reported primes with FLINT. A miss
  limits the example. The finite bound concerns the
  physical width. No target prime verdicts, training,
  deep screening, device or cloud work.

## Result under GRH

Use either the [shift-one](gfn_disjoint_grid.md) or
[shift-four](gfn_shift_four.md) inventory. Let
\(A=2^{24}, L=A/2, N=B^L+1,\ K=\mathbb Q(\zeta_A)\),
\(I=(1-B\zeta_A)\), and \(K_-=\mathbb Q(\zeta_A^2)\).
The physical bases B are even, coprime to three, have
all prime factors at most \(Y=68299\) and have a
nonempty primitive vector of odd-prime exponents.
Write \(P=\prod_{p\le Y}p,\ W=2^t P/2\). Every prime
divisor of N exceeds Y since B has exact order A there.
Evaluation at \(B^{-1}\) identifies the quotient at I
with \(\mathbb Z/N\). For \(\delta\) prime to I define
\(S(\delta)\) as the product of the A-th power residue
symbols on I with multiplicities, read in \(\mu_A\).

Grant the following observations jointly.

1. All \(S(p)\) through Y, and all symbols on the group
   of elements invertible away from two in either K
   (full) or \(K_-\) (half). Include the roots of unity
   of K in both cases.
2. For up to \(2(L-1)\) extra nonzero integral elements
   \(\delta_i\) of K, each coprime to I and of absolute
   K-norm at most \(2^{2^{53}}\), grant the low \(d_i\)
   bits of the symbol index, \(1\le d_i\le24\).
3. Take \(t\ge48,h\ge1\) and require
   \[
   h+t+\sum_i d_i\ \le\
   \begin{cases}
   65,070,000 &\text{full},\\
   115,400,000 &\text{half}.
   \end{cases}
   \]
   The full-precision protocol is \(d_i=24\) for each i.
   The variable-precision extension came from the
   independent review.

Assume GRH for the Dedekind zeta functions required below.
There exist distinct rational primes \(q_1,q_2\) **neither
dividing N**, with the following properties.

* Write \(q_i-1=m_i u_i\), where \(m_i\) is the entire
  Y-smooth part. Then \(m_1=A,m_2=3A\) and both
  \(B^{u_i}\) have exact order A. At each prime read
  \(\zeta_A\) at the mark \(\beta_i^{-1}\), where
  \(\beta_i=(B^{u_i})^{u_i^{-1}\bmod A}\).
  For every granted symbol the product on these two
  marked primes agrees to the requested precision.
* The product is N modulo **3W**, has the bit length
  and first h bits of N and satisfies
  \(0<|q_1q_2/N-1|\le2^{-h-2}\).
  The smaller prime is in \((2^{200000},2^{200001}]\).

Thus a test of existence of two local rows subject only
to these constraints always has a solution, including
when the input is prime. The assertion applies to a
finite adaptive list if its queries are fixed by B,
the permitted replies and a fixed random seed. Freeze
the queries on the genuine transcript. The matching
replies then reproduce the choices inductively.

These are formal rows. In particular \(\beta_i\ne B\bmod
q_i\), since equality would imply \(q_i\mid N\). The
product differs from N in unobserved digits. The assertion
does not apply to checking the exact order, enforcing
the equality \(q_1q_2=N\), or predicting primality from
frequencies among actual inputs. Matching two expressions
at I alone never licenses equating them at a formal mark.

## Transporting the complete aggregate

Let \(F=\mathbb Q(\zeta_{3W})\). This includes
\(\mu_{A^2}\) and every \(\sqrt p\) through Y by the
quadratic conductors. Over F form E by adjoining

* the A-th roots of all p through Y,
* the A-th roots of a basis of ordinary units modulo
  torsion in the chosen field, plus that of its dyadic
  uniformizer \(1-\zeta_A\) or \(1-\zeta_A^2\),
* one \(2^{d_i}\)-th root for each extra element.

Two is totally ramified and the displayed uniformizer
generates its unique prime ideal in the chosen field.
The unit theorem therefore gives \(r=2^{22}\) or
\(2^{21}\) generators including the uniformizer.
Torsion roots are already in F. Each radical extension
over K is abelian since its base element belongs to K
and its root-of-unity group lies in K. Thus E/K is
abelian. No independence among radicals is required.

Each prime ideal in I is unramified in E/K. For a radical
this follows from the polynomial discriminant at that
ideal. The numerator can vanish at a different prime
over the same rational prime. Let \(\sigma\) be the
arithmetic Artin symbol of I in E/K, including all
multiplicities. On F it acts by N. Its ratio on each
specified radical is exactly the corresponding power
residue symbol. In particular for the \(2^d\)-th root
one takes \(S(\delta)^{A/2^d}\), which keeps the low
d index bits. The ratio on \(B^{1/A}\) is one. Indeed
the exponent in base \(\zeta_A\) is
\(-\sum_{q^e\parallel N} e(q-1)/A=-(N-1)/A\bmod A\)
since \(q=1\bmod A\) and \(A^2\mid N-1\).

Use \(E'=E(B^{1/3})\). Primitivity excludes a rational
cube. The real cube root generates a nonnormal cubic
field, so cannot lie in the abelian F. The extension
E/F has 2-power degree, hence the cubic still has
degree three over E. As \(\mu_3\subset F\), the
extension \(E'/K\) is Galois.

### Choosing the smaller prime

Use the progression modulo \(2^{25}\cdot3P/2\) with

* \(q_1=1+A\bmod2A,\ q_1=N/4\bmod9\), using inversion,
* a nonidentity square modulo every odd prime in B
  except a nonsquare at one prime of odd exponent,
* a residue avoiding \(0,1,N\) at every remaining
  prime above three through Y.

All the odd primes in B are at least five. At three,
\(N=2\bmod3\) and \(q_1=2\bmod3\). The first interval
bound below gives such a prime avoiding N and all
additional numerator norms. Reciprocity gives
\((B/q_1)=-1\) because \(q_1=1\bmod8\).
Now \(m_1=A\), so \(B^{u_1}\) has exact order A.
Choose the degree-one prime of K with
\(\zeta_A\mapsto\beta_1^{-1}\). Its Frobenius
\(\sigma_1\) in E/K acts on \(B^{1/A}\) by the ratio
\(\zeta_A^{-u_1}\).

### Choosing the larger prime

Take \(\sigma_2=\sigma\sigma_1^{-1}\). Its action on F
is by \(N/q_1\bmod3W\), hence by 4 modulo nine.
It fixes \(\zeta_3\), so it extends to \(E'\) by fixing
the real cube root of B. This lift is central. Every
conjugate agrees on E by commutativity and fixes all
three cube roots. Apply the second interval bound to
this singleton class **over K**, keeping a degree-one
prime of rational norm \(q_2\). It gives \(m_2=3A\)
by the prescribed residues and \(A^2\mid N-1\).
In particular \(q_1q_2=N\bmod A^2\) implies
\(3u_2=-u_1\bmod A\).

The ratio on \(B^{1/A}\) is \(\zeta_A^{u_1}\), i.e.
\(B^{3u_2}=\zeta_A^{-3u_2}\) in the residue field.
Since B is a cube there, \(B^{A u_2}=1\). Cubing is
invertible on \(\mu_A\), giving \(B^{u_2}=\zeta_A^{-u_2}\).
This proves the second smooth pass and identifies the
required mark. Multiplication of Frobenius actions in
E/K gives simultaneous agreement on every specified
coordinate, including all relations between generators.

## Explicit interval sizes

The [driver](gfn_joint_height.py) verifies
\(2^{332192806}<N<2^{333192839}\),
\(\pi(Y)=6796\) and \(P<2^{98099}\).
For the first cyclotomic field use degree below
\(2^{98125}\). For \(n=[E':\mathbb Q]\) use
\[
 n<2^\ell,\qquad
 \ell=t+254410+24r+\sum_i d_i.
\]
Here the conductor times three for the cubic step is
below \(2^{t+98102}\). Each rational prime radical
costs at most 23 degree bits since its square root
is already present, and \(23\cdot6796=156308\).

At an adjoining step of degree j for a root y of
\(T^D-\delta\), with \(D\mid A\), the minimal polynomial
is \(T^j-\gamma\) with \(\gamma=y^j\) integral. Indeed
the automorphisms act by the order-j subgroup of
\(\mu_D\). The relative discriminant divides the
polynomial discriminant generated up to sign by
\(j^j\gamma^{j-1}\). By the tower norm formula the
root discriminant increases by a factor at most
\[
 j\,|\mathrm N_{K/\mathbb Q}\delta|^{1/[K:\mathbb Q]}.
\]
Use \(j\sqrt p\) for rational p, since one may start
with \(D=A/2,\delta=\sqrt p\) over F. The ordinary
units cost only j. The uniformizer has K-norm 2 or
4. The cubic costs at most \(3 B^{2/3}\).
Starting with root discriminant bounded by the
conductor, this gives
\[
 \log_2\operatorname{rd}(E')<
 \ell+49050+1+27+2(L-1)2^{30}<2^{55}.
\]
The extra 49,050 covers \(\sqrt P\).
Fewer than \(2^{78}\) rational primes divide the product
of N, P and the extra absolute norms, by the sum of
their bit bounds.

For a Galois extension over a ground field k, put n
equal to its **absolute** degree, G its relative Galois
group and C the chosen class. With \(\pi_C\) counting
unramified prime ideals of k, the GRH error in
\((|G|/|C|)\pi_C(y)\) relative to
\(\int_2^y dz/\log z\) is at most
\[
 n\sqrt y\left[
 \left(\frac1{2\pi}+\frac3{\log y}\right)
 \log\operatorname{rd}
 +\frac{\log y}{8\pi}+\frac1{4\pi}+\frac6{\log y}
 \right].
\]
Use the second bound of [Grenié and Molteni,
Corollary 1.2, p. 3](https://arxiv.org/pdf/1709.07609#page=3).
The relative group size in front of the count differs
from the degree in the error for \(k=K\).

Take intervals in \([X/2,2X]\), \(X\ge2^x\), of
length \(X2^{-b}\). Both endpoints satisfy
\(2^{16}<\log y<2^{28}\). The bracket is below
\(2^{53}\). At most \([k:\mathbb Q]\sqrt{2X}\)
prime ideals of degree above one need removing.
Removing primes above all forbidden rational primes
costs at most \(2^{78}[k:\mathbb Q]\) more. Normalizing
these counts by \(|G|/|C|\), adding the two endpoint
errors and rounding up gives \(2^{80}n\sqrt X\).
The integral difference is at least \(X2^{-b-28}\).
The margin in bits is therefore at least
\(\lfloor x/2\rfloor-b-28-\ell-80\). For margin
above one, the remaining count exceeds
\(2^{x-b-28-\ell-1}\).

For the first interval take \(X=2^{200000}\) and
\(b=0\). For the second take \(X=N/q_1>2^{331992805}\)
and \(b=h+2\). Place the second interval against X
on the roomier side of the leading-h-bit bin of N
after division by \(q_1\). The bin width before
division exceeds \(N2^{-h}\), so the entire interval
stays inside. Neither prime divides N.

| Field | Upper bound on \(\ell+b\) | Margin in bits | Count exceeds two to this power |
| --- | ---: | ---: | ---: |
| First | 98,125 | 1,767 | 101,846 |
| Second, full | 165,987,708 | 8,586 | 166,005,068 |
| Second, half | 165,986,060 | 10,234 | 166,006,716 |

## What fits at the physical width

One million extra full symbols and all dyadic units
in K allow \(t=L,\ h=32,681,392\). With the half
field the same million permit \(t=10L,\ h=7,513,920\),
covering the longest guaranteed low word on either
grid. The full and half limits with minimal leading
and trailing widths are 2,711,247 and 4,808,331
extra full symbols.

### Comparisons with fixed other bases

At the marked input every \(1-C\zeta_A^g\) is
\(B^{-g}(B^g-C)\) in the quotient. Either numerator
is allowed when coprime at I. For \(1\le g<A\)
and physical bases below \(2^{40}\), the log base
two of either absolute norm is at most
\((40A+1)L<2^{53}\). At \(g=1\), any overlap for
distinct inputs divides the odd part of \(B-C\),
already covered by the 40-bit sieve. The same
argument covers \(g=1+L\) with \(B+C\).

The table uses the half field and \(g=1\). One
presentation means either the rational or the algebraic
one per anchor. Two means both. The totals are per
selected B and use all other C in that list. The anchors
stay fixed. A simultaneous substitution of the entire
list by new integers would require other equations.

| List | Presentations | Extra full symbols | t | h |
| --- | ---: | ---: | ---: | ---: |
| Shift one, shallow | 1 | 3,814,564 | L | 15,461,856 |
| Shift four, shallow | 1 | 3,717,086 | 3L | 1,024,112 |
| Shift one, nominal | 2 | 3,307,630 | L | 27,628,272 |
| Shift four, nominal | 2 | 3,307,710 | 4L | 2,460,528 |

### Three presentations of every self-comparison

Put \(z=\zeta_A^2,\ g=1+2j,\ 0<j<L\).
The [directed self comparison](gfn_cross_pair.md)
uses \(1-B\zeta_A^g\), which reduces to \(1-z^j\)
at I. Every reduced symbol is included with the half
field, since the numerator is supported only at two.

1. A centered rational representative needs only
   \(B^{2k}-1,\ 1\le k<L/2\) in addition to the base
   axes and signs. For \(k=\min(j,L-j)\) use
   \((B^{2k}-1)B^{-2k}\) when \(j=k\) and
   \(-(B^{2k}-1)\) otherwise. At \(k=L/2\) the
   marked value is two. The \(L/2-1\) extra symbols
   leave \(h+t=14,736,728\).
2. A factored rational representative needs only odd
   k in that range. Split \(1-v^2=(1-v)(1+v)\),
   using \(-1=z^{L/2}\), until exponents are odd.
   For odd \(j>L/2\) use
   \(1-z^j=-z^j(1-z^{L-j})\). Substitute
   \(z\mapsto B^{-2}\) in each remaining monomial
   and use the centered representative at odd k.
   This needs \(L/4=2,097,152\) extras, leaving
   \(h+t=65,068,352\). For \(t=4L\) one may keep
   **31,513,920 leading bits**. All these rational
   differences are coprime to N by exact order.
3. To keep the literal \(1-B\zeta_A^g\) and literal
   \(B^g-B\) at **every** g as well as the reduced
   full symbols, grant six low index bits per literal
   entry. Taking 64th roots uses \(12(L-1)\) degree
   bits and leaves \(h+t=14,736,716\). At \(t=L\)
   this permits 6,348,108 leading bits.

There is a specific barrier to raising the last algebraic
panel to full precision by this argument. The ideals
of \(x_g=1-B\zeta_A^g\) are pairwise disjoint. A shared
odd place would divide a difference of distinct roots
of unity of 2-power order. Also N lies strictly between
consecutive squares, so some prime q divides N with
odd multiplicity. It splits completely in K and has
one different place of that odd multiplicity in each
\(x_g\). The extension F/K is unramified there.
All rational \(B^g-B\), \(g\ne1\), and all dyadic
units have valuation zero there. Taking valuations
separately proves independence of the \(L-1\) classes
of \(x_g\) modulo A-th powers over F, even after
including those rational and dyadic classes. The same
holds for the ratios of the two presentations.
Kummer theory therefore requires at least
\(A^{L-1}=2^{201326568}\) in degree for the full
literal algebraic list alone. This exceeds the
165,996,402-bit allowance before any other costs
in the fixed-first-prime interval bound. It leaves
the existence of full literal matches open.

## Finite arithmetic checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_joint_height.py
~~~

The [driver](gfn_joint_height.py) matched all 1,968
centered and factored lifts with direct substitution in
the entire quotient. Independent arithmetic matched 714
factored lifts and 32,736 marked support checks. An
independent audit reproduced both degree and error
margins with four million extra full symbols as an
additional cap. The displayed variable-precision bounds
use the larger number of extras.

At \(A=8\) the dyadic group is generated by \(\zeta_8\),
\(1-\zeta_8\) and \(1+\sqrt2=1+\zeta_8+\zeta_8^{-1}\).
Indeed for an ordinary unit u, \(u/\bar u\) is a root
of unity by the unit-circle theorem of Kronecker.
If this is an odd power of \(\zeta_8\), divide u by a
suitable root of unity times \(1-\zeta_8\) to get a
real element of valuation minus one at the dyadic
prime. This is impossible because the quadratic step
from the real subfield is ramified there. Thus u is
a root of unity times a real unit. The least real unit
above one in \(\mathbb Z[\sqrt2]\) is \(1+\sqrt2\),
as follows from the norm equation. The uniformizer
then generates the remaining dyadic valuations.

The first three products had \(q_1=6857\). Define
\(q_2=(N+\mathrm{gap})/q_1\), with \(B=35\cdot2^s\)
and \(N=B^4+1\). All passed the smooth order and
four rational checks. The mod-eight errors use the
orientation \(\zeta_8=\beta^{-1}\).

| s | Gap | Errors for \(1-\zeta_8^j,\ j=1,\ldots,7\) | Error at \(B^2-1\) |
| ---: | ---: | --- | ---: |
| 12 | −3,255,663,775,580,160 | 0,0,0,0,0,0,0 | 7 |
| 100 | −1,973,622,442,229,760 | 7,0,1,0,1,0,7 | 1 |
| 168 | −4,136,981,695,365,120 | 0,0,0,0,0,0,0 | 5 |

The latter two rational examples were retained from the
[previous run](gfn_symbol_height.md). An independent
downward scan at s=12 found the first joint uniformizer
match after 23,000 positions, with 2,585 probable primes,
849 smooth passes and 17 rational matches. At s=100
an 84,800-position prefix had 1,279 probable primes,
420 passes, six rational matches and zero uniformizer
matches. These three products only preserve W on the
residue side.

The preregistered stronger search with \(q_1=1049\)
ended at 350,000 positions. Of 37,797 probable primes,
12,553 passed smooth projection, 184 matched all four
rational axes and seven matched the dyadic units too.
None of the seven matched \(B^2-1\). An independent
longer run found the first complete match at **420,910**
positions, after 45,532 probable primes, 15,109 smooth
passes, 230 rational matches and 11 unit matches.
The step was 20,643,840 and the second prime was in
class 8,788,009. Direct replay confirmed
\[
\begin{aligned}
 B &=143360,\quad N=422388386926428160001,\\
 q_1&=1049,\qquad q_2=402649448965019689,\\
 \beta_1&=826,\qquad \beta_2=281825663716929208,\\
 q_1q_2-N&=-9114962122506240 .
\end{aligned}
\]
All three primes were proved with FLINT. The product
matches 3W, the 12 high bits (2,930), and the 16
low bits (1). In order \(2,3,5,7,1-\zeta^j\)
for j from one to seven, \(1+\sqrt2,\zeta,B^2-1\)
the two rows are
\[
 (4,5,2,3,6,3,2,4,5,1,7,1,3,5),\qquad
 (4,4,6,5,2,5,6,4,3,7,1,7,5,3).
\]
They sum to one in the second coordinate and zero
elsewhere, the exact target. At the unreduced
\(1-B\zeta^g\) and \(B^g-B\), for \(g=3,5,7\)
in each group, the errors are **1,1,6,0,6,4**.
This distinguishes the reduced and literal predicates
on an actual example.

For the 32 even anchors C from two through 64 all
comparisons were defined. At g=1 the rational and
algebraic match counts and their intersections were

| Product | Rational | Algebraic | Both at C |
| --- | ---: | ---: | --- |
| 12, 6857 | 3 | 6 | 30 |
| 100, 6857 | 3 | 7 | 34, 48 |
| 168, 6857 | 2 | 4 | none |
| 12, 1049 | 3 | 5 | 8, 30 |

The M4 parent runs including source verification,
an initially too tight upper endpoint assertion and
the final replay used 1.82 CPU / 2.23 wall seconds,
peak RSS 47,005,696 bytes. The logarithm of the upper
power lies between 333,192,838 and 333,192,838.9.
The claimed integer bit cap uses 333,192,839.
Independent scans and replays took 3.04 CPU seconds.
No GPU, cloud or full-size test. Retain the
[complete budgets](gfn_order_remainders.md) with
0% savings and 1.0000× speedup. The next question
is whether checking an actual relation in the quotient
can replace enough of the long order calculation to
change those budgets.
