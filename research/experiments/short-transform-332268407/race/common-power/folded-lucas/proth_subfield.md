# Shared polynomial roots built from the Proth shifts

One fixed integer polynomial of degree at most 256 without rational
roots can have a root of the short form below on at most **7,141 of
7,825,962** screened nonsquare positions, about **0.09125%**. For an
irreducible polynomial the upper bound is **288 positions**.
This allows a different shift spacing and different coefficients
at each position, with any number of attempts satisfying (1).
[Count and algebra checks](proth_subfield.py) · [Archived sieve](paired_band.md)

This is a coverage bound for explicit formulas. It counts candidate
positions. A probability of finding a prime among them would need
assumptions about their prime density. The bound leaves open dense
outputs, other spacings, and algorithms producing roots outside the
stated size range. A collection of many different polynomials has a
separate coverage question.

## The common shift grid

Write
\[
 m=332192752=16\cdot151\cdot359\cdot383,\qquad
 v=1+6j=u s^2,\qquad C=5^{24}v,\qquad n=1+C2^m.
\]
Here \(0\le j<2^{27}\), \(u>1\) is squarefree and \(s>0\). The
597 survivors with \(u=1\) already supply a square root of \(-1\)
and are omitted as in the [root schedule](proth_root_budget.md).
Let \(d\mid m\), \(R=2^{m/d}\), and take integer polynomials \(P,Q\)
of degree below \(d\) with coefficients of magnitude at most \(B\),
\(B\ge1\). The proposed residue is \(P(R)/Q(R)\) with \(Q(R)\)
invertible modulo \(n\). For the fixed polynomial \(f\in\mathbf Z[X]\)
write \(e=\deg f\), \(2\le e\le256\), and \(H=\sum_i|f_i|\).
The required bound is
\[
                      H(dB)^e C^{e-1}<R.                   \tag{1}
\]

This grid includes \(T=5^{12}2^{m/2}\) and the known root
\(u s T\) of \(-u\) at spacing \(d=2\). It also includes \(2^{m/16}\)
and the shifts with odd divisors of \(m\). Several spacings can be
expressed on their common refinement by using their least common
multiple as \(d\). Condition (1) then applies to the final coefficients
on that grid.

For \(H\le2^{256}\), the replay checks the following sufficient values
of \(b\) with \(B=2^b\), using \(C<2^{86}\) and \(e\le256\).

| \(d\) | \(m/d\) bits per shift | \(b\) |
|---:|---:|---:|
| 2 | 166,096,376 | 648,726 |
| 4 | 83,048,188 | 324,318 |
| 8 | 41,524,094 | 162,113 |
| 16 | 20,762,047 | 81,011 |
| 151 | 2,199,952 | 8,499 |
| 359 | 925,328 | 3,519 |
| 383 | 867,344 | 3,292 |
| 2,416 | 137,497 | 439 |
| 5,744 | 57,833 | 126 |
| 6,128 | 54,209 | 112 |

## Direct use of the known square root

For the particular ratio \((a+bw)/(c+kw)\) with \(w=u s T\) and
an invertible denominator, a direct norm gives a slightly wider
bound. Suppose the four integer coefficients have magnitude at
most \(L\). Write \(\eta=\sqrt{-u}\), \(A=a+b\eta\), \(B'=c+k\eta\)
and let \(f_{\rm hom}\) be the degree-\(e\) homogenization of \(f\).
Reducing \(\eta\mapsto w\bmod n\) is a ring map on
\(\mathbf Z[\eta]\). A modular hit sends \(f_{\rm hom}(A,B')\)
to zero, so \(n\) divides its integer norm. But
\[
   |N(f_{\rm hom}(A,B'))|\le H^2\big((1+u)L^2\big)^e.
\]
For \(H\le2^{256}, e\le256, L\le2^{648798}\) this is at most
\(2^{332192768}<n\), using \(1+u<2^{30}\) and \(5^{24}>2^{55}\).
The norm vanishes, giving an exact root in \(\mathbf Q(\eta)\).
Only quadratic factors can contribute under the no-rational-root
assumption, and each selects its own squarefree part as below.

## From one modular hit to an exact algebraic root

Suppose \(f(P(R)/Q(R))=0\bmod n\). Form
\[
        A(X)=\sum_{i=0}^e f_i P(X)^i Q(X)^{e-i}.
\]
Its degree is below \(ed\), with coefficient absolute sum at most
\(H(dB)^e\). For \(0\le r<d\), collect the coefficients \(A_i\) into
\[
        b_r=\sum_{k=0}^{e-1} (-1)^k C^{e-1-k} A_{r+kd}.
\]
These are integers with \(\sum |b_r|<R\) by (1). Since
\(CR^d=-1\bmod n\), we have
\[
       \sum_{r<d} b_r R^r=C^{e-1}A(R)=0\bmod n.
\]
The left side has absolute value less than \(R^d<n\), so equals
zero over the integers. Reducing successively modulo \(R\) shows
every \(b_r=0\). This extends the [short ratio argument](class_skip.md)
to a general polynomial and the plus sign.

Take \(\beta^d=-1/C\) over the complex numbers. The same collection
of coefficients now gives \(A(\beta)=0\). To see that
\(K=\mathbf Q(\beta)\) has degree \(d\), put \(a=[K:\mathbf Q]\).
Taking norms in \(\beta^d=-1/C\) shows that \(d\mid a\,v_r(C)\)
for every rational prime \(r\). An odd valuation at some \(r\mid u\)
forces the full power of two in \(d\) to divide \(a\). Also
\(24\le v_5(C)\le36\), which is coprime to every odd prime divisor
of \(m\). Hence \(d\mid a\), giving equality. The nonzero polynomial
\(Q\) has degree below \(d\), so \(Q(\beta)\ne0\).
The result is an exact root \(P(\beta)/Q(\beta)\) of \(f\) in \(K\).

In particular, if the root of \(f\) belongs to an irreducible factor
of degree \(l\), then \(l\mid d\). With no rational roots and
\(e\le256\), the only possibilities are \(2,4,8,16,151\).

## The dyadic factors select one squarefree part

Suppose \(l=2,4,8,16\). Put \(D=2^{v_2(d)}\),
\(\gamma=\beta^{d/D}\), \(K_2=\mathbf Q(\gamma)\). Its degree is
\(D\) by the same norm argument. Adjoining the exact root to \(K_2\)
gives a degree at most \(l\le16\) dividing \([K:K_2]=d/D\), whose
prime factors are at least 151. Thus the root is already in \(K_2\).

Every nontrivial subfield of \(K_2\) contains
\(\mathbf Q(\sqrt{-u})\) as its unique quadratic subfield. For a
proof take \(F=\mathbf Q(\zeta_D)\). An odd prime \(r\mid u\) is
unramified in \(F\), and \(v_r(C)\) is odd. Taking the norm down
to \(F\) and the valuation at any prime above \(r\) gives
\([F(\gamma):F]=D\). The splitting field of \(X^D+1/C\) therefore
has full affine Galois group on the roots \(\zeta_D^i\gamma\).
Indeed its action embeds into the maps \(i\mapsto a i+b\bmod D\)
with \(a\) a unit, and its order is \(D\varphi(D)\).

An intermediate field of \(K_2\) corresponds to a subgroup containing
the stabilizer of \(\gamma\), the full group of maps \(i\mapsto a i\).
Such a subgroup is determined by its intersection with the cyclic
translation group, since it contains all the linear parts. There is
exactly one subfield of each degree dividing \(D\), given in degree
\(l\) by \(\mathbf Q(\gamma^{D/l})\). Its quadratic subfield is
\(\mathbf Q(\gamma^{D/2})=\mathbf Q(\sqrt{-u})\).

The roots of a fixed irreducible rational polynomial are conjugate.
Their quadratic subfields are therefore conjugate as well, and a
quadratic field is fixed under every such conjugation. This forces
one squarefree \(u\) for that polynomial across all the spacings.
For the quadratic target \(X^2+u\) itself, every position with this
squarefree part already has the root \(u s T\), including composites.

In particular **zero** nonsquare positions can supply the short
roots for \(f=X^{2^h}+1\) at \(h=1,3,7\). Any exact root of that
equation generates a field of dyadic degree containing \(i\), obtained
by raising the root to \(2^{h-1}\). The unique quadratic subfield
would have to be \(\mathbf Q(i)\), which requires \(u=1\).

## A factor of degree 151 selects at most 13 positions

Let \(l=151\) and now take \(F=\mathbf Q(\zeta_m)\). The degree
\([F:\mathbf Q]=8\cdot150\cdot358\cdot382\) is coprime to \(l\).
For any root \(\alpha\) of this factor in \(K\), the degree of
\(F(\alpha)/F\) is exactly \(l\) by the tower law. Since \(d\mid m\),
the extension \(F(\beta)/F\) is cyclic, with automorphisms multiplying
\(\beta\) by \(d\)-th roots of unity. Its unique degree-\(l\)
subextension is \(F(\delta)\), \(\delta=\beta^{d/l}\). Indeed
\(\delta^l=-1/C\) and the norm argument at the unramified prime
5 gives degree \(l\). Thus \(F(\alpha)=F(\delta)\). This last field
is Galois over \(\mathbf Q\), since it contains the splitting fields
of \(X^l+1/C\) and the cyclotomic polynomial generating \(F\), and
is generated by them.

If another \(C'\) works for the same factor, its corresponding
\(\delta'\) generates the same extension over \(F\), because it
contains the conjugate roots of that factor. A generator \(\sigma\)
of the cyclic group acts on \(\delta,\delta'\) by primitive \(l\)-th
roots of unity. Hence \(\delta'/\delta^a\in F\) for some
\(1\le a<l\). Taking \(l\)-th powers and then norms to \(\mathbf Q\)
gives \(v_r(C')\equiv a v_r(C)\bmod l\) for every rational prime \(r\),
using \(l\nmid[F:\mathbf Q]\). The 13 possible values of \(v_5(C')\)
fix at most 13 scalars \(a\). Every other valuation is below \(l\)
since \(C'<2^{86}\), so each scalar allows at most one \(C'\).

## Recovering the coverage bound

The [replay](proth_subfield.py) restores the Proth half of
the original bitmap, clears the two factor archives and checks
the recorded hashes before, between and after those passes. It
recovers 7,826,559 positions, including 597 with \(u=1\).
For each of the 13,665 squarefree \(7\le u\le90{,}000\) congruent
to one modulo six, it checks the surviving positions
\[
  j=(u s^2-1)/6,\qquad s\le\sqrt{(6\cdot2^{27}-5)/u},\qquad (s,6)=1.
\]
All admissible nonsquare multipliers have \(u\equiv1\bmod6\).
Above this range \(s\le94\), allowing only 31 values coprime to six.
The 128th largest observed group has 36 members, so the first 128
counts are exact for the whole bitmap. The two largest are 288 at
\(u=7\) and 145 at \(u=31\).

| Number of largest groups | Combined positions |
|---:|---:|
| 1 | 288 |
| 8 | 1,151 |
| 16 | 1,848 |
| 32 | 2,894 |
| 52 | 3,977 |
| 64 | 4,562 |
| 128 | 7,141 |

There can be at most 128 dyadic factors. If a degree-151 factor
occurs, the remaining degree allows at most 52 dyadic factors, for
at most \(3977+13=3990\) positions. This proves the stated bound.

The small replay also compares 9,000 modular evaluations at
\(n=1+7R^d,\ R=2^{128}\) with rational polynomial remainders modulo
\(1+7X^d\). It uses \(d,e\in\{2,4,8,16\}\), \(f=X^e+c\) for
\(c=7,1,-2\), \(P=a+bX\) with \(|a|,|b|\le2\) and \(Q=X^k\)
for \(0\le k<d\). All 38 hits give \(c=7\) and \(e\mid d\).

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_subfield.py
