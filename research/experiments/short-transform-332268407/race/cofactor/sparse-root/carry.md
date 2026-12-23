# Carry constraints on modular square roots

For each of the [16 pending Lucas–Lehmer records](../ll_radicals.json), let
\(2^p-1=fC\) and take \(D=-3,-1,3\) for \(C\bmod24=7,17,23\), respectively.
Consider
\[
 P=\sum_{i=1}^n a_i2^{j_i},\qquad Q=\sum_{i=1}^n b_i2^{j_i},
 \qquad |a_i|,|b_i|<2^w,\quad \gcd(Q,C)=1.
\]
The shifts are arbitrary modulo \(p\). Coefficients can be zero and both
forms may use every position. For \(w=64\), **18 shared shifts cannot
give \((P/Q)^2=D\bmod C\)**. The [earlier norm bound](README.md)
excluded 11 shared shifts. This result holds even for composite \(C\).
It restricts expressions for the missing root. The primality of each
cofactor remains open.

| Width \(w\) | 1 | 10 | 32 | 64 | 128 | 159 | 256 | 1,024 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Shared shifts excluded through | 21 | 20 | 18 | 18 | 17 | 16 | 16 | 14 |

## Cutting at gaps between exponents

Write \(M=2^p-1\) with \(p\) an odd prime and \(H=P^2-DQ^2\).
The hypothesized root gives \(M\mid fH\). The terms of \(H\) are integer
coefficients times powers of 2 at sums \(j_i+j_k\bmod p\). An upper bound
for the sum of the absolute coefficients is
\(L=(1+|D|)n^2(2^w-1)^2\). Let \(h_0,h\) be the bit lengths of \(fL,L\).
The following argument also covers the extensions below. There, \(L\) may
be replaced by a strict power-of-two bound \(2^h\) and \(fL<2^{h_0}\).

In general suppose each exponent is a sum of \(d\) shifts, with repetitions
allowed, plus a fractional offset \(b/r\) interpreted modulo \(p\),
\(0\le b<r\), \(r<p\). The ordinary square-root problem has \(d=2,r=1\).
There are at most \(K=r\binom{n+d-1}{d}\) positions. Keep terms with
different formal monomials separate, even if their exponents coincide.
Assume
\[
 h_0<p,\qquad K(h_0-1)<p,\qquad n\,d^{n-1}(rh-1)<p. \tag{1}
\]
Here \(h\ge2\). The cyclic gaps between terms sum to \(p\), so some gap
has length at least \(h_0\). Rotate to start immediately after that gap.
This multiplies the residue by a unit modulo \(M\). The largest resulting
exponent is at most \(p-h_0\), so the ordinary rotated sum times \(f\)
has magnitude at most \((2^{h_0}-1)2^{p-h_0}<M\). It must equal zero.

Divide the integer equality by \(f\). At each remaining gap of length
at least \(h\), all terms below the gap sum to a multiple of \(2^u\),
where \(u\) is the first exponent above the gap. Their absolute sum is
strictly less than \(2^u\). Thus the terms on each side sum to zero
separately. Call each resulting group of consecutive terms a cluster.
Only the first cut pays for the size of \(f\).

## Lifting a cluster to rational exponents

Let \(v\) be the multiplicity vector of a monomial, so its exponent is
\(v\cdot j + b/r\bmod p\) and \(\sum v_i=d\). For adjacent terms in one
cluster with gap \(0\le\delta<h\), impose
\[
 (v'-v)\cdot X=r\delta-(b'-b).
\]
This system has the solution \(X_i=rj_i\bmod p\). Every coefficient
row sums to zero and is a sum of \(d\) differences of standard basis
vectors. Any \(a\)-row square minor has magnitude at most \(d^a\) by
multilinearity. In each expanded determinant a row has at most one
\(+1\) and one \(-1\). If every row has both, the determinant is zero.
Otherwise expansion along a row with at most one entry proves the unit
bound by induction.

Let the coefficient matrix have rational rank \(a\le n-1\). Each augmented
minor of size \(a+1\) vanishes modulo \(p\) by consistency there. Expanding
along the constants bounds its magnitude by
\((a+1)d^a(rh-1)<p\) from (1), so it vanishes over the integers. Thus
the system is consistent over the rationals. Choose a nonzero rank minor
of absolute determinant \(m\le d^a\), using \(m=1\) at rank zero. Set
free coordinates to their original integer values \(rj_i\). Cramer's
rule gives a solution of denominator dividing \(m\) with the original
residues modulo \(p\), since \(m<p\).

Replace each \(2^{j_i}\) by the real \(2^{X_i/r}\) and the offset by
\(2^{b/r}\). All within-cluster exponent differences are preserved
exactly, so the lifted polynomial vanishes. The lifted \(Q\) remains
nonzero. Indeed with \(t=2^{1/(rm)}\), its Laurent expression specializes
to the original unit modulo \(C\) under
\(t\mapsto 2^{(rm)^{-1}\bmod p}\). This respects the minimal polynomial
\(t^{rm}-2\) by \(2^p=1\bmod C\) and Eisenstein's criterion at 2.

Every totally real element of \(\mathbb Q(t)\) belongs to
\(\mathbb Q(\sqrt2)\). Write it in the power basis as
\(\sum_{i=0}^{rm-1} c_it^i\). Its values at \(t\zeta_{rm}^k\) are all real.
Fourier inversion gives \(c_it^i=c_{rm-i}t^{rm-i}\) for \(0<i<rm\).
A nonzero coefficient here requires \(2i=rm\) by the degree of \(t\).
Consequently a lifted ratio cannot square to \(-1\) or \(-3\) in this
real field, or to 3 since \(\sqrt3\notin\mathbb Q(\sqrt2)\).

At \(n=18,w=64\), the 16 cases have \(h_0\le297\), \(h\le139\) and
\(K=171\). The last two left sides in (1) are at most 50,616 and
325,582,848. The smallest exponent is 332,196,427.

## Translated sets of fractional shifts

Each arbitrary position \(j_i\) can instead have an independent word at
every position \(j_i+b/r\bmod p\) for \(0\le b<r\). This permits both
forms to use \(nr\) terms. For \(r>1\) take
\(L=2(1+|D|)(nr(2^w-1))^2\). Two fractional offsets add to less than
2, so reducing their sum to the interval \([0,1)\) costs at most a factor
of 2 in each coefficient. All other steps above apply. At width 64 the
bounds exclude the following numbers of arbitrary starting positions.

| Offsets \(r\) per position | 2 | 4 | 16 | 64 | 1,024 | 65,536 | 262,144 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Starting positions \(n\) | 17 | 16 | 14 | 12 | 8 | 3 | 2 |

For example, the last entry allows two translates of a prescribed
262,144-element progression. The step is \(262144^{-1}\bmod p\).

## Reversing the Lucas–Lehmer trace

For this application assume \(M=2^p-1\) prime and put \(F(x)=x^2-2\).
A [reverse witness](../reuse/transfer/reverse.md) at level \(s\ge4\)
satisfies \(F^{\circ(s-2)}(P/Q)=0\bmod M\). Then
\(F^{\circ(s-3)}(P/Q)=\pm2^{(p+1)/2}\bmod M\). Set \(d=2^{s-3}\),
\(P_1=P,\ P_{2u}=P_u^2-2Q^{2u}\). The vanishing polynomial becomes
\(P_d\mp 2^{1/2}Q^d\), with \(r=2\), \(f=1\). Here \(P,Q\) use the original
\(n\) shared positions without fractional offsets.

For \(A=n(2^w-1)\) the sum of absolute coefficients of \(P_d\) is at most
\(c_d A^d\), where \(c_1=1,\ c_{2u}=c_u^2+2\). Since
\(c_{2u}+1\le(c_u+1)^2\), the whole polynomial has coefficient sum at most
\((2A)^d\). Use \(h_0=h=1+d(1+\lceil\log_2 A\rceil)\). A lift would imply
\(F^{\circ(s-2)}(P/Q)=0\) over the reals. All roots are traces
\(z+z^{-1}\) of primitive \(2^s\)-th roots of unity, hence totally real
of degree \(2^{s-2}\ge4\). This contradicts the field bound above.

Both project exponents 332,268,407 and 337,223,773 give these limits.

| Reverse steps \(s-2\) | 2 | 3 | 4 | 5 | 6 | 10 | 18 | 21 | 22 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Shared shifts at width 1 | 20 | 10 | 7 | 5 | 4 | 2 | 1 | 1 | 1 | 1 |
| Shared shifts at width 64 | 17 | 9 | 6 | 4 | 3 | 2 | 1 | 1 | 1 | 0 |

## Replay

Run `rtk proxy nice -n 19 python3 -B carry.py` in this folder.
The [checker](carry.py) uses the [archive validation](validate.py), recomputes
the bounds and compares with [carry.json](carry.json). It checks 100,224
signed-unit two-position ratios directly over six small moduli and another
702 ratios using three fractional offsets. Two synthetic zero sums force
a cluster across the cyclic boundary at \(p=1279\). Solving the actual gap
equations gives denominators 1 and 4 and preserves the cancellations.
These synthetic denominators \(Q\) vanish deliberately, so the tests exercise
the lifting step alone.
