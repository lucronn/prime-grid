# Extending the certificate bounds beyond one Jacobi sum

Use the [sum-of-squares certificate](jacobi.md) with \(p=N=k2^m+1\)
prime and \(D=2^m,\ d=D/2,\ n=2m\). Fix a primitive \(D\)-th root
\(\omega\bmod p\). Let \(Z(j)\) indicate \(F(\omega^j)=0\bmod p\)
for odd \(j\bmod D\). Exactly one of \(j,-j\) is a zero. In fact
the roots lift uniquely at every power of \(p\) by Hensel's lemma,
and \(FF^*=p\) gives total \(p\)-adic valuation one on the two
evaluations. The arguments here use the **integer** product identity.

## A support bound with no assumption on the zero pattern

If \(F\) has \(s\) nonzero terms at positions \(a_i\), form the
rows \(e_i-e_j-e_k+e_l\) whenever
\(a_i-a_j=a_k-a_l\bmod d\). They have rational rank \(s-1\).
Otherwise take a nonconstant integral nullvector \(v\) and set
\(P(t)=\sum_i f_{a_i}\zeta^{a_i}t^{v_i}\) for a complex primitive
\(D\)-th root \(\zeta\). In \(P(t)\overline P(t^{-1})\), with
conjugation on coefficients, equal differences modulo \(d\) have
equal powers of \(t\). Their coefficients cancel by \(FF^*=p\),
except for the constant \(p\). Yet the extreme coefficients of
\(P\) are nonzero by independence of the cyclotomic power basis,
so their cross-term cannot vanish.

Take \(s-1\) independent rows and delete a column. The resulting
determinant is nonzero since the rational kernel consists of constants.
Its modular kernel contains the translated index vector, which has
an odd entry since \(T\) requires both parities. Multiplying by
the adjugate shows the determinant is divisible by \(d\). Expanding
each row as a sum of two signed incidence rows bounds its magnitude
by \(2^{s-1}\). Each incidence determinant is 0 or \(\pm1\), by
expansion along a singleton row or the all-ones kernel if no such
row exists. Thus \(s\ge m\). At target scale even this many literal
\((m-1)\)-bit indices cost at least 2.99 hours to write at 320 GB/s
per witness, or over 525 T4-years if required for every one of the
modeled 1,539,058 tests. A construction only for a successful prime
would pay this cost once per copy.

## Many zeros must switch under the sign automorphism

In \(\mathbb Z[\zeta]\) set \(U=F^*\tau F\) and
\(W=U^3-p^2\sigma_3 U\), where \(\sigma_3\) sends
\(\zeta\mapsto\zeta^3\). Write \(h\) for the number of nonzero
evaluations of \(U\bmod p\). These are exactly the \(j\) with
\(Z(j)=1,\ Z(j+d)=0\). We have \(h>0\) since the constant
coefficient \(T\) is a unit modulo \(p\).

The element \(W\) is nonzero. Otherwise \(U/p\) cubed would equal
its image under a finite-order automorphism. This would make \(U/p\)
a root of unity, forcing \(U=0\bmod p\). Frobenius at 3 gives
\(W\in3\mathbb Z[\zeta]\), and each complex conjugate has magnitude
at most \(2p^3\) since \(|U|=p\) at every embedding. At the
\(d-h\) lifted roots where \(p\mid U\), the valuation of \(W\) is
at least three except at at most \(h\) roots with \(\sigma_3U\)
nonzero modulo \(p\), where it is at least two. Multiplying conjugates
gives

\[
 3^d p^{3d-4h}\le|\operatorname{Norm} W|\le(2p^3)^d,
 \qquad h\ge\frac{d\log_2(3/2)}{4\log_2 p}>\frac{d}{8n}.
\]

The estimate applies to any integral certificate. It supplies
many usable starting points without assuming random zeros.

## Which zero patterns can be compact?

Consider a list of \(t\ge1\) residues \(c_i\bmod D\). Allow **any**
Boolean function of the addition carries

\[
 [Aj]_D+[Bj]_D\ \ge D,
 \qquad A,\ B,\ A+B\bmod D\text{ all in the list},
\]

where brackets mean least nonnegative residue. For a nondegenerate
Jacobi sum \(J(\chi^A,\chi^B)\), reduction at \(j\) and the same
binomial argument as before give valuation one for no carry and
zero for a carry. Here \(A,B,A+B\) must be nonzero modulo \(D\).
Equality to \(D\) in the test is then impossible. Changing the
character orientation multiplies the three slopes by an odd unit.
Multiplication, division and rational scaling add or subtract local
valuations. Thus the class includes certificates obtained as such
products and quotients with the stated slope budget, whenever the
final element is integral and meets both certificate conditions.
Additive cancellation may yield other zero patterns.

Put \(S=2^{\lfloor(m-2)/(t+1)\rfloor}\) and assume \(S>3\).
Let \(a_0=2S^t,\ b_0=d/a_0\ge S\). Partition the unit \(t\)-cube
into \(S^t\) equal boxes. Two among the \(S^t+1\) points with
coordinates \(\{u c_i/a_0\}\), \(0\le u\le S^t\), share a box.
Their positive index difference \(u\le S^t\) gives
\(\|u c_i/a_0\|\le1/S\) for every slope. Use the step
\(\Delta=2b_0u\). It has order \(a=a_0/\gcd(u,a_0)\) on the
odd-index grid, where \(2\le a\le d/S\).

The centered step of each normalized residue \([c_i j]_D/D\)
has magnitude at most \(1/S\). On an orbit of length \(R\),
the number of wraps is exactly \(R\) times this magnitude by
telescoping. When no slope wraps, each carry is unchanged because
its change is an integer of magnitude at most \(3/S<1\).
Hence the number \(V\) of positions with \(Z(j)\ne Z(j+\Delta)\)
is at most \(td/S\).

Take rank \(r\) across the cut with \(a\) low-index settings.
Each of the \(h\) starting zeros has a nonzero in its orbit since
the half-orbit shift is \(d\). At most \((r-1)V\) of these starts
can encounter a change in the next \(r-1\) steps. The
[determinant proof](jacobi.md) with \(\rho=\omega^\Delta\) gives

\[
 h-(r-1)V\le r(a-r),\qquad
 r>\frac{S}{8n(t+1)} .
\]

For a separate support bound put \(S_0=2^{\lfloor(m-2)/t\rfloor}\)
and use \(a_0=d\) in the same argument. On a mixed orbit at most
a fraction \(t/S_0\) of positions change status. A homogeneous
run has length at least \(S_0/t\). If needed negate its indices
to obtain a zero run in a mixed orbit. Merge equal frequencies on
that orbit. A nonzero exponential sum with \(s'\) distinct frequencies
cannot vanish at \(s'\) consecutive steps by Vandermonde, so the
coefficient support exceeds \(S_0/t\).

**At one million slopes**, both scale exponents are 166. Some
ordinary binary cut has rank over \(2^{114}\), and support exceeds
\(2^{146}\). Both costs rule out explicit term lists and explicit
state vectors at one bit per entry in one T4-year. This conclusion
allows a different cut for each pattern. It leaves open implicit
arithmetic circuits and the weaker modular certificate.

## Tests

The independent orbit check covered 1,338 nondegenerate normalized
second slopes modulo 64, 256 and 1,024. Exactly 1,332 mixed patterns
met the stronger one-slope run bound \(\sqrt D/8\). For that
specialization choose \(1\le u\le\sqrt D\) with
\(\|cu/D\|\le1/\sqrt D\), use step \(2u\), and sum the three
wrap rates at slopes \(1,c,1+c\).

At \(p=673,2113,9601\) the full character-sum check included six
degenerate unit sums, 212 valid certificates and six nondegenerate
products failing the gcd. All predicted zeros and 10,310 shift
inequalities agreed. Exact norm descent checked divisibility at 3
and \(p\) on every valid example. An independent mathematical
review confirmed the bounds including the one-million-slope case.
Run [python3 -B jacobi_carries.py](jacobi_carries.py) and
[python3 -B jacobi_check.py](jacobi_check.py). The additional
primary run took 0.39 s wall, 0.35 s CPU and 29.4 MiB peak RSS
on the Apple M4. These are algebraic checks on deliberately selected
primes and masks. They provide no target yield or speed increase.
