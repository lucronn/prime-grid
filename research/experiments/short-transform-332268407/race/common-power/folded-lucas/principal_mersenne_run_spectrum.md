# Fourier cost of the final Mersenne run parity

For a **squarefree composite** \(M=2^p-1\) with prime exponent
\(332192807\le p\le500000000\), the [run calculation](principal_mersenne_runs.md)
needs more than **1,690,000,000,000 binary cyclotomic orbits** in
any additive Fourier expansion of its complete answer word over
all unit multipliers. This holds after summing over x, both for the
raw word and for its discrepancy from the prime prediction.

The count measures explicit spectral support. For comparison, at
a prime M the raw answer is the Jacobi bit repeated, which requires
\((M-1)/(2p)\) orbits yet is cheap by quadratic reciprocity.
Direct arithmetic on a multiplier remains a separate possibility.
[Exact small replay](principal_mersenne_run_spectrum.py)

## Exact support, including repeated prime factors

Take any odd prime exponent p. For each \(q^e\parallel M\) let
\(\lambda_q(u)\) indicate that u is a nonsquare modulo q. The CRT
formula for the run test gives a vector on the units
\[
 D(u)=\bigoplus_{q^e\parallel M} v_q\lambda_q(u).
\]
The raw vector \(v_q\) consists of bits 1 through \(s-1\) of
\(q\oplus q^2\oplus\cdots\oplus q^e\), with
\(s=\lceil(6p+42)/29\rceil\). For the discrepancy, toggle each bit
when e is odd. A scalar projection projects each \(v_q\) as well.

Let \(\zeta\) generate \(\mathbf F_{2^p}^{\,*}\). In expansions
\(D(u)=\sum_a c_a\zeta^{au}\), \(a\bmod M\), allow arbitrary
field-vector coefficients and arbitrary values off the units.
Call q active if \(v_q\ne0\). The minimum number of nonzero
frequencies, counting a vector once, and minimum number of orbits
under \(a\mapsto2a\) are respectively
\[
 \boxed{\ \sum_{q\ {\rm active}}\frac{q-1}{2},\qquad
          \sum_{q\ {\rm active}}\frac{q-1}{2p}\ } .
\]
The same minima hold for a scalar answer plus either constant when
some q is active.

### One prime component

Write \(m=(q-1)/2\). The order of two modulo q is p, so \(p\mid m\)
and two is a square. For a primitive q-th root \(\eta\), the transform
of \(\lambda_q\) padded by zero at zero has coefficient \(m\bmod2\)
at frequency zero. At nonzero frequencies the two possible values
are the sums of \(\eta^a\) over the squares and nonsquares. Squaring
fixes each sum and they add to 1, so m coefficients are zero and m
are one. Fourier normalization is trivial since q is odd.

For \(\lambda_q+c\) on the units, pad the value at zero by
\(m\bmod2\) for **either** \(c=0\) or \(c=1\). The zero frequency
then vanishes. The nonzero coefficients all shift by \(c+(m\bmod2)\),
retaining exactly m ones. Lift this function modulo q to the full
modulus and multiply by \(v_q\). Distinct primes use disjoint
frequencies of respective additive orders q. Each support is closed
under doubling. This gives the asserted upper bounds, placing a
scalar constant on any one active component.

### Why mixed frequencies cannot lower the count

Induct on active components, allowing an arbitrary constant vector
in the lower bound. Split off an active \(q^e\) by CRT, writing u as
\((a,b)\). The required function on units is
\(v_q\lambda_q(a)+B(b)\). Group any expansion by its local frequency
modulo \(q^e\). For fixed unit b, its difference from the canonical
lift with \(\lambda_q(0)=0\) is supported on \(q\mid a\). Its local
Fourier coefficients at \(j q^{e-1}\), \(0\le j<q\), therefore all
equal the same function of b, since the local character there is 1
on every multiple of q.

Thus the group at zero represents \(B+g\), shifting B by a constant
vector if needed. Among the other indicated groups, m represent g
and m represent \(g+v_q\). Let \(L(H)\) be minimal frequency count
on the remaining unit coordinates. The total is at least
\[
 L(B+g)+mL(g)+mL(g+v_q).
\]
If \(g=v_q\) identically this is \(L(B+v_q)+m\). Otherwise
\(L(g+v_q)\ge1\) and \(L(B+g)+L(g)\ge L(B)\), giving at least
\(L(B)+m\). Induction gives the sum claimed. Each orbit contains
at most p frequencies, and the construction attains p per orbit.

## Size for squarefree composites

Put \(X=2^s\). In the raw word inactive primes equal 1 modulo X.
For the discrepancy they equal \(-1\bmod X\). There is at least
one active prime in either case. For the raw word this follows from
\(M=-1\bmod X\), and for the discrepancy from the
[nonvanishing proof](principal_mersenne_runs.md#why-the-discrepancy-matrix-is-nonzero).
Thus the product of active primes exceeds one and equals \(\pm1\bmod X\),
so it is at least \(X-1\).

Write active primes as \(q=2pk+1\) and let K be the sum of the
distinct positive k. Since \(q=\pm1\bmod8\), k lies in classes
\(0,1\) or \(0,3\bmod4\), with the choice fixed by p. The smallest
possible list starts \(1,4,5,8,9,12,\ldots\), whose first r entries
sum to at least \(r^2\). If \(K\le R^2\), \(R=1300000\), there are
at most R active primes. Pad the list of k with zeros to length R.
AM–GM now gives
\[
 2^s-1\le\prod(1+2pk)\le(1+2pK/R)^R
 \le(1+2pR)^R<2^{51R}.
\]
This contradicts \(s\ge68729548\) and \(51R=66300000\). Therefore
the orbit count \(K>R^2\). For a uniform binary projection of the
word, each active vector stays active with probability one half,
so the **mean** required orbit count is \(K/2\).

## Small control

At \(p=11\), \(M=23\cdot89\), literal threshold sums matched the
CRT word at all 176 unit orbit representatives. This checks the
identity below the range of the general rejection guarantee.
For each scalar test the replay enumerated all 2,048 binary
rotation-invariant completions on nonunits and computed their
transforms in \(\mathbf F_{2^{11}}\). The minima agreed for both
constant choices.

| Active primes | Frequencies | Orbits |
| --- | ---: | ---: |
| 23 | 11 | 1 |
| 89 | 44 | 4 |
| 23 and 89 | 55 | 5 |

~~~sh
rtk proxy nice -n 19 python3 -B principal_mersenne_run_spectrum.py
~~~
