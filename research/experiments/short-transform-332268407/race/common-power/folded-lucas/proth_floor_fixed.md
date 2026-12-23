# Double-width binary reciprocals erase the Proth prime signal

At the single input \(F\) in the [two floor sums](proth_floor_streams.md),
replacing \(1/n\) in both floors by a rounded or truncated binary
reciprocal gives **zero for every candidate** through \(2m\) fractional
bits. The [replay](proth_floor_fixed.py) checked 66,940 such differences
including the extended ranges below. It covered 88 families and 1,472
labels, of which 397 were prime.

## Fixed-input calculation

Take \(B=2^m,\ m\ge2\), positive odd \(H\), and \(n=1+Bh\) for
\(h\mid H,\ 0<h<B\). Use an odd positive base \(a\) with Jacobi symbol
\(-1\) at every candidate. Put \(E=BH/2,\ F=a^E+1\).
The exact difference \(\lfloor F/n\rfloor-\lfloor(F-1)/n\rfloor\)
is the prime indicator. Euler's criterion gives \(n\mid F\) at a prime
since \(H/h\) is odd. A common prime divisor of \(F,n\) would be
\(1\bmod B\) by the order of \(a\), and its cofactor in \(n\) would
also be \(1\bmod B\). Two such nontrivial factors exceed the size bound.

For integers \(D>0,\ 0\le A<D\), the substituted difference is
\[
 J(A,D)=\lfloor FA/D\rfloor-\lfloor(F-1)A/D\rfloor
       =[\,FA\bmod D<A\,].
\]
Indeed subtracting \(A\) borrows exactly when the least residue is below
\(A\). For odd \(a\), \(a^2\equiv1\bmod8\). Each further squaring
adds at least one bit of divisibility of the difference from one.
Raising to the power \(H\) preserves the congruence, so
\(F\equiv2\bmod 2B\).

Let \(D=2^s,\ s\ge1\), with \(A\) the floor or nearest integer to
\(D/n\). Always \(2A<D\), since \(n\ge5\) and \(D\ge2\).
If \(D\le2B\) the residue is \(2A\). For \(D>2B\), the residue is
still \(2A\bmod 2B\), hence at least \(2A\) whenever \(A<B\).
Both cases give zero. Through \(s=2m\),
\[
 D/n\le B^2/(B+1)=B-1+1/(B+1),
\]
so both rules have \(A<B\).

* For odd \(h\ge3\) this holds through \(s=2m+\lfloor\log_2h\rfloor\).
  Then \(D\le(h-1)B^2\), giving \(D/n<B-B/h<B-1\).
* For \(h=1\) take \(s=2m+d,\ 0\le d<m\). The fractional part of
  \(D/n\) is \(2^d/(B+1)<1/2\), so both rules yield \(A=2^d(B-1)\).
  The rational approximation is unchanged through \(s=3m-1\).

Other synchronized denominators fail directly. For \(0<2A<D\),
\(D\mid a^E\) gives residue \(A\) and \(D\mid a^E-1\) gives \(2A\).
Both yield zero. For \(D\mid a^E+1\) the residue is zero and every
label passes. The replay checks 97 instances by direct integer division.

## Two reversed decisions with a correct total

With \(B=16,\ H=39,\ a=3\), take \(h=1,13\).
At \(F=3^{312}+1,\ D=2^{26}\), nearest rounding gives

| \(n\) | \(A\) | \(FA\bmod D\) | Exact | Rounded |
|---:|---:|---:|---:|---:|
| 17 | 3,947,580 | 26,305,272 | 1 | 0 |
| 209 | 321,095 | 238,638 | 0 | 1 |

Both totals equal one. Either singleton query would select the wrong
branch. These calculations address direct reciprocal substitution at
the specified precisions. A procedure that corrects the missing carries
or evaluates the sum by a different identity remains open.

~~~sh
rtk proxy nice -n 19 python3 -B proth_floor_fixed.py
~~~
