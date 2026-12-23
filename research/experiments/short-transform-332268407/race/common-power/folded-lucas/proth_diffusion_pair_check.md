# A bounded number of lookups for the two-copy term

The [two-copy contribution](proth_diffusion_pairs.md) at
\(m=332192807\) has exactly the same five components as at
\(m=4247\) for all three requested labels. The calculation uses
a fixed number of arithmetic operations, bit-length queries and
period-15 lookups on \(O(\log m)\)-bit integers. [Replay](proth_diffusion_pair_check.py)

| \(u\) | Unequal | Carry stops | Carry crosses | High shift | Repeated | XOR |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| 21 | 1 | 1 | 1 | 0 | 0 | 1 |
| 29 | 0 | 0 | 0 | 0 | 0 | 0 |

Assume \(m\ge15\) odd, \(u\in\{5,21,29\}\), \(F=u-1\).
For a binomial \(\binom{k+q}{k}\), Lucas's test requires
\(k,q\ge0\) and \(k\mathbin{\&}q=0\). Write \(x,y\) for the
popcounts of the two high parts in the two-copy formulas,
\(g=x+y\) and \(\delta\) for the indicator of equal high parts.

## Unequal weights

The high parts are \(v,F-v\), with the first belonging to the
larger weight. Put \(j=m+g-5a\), where \(a\) is the smaller,
even weight. The binomial gives
\[
 k=m+y-1-4a,\qquad q=16a-3m-4g+x,\qquad
 Z=4k+q=m-4-3x,\qquad k-q=4j+y-x-1.
\]
For \(j\ge1\), \(k\ge q\) since \(x\le4\) and the case \(x=4,y=0\)
would require \(v=F\) of weight four. Equality with disjoint bits
would force \(Z=0\), impossible for these \(m,x\).
Conversely \(k>q\) implies \(j\ge0\) since \(y\le4\).
We count all \(k>q\) and remove the single possible \(j=0\)
case by direct substitution if \((m+g)/5\) is even integral.

Even \(a\) means \(k\equiv K=m+y-1\bmod8\).
This and \(0\le k\le Z/4\) already force a positive integral
weight. Use the least residues \(K,R\), with
\(R=(Z-4K)\bmod8\). Reject \(Z<4\) or \(K\mathbin{\&}R\ne0\).
Let \(p\) be the highest set power of two in \(k\). Then
\(q<p\) and \(k+q<2p\) by disjointness, so \(4p\le Z<8p\).
Thus \(p=2^{\operatorname{bitlength}(Z)-3}\).
If \(p<8\), check \(k=K,q=R\) directly.

For \(p\ge8\) put \(N=Z-4p-4K-R\). Every free bit below \(p\)
and above the low three can be used in \(k\), in \(q\) or in
neither. Its contribution to \(Z\) is four times, once or zero
times its place value. The parity is therefore
\[
 [X^N]\prod_{8\le 2^i<p}(1+X^{2^i}+X^{4\cdot2^i})
 = [X^N]\frac{1+X^p+X^{4p}}{1+X^8+X^{32}} .
\]
The equality follows by Frobenius. Since \(N<4p\), only the
indices \(N,N-p\) of the reciprocal enter. A negative index or
one outside \(8\mathbb Z\) gives zero. At \(8i\ge0\) the answer
is one exactly for \(i\bmod15\) in
\(\{0,1,2,3,5,7,8,11\}\), since
\[
 (1+X+X^4)(1+X+X^2+X^3+X^5+X^7+X^8+X^{11})=1+X^{15}.
\]

## Equal weights

For both carry types the pair is \(k=A-4a,\ q=B-4a\).
The permitted weights have \(a\ge a_0,\ a\equiv e\bmod2\).

| Case | \(A\) | \(B\) | \(a_0\) | Parity choice |
|---|---|---|---|---|
| Carry stops | \(m+y-1\) | \(m+x-1-\delta\) | \(\lceil(m+g)/5\rceil\) | Each \(e\) with \(\lfloor(2m+g-1+e)/2\rfloor\) odd |
| Carry crosses | \(m+y\) | \(m+x\) | \(\lceil(m+g+2)/5\rceil\) | \(e=(m+g)\bmod2\) |

Let \(M=\max(A,B)\), \(c=|A-B|\le5\).
Check \(L=M-4a<8\) directly for \(c\le L<8\).
For \(L\ge8\), disjointness of \(L,L-c\) places the two numbers
on opposite sides of the highest set power of \(L\), so
\(L=2^i+r,\ i\ge3,\ 0\le r<c\).
For each such \(r\) require
\[
 r\mathbin{\&}((r-c)\bmod8)=0,\qquad M-r\equiv4e\bmod8 .
\]
This suffices for disjointness since \(r<8\) and \(L-c<2^i\).
The only remaining test is \(2^i\le J=M-4a_0-r\).
For \(J\ge8\) there are \(\operatorname{bitlength}(J)-3\) choices,
otherwise zero. If \(c=0\), only the direct case \(L=0\) can occur.

The high shift already fixes \(5a=m+g+1\), and the repeated
case fixes \(4a=m-1+w(F)\). The replay tests each directly.

## Periodic intervals

Let \(n=\lfloor\log_2 m\rfloor\ge11\), \(D=2^n\). In the intervals
\[
 [D+128,5D/4-128],\qquad [5D/4+128,2D-128]
\]
the five answers for each \(u\) depend only on the interval choice,
\(m\bmod120\) and \(n\bmod4\). Here \(m/5\) is more than 25
away from every power of two. The only nearby threshold inside
the band occurs at \(m=5D/4\).

* In the unequal case \(p=D/4\), \(N>0\), and \(N-p\) has
  fixed sign on each interval. The two reciprocal tests use
  indices modulo 120. The residue of \(p\) modulo 120 depends
  only on \(n\bmod4\), since \(p\) is divisible by eight and
  \(2^4\equiv1\bmod15\).
* At \(j=0\) the counts \(k,q\) are \(a-x-1,a-y-1\).
  For a high shift they are \(a-x-1,a-y-1-\delta\).
  In either case both lie within six of \(m/5\), so they share
  their highest set bit and fail Lucas's test.
* In the equal-weight table, \(J\) is within 18 of \(m/5\).
  Its bit length is \(n-2\) below the middle threshold and
  \(n-1\) above. For \(L<8\), the lower bound on \(a\) is
  automatic. All remaining comparisons use residues modulo eight.
* For the repeated term, integrality and oddness of \(a\) use
  \(m\bmod8\). When allowed, \(m-1-3a>2\) has fixed parity.
  The adjacent-one count in the repeated formula therefore
  has fixed parity as well.

The prize exponent lies in the lower interval with \(n=28\)
and \(m\equiv47\bmod120\). The lower interval for \(n=12\)
contains 4247 in the same class. This equivalence concerns only
the two-copy term.

## Checks

Run `python3 -B proth_diffusion_pair_check.py` with the standard
library. Direct enumeration of odd indices and complement lookups
agreed on all 75 components at \(m=15,17,19,21,23\). The replay
also compares five exponents to their interval representatives.
One low-priority run used 0.014 CPU seconds in total and
0.00009 seconds for the three prize-scale labels.
