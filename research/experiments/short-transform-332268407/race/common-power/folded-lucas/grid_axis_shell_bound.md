# Sharp probability for the first occupied shell

Fix any nonempty set J of winning positions in \(\mathbf F_2^{23}\).
Draw a uniformly random invertible binary matrix A and an independent
uniform shift b. Group \(y=Aj+b\) into the singleton zero and the
23 shells indexed by the highest set bit, starting at the low end.

The probability that the lowest occupied shell has one or two winners is
at least
\[
 p_*=\frac{12584959}{16775168}=0.750213589515169\ldots .
\]
An affine subspace of dimension 12 attains equality. The
[locator](grid_axis_locator.md) can recover the one or two positions
on this event. Counts modulo four on their own can confuse one with
five or two with six, so candidate verification is still required.
This probability is conditional on at least one winner and access to
the shell data. It gives no prior probability that J is nonempty.

[Exact recurrence and exhaustive small checks](grid_axis_shell_bound.py)

## Follow a zero prefix

Read y from the most significant bit. Keep the points matching a
prefix of zeros. At any stage with one or two points left, the first
occupied shell has at most that many points. With at least three
points, a new bit constant one on the retained set ends in failure,
since that whole set is the lowest occupied shell. A constant zero
leaves the set intact. A nonconstant bit retains its nonempty zero
side, which has strictly smaller affine dimension.

Fix all earlier matrix rows and shift bits, let m be the number of
unread bits, and let d be the dimension of the affine hull of the
retained set. Before success \(2\le d\le m\). The next row is uniform
outside the span of the earlier rows, since all independent row prefixes
have the same number of completions. The earlier span lies in the
annihilator of the d-dimensional difference space. Thus the probability
of a constant bit is
\[
 q(m,d)=\frac{2^{23-d}-2^{23-m}}{2^{23}-2^{23-m}}
       =\frac{2^{m-d}-1}{2^m-1}.
\]
Its value is fair because of the independent offset bit.

Conditional on a nonconstant bit, the restriction of the row to the
difference space is uniform over nonzero functionals. Each has the
same number of extensions, all automatically outside the earlier span.
Its value at a fixed point of the retained set is again fair. Thus
the law of the next proper cut of that set depends only on the set,
independently of m, previous row choices or the number of constant
zeros already seen.

## The exact probability along a strict dimension path

Pre-sample the successive nonconstant affine cuts by this rule,
independently of the draws that decide constant steps. Stop the
pre-sampled sequence when at most two points remain. Write
\(d_1>\cdots>d_t\ge2\) for the dimensions just before each proper
cut and \(D=(d_1,\ldots,d_t)\). A cut may never be used in the
actual run if a constant one intervenes. Pre-sampling avoids
conditioning on survival of those steps.

The success probability given this path with m bits remaining is
\[
 P(m,D)=2^{t-m-1}+(1-2^{-m-1})\prod_{d\in D}
               c_d,\qquad c_d=\frac{2^{d+1}-2}{2^{d+1}-1}.
\]
For an empty path this equals one. Otherwise, with \(d=d_1\),
\(q=q(m,d)\) and \(D'\) the tail, the three possible bit outcomes give
\[
 P(m,D)=\tfrac q2 P(m-1,D)+(1-q)P(m-1,D').
\]
Omit the first term at \(d=m\), where \(q=0\). Substitution proves
the formula by induction. The coefficient of the remaining product
uses
\[
 (1-2^{-m-1})c_d=(1-2^{-m})(q c_d/2+1-q).
\]
The two terms in the recurrence containing \(2^t\) add to \(2^{t-m-1}\).

## Worst case and repetitions

Since \(c_d\) increases with d, among paths of a fixed length t the
minimum occurs at \(D=(t+1,t,\ldots,2)\). This path occurs with
certainty for an affine \((t+1)\)-flat because each nonconstant
affine cut exactly halves it. Writing \(u=t+1\), telescoping gives
\[
 \prod_{d=2}^u c_d=\frac{1-2^{-2}}{1-2^{-u-1}},\qquad
 P_{\rm flat}(m,u)=1-(1-2^{u-m})\frac{2^{u-1}-1}{2^{u+1}-1}.
\]
Every set gives an average of conditional probabilities bounded
below by the minimum over \(1\le u\le m\). A singleton already
succeeds and shares the \(u=1\) value. At \(m=23\) the unique
minimizing dimension among flats is 12, as verified by comparing
all 23 fractions exactly. The neighboring values at 11 and 13 are
0.750244140625 and 0.7502898750801136, respectively.

The example remains available as a subset of the
[unresolved positions](grid_axis_window.md#new-screening-records).
For any fixed 12-dimensional direction, at most 514 of its 2,048
cosets contain a known exclusion. This is tightness over arbitrary
sets of indices. Whether any such coset consists of prime labels is
unknown.

For a set of size K the number of proper cuts is at most
\(\max(0,K-2)\), and at most two hits always give success.
For r independent affine maps on the same fixed nonempty set,
at least one succeeds with probability at least \(1-(1-p_*)^r\).
This exceeds 93.7606% for two maps and 99.6107% for four.
Each map needs its own shell data.

## Checks

An independent upper bound on failure allows an adversary to change
the next smaller dimension after seeing m. Start with \(U(m,0)=U(m,1)=0\).
For \(d\ge2\) set
\[
 U(m,d)=\tfrac q2(1+U(m-1,d))+
         (1-q)\max_{0\le u<d} U(m-1,u).
\]
Again omit the repeat term for \(d=m\). Induction gives the success
bound \(1-\max_d U(23,d)=0.7502135895142599\ldots\), within
\(10^{-12}\) of the sharp result.

The replay verified the recurrence coefficients on 253 states.
For dimensions one through three it enumerated every nonempty
selection and every invertible affine map. For dimension four
it enumerated every map on 12 selected sets. All 4,213,806 cases
were included in direct shell frequencies. For each selection
those frequencies agreed exactly with an independent enumeration of
nonconstant affine cuts and their dimension paths.

| Dimension | Affine maps | Selections | Minimum observed frequency |
|---:|---:|---:|---:|
| 1 | 2 | 3 | 1 |
| 2 | 24 | 15 | 1 |
| 3 | 1,344 | 255 | 13/14 |
| 4 | 322,560 | 12 | 25/28 |

The run took 0.65 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_axis_shell_bound.py
~~~
