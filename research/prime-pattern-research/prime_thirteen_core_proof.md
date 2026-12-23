# When can the same values survive the maximum number of shifts?

For an odd number \(n\) of rows, if \(k\ge1\) selected side values
are common to \(m\) different distances, then
\[
                         k+m\le n+1.
\]
At equality, the signed shifts are consecutive or form two consecutive
blocks of almost equal length. For \(m\ge3\) the possible gaps and all
the common row positions admit a short classification. This argument
uses only integer intervals. See the [prime census and polynomial proof](prime_thirteen_core.md)
for the application to actual primes.

## Coordinates

Use zero-based rows \(0,\ldots,n-1\) with centers \(a+iD\), \(D>0\).
A view has a positive distance and chooses one of the two side values
on each row. Require the \(3n\) center and side sites to be distinct
within each view. All intervals below contain integers and include
both endpoints.

Choose the sign of each distance so that one particular common value
always occurs on the left, meaning the center minus the signed distance.
Subtracting its representations shows that signed distances differ by
multiples of D of magnitude at most \((n-1)D\). Every other common
value also keeps its side. A side change would make the sum of the
two signed distances another multiple of D of magnitude at most
\((n-1)D\). Together the sum and difference would give twice the
smaller absolute distance as a positive multiple of D at most
\((n-1)D\), a collision within that view.

Write the signed distances as \(\delta+jD\), with \(J\) the set of
shifts j, \(\min J=0\), \(\max J=w\), \(|J|=m\). We allow the global
reversal of signs as well. This replaces \(J\) by \(w-J\) and swaps the
roles of X and Z below. Write
\[
 h=n-k,\qquad g=w+1-m,\qquad L=n-w.
\]
Thus h counts rows outside the common selection, g counts missing
shifts, and \(L\ge1\). Let X be the left common rows at shift 0
and Z the right common rows at shift w. The common rows at shift j
are exactly
\[
               X+j \quad\text{and}\quad Z+w-j.
\]
Both X and Z lie in \([0,L-1]\), and \(|X|+|Z|=k\). A left and a
right value must never land on the same row, so the entire constraint is
\[
                 (X-Z)\cap\{w-2j:j\in J\}=\varnothing.       \tag{1}
\]
Here \(X-Z\) contains all pairwise differences \(x-z\). Conversely
these conditions place k distinct common values in every view. For
geometric examples one can take \(D=3,\ \delta=1\) and a large enough
positive a, then choose either side freely on the remaining rows.
Requiring primes imposes additional arithmetic conditions.

## Counting the missing shifts

After subtracting j, the two disjoint sets \(X\) and \(Z+w-2j\)
fit inside an interval of length \(L+|w-2j|\). Put \(b=k-L=w-h\).
Every occupied shift satisfies
\[
                             |w-2j|\ge b.                    \tag{2}
\]
The desired conclusion is \(g\ge b\), immediate if \(b\le0\).
For \(b>0\), we have \(b\le w\) from \(k\le n\) and \(b\le L\)
from \(k\le2L\).

* If k is even, w and b have opposite parity since n is odd.
  Exactly b integers in \([0,w]\) fail (2).
* If k is odd, w and b have the same parity. Exactly \(b-1\)
  integers fail (2). The two boundary shifts \(w-2j=\pm b\)
  cannot both occur. They would make \(X,Z+b\) partition
  \([0,k-1]\) and \(X+b,Z\) partition the same interval.
  If X and Z differ, let v be the first index where they differ.
  Then \(v-b\) has the same membership in X and Z, even if it is
  negative. The partitions therefore give v the same membership
  in X and Z, a contradiction. Hence \(X=Z\), impossible for odd k.

This proves the bound. Equality means \(h=m-1\) and \(b=g\).
For \(g>0\) the missing shifts must be exactly the central omissions
just counted, including one boundary shift in the odd-k case. Thus
J has two solid end blocks of equal size for even m, or sizes differing
by one for odd m. When \(g=0\) every shift occurs.

## All equality cases for at least three views

In what follows \(k=n+1-m\), \(w=m-1+g\) and \(L=k-g\).
The cases below are exhaustive. Each construction satisfies (1).

### Consecutive shifts, \(g=0\)

Here \(J=[0,m-1]\). Either one of X and Z is all of \([0,k-1]\)
and the other is empty, or each occupies a full parity class in
\([0,k-1]\). With odd k they take opposite classes. With even k
they take the same class.

For odd k, m is odd. The middle shift forces X and Z to partition
the interval. The two adjacent shifts prohibit differences \(2,-2\)
between X and Z. Each parity class must therefore lie wholly in one
of the sets.

For even \(k=2s\), m is even and at least four. The forbidden
differences include \(1,-1,3,-3\). Combine even members of X with
odd members of Z into one list, and odd members of X with even
members of Z into a second list. Each list has no consecutive
indices, hence has at most s members. Their sizes sum to \(2s\),
so both have size s. In a list of s indices in \([0,2s-1]\)
spaced at least two apart, there is only one spare unit of length.
Any internal gap bigger than two would be three, which is forbidden.
Each list is therefore all even or all odd. This gives the stated
possibilities. Conversely the parity of every shift difference
\(w-2j\) excludes all collisions in these constructions.

For \(k=1\) only the two single-side choices exist, since one
parity class is empty. A positive gap would give \(L=k-g<1\).

### Odd number of views and a positive gap

Let \(m=2u+1\) with \(u\ge1\). Up to global reversal,
\[
 J=[0,u]\ \cup\ [u+g+1,2u+g].
\]
Necessarily \(k=2g+1\). There are two choices of common rows
in this orientation,
\[
 (X,Z)=([0,g-1],[0,g])\qquad\text{or}\qquad
 (X,Z)=([0,g],[1,g]).
\]

To see this, at \(j=u\) the sets X and \(B=Z+g\) partition
\([0,k-1]\). X contains the first g indices and B the last g,
so \(k\ge2g\). At \(j=u-1\), \(B+2\) avoids X. Thus B is closed
under addition of two while still in the interval. At \(j=u+g+1\),
\(B-2g-2\) avoids X.

Now 0 is in X and the even index \(k-1\) is in B. If \(k-1\ge2g+2\),
let v be the first even member of B. If \(v\ge2g+2\), the earlier
even index \(v-2g-2\) is in X, a contradiction. If \(v<2g+2\),
closure puts \(2g+2\) in B, sending it to 0 in X, again impossible.
So \(2g\le k\le2g+2\), and odd k gives \(k=2g+1\). Only cell g of
the partition remains free. Its two assignments give the two
constructions. Every other shift has \(|w-2j|>g\), beyond the
largest possible absolute difference of X and Z.

### Even number of views and a positive gap

Let \(m=2u\) with \(u\ge2\), \(k=2s\), and \(d=g+1\ge2\). Then
\[
 J=[0,u-1]\ \cup\ [u+d-1,2u+d-2].
\]
Exactly the following choices work.

* \(d=s+1\), so \(g=s\). The only choice is \(X=Z=[0,s-1]\).
* \(d=s\), so \(g=s-1>0\). Both sets contain \([1,s-1]\).
  In addition choose exactly one of \(0\in X,\ s\in Z\), and
  independently exactly one of \(s\in X,\ 0\in Z\). This gives
  four possibilities.

Indeed the two inner shifts give the disjoint pairs
\(X,Z+d\) and \(X+d,Z\), each inside \([0,k]\) with one hole.
Connect x in the first copy to \(x+d\) in the second for every
\(x\in X\), and \(z+d\) in the first to z in the second for
every \(z\in Z\). This is a matching of size k between two copies
of \(k+1\) rows at jump d.

In each residue class modulo d, consecutive rows of
that class connect alternately across the two copies, forming two
paths. For a class of length c these paths together can match
\(2\lfloor c/2\rfloor\) pairs. Since there is only one hole in
each copy, exactly one class has odd length. Dividing \(2s+1\)
by d gives remainder 1 with even quotient or remainder \(d-1\)
with odd quotient. Hence \(d\mid s\) or \(d\mid(s+1)\).
On an even-length class the perfect matching is unique. If its
least member is v, both X and Z contain \(v,v+2d,v+4d,\ldots\)
up to the second-to-last member.
This is the [two-view row argument](prime_thirteen_swaps.md).

Since \(u\ge2\), the next shifts forbid cross-differences
\(\pm(d+2)\). This narrows the divisibility condition.

* If \(s=ad\) with \(a\ge2\), residues 1 through \(d-1\) have
  length \(2a\). The first member \(d-1\) of its class and the
  third member \(2d+1\) of class 1 are forced in both sets.
  They differ by \(d+2\).
* If \(s+1=ad\) with \(a\ge2\), residues 0 through \(d-2\) have
  length \(2a\). Now \(d-2\) and \(2d\) are forced in both
  sets, again differing by \(d+2\).

These contradictions include \(d=2\), where the two forced
members are in the same class. Thus \(a=1\). When \(d=s+1\),
\(L=s\) forces both sets to be full, and all forbidden differences
have magnitude at least \(s+1\). When \(d=s\), \(L=s+1\) and the
even classes force \([1,s-1]\). The only possible conflicts are
the two endpoint pairs at distance s. Two more memberships are
needed, so one from each pair is necessary and sufficient.
For \(k=2\) only the positive gap \(g=1\) is possible, giving
\(X=Z=\{0\}\). The consecutive case was covered separately.

## Thirteen rows

For \(n=13\) and \(m=6\), at most eight values survive. At equality
there are just three normalized shift sets.

| Missing shifts g | J | Choices of \(X,Z\) |
| ---: | --- | ---: |
| 0 | 0, 1, 2, 3, 4, 5 | 4 |
| 3 | 0, 1, 2, 6, 7, 8 | 4 |
| 4 | 0, 1, 2, 7, 8, 9 | 1 |

The [six-view prime chain](prime_thirteen_swaps.html#chain-1) uses
consecutive shifts and both sides. The classification forces two
four-term progressions of step \(2D\), one moving each way.

More generally, at \(3\le m\le11\) there are three choices of J
per m. For odd m count the two reflected positive-gap shapes
separately. For even m the two positive gaps have different lengths.
At \(m=12\) there are two choices of J and at \(m=13\) just one.
For \(m=2\) the [jump rule](prime_thirteen_swaps.md) gives the five
shapes \(\{0,d\}\) with \(d=1,2,3,6,7\). This accounts for
\(9\cdot3+2+1+5=35\) distinct normalized sets J at equality.

## What changes with even n?

The interval count always forbids at least \(b-1\) shifts for
\(b>0\), giving \(k+m\le n+2\). With even n the partition argument
can allow \(X=Z\) and even k. For example let \(n=4\),
\(J=\{0,1,2,3\}\), \(X=Z=\{0\}\). The two common rows are j and
\(3-j\), distinct in all four views. Here \(k+m=2+4=6\).
In fact the same construction with all n shifts works for every
positive even n.
