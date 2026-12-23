# Isolated root contributions after clipping and signing

## Protocol · 2026-12-19

Test whether nearby generators or nearby moduli can cancel
all but a small number of [signed divisor contributions](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md).
Use the production heights \(j=K-W\) for both widths, on
every prescribed path. Group first by the corrected modulus
\(b=dq\), so a squarefree \(b\) has just the \(q=1\) term.
Keep the selector at five, the strict real endpoint and all
roots, including reflected signs. Estimate how much absolute
error would result if the surviving terms were charged
separately. A proof requiring a visit to each generator
before clipping would only address the input cost.

For a primitive generator \(x+y\sqrt2\), take \(x>2|y|\),
\(x\) odd, with the unit convention proved below. At fixed
\(x\) try changing \(y\) by one or five, and at fixed \(y\)
try changing \(x\) by two. Allow reflection of \(y\) as
well. Separately permit arbitrary grouping inside one modulus
and pairing to any other modulus at distance at most eight.
Try to produce a positive lower bound on unpaired terms on
one of a short sequence of consecutive levels. Compare the
bound with the \(2^{-56}\) per-level debit. Distinguish
termwise bounds from the true signed sum across the remaining
indices. Check whether the result extends to a change of
histogram or a shorter path.

On small heights \(K=4,\ldots,8\) then \(9,\ldots,12\),
match reduced generators against every root by an independent
divisor enumeration or a direct residue calculation. Check
the alternating sums against primitive word counts with all
square corrections. Independently test the geometry of the
band, both isolation conditions and the multi-level bounds
on small trees. Include failures of a single-level guarantee,
a single root sign and dropping the selector. Use a small
one-core replay and exact rational checks of all large-scale
constants. Reject a proposed exact identity at the first
mismatch. No production powers or large sieves.

## What persists after taking the differences

Set \(K=166490646\), take either \(s=W=2753536\) or
\(s=W=1180672\), and put \(j=K-s\). These levels lie on
the start-specific part of the forward path and also on the
[shared reverse scheme](quadratic_line_radius_strip_singular_grid_cmspinlateanchor.md).
Take **any** prescribed address for the 141 increments
beginning at \(j\), and either of the two integer histograms
below. Use \(D=2^{K+1},\ L=2^{j+1},\ X=D/L=2^s\).
For \(N=2D^2-z^2\), write \(e=N/d\), and take \(d<e\).
The weight of the term is \(\chi_{-40}(d)\) times the
selector \([N\bmod5\in\{2,3\}]\) and one of

* \(\prod_{p\mid\gcd(d,e)}(1-\chi_{-40}(p))\), the primitive
  count \(R\), or
* \([\gcd(d,e)=1]\), the [alternate count \(U\)](quadratic_line_radius_strip_singular_grid_cmspinprimjoin.md).

Both last factors are nonnegative. The following obstruction
holds **after** adding every term of a group with its sign,
including the correction, endpoint and both child signs.

| Group given free internal summation | Permitted local partners | Capped absolute mass on some level | Groups needed on that level |
|---|---|---:|---:|
| A generator and its conjugate | \(y\pm1,y\pm5\) at fixed \(x\), or \(x\pm2\) at fixed \(y\), with reflection | \(>2^{-47}\) | \(>2^{s-56}\) |
| All roots of one \(d\) | Any other \(d'\) with \(\lvert d-d'\rvert\le8\) | \(>2^{-26}\) | \(>2^{s-99}\) |

The level can depend on the path, grouping and histogram.
The last column allows omitting terms whose **sum of absolute
values** is at most \(2^{-56}\) at that level. A group there
has no permitted external partner. The result concerns
individual visits with these pairing rules. It leaves open
a global summation, a bound on the signed error across many
groups, or a method using fewer levels. In particular the
local four-cell decoder can avoid all 141 levels at the cost
of a parity at another deep address.

## From roots to the generator grid

A root \(r^2=2\bmod d\) determines the kernel of
\(\sqrt2\mapsto-r\) in the norm-Euclidean ring
\(\mathbb Z[\sqrt2]\). The [determinant construction](quadratic_line_radius_strip_singular_grid_cmspindetpath.md)
gives a totally positive primitive generator \(x+y\sqrt2\)
of norm \(d\). Its embedding ratio is well-defined modulo
\((3+2\sqrt2)^2\). Requiring the ratio between
\((3+2\sqrt2)^{-1}\) and \(3+2\sqrt2\) is equivalent to
\(x>2|y|\). Equality is impossible for odd \(x\), so there
is one representative. Conversely a primitive point in this
cone with odd \(x\) has \(y\) invertible modulo \(d\) and
\(r=x/y\bmod d\), including the trivial modulus by convention.
The two equations for its complement are
\[
  xa+2yb=z,\qquad xb+ya=D,\qquad e=2b^2-a^2 .
\]
They have integer solutions exactly at \(z=Dr\bmod d\).
Thus the signed progression \(z=z_0+Li\) meets each root
in one class of \(i\bmod d\). The conjugate has root \(-r\).
For odd \(x\), the two-adic part of \(\chi_{-40}(d)\) is
\((-1)^y\), so \(y\mapsto y+5\) reverses the character
whenever both generators are valid. The calculation below
tests whether such potential partners exist.

## Two families with no local partner

Write \(Y=X/256=M^2\). Use
\[
 3M/8\le x<M/2,\quad 0<y\le M/16,\quad x\ {\rm odd},\
 y\ {\rm even},\quad 17Y/128\le d<Y/4 .
\]
The last bound follows from the box. All terms are above
both omission cutoffs throughout the 141 steps, even with
\(q=1\). Retain squarefree \(d\), which implies primitivity.

1. For generator isolation prescribe \((x,y)\) modulo
   \(3,5,7,11,13\) by the respective pairs
   \((0,-1),(0,1),(0,-5),(-2,0),(2,0)\).
   These make \(d\) a unit at all five primes. Each shift
   listed in the table forces a common prime in the new
   coordinates. The condition at three kills both \(y+1\)
   and \(y-5\). The negative of \(y\) has the same obstruction
   with the shifts reversed. This uses one class modulo
   \(P=30030\) in both coordinates.
2. For modulus isolation prescribe \(d=2,2,5\) modulo
   \(3,5,11\) respectively. These inert primes yield
   \(4\cdot6\cdot12=288\) classes of pairs modulo \(P=330\)
   including the stated parities, by the norm map or direct
   enumeration. Since \(d=1\bmod8\), the only nearby
   displacements that could give an active odd modulus are
   \(-8,-2,6,8\). They force divisibility by \(3,5,11,5\)
   respectively. None can divide any label on the shell.

### Uniform squarefree supply

For any one class above, more than \(Y/(256P^2)\) points
in the box have squarefree norm. Before sieving the area
term is \(B=Y/(128P^2)\). At a prime \(p\nmid P\), the
condition \(p^2\mid d\) lies in at most three lattices.
One requires \(p\mid x,y\). The others require
\(x=r y\bmod p^2\) at a root \(r^2=2\bmod p^2\).
Within one lattice and CRT class, a nonzero difference is
\(P(u,v)\) with \(p^2\mid u^2-2v^2\). Its sup norm is at
least \(Pp/\sqrt2\), since the norm is nonzero. Counting
rectangles of that side bounds the loss per lattice by
\[
 \left(\frac{\sqrt2 M}{8Pp}+1\right)
 \left(\frac{\sqrt2 M}{16Pp}+1\right).
\]
Only \(p\le M/2\) occur. Relative to \(B\), the main
loss is bounded by
\[
   6\sum_{\substack{p\ge7\\p\ne11}}p^{-2}
   \le 6(1/49+1/81+1/18-1/121)<.481 ,
\]
using odd integers and an integral. The initial count
error and all boundary terms together cost less than
\(1024P^2\,2^{21}/M<.001\) in the same units, using
\(\sum_{p\le M/2}1/p\le1+\log(M/2)<2^{21}\)
and \(M>2^{100}\). This proves the supply claim.

Each primitive generator is one of \(2^{\omega(d)}\)
roots. The [odd convolution bound](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md)
on active moduli implies that those with \(\omega(d)>64\)
cost at most
\[
  2^{-65}\sum_{d\le Y,\ {\rm active}}4^{\omega(d)}
    \le 2^{-65}Y(1+\tfrac14\log Y)<2^{-46}Y .
\]
After removing these, more than \(2^{-39}Y\) positive-\(y\)
generators remain for the first family and more than
\(2^{-18}Y\) for the second. The first family selects at most
one member of each conjugate pair. In the second, mark by
\(r_g\) the number of retained generators in modulus group
\(g\), at most \(2^{64}\). In the first set \(r_g=1\).

## Coprime hits and a telescoping lower bound

The open interval on each root after clipping has length
in units of its progression
\[
   2(X/d)\sqrt{2-(d/D)^2} .
\]
The square root lies between \(7/5\) and \(10/7\).
Thus the number of integer hits is at least 2,816 and
at most 5,632. Three of five consecutive hits pass the
selector. In each selected class the cofactor \(e\)
changes modulo \(p\mid d\) with nonzero slope
\(-10Lz\bmod p\) per step, since \(p\nmid 10Lz\).
The reciprocal sum of the first 64 primes equal to
\(\pm1\bmod8\) is below .552. The number of selected
hits coprime across the split is at least
\[
        3((1-.552)\lfloor2816/5\rfloor-64)>512 .
\]
There are fewer than \(2^{12}\) selected hits per root.
The largest primitive correction is \(2^{64}\), so the
initial count \(n_0\) of a whole group, with its common
character factored out, satisfies
\[
        512r_g\le n_0<2^{12+64+64}=2^{140}.
\]
This argument also works with the uncorrected count on
this band. For \(R\) it includes **every** square correction
at the same small divisor, even those with \(q>1\).

Let \(n_i\) be the successive nonnegative integer counts
along the specified path, starting from the parent of
level \(j\). Its normalized signed contributions, up to
the same overall character, are
\(\delta_i=2^{i-1}(2n_i-n_{i-1})/(2X)\), \(1\le i\le141\).
Then
\[
 \sum_i|\delta_i|
 \ge \frac{|2^{141}n_{141}-n_0|}{2X}
 \ge \frac{n_0}{2X}\ge \frac{r_g}{Y}.
\]
The second inequality holds whether the final count is zero
or positive. Every individual contribution has magnitude
below one, so reduction modulo four preserves its distance
to zero.

Cap each absolute contribution at \(r_g/Y\). The sum over
levels of these capped values is still at least \(r_g/Y\).
Now sum over groups and pigeonhole over levels. On one level
the capped mass exceeds \(2^{-39}/141\) or \(2^{-18}/141\),
respectively. Removing a \(2^{-56}\) debit leaves more than
\(2^{-48}\) or \(2^{-27}\). Divide by the largest cap
\(1/Y\) or \(2^{64}/Y\) to obtain the visit counts above.
Even the weaker count at the smaller width exceeds
\(2^{1180573}\). This bounds explicit local pairing and
absolute-error accounting only. The total after cancellation
between unrelated groups could be small.

The same visit bounds hold at the reverse scheme's
\(2^{-52}\) tolerance, since \(2^{-39}/141-2^{-52}>2^{-48}\)
and \(2^{-18}/141-2^{-52}>2^{-27}\). Independent review
also reduced the number of required levels to **130**.
For one root index the at most 5,632 hits before selection
consecutively by \(k\). A prime of \(d\) dividing both
cofactors at \(k,l\) must divide \(k-l\), since their
step in \(z\) is \(Ld\) and the cofactor slope modulo
that prime is a unit. At most three distinct active primes
divide such a nonzero difference, as
\(7\cdot17\cdot23\cdot31>5632\).
Thus two sets of common primes have total cardinality
at most \(64+3=67\), so at most one hit has more than
33 such primes. The weight per root is below
\(2^{64}+5632\cdot2^{33}<2^{65}\), giving \(n_0<2^{129}\).
The telescoping proof now applies with 130 in place of 141.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinrootgap.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspinrootgap.py)
matched 5,851 generators, 31,985 clipped pairs, 8,176 spin
words, 11,563 signed labels and 16,343 parent differences.
Omitting one generator sign changed 3,221 labels, omitting
the selector changed 3,219. A separate \(s=20,j=10\)
band checked 42 roots, 101,331 selected hits, 97,741
coprime hits and 252 paths with both histograms. The first
difference vanished on 33 of those paths. The code checks
the exact CRT conditions, reciprocal sum and large-scale
bounds. An independent prime-researcher review reproduced
the squarefree, tail, hit and telescoping bounds. Cost
**.75 M4 CPU seconds**, .78 wall, 29,786,112 bytes peak
RSS. No production data or accelerator use.
