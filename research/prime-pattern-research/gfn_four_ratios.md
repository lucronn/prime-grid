# Four-term observations with six distinct differences

## Protocol · December 21, 2026

The [three-term audit](gfn_additive_prefix.md) gives
a way to separate simultaneous symbols at comparison
primes by testing polynomial squares. Its exploratory
pilot found that every collision of four-term ratios
through degree 41 on signed six-difference supports
also occurred as a three-term ratio. Test whether
such terms can always be reduced to earlier observations.

For positive gaps r,s,t orient \(r<t\) and require
the six distances \(r,s,t,r+s,s+t,r+s+t\) distinct.
Write \(U=aX^r,V=bX^s,W=cX^t\) with phases in
\(\mu_A,\ A=2^{24}\), and use
\[
 f=1+U+UV+UVW,\qquad f^*=1+W+WV+WVU.
\]
A direct collision means equal \(f/f^*\) for distinct
oriented forms. An inverse collision means reciprocal
ratios. The leading term of \(f/f^*-1\) forces the
other first gap to equal r and its phase to equal
a or \(-a\) respectively.

* Reproduce all signed rows through degree 41 with
  exact polynomial gcd and canonical constant term,
  independently of the integer evaluation pilot.
  Then increase the maximum degree to 61, including
  pairs crossing the old boundary. Compare each
  repeated ratio up to inversion with all normalized
  signed three-term ratios up to the corresponding
  degree. Retain a counterexample if any collision
  lacks such a representative. Count the direct and
  inverse collisions and the rows with a three-term
  representative. Measure the actual work.
* Test the explanation in characteristic two, where
  all dyadic phases reduce to one. For each orientation
  cross multiply the ratios and group support exponents
  as integral linear forms in the gaps. Each coefficient
  group must have even cardinality. Enumerate the
  possible rational subspaces by imposing an equality
  for an unmatched term at a time, retaining positivity
  and all six differences. Check every small instance
  against the subspaces and include accidental mergers
  of even groups when returning to characteristic zero.
* Seek an exact proof for every phase, checking
  reductions and any remaining support exceptions.
  Use the independent factor-swap and cyclic lift
  arguments only after verifying their hypotheses.
  No target prime labels, ranking credit or physical
  time saving are implied by this comparison test.

### Extension after the signed census

The fresh signed gcd census through 61 matched the
pilot pattern. Before scaling the algebra test, check
whether any support length can be admitted if all
positive exponents come from one fixed sequence,
successive ratios strictly greater than three.
Enumerate all signed sums with at least three terms
from each of the two sequences (1,4,13,40,121)
and (2,7,22,67), always including constant one.
Factor the reduced numerators over the rationals and
require a single irreducible of multiplicity one and
unique ratios up to inversion within each sequence.
Include the known collision at exponents 1,3,5 as
a failed spacing control. Check the physical term
counts by exact integer inequalities.

## Complete list for four terms

**Result.** Put \(U=aX^r,\ V=bX^s\) for arbitrary
positive r,s and dyadic phases a,b. Up to swapping
the two observations, every direct or inverse collision
comes from the following family. Use a row only if
its six differences are distinct.

| Row | Three consecutive gap monomials | Factorization with \(H=1+U-U^2V\) |
| --- | --- | --- |
| A | \(-U,V,-U^2\) | \((1-U)H^*\) |
| B | \(U,V,-U^2V\) | \((1+UV)H\) |
| C | \(U,U^2V,-UV\) | \((1+U^2V)H\) |

B and C agree directly. A is inverse to either.
Every row already reduces to a binomial times a
three-term expression or its reversal. The same
list characterizes all four-term observations with
a three-term ratio, including those that appear
only once at a finite degree cut.

Indeed a nongeometric midpoint trinomial has first
ratio coefficient a difference of dyadic roots, a
nonunit above two. It cannot match a four-term
leading coefficient. Orient any other trinomial as
\(1+U+UQ\) with \(\operatorname{ord}Q>r\). Put
\(V=-Q/U\). Then the trinomial is H and row C
always has six distinct distances for positive r,s.
It serves as a comparison even if its degree exceeds
the cut. Equality with this very row or a collision
with it proves the characterization by the list.
Conversely each row's H has smaller degree than
the row itself.

The proof below enumerates the necessary exponent
equalities by comparing the lowest unmatched powers
after each cancellation. It works both over the
dyadic field and with all phases set to one in
characteristic two. In either case three unit
monomial coefficients at the lowest power cannot
sum to zero, as reduction above two gives one.
The cases allow all further accidental coincidences.
Thus in characteristic two the distinct-support
possibilities are precisely the three pairs of
gap vectors from
\[
 (r,s,2r),\quad(r,s,2r+s),\quad(r,2r+s,r+s),
\]
with the indicated orientations. Equal supports
also give the trivial direct equality.

### Direct equality

Use gap monomials \(U,V,W\) and \(U,S,T\), with
orders \(r,s,t\) and \(r,d,k\). The first gap and
its phase were forced by the ratio. After cross
multiplication and collection one obtains
\[
 (W-T)(1+U)(1+V)(1+US)
      =(V-S)(U-T)(1-UW).
\]
If \(V=S\) then \(W=T\). If \(s=d\) but \(V\ne S\)
the right side has order \(r+s\), impossible for
\(W-T\) because neither outer gap can have that order.
Interchange the forms to take \(s<d\).
The right side now starts with UV, and W cannot
have order \(r+s\). Hence \(T=-UV\) and W has
higher order. Set \(W=UVZ,\ S=VL\), with Z and L
of positive orders. Cancellation gives
\[
 (1+Z)(1+U)(1+UVL)=(1-L)(1-U^2VZ).
\]
Equivalently
\[
 U+Z+L+UZ+UV[(1+U+Z)L+UZ]=0.
\]
The lowest terms among U,Z,L force an opposite
pair. If \(L=-U\), then \(S=T\), forbidden. If
\(L=-Z\) this gives \(U(1+Z)(1-VZ)=0\), impossible.
Thus \(Z=-U\) and \((1+UV)(L-U^2)=0\). This is
exactly B paired with C.

### Inverse equality

Now take gaps \(U,V,W\) and \(-U,S,T\). The
condition \(fg=f^*g^*\) is
\[
 (U-W)(1+V)(1-U-US(1+T))
   =(U+T)(1+S)(1+W+WV(1+U)).
\]
First suppose \(V=S\). Cancelling \(1+V\) leaves
\[
 U^2+W+T+WT+V(U^2+U^2W+U^2T+WT)=0.
\]
The lowest order among \(U^2,W,T\) forces an
opposite pair. The choice \(T=-W\) gives
\((U^2-W^2)(1+V)=0\), impossible. Thus one outer
gap equals \(-U^2\).

For \(V\ne S\), arrange \(s\le d\). On subtracting
the right side the possible lowest terms are
\(UV,-US,-U^2,-W,-T\). Terms omitted from this
list all have strictly higher order than the
minimum. Neither s nor d equals r. Also \(t\ne r+s\)
and \(k\ne r+d\). A tie of UV and US alone would
force \(V=S\), and a triple tie of W,T and \(U^2\)
is impossible. A tie forcing \(T=-W\) reduces to
\[
             (V-S)(1-UW)=(U+W)(1+V)(1+S).
\]
The left side has order s and the right side r,
again impossible. A tie with \(U^2\) gives the
desired outer gap. The remaining possibility is
\(T=UV\). Cancelling \(1+V\) then gives
\[
 -U(U+S+US+U^2VS)=W(1+UV+U^2V+UVS).
\]
For \(d<r\) this forces \(W=-US\) and hence
\(-U^2(1+S)(1-VS)=0\). For \(d>r\) it forces
\(W=-U^2\), as required.

After swapping if necessary take \(W=-U^2\).
Then
\[
 f=(1+U)(1+UV-U^2V),\qquad
 f^*=(1+U)(1-U-U^2V).
\]
Use \(J=1-U-U^2V\). In \(gJ^*-g^*J=0\) the
possible lowest terms are \(-US,-T,UV\).
Since \(k\ne r+d\), either \(S=V\) or \(T=UV\).
In the former case substitution gives \(T=-U^2V\).
In the latter the previous cancellation with
\(W=-U^2\) leaves \(-U(1+U)(S-U^2V)=0\).
These give A paired with B or C on replacing U
by its negative in the table. Direct multiplication
of the displayed factorizations verifies sufficiency.

## From ratios to independent comparison symbols

The [conjugate reversal argument](gfn_additive_prefix.md#why-reversal-gives-a-complete-test-for-three-terms)
extends to these four-term polynomials. Swapping
any irreducible factor with its unnormalized conjugate
reversal preserves the six nonzero positive
autocorrelation lags under every embedding. Fewer
than four terms cannot supply six lags. The total
mean square energy is four, forcing exactly four
terms, with all coefficients roots of unity.
Each positive difference occurs once.

The largest lag gives the diameter D. The next
largest is \(D-r\) after orientation, so r is
known. Removing \(D,D-r,r\) leaves \(s,t,r+s\)
with sum \(D+s\), determining both s and t.
The coefficients then follow from the correlations
against the constant term after normalization.
Only f and its star are possible. By the irreducible
factor argument each has precisely one non-self-star
irreducible of multiplicity one. Consequently the
table accounts for all shared pairs of those factors
with another such four-term form or a trinomial.
Every remaining distinct four-term form contributes
its own independent pair to the polynomial square
test. A representative of a shared class suffices.

For \(j\) trinomials and \(k\) four-term observations
retained across both families, the
[cyclic lifting lemma](gfn_additive_prefix.md#lifting-a-cyclic-square)
uses \(h=81^j256^k\). At maximum degree
\(M/2^\Delta\) it suffices that
\[
 129+\log_2(j+k)+2j\log_2 81+16k<\Delta.
\]
Under this bound choose at most one term per
nongeometric class. Their full F-th symbols can be
assigned arbitrarily together after granting the
old real and binomial data at the marked comparison
primes. Any separately granted three-term observations
must be counted in this bound as well.

## Arbitrarily long sums on a common sequence

There is a shorter proof for many power checkpoints.
Take a single fixed sequence of positive exponents
with \(e_{i+1}>3e_i\). Use any subset of at least
two positive exponents, with constant one and
arbitrary dyadic phases. All **distinct** such
polynomials have their own non-self-star factor
pair, regardless of length.

To see this let l be the term count including one,
q the largest exponent and p the second largest.
The distances among the lower points are at most p,
whereas those to q are at least \(q-p>2p\) and
all different. By induction all positive differences
are distinct. After swapping a factor the
\(\binom l2\) nonzero lags and total energy l again
force exactly l terms with unit coefficients.
Any support with these distances and endpoints
0 and q must be contained in \([0,p]\cup[q-p,q]\).
Distances between the clusters exceed p since
\(q>3p\). If the first cluster has b points, then
\(b(l-b)=l-1\), so one cluster is a singleton.
Orient it at q. Its distances recover all other
points. The lag coefficients recover the phases.
The factor argument above applies without change.

To distinguish ratios use the series of \(f/f^*\).
Below \(q-p\) the series equals the lower part of
f. At \(q-p\) its coefficient is minus the ratio
of the top phase to the preceding one. A form
with larger top exponent has its denominator's
first nonconstant term beyond q, and the shared
sequence has no vertex at \(q-p\). Thus equality
requires the same top exponent. All lower powers
and phases can then be read below \(2q/3\), and
the coefficient at \(q-p\) recovers the top phase.
For inverse equality the two smallest positive
exponents must agree, say x, and their phases
must be opposite. At \(2x\) the product of the two
ratios then has a nonzero coefficient from those
first terms alone. No second power or denominator
correction can occur that early. This contradicts
a product of one.

In particular taking every other binary prefix of
a positive exponent gives the required separation,
since appending two bits at least quadruples it.
For a list of r different sums with lengths \(l_i\)
use \(h=\prod_i l_i^4\) in the lift. This gives
the joint sufficient condition
\[
        129+\log_2 r+8\sum_i\log_2 l_i<\Delta .
\]
There is no parity restriction. The common sequence
condition is important when comparing sums across
different supports.

| Last stage | Slack bits \(\Delta\) | Four terms | Up to \(2^{22}\) terms per sum |
| ---: | ---: | ---: | ---: |
| 1 | 170,290,518 | 10,643,147 | 967,558 |
| 2 | 89,339,563 | 5,583,713 | 507,610 |
| 3 | 8,388,608 | 524,278 | 47,661 |
| 4 | 4,194,316 | 262,135 | 23,830 |

The four-term column applies also to the six-distance
case after reduction. The last column is restricted to
the common separated sequence. The slack bits use
the [physical checkpoint schedule](gfn_additive_prefix.md#physical-consequence).
These are sufficient counts for a comparison model
where the base is rescaled. No conclusion on the
distribution with the base fixed at three follows.

## Exact replay and decision

The [census](gfn_four_ratios.py) divides f by its
polynomial gcd with the reversal and normalizes the
constant to one. The denominator is the star of
the reduced numerator. A separate implementation
uses bit polynomials and Euclidean division over the
binary field. The symbolic lowest-order branches
above give the support subspaces directly. The
replay compares the resulting **sets** of signed
and binary pairs, their orientations and the
individual rows having a three-term representative
against independent gcd computations. All matched,
including specializations where multiple exponents
in the cross products coincide.

| Field and cap | Rows | Three-term rows | Direct pairs | Inverse pairs |
| --- | ---: | ---: | ---: | ---: |
| Signed 41 | 36,504 | 1,792 | 336 | 772 |
| Signed 61 | 129,960 | 4,184 | 800 | 1,852 |
| Binary 41 | 4,563 | 445 | 84 | 193 |
| Binary 61 | 16,245 | 1,041 | 200 | 463 |

In the signed census through 61, 2,988 rows
participated in collisions, in 336 classes of size
two and 772 of size three. The extension beyond
the pilot added 464 direct and 1,080 inverse pairs,
including cross-boundary pairs. Every one already
had a three-term representative. The repeated
rows are a subset of the four-term rows with
three-term representatives.

For the two separated sequences the replay found
232 and 72 distinct classes, with counts by
increasing length of (40,80,80,32) and (24,32,16).
Each reduced numerator had one irreducible factor
of multiplicity one over the rationals. The unspaced
control \(1+X-X^3,\ 1-X-X^5\) did collide after
reversal. Integer bit lengths verify the table
including the first excluded count in each cell.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_four_ratios.py
~~~

The initial separated replay used 2.31 CPU / 2.45 wall
seconds on one low-priority M4 thread. The first three runs
combined took 5.82 CPU / 6.12 wall seconds, peak RSS
41,664,512 bytes. The independent pilot was charged
in the [three-term study](gfn_additive_prefix.md).
The prime-researcher direct and inverse proofs
required no additional numerical runs.

These reductions eliminate duplicate mathematical
observations. They save no work on the existing
campaign, which relies on the ordinary sieve and
order proof. Retain the
[conditional 50% budgets](gfn_order_remainders.md),
including the full screening, proof, retry, recovery,
independent replay and audit costs. Credited saving
0%, speedup 1.0000×. No target labels, GPU or cloud
work. The next test is to use consecutive prefixes
where a new exponent is exactly twice its predecessor
or one larger. Repeated differences and reciprocal
factors can then occur. Before any ranking experiment,
test which identities remain after removing geometric
sums and products with the known binomials.

### Follow-up to the separation test

Try replacing the strict factor three by a strict
factor two. An alternative orientation preserves
the distances to the endpoints in pairs, but moving
two interior points to opposite sides strictly
increases their mutual distance. Check the series
argument separately when the third exponent is
at most three times the first positive exponent.
Verify all signed sums on (1,3,7,15,31,63),
(2,5,11,23,47) and (2,6,13,27,55) before extending
the conclusion. Use the same single-factor and unique
ratio tests. Preserve an explicit failure at equality.

### Consecutive positive prefixes

A sum whose first exponent is itself positive can
be normalized at that exponent. This raises the
successive ratios of the remaining differences
strictly above two even when every original step
is a doubling. Test whether sums with different
first exponents can share a reduced ratio. Freeze
two sequences (1,2,4,8,16,32,64) and
(1,2,5,10,21,42,85). Take every subset of at least
three powers with first coefficient one, other
signs arbitrary. Subtract the first exponent of
each subset before comparing. Require a single
irreducible of multiplicity one per reduced numerator
and no two identical or inverse ratios in each list.

## Strict doubling suffices

**Strengthened result.** The common sequence theorem
holds for \(e_{i+1}>2e_i\). Keep the constant one
and at least two positive powers. The distance
induction still works because \(q-p>p\). There
are exactly \(l-2\) lags strictly between \(q/2\)
and q, namely \(q-x\) for the interior points x.
Every interior point of an alternative support
uses one such lag to an endpoint. A midpoint is
impossible by distinctness. Hence all interior
points arise by independently replacing x by x
or \(q-x\). Their sums of distances to the two
endpoints are fixed. Reflecting just one of x,y
increases their mutual distance from \(|x-y|\)
to \(q-x-y\), strictly larger since \(q>2p\).
The same multiset of distances forces all choices
to agree. An independent proof audit also obtained
this distance-sum argument.

For direct equality read lower powers below \(q/2\).
The coefficient at \(q-p\) is again observable
and \(q-p\) is absent from the entire common
sequence since its last vertex before q is less
than \(q/2\). This proves uniqueness as before.

For inverse equality let the shared first positive
exponent be x. If both forms have three terms, the
[three-term classification](gfn_additive_prefix.md#classifying-the-equal-and-inverse-ratios)
requires tops \(3x,5x\), impossible in the common
sequence. A form with at least four terms has no
denominator correction through \(2x\), since its
penultimate exponent exceeds \(2x\) and the last
gap exceeds that exponent. If both forms are that
long, the product again fails at \(2x\).

In the mixed case the only possible extra term
through \(2x\) is from the trinomial denominator.
It must occur exactly at \(2x\), since an earlier
term after x would have nothing to cancel. Thus its
top is \(3x\). Put \(t=aX^x\). Cancelling the product
at \(2x\) forces \(f=1+t-t^3\). Exactly
\[
                 \frac{f^*}{f}=1-t-\frac{t^4}{f}.
\]
The required partner's second nonconstant series
term has order \(4x\). For any longer form that
term is its second positive exponent, since its
denominator starts after the penultimate exponent.
The common sequence contains \(3x\) and cannot
contain \(4x\). This rules out the final case.

At equality a constant term can matter. On
\(1,2,4\) the sums \(1+X+X^2\) and \(1+X^2+X^4\)
both reduce to ratio one. The three new strict
sequences gave 716, 232 and 232 distinct classes,
all passing the single-factor test.

### All positive powers from an ordinary binary chain

Let \(a_1>0,\ a_{i+1}\ge2a_i\), allowing equality.
Use any sum of at least three different powers
\(X^{a_i}\) with dyadic phase coefficients, considered
up to multiplying the whole sum by a common phase.
This time require the original powers all to have
**positive** exponents, so the original list may
include every successive binary prefix including
actual doubling steps.

For each sum with earliest exponent b, divide by
its first monomial. The later exponents \(a_i-b\)
form a common strict sequence for that b, since
\(a_{i+1}-b\ge2(a_i-b)+b>2(a_i-b)\).
The first nonconstant power in its ratio has order
\(a_j-b\) at the next selected exponent. All positive
differences among the original \(a_i\) are distinct.
Indeed the new differences ending at \(a_i\) are
at least \(a_{i-1}\), whereas every earlier difference
is strictly smaller by positivity. Thus a direct
or inverse match forces the same first two selected
exponents, in particular the same b. The strict
sequence result applies. The removed monomial's
symbol is already prescribed.

Both consecutive-prefix lists gave **1,044 distinct
classes** each, distributed as 140, 280, 336, 224,
64 by lengths three to seven. All reduced numerators
passed the factor test. The same joint lift bound
applies to the entire positive-prefix stream. For
example it allows any 23,830 such observations of
at most \(2^{22}\) terms each through the fourth
stage. With as many as \(2^{29}\) terms per observation,
covering the entire physical stream, it allows
18,078 observations since
\(129+\log_2 r+232r<4194316\) up to that r.

The final expanded replay used 2.97 CPU / 3.01 wall
seconds. Including both follow-ups the five runs
used **11.24 CPU / 12.00 wall seconds** in total,
peak RSS 42,205,184 bytes. The forecast is unchanged.
A remaining case is the extra literal constant one
beside a chain that permits exact doublings. Classify
the repeated distances involving zero and test the
residual ratios after geometric reductions.
