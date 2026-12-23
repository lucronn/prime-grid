# Triangular masks on the actual sieved population

## Protocol · 2026-12-19

Use the [Euler-power identity](quadratic_line_radius_strip_other_forms.md)
over the binary field. Put \(E=\prod_{j\ge1}(1+q^j)\),
\(F=E^{13}\) and \(T_v=v(v+1)/2\). A complete query
of \(F_{r-T_v}\) over every \(v\ge0\) with \(T_v\le r\)
collapses to a unary test by the triangular series \(E^3\).
Can sums of such queries express the actual narrow
windows, or any of their adaptive subqueries?

* Permit all shifts \(0\le r\le X/24\), arbitrary XOR,
  all changes outside the TF24 progression for free, and
  individual corrections inside. On that progression demand
  equality as masks. For a query meeting an interior target,
  bound the number of other terms of that query which are
  also genuine sieved labels. Check how many such terms a
  second translate can cancel. Use congruences on **both**
  triangular indices, including nonunits, and a weighted
  distance bound for overlaps. Reject a direct mask
  decomposition if it requires more corrections than
  reading the targets individually.
* Test direct multiplication and the collapsed answer
  through degree 8,191. On complete toy populations at
  \(a=5,7\), wheels 7 and 35 respectively, test all label
  positions with odd triangular parameters from 1 through
  39 where the query fits. Rebuild every projected mask
  from an independent congruence calculation. Include
  distant same-residue parameters, singular parameters,
  arbitrary cancellations, the actual marker values and
  the effect of discarding labels outside the population.
  At separate small odd moduli 9, 15, 21 and 45 check the
  pair-distance lemma, including collisions that require
  the loss from a shared gcd. Validate the shortening
  bound on all binary words of length through eight with
  positive integer weights. No large integer searches or
  target powers. Use one local low-priority thread.

After the first replay, strengthen the free changes to include
all progression entries with a prime divisor through
\(2^{80000}\). Bound the survivors of a single translate
using only ordinary divisibility information. Test the
69th-order Bonferroni lower sum and the omitted degree 70
on all hit counts up to 140. Check the endpoint calculations
by rational arithmetic. Preserve the same inside-population
equality requirement at every remaining position.

## A complete answer by one square test

For \(N=24s+13\) let \(F_s=[q^s]E^{13}\) over
\(\mathbb F_2\), zero for negative \(s\). These are the
[ordinary prime marks](quadratic_line_radius_strip_other_forms.md)
on the whole population. Jacobi's triangular identity and
Euler's pentagonal identity give
\[
 \bigoplus_{v\ge0} F_{r-T_v}
 =[q^r] E^{13}E^3=[q^r]E(q^{16})
 = [16\mid r]\,[24(r/16)+1\text{ is a square}].
\]
Indeed a square congruent to one modulo 24 has an integer
square root congruent to one or minus one modulo six.
This gives a complete parity with one small-constant
division and a single integer square-root test, even for a
target-sized index. The question is how to isolate the
requested labels.

Let \(X=3^{209590328}\), \(m=8W^2\), with \(W\) and
the unit residue \(C\) as in the [square-step plan](quadratic_line_radius_strip_square_budget.md).
A query means its binary incidence vector on indices,
with \(0\le r\le X/24\). Grant arbitrary changes outside
\[
 \mathcal P=\{s:X/2<24s+13<X,\quad24s+13=C\bmod m\}
\]
and on every label divisible by a prime through \(2^{80000}\).
These changes are a relaxation for proving a lower bound.
The actual cheap answer includes every omitted term.
Also allow individual inside corrections, each at one unit
of cost. We require equality on all remaining positions
as a mask. Extra relations between the actual values of
\(F\) are a possible way beyond this model.

**Claim.** For any target of at most \(2^{23}\) positions
in the remaining set, all with
\(24s+13>X/2+X/2^{128}\), each targeted position needs
its own repair in any representation of total cost at most
\(2^{3000000}\). Singleton access therefore attains the
minimum. The bound is uniform over overlaps, signs in the
underlying norm and all choices of starts. The low edge
excluded here has probability below \(2^{-102}\) over
the planned slots by the uniform marginal bounds on
either schedule.

## Many other surviving labels on one translate

Cancel repeated queries. Suppose a surviving query touches
a target. Put \(u=2v+1\) and \(g=\gcd(u,W)\). Its label is
\(24r+16-3u^2\). Take
\[
  u'=u+2W^2 k/g,\qquad k\ge0,\qquad
  2W^2 k/g\le\sqrt X/2^{132}.
\]
Then \(u'^2=u^2\bmod8W^2\), since
\(k(u/g)+k^2(W/g)^2\) is even. Also \(u<\sqrt X\).
The label decreases by less than \(X/2^{128}\).
Every resulting position belongs to \(\mathcal P\).
The number \(M\) of consecutive \(k\)'s satisfies
\[
 M> 2^{166096405-132-1-2\cdot80043733}g
    =2^{6008806}g .
\]
No square-root existence conjecture is involved.

Even the extra free sieve leaves more than \(M/2^{26}\)
positions. For \(Y=2^{24}<p\le Z=2^{80000}\) the
quadratic in \(k\) excludes at most two residues, since
the step is a unit at \(p\). Write \(\nu_p\) for that
number and \(V(z)=\prod_{p\le z}(1-1/p)^{-1}\).
The [Rosser–Schoenfeld bounds](https://doi.org/10.1215/ijm/1255631807)
give \(V(Z)/V(Y)<4000\), so
\(\sum\nu_p/p<2\log4000<17\). The complete surviving
fraction exceeds
\[
 4000^{-2}\prod_{p>Y}(1-1/(p-1)^2)
 \ge 4000^{-2}(1-1/(Y-1))>2^{-25}.
\]
Use the odd Bonferroni sum through degree 69.
The complete-density loss is at most
\(17^{70}/70!<2^{-46}\). CRT endpoint losses are at most
\(70(2Z)^{69}<2^{-120}M\) slots. These bounds charge
all light and repeated-index cases without running that
sieve.

## Intersection of two translated masks

Write \(w=\omega(W)=1077870\). A different query \(r'\)
hitting one of the positions above supplies an odd \(v'>0\)
with \(u'^2-v'^2=8(r-r')\). In particular \(v'^2\) is
fixed modulo \(W^2\). Relative to a first solution, the
product of sum and difference is divisible by \(p^{2e}\)
for \(p^e\Vert W\). One factor is divisible by \(p^e\).
Thus \(v'\) has at most \(2^w\) possible classes modulo
\(W\), even at singular roots.

In one such class put
\(d=|u'-v'|,\ f=u'+v'\). These have fixed residues modulo
\(W\) and \(df=A=8|r-r'|<2^{332192812}\). The sign of
the difference is fixed and each pair determines \(u'\).
Group the \(d\)'s by dyadic length. For two different
members of a bin write
\[
 d_1=tD_1,\ d_2=tD_2,\quad
 f_1=lD_2,\ f_2=lD_1,\quad (D_1,D_2)=1,\ D_1>D_2 .
\]
Since \(W\mid t(D_1-D_2), l(D_1-D_2)\) and
\(\gcd(W,t,l)\mid\gcd(W,u')=g\), we have
\(D_1-D_2\ge W/g\). In a single bin \(D_1<2D_2\),
so \(D_2>W/g,\ D_1>2W/g\). This last strict inequality
also handles \(g=W\). A prime-researcher independently
verified the reduction and this sharpened distance.

Encode a divisor by its exponent at each prime of \(A\),
using a prefix of ones in the available multiplicity, with
bit weight \(\log_2p\) per occurrence. The total weight is
\(\log_2 A\), and two such words have weighted distance
\(\log_2(D_1D_2)>\delta=2\log_2(W/g)+1\).
First fix all valuations at primes through \(2^{14}\),
costing at most \(29\cdot2^{14}\) bits since every exponent
is below \(2^{29}\). Fix additional occurrence bits at larger
primes until the remaining weight is at most \(2\delta-1\).
This needs at most
\[
  1166384+(2/7)\log_2g
\]
additional bits, by \(\log_2W>78965863\) and at least
14 weight per bit. These are counts of possible patterns.
The argument never needs to compute the words at production.

If \(b\) words remain together, each bit separates at most
\(b^2/4\) unordered pairs. Therefore
\(\delta b(b-1)/2\le (2\delta-1)b^2/4\), giving
\(b\le2\delta<2^{29}\). Including fewer than \(2^{29}\)
bins and the classes of \(v'\), the total overlap on our
chosen subset is less than
\[
             2^{2720000}g^{2/7}.
\]
With at most \(2^{3000000}\) queries or repairs, even
their union plus all \(2^{23}\) target positions cannot
account for the \(>2^{6008780}g\) surviving positions
of the original query. At least one untargeted incidence
would remain. Thus none of the translates in such an
exact representation can hit a target. This proves the
claim, including arbitrary XOR cancellations.

## Results

The [replay](quadratic_line_radius_strip_triangles.py)
multiplied the Euler series through 8,192 terms. It found
2,586 ones before the triangular convolution and 37
after it, with every collapsed answer matching the square
test. Both calculations agreed on all 720 projected
queries including 378 singular incidences. Clipping to
the population changed 141 actual bits. Among the small
projections 711 contained just one in-range label, the
opposite of the production-size supply bound. All 8,192
subset masks on the selected rows agreed with direct
XOR, including 4,094 nonempty cancellations.

There were 17 planted distance examples, 13 requiring
the gcd loss, 107,352 root comparisons, 252 weighted
suffix tests and 141 checks on the Bonferroni remainder.
The M4 passes used 1.11 and 1.31 CPU seconds, 1.52 and
1.90 wall seconds with at most 63,160,320 bytes RSS.
The second included the stronger sieve. No target powers
or search were run.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_triangles.py
~~~

The identity prices a full translated sum. To use the
[23-answer budget](quadratic_line_radius_strip_square_budget.md)
the missing operation is acquisition of the **restricted**
coefficient. A reciprocal series, a different dilation or
an identity exploiting the actual values could be cheaper
than cancelling complete incidence vectors.
