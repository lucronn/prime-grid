# Can a favorable start make the complete rectangle cheap?

## Protocol before the small checks · December 21, 2026

The [fixed rectangle floor](gfn_theta_line_circle_floor.md)
is in expectation for a width and prime prefix chosen
before the start. Test whether choosing **both after
seeing w**, separately by rank, escapes this price.
Include every integer order between adjacent powers
of two. Keep the complete list, full query and return
charges of the same reader. Require a common floor
above \(2^{109159700}\) on each eligible rank except
on a set of starts of probability below \(2^{-2000000}\).
Count the ranks where a long auxiliary prime prefix
can annul the local unit calculation. Price deliberate
rejection of the remaining typical starts.

For short intervals test the second moment of a
smooth minorant, centered on its zero frequency.
Fix the first 292,992 auxiliary primes. Condition only
on the residue modulo that product, even when a
larger prefix is later chosen. Bound the correlation
of shifts \(h\sqrt d\) and \(l\sqrt e\) by the
second derivative and row and column counts of near
coincidences. Include every exact arithmetic resonance.
Use the mean square of the Fourier sums of the
permitted residues over a **complete** discriminant
period. Retain the cost of using an incomplete subset,
the Fourier tail, noncoprime frequencies, the union
over starts' possible settings and the full-period
regime. Reject on any failed exponent or identity.

On small moduli verify the exact local autocorrelation
by independent counting including zero. Check composite
frequency classes by explicit transforms on mixed
products, including a nonunit candidate as a failure
control. Check near-resonance occupancies on both
axes, exact ties and the row loss if exact ties are
removed. On small ranges test every intermediate order
against the same inner interval, and compare the
shortest and longest lists' returns for several actual
starts. Save a larger range and an additional prime
for transfer. These are deterministic controls with
no fitted density, GPU, cloud or physical candidates.
Aim for one M4 CPU second at low priority.

## Statement

Use the [rectangle supply and rule](gfn_theta_line_circle_rectangle.md#counting-the-conjugate-pairs-directly).
Use the same complete reader as in the
[fixed-parameter lower bound](gfn_theta_line_circle_floor.md#lower-bound-for-the-fixed-protocol).
It generates the compatible residues at occupied
degrees modulo the wheel, queries every retained
degree including empty intervals and tests every
returned integer. It can omit empty groups and
share setup. At every rank it can now choose **any**
integer \(1\le B<\sqrt N\) and any finite consecutive
auxiliary prime prefix of length q, after seeing
the entire panel.

For every start at least 5,488,608 ranks are coprime
to the first \(q_1=2900000\) auxiliary primes. Each
prime can divide at most one rank by pairwise
coprimality. Call those coprime ranks eligible here.
Every prime rank is eligible since even iterating
Bertrand's bound \(q_1\) times from \(Y=2^{25}\)
gives a number smaller than any rank.

* For every start and every eligible rank this reader
  requires more than \(2^{94742041}\) indexed items.
* Except on a set of uniform starts with probability
  below \(2^{-2000000}\), **simultaneously** at all
  eligible ranks and settings the charge exceeds
  \(2^{109159700}\) items at each such rank.

The second bound will use a second moment over the
actual starts. Both concern the stated traversal.
One eligible rank suffices to charge the full reader.
Shared items cannot be added across ranks without
a separate disjointness proof.

## Deterministic reductions

Write \(C=2^b\le B<2C,\ D=C^2,\ b_0=54579899\),
\(b_1=28000000\). For \(b\le b_0\) take the set
\(\mathcal D\) of distinct \(d=2a^2-c^2\) from
coprime \(1\le c\le a\le C/2\), taking just one at
\(C=1\). The [multiplicity and divisor-square bound](gfn_theta_line_circle_floor.md#degrees-that-survive-every-inert-prime-cutoff)
gives \(|\mathcal D|>D2^{-91}\). All are at most
D and pass the four low classes and every inert
prime cutoff. For \(b\ge b_0\) the set at \(b_0\)
alone therefore costs more than \(2^{109159707}\)
queries, even if some intervals are empty.

For \(b<b_0\), every projected interval at a degree
\(d\in\mathcal D\) contains the same inner segment
for **every** order in the bin,
\[
 \left[\sqrt{dN/2},\sqrt{dN/2}+\ell\right],
 \qquad \ell=2^{166096395-3b}.
\]
Indeed \(\ell<\sqrt N/(64B^3)\), so the
[rectangle endpoint argument](gfn_theta_line_circle_floor.md#a-common-subinterval-for-every-degree)
applies with the full B. This costs three bits of
length relative to the isolated dyadic order.

At any prefix through \(q_1\), let \(M=PQ\) be
the modulus, \(t=\log_2 M,\ K=2063687+q\).
For an eligible rank each represented degree has
at least \(M2^{-K-12}\) compatible residues, by
the [local count and lifting argument](gfn_theta_line_circle_floor.md#occupied-rows-and-mandatory-lists).
Even a longer prefix must represent all these pairs
by projection. At most \(1+D/M\) degrees share a
residue. Thus the number of required pairs for a
reader using that prefix or a longer one exceeds
\[
                   2^{\min(2b,t)+t-K-104}.                 \tag{1}
\]
The unit condition is deterministic on the eligible
ranks. There is no probability loss here.

If \(q\ge q_1\), one degree at \(q_1\) already
costs more than \(2^{115939217}\) records. For
\(q<q_1,\ b<b_1\), either \(\ell\ge M\), giving
at least \(\ell/(2M)\) returns per listed residue,
or \(t>\log_2\ell>2b\), giving the list bound (1).
Both cost more than \(2^{133132604}\) items.
For \(b_1\le b<b_0\), using only the prefix P
in (1) gives the all-start floor
\(2^{2\cdot48402916-2063687-104}=2^{94742041}\).

For a sharper result take \(q_*=292992\) and denote
this fixed prefix by Q throughout the rest of the
argument. We have \(55758314<t<55852000\) by the
[block product calculation](gfn_theta_line_circle_floor.py).
For \(b\ge b_1,\ q\ge q_*\), equation (1) exceeds
\(2^{109159845}\). At every **shorter** prefix the
returned u in the inner interval include every
return passing the \(q_*\) test, with the same
d and N. We need one simultaneous lower bound
for those returns. Complete periods already give
the claim when \(\ell\ge M\).

## A second moment for the short intervals

Fix a rank and condition only on w modulo Q. Work
on classes with N a unit modulo M. No conditioning on
the larger \(q_1\) prefix is needed. Put \(e(x)=e^{2\pi i x}\)
and \(A_d(h)=\sum_u e(hu/M)\) over the compatible
residues \(u\bmod M\), so \(A_d(0)\) is their count.
For \(a=\ell/M<1\), use the
[translated convolution of 256 intervals](gfn_theta_line_circle_floor.md#short-intervals-with-a-fixed-auxiliary-class)
supported inside the arc of length a for each
allowed residue. Its mean is \(a/256\). Sum the
minorants over all residues and all \(d\in\mathcal D\).
Divide by \(a/256\), obtaining zero-frequency mass
\[
       S=\sum_{d\in\mathcal D} A_d(0)>DM2^{-K-103}.
\]
Since \(a>2^{-53500000}\), the omitted Fourier tail
beyond \(H_*=2^{54000000}\) has magnitude at most
\(S(2H_*/255)(256/(aH_*))^{256}<2^{-10000000}S\)
at every start. The remaining nonconstant term is
of the form
\[
 Z(j)=\sum_{0<|h|\le H_*} c_h
        \sum_{d\in\mathcal D} A_d(h)
          e\left(-h\sqrt{dN(j)/2}/M\right),\quad |c_h|\le1 ,
\]
where j runs over the conditioned step-\(6Q\)
progression. The common inner length keeps the
translation coefficient independent of d.

### Mean square of the residue sums

Let \(R_h^2=M^{-1}\sum_{d\bmod M}|A_d(h)|^2\).
At a prime p of M, write \(s_p=(p+1)/2\) and
let R indicate a square residue including zero.
The cyclic correlation summed over d is
\[
 C_p(x)=\sum_{d,u\bmod p}
 R(2u^2-dN) R(2(u+x)^2-dN)
 =
 \begin{cases}
   p s_p & x=0,\\
   s_p^2 & x\ne0 .
 \end{cases}
\]
At nonzero x the difference of the arguments
determines u and then the first argument determines
d. Taking the finite Fourier transform gives
\(p s_p-s_p^2=(p^2-1)/4\) at nonzero frequencies.
At frequency zero the mean square is at most
\(p^2\) after division by p. CRT changes each
local frequency by a unit. Hence, for \(g=(h,M)\),
\[
 R_h^2\le M4^{-K}g4^{\omega(g)},\qquad
 \sum_{0<|h|\le H_*} R_h
 \le 2H_*\sqrt M\,2^{-K}\prod_{p\mid M}(1+2/\sqrt p)
 <2H_*\sqrt M\,2^{-K+10000}.
\]
For the sum, dominate \(\sqrt g\,2^{\omega(g)}\)
by its divisor sum and count multiples. The natural
log of the product is at most \(4\sqrt K\) using
\(p_j\ge j\), and \(\sqrt K<1536\).
Over any subset of \(1,\ldots,D\) the squared norm
of the h-th amplitude is at most \(2D R_h^2\)
because \(D>M\). This estimate does not require
the represented degrees to be equidistributed.

### Correlated shifts, including exact ties

In the expansion of \(\mathbb E|Z|^2\) fix nonzero
h and l and put \(r=|h\sqrt d-l\sqrt f|/C\)
for \(d,f\in\mathcal D\). The joint phase is a
single multiple of \(\sqrt{N(j)/2}/M\). For \(r>0\)
its minimum absolute second derivative \(\lambda\)
is bounded by
\[
 2^{-225886340}Q C r<\lambda<2^{-163850000}\,2H_* .
\]
This follows from \(9k_i^2\,2^{224000000}M/N^{3/2}\)
times \(Cr/\sqrt2\) and the same bounds on N and
its relative variation. The conditional length is
\(J>2^{171699999}/Q\). Using \(b\ge b_1\) and
\(\log_2 Q<7448750\), the
[monotone derivative estimate](gfn_theta_line_circle_unit.md#counting-short-intervals-over-the-actual-starts)
bounds the normalized exponential sum in magnitude by
\[
      2^{-54900000}+\min(1,2^{-68000000}/\sqrt r).
\]
At \(r=0\) use one for the second term. Exact ties
can occur even for distinct frequencies.

In each row, the signed values \(l\sqrt f/C\)
are spaced by at least \(1/(2D)\), and the column
statement follows with h. On each side of the
target charge the nearest value by one. The j-th
further neighbor has distance at least \(j/(2D)\).
Thus each row and column sum of the last displayed
majorant is at most
\[
 D2^{-54900000}+2+6D2^{-68000000}
 <D2^{-54899999}.
\]
Here \(D\ge2^{56000000}\). By Cauchy–Schwarz with
this nonnegative matrix as weight, its bilinear
form is bounded by the maximum row or column sum
times the two Euclidean norms. The fixed frequency
pair costs at most \(2^{-54899998}D^2R_h R_l\).
Consequently
\[
 \frac{\mathbb E|Z|^2}{S^2}<
 2^{-54899998+2(54000000+1+10000)+206-55758314}
 =2^{-2638104}.
\]

### Uniformizing the bound

The conditional probability of \(|Z|>S/4\) is
below \(16\cdot2^{-2638104}\). Outside this event
the minorant counts at least \(aS/512\) returns,
which exceeds
\[
  2^{166096395-b-K-91-12-9}\ge 2^{109159705}.
\]
Average over the unit classes with their actual
frequencies. This bounds the joint event of a unit
rank at \(q_*\) and failure. Every eligible rank is
such a unit. Union over \(2^{23}\) ranks and fewer
than \(2^{26}\) integer b values. The same inner
segment covers every order in a bin and every shorter
prefix. This proves both claims without assuming
independence across ranks, intervals, primes or settings.

Even with a free test for an exceptionally cheap
start, \(2^{1999999}\) draws from the uniform start
law give probability below one half of encountering
one by the union bound. The weaker all-start result
also applies to intentionally constructed starts in
the same supply. The estimates concern the cost of
reading the bitmap, independently of how often a
prime exists there.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_rectangle_adaptive.py
~~~

The [checker](gfn_theta_line_circle_rectangle_adaptive.py)
verified 465 exact local shifts and 334 composite
frequency values. All 167 singular controls changed
the unit formula. There were 12,300 row and column
checks, 274 ties including 69 with different frequency
magnitudes, and 21 grids requiring the extra nearest
point. At 24,723 intermediate-order checks, the
common segment fit at both endpoints. The direct
and successive filters agreed on 10,561 returns,
45,148 removals and 839 empty ranges. A separate
bitset check reproduced 3,190 local coefficients,
with failures on all nine singular primes. Independent
row and column tests covered 240 matrices, 349,440
pairs and 190 resonances. These controls check the
arithmetic. The probability bound is analytical.

Single low-priority M4 run .32 CPU / .47 wall seconds,
peak 23,592,960 bytes. Independent controls .20 CPU /
.25 elapsed, peak 16,220,160 bytes. No GPU, cloud
or production verdicts. Retire tuning the complete
rectangle. Keep the [same campaign and proof cost](gfn_theta_line_circle_rectangle.md#controls-and-campaign-price),
0% measured time saving, 1.0000×. Next test skipping
most degrees in a deliberately incomplete reader,
charging the probability that it ever presents a
genuine prime for proof.
