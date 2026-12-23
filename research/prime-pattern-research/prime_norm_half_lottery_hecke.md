# Hecke operations on the whole ordinary stride

## Protocol · 2026-12-20

Use the [one-row register](prime_norm_half_lottery_window.md)
with \(7,900,000\) slots and its first scalar coefficient.
Test whether applying ordinary Hecke operators before a
lower-step section, then combining sections with shifts,
dilations and rational masks, computes the target section.
Look for an exact reduction in the common-divisor case.
For a refined progression at step \(S/R\), also determine
the minimum order of a rational filter that implements
the first scalar on an arbitrary tape. Test small masks
before interpreting the formal identities on real labels.

* Write \(X_1=qE(q^{24}),\ O=X_1^7\) over the binary
  field. Predict \(T_nO=[n\text{ square}]O+[q^n]O\cdot X_1\)
  for all \(n\) prime to six. Compare common-divisor sums
  against direct positive norm counts on \(1\le n\le121\)
  and \(1\le j\le240\), then at \(122\le n\le343\)
  and \(241\le j\le360\). Include repeated primes and a
  counterexample to pure dilation. Test common steps
  at five, seven, eleven and 31, including both vanishing
  and nonvanishing square corrections and a repeated
  step prime. Check finite shifted cuts, including a
  residue with an earlier term.
* At the physical binary denominator use unit seeds
  1, 3 and 65. Compare the minimal recurrence orders of
  the stretched words at \(R=1,2,3,4,7,14,47\), including
  the factor 47 shared with the period. Use direct binary
  elimination on short words and a degree calculation on
  the full list. Require a failure of the same-order claim
  for a nonunit seed. Reject each identity on one mismatch.
* On actual equally sieved labels of the finer grid, permit
  arbitrary adaptive individual mark queries given the
  slope residue modulo \(R\) and the independent seed.
  Test whether 3,200,000 probes can achieve scalar error
  below .004, assuming Dirichlet GRH. Replay the lower
  bound with rationals at both support endpoints, including
  the two extreme overlaps with the query list. Check the
  pointwise inequalities on dependent toy tapes and the
  fine-grid moment indexing by two counts with shared
  prime factors and unequal slope classes. This bound
  concerns mark access. A compressed evaluation of a sum
  need not expose its individual marks.

## Results

The Hecke orbit has just two generators. A prime common
to origin and stride gives an exact lower-step formula
with one unary square correction. Every draw capable of
containing a prime has **coprime origin and stride**.
On those draws no finite rational combination of the
lower-step sections specified below gives the whole
ordinary section, even allowing dilations, shifts and
arbitrary Hecke indices. This concerns identities of
series, with no timing assumption.

On a finer grid of step \(S/R\), the direct filter for
the first bit has minimum denominator degree **\(69R\)**
on an arbitrary coefficient tape. On actual equally
sieved labels, an adaptive reader restricted to 3,200,000
individual ordinary marks has first-bit error above
**.00467782** under the stated input disclosure and
Dirichlet GRH. The two bounds have different hypotheses.

## A two-dimensional Hecke orbit

Write \(X_1=qE(q^{24}),\ O=X_1^7\) with
\(E(q)=\prod_{j\ge1}(1+q^j)\) over \(\mathbb F_2\).
Let \(x(n),f(n)\) be the respective coefficients.
Euler's identity gives \(x(n)=1\) precisely on squares
of integers coprime to six. The
[ordinary norm formula](quadratic_line_radius_strip_riesel.md)
gives \(f(n)=1\) precisely at
\[
       n=pw^2,\qquad p\equiv7\pmod{24}\text{ prime},
       \quad (w,6)=1,\quad v_p(w)\text{ even}.
\]
In particular \(f(n)\) counts positive representations
by \(4a^2+3b^2\) modulo two at \(n=7\bmod24\) and
vanishes in all other residue classes.

For \((n,6)=1\) use the [binary Hecke convention](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md)
\[
 [q^j]T_n H=\sum_{d\mid(n,j)}[q^{nj/d^2}]H .
\]
Write \(U_p\) for extraction at multiples of \(p\)
and \(V_pH=H(q^p)\). Then for \(p>3\) prime,
\[
 T_p=U_p+V_p,\qquad T_pX_1=0,\qquad
 T_p O=[p=7\bmod24]X_1 .                                    \tag{1}
\]
Indeed write \(j=p^e b,\ p\nmid b\). For odd \(e\)
the two indices in \(T_p O\) have even powers of \(p\)
and the same status, since the distinguished prime would
have to divide \(b\). For positive even \(e\) the two
odd exponents \(e+1,e-1\) include exactly one equal to
one modulo four. This leaves precisely a square \(b\)
prime to six when \(p=7\bmod24\). At \(e=0\) the sole
term gives the same criterion. The two square tests in
\(T_p X_1\) always agree, taking the absent term as zero.

On this span \(T_p^2=0\). The divisor sum gives
\(T_{p^{a+1}}=T_pT_{p^a}+T_{p^{a-1}}\) for \(a\ge1\)
and multiplicativity at coprime indices. Thus the
even powers have image operator \(I\) and the odd powers
\(T_{p^{2j+1}}=(j+1)T_p\) on the span. Two prime
operators in succession vanish there. Consequently
\[
 \boxed{\displaystyle
 T_n O=x(n)O+f(n)X_1,\qquad T_n X_1=x(n)X_1 .}                \tag{2}
\]
For example a weighted sum of the Hecke operators at
the actual labels sends \(O\) to the desired weighted
bit times \(X_1\), since the labels are nonsquares.
Constructing this two-by-two matrix still requires
its unknown entry.

### The positive reduction on a shared prime

Write \(F_{A,S}(t)=\sum_{j\ge0} f(A+jS)t^j\) and
\(G_{A,S}\) for the same construction with \(x\).
If \(A=pB,\ S=pT\), the \(V_p\) term in (1) gives
\[
 F_{A,S}=[p=7\bmod24]G_{B,T}+
 \begin{cases}
 t^{j_0}F_{(B+j_0T)/p,T}(t^p),&p\nmid T,\\
 F_{B/p,T/p}(t),&p\mid T,\ p\mid B,\\
 0,&p\mid T,\ p\nmid B .
 \end{cases}                                                \tag{3}
\]
Here \(0\le j_0<p,\ B+j_0T=0\bmod p\). In the first
case a prefix of length \(n\) uses exactly those
\(j_0+pi<n\) with \(i\ge0\). In all cases \(0<A<S\)
keeps every lower origin below its step. Starting a
prefix later requires deleting earlier terms.

In the [physical construction](prime_norm_half_lottery_window.md)
the labels are wheel units, \(S=m\Delta\), and
\(\Delta<2^{k+458}<A\). Any common prime must divide
\(\Delta\) and is smaller than every label. Therefore
all such rows are already composite throughout. The
[common-divisor estimate](prime_norm_prefix_rank.md)
with \(J=K/2^{32}\) bounds the probability of this
case by \(1/2^{25}\) plus the displayed endpoint errors,
below \(3\cdot10^{-8}\). Prime proposals get no credit
from the reduction, even if the gcd test is free.

## Why the coprime section does not descend

Let \(A=7\bmod24,\ 24\mid S,\ (A,S)=1\). For the
register \(e=(A-7)/24,\ g=S/24,\ 0\le e<g\) we have
\[
  \Lambda_{e,g}\left(E(z)^7 H(z^g)\right)
      =F_{A,S}(t) H(t),\qquad
  \Lambda_{e,g}Y=\sum_{j\ge0}[z^{e+gj}]Y\,t^j .
\]
This holds for any power series \(H\). In particular
it moves the entire register recurrence outside the
section. A nonzero rational \(H\) can be cleared in a
formal linear identity.

The section \(F_{A,S}\) lies outside the rational span
of 1 and any finite collection of series
\[
   \sum_{j\ge0}[q^{B_i+T_i j}]\,T_{n_i} O\ t^{d_i j},
   \qquad B_i,T_i,d_i>0,\quad T_i<S,\quad (n_i,6)=1 .         \tag{4}
\]
The same holds with \(X_1\) in (4), or with a finite
composition of the Hecke operators before extraction.
Allow arbitrary rational functions in \(t\), including
monomial shifts, over any extension of the binary field.
In ordinary Euler coordinates \(T_i=24g_i\), so this
includes every smaller positive Euler step \(g_i<g\).
The comparison measures the step **at extraction**.
Taking \(U_R\) after extracting at step \(S/R\)
can plainly restore the full step.

To prove the claim use (2), clear denominators and
collect the target shifts. Select any surviving
\(t^a F_{A,S}\). At output index \(u\), it tests
\(N=A+S(u-a)\). Put \(D=\operatorname{lcm}_i d_i\),
using 1 for an empty list. Choose a class of \(u\bmod D\)
in which \(N\) is a unit modulo \(D\). For primes of \(D\)
dividing \(S\) this is automatic, and at each other
prime only one class is forbidden. On this class every
shift \(t^b\) of (4) is absent or tests the affine form
\(M=B_i+T_i(u-b)/d_i\), integral for sufficiently large
compatible \(u\). If \(M\) were proportional to \(N\),
then
\[
                 S(d_iB_i-T_i b)=T_i(A-Sa),
\]
forcing \(S\mid T_i\), impossible. The other target
shifts are also nonproportional after collecting duplicates.

Now parameterize the chosen class by one integer.
For each remaining term choose a fresh prime two modulo
three, greater than three, avoiding the slopes and the
nonzero determinant with \(N\). Force its test label
to that prime modulo its square. This kills both \(x\)
and \(f\), while \(N\) remains a unit at that prime.
CRT and Dirichlet's theorem supply arbitrarily large
indices with \(N\) prime. Only the selected shift survives,
contradicting the identity. This extends the
[binary section argument](prime_norm_half_lottery_sections.md)
to the whole stride, including mixed odd factors and
zero insertion at unrelated periods. It uses no conjecture
about prime density in a finite interval.

## Exact filter order at a finer step

For the first register bit, the [unit seed](prime_norm_half_lottery_window.md)
gives \(H(t)=B_r(t)/D^*(t)\) with denominator degree
69 and numerator degree below 69. This fraction is
reduced. Indeed \(\ell\) extracting the top bit and
its first 68 shifts observe all 69 state bits by
triangularity. A shorter recurrence would give a
nonzero polynomial \(P\) of degree below 69 with
\(\ell(T^jP(T)r)=0\) for every \(j\ge0\), hence
\(P(T)r=0\) in the register. Since \(r\) is a unit
this contradicts the defining modulus of degree 69.

For \(R\mid g\), set \(T=S/R\). The exact scalar is
\[
       [t^{R(n-1)}]F_{A,T}(t)\,\frac{B_r(t^R)}{D^*(t^R)} .
                                                                  \tag{5}
\]
This uses the series starting at \(A\). If \(A\ge T\)
and the raw section is taken at the least positive
residue \(B\) of \(A\bmod T\), first remove the
\(\lfloor A/T\rfloor\) preceding terms and shift the
remaining series down. The order statement below
already grants that correction.

Substitution \(t\mapsto t^R\) in a polynomial Bézout
identity preserves coprimality, even for even \(R\)
or \(R\) sharing factors with \(2^{23}-1\). Hence
the reduced degree is **exactly \(69R\)**. The same
minimum holds for proper rational filters giving just
(5) on all binary tapes of this finite length. Testing
one set bit at a time fixes the first \(R(n-1)+1\)
coefficients. Subtract a proposed proper fraction of
degree \(d<69R\) and clear denominators, both units at
zero. The numerator has degree below \(69R+d\) and
vanishes through at least \(138R\) coefficients, hence
must be zero. A numerator of unrestricted degree could
instead store the whole finite mask. Stretching keeps
23 denominator terms, so this degree calculation alone
does not require evaluating \(69R\) separate entries.

## Actual marks on a finer progression

Fix \(1\le R\le2^{128}\) independently of the draw,
and any residue \(\rho=\Delta\bmod R\) for which \(S/R\)
is a multiple of 24 and retains every prime of the
wheel. This includes all powers of two in range,
and \(R=2^{23}-1\) when \(R\mid\Delta\).
Grant the reader this residue, the independent seed,
and arbitrary independent coins. It can adaptively
request the ordinary mark at any position
\[
                 A+iS/R,\quad 0\le i\le R(2^{23}-1),
\]
including every position between stored slots. The high input
words influence the decisions only through the replies.
The target is the first scalar bit with no guard terms.
In particular this model permits off-row probes and
unrestricted computation on the transcript.

### The pair bound with slope residue supplied

Use \(k=166096420,\ X=2^{2k},\ K=2^{k+400},\)
\(J=K/2^{32}\) and the original independent anchor and
slope words. With \(\Delta=Rz+\rho\) the slope interval
has length \(J'\ge J/(2R)\). Put \(C_0=m\rho/R\),
integral in the specified class. The test label is
\[
               A_0+iC_0+m(a+iz).
\]
At fixed \(z\) the [ordinary single and cofactor bounds](prime_norm_prefix.md)
apply unchanged since each label remains a wheel unit.
For a pair \(i<j\) freeze \(a+iz\). Fewer than \(2K\)
such indices occur, since \(i(J'-1)<2^{23}J\).
Each leaves a consecutive interval of \(z\) and the
second step is \(m(j-i)\). At a first prime the second
class is reduced. Indeed both labels are wheel units,
their difference is a multiple of \(j-i\), and the
first prime exceeds \(j-i\). The gap \(j-i<2^{151}\)
has at most six distinct prime factors above \(2^{25}\).
The totient correction is at most \((1+2^{-25})^6\).
The second progression step is below \(2^{k-305}\)
and the endpoint error is at most
\(2^{k+30}/J'\le2^{-209}\), within the original slack.

Thus under Dirichlet GRH the following bounds apply
conditionally on every such residue, with \(L=2^{21}\).
The [directed single bounds](prime_norm_split.md)
are \(u=.2811038975/L,\ v=.2811039304/L\), the distinct
prime pair upper is \(c=.0790194197(1+2^{-25})^6/L^2\)
and the false mark upper is \(\epsilon=8.4\cdot10^{-9}/L\).
The pair calculation averages over the remaining
slopes as well as the anchor.

### The all-zero replies

Fix the disclosed data. The target uses a set of
\(3701601\le h\le4198400\) core positions by the
[register weight bound](prime_norm_half_lottery_window.md).
Follow the reader with every mark reply set to zero.
Pad its set of distinct queried positions to
\(b=3200000\) if needed, imposing zeros on the padding
as well. Write \(d\) for its intersection size with
the target, and \(m_1=h+b-d\) for the union size.

For the true prime tape let \(Z\) count primes in the
union and \(W\) those in the unqueried target positions.
The indicator of odd target with all queried positions
zero dominates \(W(2-Z)\), by inspection at \(Z=0,1\)
and nonpositivity thereafter. Even target with the same
zeros dominates \(1-Z\). Passing to the ordinary tape
costs at most \(m_1\epsilon\). Whichever bit the reader
outputs on this path, the error is at least the smaller of
\[
  (h-d)\big[u-(m_1-1)c\big]-m_1\epsilon,\qquad
                       1-m_1(v+\epsilon).
\]
The first is separately concave in \(h,d\), the second
affine. It suffices to check the four corners of the
rectangle, since \(0\le d\le b<3701601\). The smallest
lower bound is **.00467782497** at \(h=4198400,d=0\).
This exceeds the .00019250 lower-bound margin of the
window design if every scalar error is charged as a
lost trial. An error can also occur on a trial that
would already have failed. The estimate gives a scalar
error bound, with no claim about that overlap.

## Controls and cost

Use the [single-thread command](prime_norm_half_mix.md)
with [prime_norm_half_lottery_hecke.py](prime_norm_half_lottery_hecke.py).
The replay compared 18,720 Hecke terms in two disjoint
index ranges, with 22 errors from omitting shared
divisors. It checked 1,246 common-prime terms including
68 unary corrections, and 1,188 shifted cuts. Seventeen
starts had a marked predecessor. The three unit seeds
gave degrees 69, 138, 207, 276, 483, 966 and 3,243.
The nonunit \(2^{23}+33\) instead gave \(46R\).
Direct Hankel ranks agreed through \(R=7\).
The fine-grid check compared 438 pair counts in five
slope classes with 2,814 simultaneous prime hits.
Both pointwise inequalities held on all 16,384 toy
tape and probe combinations.

One low-priority run used .41 M4 CPU seconds, .50 wall
seconds and 51,249,152 bytes peak RSS. No training,
production labels, GPU or cloud computation. The
[window budget](prime_norm_half_lottery_window.md)
still leaves 16,197,196–17,720,330 seconds for acquisition,
decoding, traffic and retries after charging the primary
and independent replay. The [direct estimate](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one M4 thread
and one T4. An implicit finite sum using the full anchor
and slope remains open.
