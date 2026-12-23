# Adaptive bits of the actual shifted labels

## Two unconditional bounds · 2026-12-19

Freeze any grid of the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Only the common anchor is random. Grant arbitrary
computation, previous data independent of that anchor
and adaptive choices of observations across all
\(2^{24}\) slots. Count success as selecting at least
one actual prime, even granting free perfect proof.
The following bounds include carries in the integer
labels, including carries into bits above the anchor.

* If every path leaves some 2,080 consecutive moving
  bit columns completely unread, the probability is
  below **.4161 for five** selections and **.4993 for
  six**. A fixed common gap needs only 2,052 columns.
  This first test permits all the other label bits.
* With scattered observations under either budget
  below, the probability is below **.1393 for five**
  and **.1672 for six**. No gap is required. The
  second test includes adaptive modular information.

| Pathwise budget | Read credits | Maximum odd lcm |
| --- | ---: | ---: |
| More scattered bits | 75,000,000 | \(2^{256}\) |
| More modular information | 50,000,000 | \(2^{32768}\) |

One actual binary digit of one chosen label costs
three credits. At a chosen position the entire column
of \(2^{24}\) labels costs 27 credits. More generally
a simultaneous query on \(s\) chosen labels at one
position costs \(3+\lceil\log_2 s\rceil\). The first
budget therefore allows **25 million** arbitrary
single-bit queries or **2,777,777** full columns.
The positions, labels and query sizes can depend
on all earlier answers. A comparison of a label to
a chosen integer costs two credits. One raw bit of
\(Wa\) costs one. The entire quotient
\(\lfloor Wa/K\rfloor\) is free.

One may request remainders of the anchor or labels
modulo adaptive integers. Charge the lcm of the odd
parts on the actual path. For the dyadic parts charge
one credit per newly exposed low bit of \(Wa\) through
the highest dyadic precision requested, since \(W\)
is odd. Access to the anchor modulo the requested
integer determines the label residues as well.

For both tests the selections can be interleaved
with further observations. Fix the coins and follow
the all-miss path up to the attempt limit. Every
first success belongs to the resulting list. This
grants binary prime or composite feedback. Further
feedback from a failed proof must be accounted for
as additional observations. The budget covers the
entire search on the same draw. The prime bounds
use no independence of labels or prime distribution
hypothesis.

## Exact digit coordinates and a movable gap

Set
\[
 k=166096404,\quad n=k+449=166096853,\quad K=2^n,\qquad
 S=2^{k-2046},\quad m=SW .
\]
The [wheel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
gives \(W<2^{1590}\) odd and
\(m/\varphi(m)<12.59690\). Write
\[
     z=Wa,\qquad N_e=A_0+m(a+h_e)=c+S(z+C_e),
      \qquad 0\le c<S ,
\]
where \(h_e\) is the slot shift and \(C_e\) is
known for every slot. The anchor \(a\) is uniform
in \([0,K)\). The moving columns for the gap test
are positions \(0,\ldots,n-1\) of \(z+C_e\),
counted from the least significant bit, i.e. with
the common \(\log_2 S\) bits removed. Higher columns
may all be inspected.

Fix a gap \([t,t+g)\) and fix all digits of \(z\)
outside it, including the quotient by \(K\).
There are \(W2^{n-g}\) such outside patterns.
As the \(g\)-bit integer varies, every label's
digits below the gap stay fixed. Its whole high
word has at most one transition, the carry across
the upper gap endpoint. The union on all labels
therefore makes at most \(2^{24}+1\) intervals.
Within each, requiring \(W\mid z\) takes a single
progression of gap integers of step \(W\), possibly
empty. This gives an anchor progression of step
\(2^t\) with constant observations.

If the gap depends on the path, choose the first
eligible gap of that transcript. Whenever one anchor
in the component follows such a transcript, every
other anchor in the component follows it too, by
induction on the adaptive queries. Thus components
assigned to different gaps do not overlap. Allowing
all possible gap starts costs a factor below \(2^{28}\).
For fixed \(g=2052\) with a prescribed location,
or \(g=2080\) with an adaptive location, the total
number \(J\) of nonempty progressions satisfies
\[
             J<K\,2^{-437}.
\]

In a component of length \(l\ge2\) a chosen slot
has label step \(m2^t\), with primes in its step
already covered by the wheel. The [interval
Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
on the interval of length \(l m2^t\) ending at the
last label gives at most
\(\min(l,25.1938\,l/\log l)\) primes. Use the
trivial value at \(l=1\). This count bound is
concave, as in the [progression argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md).
Jensen over the components therefore gives at most
\[
          \frac{25.1938}{\log(K/J)}
                 <\frac{25.1938}{437\log 2}
\]
per selection, including the shortest components.
A union over the attempts proves the first result.

## An auxiliary experiment for scattered columns

For analysis sample \(z\) uniformly from \([0,WK)\)
without the wheel restriction. Given its quotient by
\(K\), the low \(n\) bits are independent fair bits.
Simulate odd remainder queries by a separate consistent
uniform residue oracle for \(a\), independent of these
bits. When the running odd lcm grows from \(M\) to
\(M'\), choose uniformly among the \(M'/M\) extensions
of the old residue. This supports noncoprime and
adaptive moduli. Stop a formal path before exceeding
either budget, including on unrealizable answers.

On a terminal path with odd lcm \(M\) and residue
\(a=r\bmod M\), the actual probability measure is
obtained from the auxiliary measure by the weight
\[
                WM\, [\,z=Wr\bmod WM\,].                     \tag{1}
\]
Indeed the probability of those auxiliary residue
answers along the fixed path is \(1/M\), and the
physical anchor distribution restricts \(z\) to
multiples of \(W\) with weight \(W\). The product
\(WM\) also works if \(M\) overlaps \(W\). This
conversion remains true for a refinement of the path
that records the extra digits used in the simulation.

### Carry costs for adaptive queries

For a bit query at position \(j\) of \(z+C_e\),
the value as a function of \(z\bmod 2^{j+1}\)
changes at at most two cuts. If \(j\ge n\), the
top quotient has already been fixed and there are
at most two cuts in the whole remaining interval.
A simultaneous query of \(s\) shifted bits at the
same position has at most \(2s\) cuts. Restrict to
the still possible words on the relevant low digits,
in order. Already revealed digits can only remove
cuts. The still free digits, read most significant
first in this word, bisect it into equiprobable
ordered intervals. After \(l\) new digits at most
\(2s\) of the \(2^l\) prefixes can still straddle
a cut. Exhausting the remaining digits ends the
query immediately.

Consequently the fresh cost is conditionally
stochastically bounded by
\(1+\lceil\log_2 s\rceil+G\), where
\(\Pr(G>h)=2^{-h}\) for nonnegative integer \(h\).
A single threshold needs at most \(G\).
This is a conditional tail bound after *any*
refined history. Each comparison or column query
is charged its deterministic allowance plus two,
the mean of \(G\). The predictor may use the
extra revealed digits too. No simultaneous
independence of different carry events is assumed.

For \(0\le t\le.02\),
\[
   \log\mathbb E\exp(t(G-2))
           =-t-\log(2-e^t)\le2t^2 .
\]
The value and derivative vanish at zero and the
second derivative \(2e^t/(2-e^t)^2\) is below four.
Iterating conditional moment bounds, padding the
run by zero-cost steps, gives
\[
   \Pr_{\rm aux}(\text{fresh bits}>F)
         \le \exp[-t(F-C)+Ct^2]                              \tag{2}
\]
for \(C\) credits, since at most \(C/2\) queries
need the random allowance. For 75 million credits
take \(F=76\) million and \(t=.01\), giving
\(e^{-2500}\). For 50 million take \(F=54\)
million and \(t=.02\), giving \(e^{-60000}\).
Even multiplying by the maximum weight in (1),
respectively \(2^{1846}\) and \(2^{34358}\), both
exceptional probabilities are below \(2^{-1000}\).

## Prime upper bound on the remaining paths

Use the following two parameter sets in table order.
The columns \(c_0,w\) give \(B=2^{c_0},\,Y=2^w\).
Here \(D_0\) bounds the bits of \(WM\).

| \(F\) | \(D_0\) | \(c_0\) | \(w\) | \(\eta\) |
| ---: | ---: | ---: | ---: | ---: |
| 76,000,000 | 1,846 | 16,384 | 1,048,576 | .47 |
| 54,000,000 | 34,358 | 65,536 | 4,194,304 | .37 |

At a refined terminal path the auxiliary distribution
is a binary subcube with at most \(F\) fixed bits.
The selected slot is fixed there. Let \(\mathcal D\)
contain all squarefree \(d\le Y\) whose prime factors
exceed \(B\), including one. With \(c_d\) the Ramanujan
sum over primitive additive characters, put
\[
  G_0=\sum_{d\in\mathcal D}\frac1{\varphi(d)},\qquad
  V(N)=\left(\frac1{G_0}\sum_{d\in\mathcal D}
         \frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2 .
\]
Every prime label exceeds \(Y\), so \(V=1\) on primes
and \(V\ge0\) everywhere. The [square expansion](selector_sieve.md)
gives \(V=1/G_0+\sum_{q>1}\gamma_q c_q\), with
\[
      |\gamma_q|\le G_0^{-1}q^{-1+2/c_0},\qquad
      B<q\le Y^2,\quad (q,2WM)=1.                            \tag{3}
\]
For clarity, use \(c_p^2=(p-1)+(p-2)c_p\).
A retained prime can come from either side or
both, costing at most \(3/(p-1)\). The remaining
common primes contribute a sum at most \(G_0\)
before dividing by \(G_0^2\). The stated power
follows from \(p>2^{c_0}\).

Grouping integers by their radical and removing
the parts supported on primes through \(B\) gives
\[
 G_0\ge\sum_{\substack{m'\le Y\\p\mid m'\Rightarrow p>B}}
       \frac1{m'}\ge\log Y\prod_{p\le B}(1-1/p).
\]
Indeed restoring all small prime powers costs
at most their full reciprocal Euler product. The
[explicit Mertens bound](quadratic_line_radius_strip_square_budget.md)
therefore gives \(1/G_0<1.783c_0/w=1.783/64\).

### Two windows on a leaf

Keep the constant \(1/G_0\) times the **exact**
weight (1). Its sum over good leaves is at most
\(1/G_0\). This avoids requiring the wheel or
the modular observations to be uniform inside
any one leaf. For the nonconstant part, expand
(1) in the \(WM\) additive characters modulo \(WM\).
Each has coefficient of modulus one. For
\(2^{j-1}<q\le2^j\) the resulting frequencies in
\(z\) are
\[
              \frac{a'}q+\frac{h}{WM}\pmod1,\qquad
             (a',q)=1,\quad 0\le h<WM .
\]
The label step \(S\) permutes the primitive
numerators. The reduced denominator's part
coprime to \(WM\) is precisely \(q\), so these
frequencies are distinct. Their circular
separation is at least \(1/(WM\,2^{2j})\).
Multiplying by any power of two permutes the set.

Put \(l=D_0+2j\) and partition the \(n\) bits into
whole windows of length \(l\), dropping the remainder.
Choose two windows having the fewest fixed digits.
Their average number of fixed digits is at most
\[
       \frac{F}{\lfloor n/l\rfloor}\le
       \frac{Fl}{n-l}<\eta l .
\]
For the last inequality use \(l\le D_0+4w\) and
the table. There are more than two whole windows
even at the largest length.

For one window with \(m'\) fixed bits, its normalized
Fourier polynomial after shifting to start at zero
has degree below \(2^l\) and squared coefficient
sum \(2^{m'-l}\). By the [additive large sieve](https://doi.org/10.1112/S0025579300004708)
its squared moduli on these frequencies sum to at
most \(2^{m'+1}\), since the spacing is at least
\(2^{-l}\). The same estimate holds at the original
bit offset by the permutation property. Remaining
free digits are independent and their factors have
modulus at most one. Cauchy–Schwarz on the two
windows thus bounds the sum of absolute Fourier
averages by \(2^{1+\eta l}\).

By (3), after factoring out \(1/G_0\), the error
on this leaf in this band is at most
\[
          2^{2+\eta D_0-(1-2\eta-2/c_0)j}.
\]
The sum for \(c_0<j\le2w\) is below \(2^{-100}\)
in both rows: the exponent at \(j=c_0\) is below
\(-110\), and the decrease per step exceeds .05.
The error is measured relative to **auxiliary**
leaf mass. Summing those masses costs at most one,
irrespective of how the queried positions and
moduli were chosen.

For \(s=5,6\) attempts the resulting success bound is
\[
          2^{-1000}+s(1+2^{-100})\,1.783/64 .
\]
This proves the scattered-bit claims. All calculations
here are analytic. There was no model training,
arithmetic replay or hardware expenditure on labels.
The result gives a ceiling on these observation
strategies even with free selection and verification.
The [annual acquisition window](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
and direct-search cost estimates receive no timing
credit. A feature of the full anchor outside the
stated observation models would need a separate test.
