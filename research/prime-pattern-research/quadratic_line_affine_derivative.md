# Direction derivatives of an affine parity query

## Protocol · 2026-12-18

For the [binary affine scans](quadratic_line_affine_moments.md),
fix a set \(S\) of address bits, with duplicates of the output
counted with multiplicity. Ask whether a Boolean formula for
\(Q(a,M)=\bigoplus_{v\in S} f(a+Mv)\) can omit high interactions
among the random directions of \(M\). Use the full \(2^{21}\)
flat and the first 1,951,424 reflected Gray addresses. Keep the
original positive theta bit, sieve, contamination and minimum
prime-density assumptions.

* Predict that a mixed difference in distinct direction columns
  has the original parity law on a full flat. Test separately
  a prefix, repeated axes in one column and singular images.
  With \(t\) varying axes, bound the bias of the error sign
  raised to \(2^t\) by the bias of the differenced query. Use
  three copies of one column to amplify the number of slots by
  four for an ordinary Boolean degree test. Check the sixth
  moment envelope outside the earlier monotone range by a
  separate convexity proof. Include an independent-draw extension
  and the case of a shared formula using all those draws.
* Price the error forced by a cutoff on the number of columns
  in a term and by a cutoff on the degree in direction bits.
  Compare the first answer alone against both the **whole**
  discovery margin and the equally divided margin in each
  23-call schedule. Test degree eight for the six-million plan
  and a lower cutoff if the first test fails. Include the cost
  of proof and independent replay. Do not equate a wrong answer
  with a lost prime.
* At every fixed offset, use the
  [raw rank bound](quadratic_line_field_trace.md) to test whether
  an explicit direction polynomial needs more than
  \(2^{2300000}\) monomials. Check the assignment rule for
  complete and incomplete sets. Try dropping a column even
  when retaining arbitrary functions of all remaining inputs.
* Exhaust all 16 Boolean functions on two bits, all nonempty
  three-bit Gray prefixes, all offsets, all triples of binary
  directions and all replacements through three mixed axes.
  For the bias bound check all two-column tables against all
  sums of one-column functions on the same two-bit range.
  Include three repeated axes, every Boolean polynomial of
  degree at most two in the single two-bit direction and the
  case of two independent draws. Compare direction coefficients
  by symbolic expansion and subset transformation. Check for
  an explicit failure of the full-flat identity on prefixes.

One low-priority CPU thread, tiny arithmetic controls, no new
predictive labels, target powers, cloud or GPU. A violation of
an identity or envelope rejects the corresponding bound.

### Refinement after the initial exhaustion

The degree-nine lower bound on the first full flat was
just under the equal debit. For the expanded draw with
\(x=np>1\), test the alternate sign majorant
\[
    B_6(c,1)+6\left(\binom c5-6\binom c6\right).
\]
Check all counts through ten by substitution and the
remaining range by comparison to the fourth truncation.
Compare with clean binomial and Poisson factorial moments
and a convex envelope with rational error slack. Retain
every earlier dependency debit and false-mark charge. Test
whether this also excludes degree nine under the first
full block's equal debit. Try subtracting more of the sixth
term and require a counterexample.

## How a mixed difference changes the query

Write \(V=\mathbb F_2^{83388608}\). The input is a uniform
offset \(a\) and independent uniform direction columns
\(M_j\in V\). On the [original pre-sieved line](quadratic_line_cubes.md)
let \(f\) be the parity of the positive odd representations
\(x^2+8y^2=A^2-2Z^2(t_0+18i)^2\). All additions of indices
in this note mean binary XOR **before** evaluating this integer
expression. Take
\[
 Q_S(a,M)=\bigoplus_{v\in S} f(a+Mv),
 \quad S=\{G(j):0\le j<n\},\qquad G(j)=j\oplus(j\gg1).
\]
All the following identities hold with repeated output values.

On a full \(k\)-flat, \(Q=\prod_{j<k}(1+T_{M_j})f(a)\) where
\(T_b f(a)=f(a+b)\) in characteristic two. Varying column \(j\)
by \(u\) replaces its factor in the XOR of the two answers by
\[
          (1+T_{M_j})+(1+T_{M_j+u})=T_{M_j}(1+T_u).
\]
Thus a mixed difference on distinct columns is **another full
query** with those columns replaced by increments and the old
columns added to the offset. It has exactly the original law for
fresh independent uniform increments.

For a prefix or repeated axes use column indices \(j_1,\ldots,j_t\)
and fresh increments \(u_i\). The mixed difference XORs all
\(2^t\) choices of applying each update or skipping it. For a
fixed \(v\), an axis with \(v_{j_i}=0\) cancels its entire
contribution. The exact remainder is
\[
 \bigoplus_{\substack{v\in S\\v_j=1\ (j\in J)}}\
       \bigoplus_{b\in\mathbb F_2^t}
           f(a+Mv+\textstyle\sum_i b_i u_i),
 \qquad J=\{j_1,\ldots,j_t\}.
\]
Choose \(J\) to be the lowest \(\ell\) columns. The selected
addresses have constant low bits, absorbed into a uniform
offset. Every aligned \(2^\ell\)-block contains the required
low pattern exactly once. Its high bits are the Gray code of
the block number. A final incomplete block adds zero or one
point. Let \(c(n,\ell)\) count the selected addresses. The
new addresses comprise a Gray prefix of \(c(n,\ell)\) high
values times the complete cube of \(t\) new low bits. Hence
the differenced answer has the affine-query law with
\[
                    m=2^t c(n,\ell)
\]
slots. The low bits of a Gray block can be reversed without
altering a complete cube. To evaluate \(c\) use
\(\lfloor n/2^\ell\rfloor\) plus one if the inverse Gray
rank of \(2^\ell-1\), XORing its top Gray bit with the block
parity before inversion, falls inside the tail.

## A lower bound on prediction error

Let \(P\) be any Boolean estimator, possibly using other
independent data or coins. There are two classes.

* **Columns per term.** Each term of an XOR may be an arbitrary
  function of the offset and at most \(d\) direction columns.
  Take \(t=d+1,\ \ell=t\). More generally it suffices that
  every term omit at least one column in the chosen \(J\).
* **Degree in direction bits.** At each offset the binary
  polynomial for \(P\) has degree at most \(d\). For \(d\ge2\)
  take \(t=d+1,\ \ell=t-2\), using the first column on three
  axes. Here the differenced full flat has **four times** as
  many slots. An arbitrary function of one column can survive
  repeated differences, which is why this second test needs
  the degree hypothesis.

Write each selected column as a sum of independent uniform
vectors, one per occurrence. This preserves the input law.
Draw two independent copies of each of the \(t\) vectors and
evaluate on all corners of their product. The increments
between copies are independent of the base vectors. In either
class the mixed difference of \(P\) is identically zero. For
the second class, the substitution is linear, so every term
of degree below \(t\) misses at least one of the \(t\) vectors.

For \(e=\Pr(P\ne Q_S)\), repeated Cauchy–Schwarz gives
\[
 |1-2e|^{2^t}
 \le \mathbb E\prod_{b\in\mathbb F_2^t}(-1)^{P_b+Q_b}
 =\mathbb E(-1)^{Q_{S_m}}.
\]
Indeed, condition on everything except one axis, square the
conditional mean and average. This bounds the square of the
previous mean and introduces two independent copies of that
axis. Repeat for each axis, holding offsets, unused inputs and
coins common throughout. The last equality uses the new
prefix law above. If its bias is at most \(B\), the error is
at least \((1-B^{1/2^t})/2\). In particular an exact
annihilator of this form is impossible whenever \(B<1\).

For independent scans \(i\), allow the estimates to use
all of their inputs jointly. Require the same degree bound
in **all** direction bits or the same column bound counting
the groups of corresponding columns across scans. Use the
same \(t\) axes, each carrying an independent vector per scan.
Apply the preceding argument to each XOR of a nonempty subset
of outputs. The resulting queries are independent across
scans, so the bound on the absolute bias of the corresponding
XOR of errors is \(\prod_{i\ \mathrm{in\ subset}} B_i^{1/2^t}\).
Expanding the indicator of all correct answers gives
\[
      \Pr(\text{all correct})\le
              \prod_i (1+B_i^{1/2^t})/2 .
\]
This joint guarantee concerns a requested vector of independent
scan answers. Only the first answer is automatic on the adaptive
search path.

## A bias cap beyond the original scan size

Use \(W=2^{23}\), \(1.10/W\le p\le1.30/W\) for prime
density and \(x=mp\), with \(m\le W\). Write
\(B_j(c,p)=\sum_{i=0}^j\binom ci(-2p)^i\) and
\(E_j(x)=\sum_{i=0}^j(-2x)^i/i!\). For a true prime count
\(C\), \(B_6(C,1)\ge(-1)^C\) by the
[binomial sign bound](quadratic_line_bch.md). For the larger
values of \(x\) use the additional majorant
\[
 H(C)=B_6(C,1)+6\left(\binom C5-6\binom C6\right)
     =B_4(C,1)-26\binom C5+28\binom C6 .
\]
Direct substitution checks zero through ten. At \(C\ge11\)
the last two terms together are nonnegative. The sign bound
fails at seven and eight if the multiplier six is raised to
seven. This change reduces the upper bound when the mean
exceeds one and the fifth factorial moment would otherwise
be overcharged.

For both majorants the [affine moment counts](quadratic_line_affine_moments.md)
and \(\alpha_4\le .000028p^3\) give a common upper bound
on the **excess sign expectation** over the independent law,
\[
 2D(x)=2(.000028)\left[x^3/3+(2/45)(16x^5+15x^4)\right].
\]
To see why this applies up to \(x=1.30\), the positive
coefficients at orders four and six are at most 16 and 64.
The fifth-order excess is nonnegative and its coefficient
negative. There are at most \(m^3/24\) planes. The six-sets
containing a plane and two free points contribute at most
\((m^3/24)(m^2/2)p^2\alpha_4\) before the coefficient.
Six-circuits contribute at most \((m^5/720)p^2\alpha_4\).
Triples of pairs with a common difference contribute at most
\((m^4/48)p\alpha_4\), by the third moment of pair
correlation, which is at most \(p\) times its second moment.
These estimates avoid relying on monotonicity of the clean
bound beyond the original range.

Under independent placement \(B_6(m,p)\le E_6(x)\) by the
[Poisson comparison](quadratic_line_bch.md). The alternate
majorant adds \(6\binom m5p^5(1-(m-5)p)\). When the whole
interval has \(x>1\), bound the clean part by
\[
 E_6(x)+x^5(1-x)/20+
 \frac{x_{\max}^5}{20}
 \left(5p_{\max}+\frac{10(x_{\max}-1)}{m}\right).
\]
Indeed \(\prod_{j=1}^4(1-j/m)\) lies between \(1-10/m\)
and one. Both clean bounds attain their maxima at endpoints
on the required interval by convexity. For the original
polynomial \(E_6''=4E_4>0\) by Taylor's remainder. For the
alternate polynomial the second derivative is
\[
              4(1-x)^2+x^2(2-x)(12-7x)/6\ge0.
\]
Use the smaller certified maximum and add \(2D(x_{\max})\)
and \(2(.000387)m/W\), the latter from the
[single-slot false-mark bound](quadratic_line_differences.md).
This is \(B\) for the positive mark. The code certifies both
endpoints of each ninth-decimal error interval by rational
power comparisons.

## First-query results

The six-million plan has first length 1,951,424, discovery
floor .50760433796 and equal debit .00033062339. The four
dyadic blocks have first length \(2^{21}\), floor .51850313871
and equal debit .00080448429. In each row the estimate at the
stated cutoff or below exceeds the specified error budget.

| Plan | Debit available on first query | Columns per term | Error at least | Degree in direction bits | Error at least |
| --- | --- | ---: | ---: | ---: | ---: |
| Six million | Whole .007604338 | 4 | .007928291 | 5 | .014483188 |
| Six million | Equal share | 8 | .000499321 | 10 | .000459116 |
| Four dyadic | Whole .018503139 | 2 | .033200006 | 4 | .029543916 |
| Four dyadic | Equal share | 7 | .001072398 | 9 | .000950743 |

For instance the six-million degree-ten test uses
\(t=11,\ell=9,\ m=7806976\) and \(B<.152376\).
The full-flat degree-nine bound before the improved majorant
was below .000798240. The new cap there is below .142420.
For a **joint** request for all scan answers, degree ten
forces at least .00145375 error on six blocks and .00148626
on four. The bounds use the stated union-bound accounting.
An answer error can still leave a search successful, and
the proof allows estimators of higher degree, more column
interactions or a different accounting of actual search loss.

## Exact expansion at any fixed offset

Fix any \(a\). The matrix of \(f(a+x)\) across the low and
high cuts in the [raw identity minor](quadratic_line_field_trace.md)
has rank above \(2^{1339972}\) after fixing the top six
bits of \(x\) appropriately. XOR by \(a\) permutes the rows
and columns. Passing to binary squarefree coefficients on
each side is invertible. Each side has at most
\(b=22\cdot1895196\) variables. The number of supports of
size at most \(s=120000\) is at most
\((3b/s)^s<2^{1320000}\) by the binomial bound. Deleting
these rows and columns leaves rank above \(2^{1339971}\).
Consequently the unrestricted polynomial of \(f(a+x)\)
has more than that many terms of degree at least 240,002.
Fixing the top bits can only map each full monomial to
one smaller monomial or zero.

In a monomial indexed by \(I\), substitute \(x_i=\sum_j M_{ij}v_j\).
Every assignment \(\sigma:I\to\{0,\ldots,20\}\) contributes
the distinct monomial \(\prod_{i\in I} M_{i,\sigma(i)}\)
multiplied by the parity of addresses whose support contains
the image of \(\sigma\). No other input monomial or assignment
has the same direction variables. The all-ones address has
Gray rank 1,398,101 in both first queries. Hence every
surjective assignment survives, and on the full flat these
are the only survivors. With \(d=|I|\), specifying a bijection
on the first 21 bits alone yields \(21!\,21^{d-21}\)
surjections. The direction polynomial at **every** fixed
offset has degree at least 240,002 and more than
\(2^{2389896}\) terms under the raw density premise.

## Replay and price

Run [the checks](quadratic_line_affine_derivative.py) with the
[one-thread setup](quadratic_line_supply.md). The replay
verified 32,768 direction coefficients and 1,531,904
mixed masks, each recording the parity at all four possible
outputs simultaneously. Axis permutations give the same
test, so the replay uses one representative per multiset.
Using an unchanged prefix after replacing distinct columns
failed on 182,656 masks. There were 8,388,608 two-axis
bias tests, 4,194,304 joint tests and 33,024 checks with
three perturbations of one column. The latter include every
three-bit Boolean table against every degree-two predictor.
The M4 replay used .45 CPU seconds, .49 wall seconds and
64,208,896 bytes peak RSS. The first pass used .45 CPU
seconds. No trained predictor, new holdout, target powers,
GPU or cloud.

Reading even one bit per term of the explicit direction
expansion at 320 decimal GB/s would take over
\(2^{2389829}\) years. The [same schedule](quadratic_line_affine_moments.md)
allows roughly 8.91–10.37 days per answer for setup,
acquisition and recovery after 1 ms per position, 75 reserve
days and two independent proof paths. Direct testing on
this line remains 364,394–601,461 T4-years for half odds.
The cutoffs give no measured discovery saving. A decisive
next test would evaluate a factored high-degree expression
on one randomly chosen flat, including its integer carries
and all intermediate summaries.
