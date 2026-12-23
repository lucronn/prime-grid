# A short sequence of parity decisions followed by one position word

## Protocol · 2026-12-19

The [sampling comparison](prime_norm_half_shared.md) gives
no gain over using observed deletions. Use the actual sieve
to assign public ranks and try to acquire the address of
a unique prime in one weighted parity word. Keep a strict
budget of 22 private output bits in the
[public record model](prime_norm_half_square.md).
Compare with the 22 sequential yes/no replies based on the
[paired marks](prime_norm_half.md). The cost of evaluating
each linear form remains explicit.

Take \(m=2^r\) independent full rows of one common length
\(n\) on the fixed TF25 wheel. Use two through five binary
decisions, then one word of \(22-r\) bits. The first
decision asks for the parity of the first half of the rows.
Keep it on odd, otherwise keep its complement, and repeat
with the retained rows. At one remaining row, sieve just
this row publicly. Return the XOR of the zero-based survivor
ranks of the ordinary odd marks. Test the proposed rank even
when it is zero. Give credit only for an actual singleton
on the selected row. Compare replacing parity by existence
of an odd row, with actual intermediate outputs and cost
charged separately. An inexpensive scalar estimate suggests
a possible four-row design with one Boolean product and a
pure XOR design with eight rows.

* Test TF35 through TF38, including the public work,
  one deterministic primary, signed independent replay,
  reserve, random inputs, .002002 execution loss and
  distance and ordinary composite losses. Use the fixed
  wheel constants from the [independent count](prime_norm_split.md)
  under Dirichlet GRH. Use no joint prime independence
  inside a row. Charge public overflow with a factorial
  moment at a fixed prime slot and the clipped slope.
  Try 64 equal steps per doubling after determining
  the best integer depths. Minimize public cost subject
  to a net floor above .502 and a positive allowance
  for acquisition. Compare a .50 threshold and a pure
  XOR fallback requiring just two decisions.
* Use the single and pair bounds to price the chance
  that a winning odd row has three or more primes.
  Prove that selection through parity alone depends on
  the odd indicators and control the cost of the extra
  odd counts before replacing the unknown prime law.
  Compare parity with the fixed nonadaptive rank XOR
  of the row numbers. Check every binary word through
  16 rows and all words on counts 0, 1, 2, 3 through
  eight rows. Check exact rational mixtures on coarse
  four- and eight-row laws, including deliberate failures
  crediting all odd weights.
* Test the address acquisition on \(N_i=127+480(a+i\Delta)\),
  \(0\le a<16,\ 9\le\Delta<25,\ 0\le i<16\), public
  primes 7, 11, 13 and 17. Check Euler coefficients by
  direct positive norms and prime labels by trial division.
  Verify the survivor-rank word and coarse queries, including
  gaps, public whole-row strikes and zero rank. Test a
  shortened address and raw-index control. Price the
  necessary arithmetic and mask storage. Reject calendar
  credit unless a working acquisition algorithm fits.
  No production labels or GPU.

### Numeric grid before pricing

Use cutoff \(B=2^d(1+j/64)\), \(0\le j<64\),
and include the final TF38 point. For survivor capacity
\(M=2^{22-r}\) and the explicit upper survival
\(\sigma\), set \(n=\lfloor M(1-\delta)/\sigma\rfloor\)
with \(\delta\) from .001 through .018 in steps of
.00025. Use the nearest integer to \(M\delta/(1-M/n)\)
as the moment order, clipped to 512 through 32768.
Keep \(n<2(M-h)\). Check the first crossing at each
target, the best integer-point scores and the selected
neighbors by rational arithmetic. Use the
[Rosser–Schoenfeld prime count](prime_near_compact_queue.md)
and the existing 100 µs and 1 ms public tree scenarios.
Reserve 4–20 seconds of input time per row and 1 ms
per raw position even before the public sieve. Include
a sensitivity with charged acquisition equal to one
quarter of the total residual budget per stage. An
overlarge estimate in a control does not rule out all
other decoders or other prime laws.

### Root control

For the four-row plan also compare every initial parity
of any subset and allow an arbitrary final binary answer
about the row parities. A separate prime-researcher
suggests that the balanced parity of two rows already
maximizes this probability. Check all 16 initial masks,
every pair of possible output rows in either branch
and a symbolic inequality on \(0\le q\le1/2\).

## Result

**Three stages suffice for 22 private bits** with four
independent rows and a public sieve through \(123\cdot2^{29}\).
The first two stages choose the row. The last returns a
20-bit word. The net probability floor under Dirichlet GRH
and the stated execution assumptions is **.5020842702**.
An eight-row variant uses only XOR at every stage and
gives **.5020587763** in four stages. The
[overlapping parity construction](prime_norm_half_overlap.md)
reduces its public cost using one Boolean product.
These are sufficient reductions conditional on acquiring
the words. No fast full-size evaluator has been demonstrated.

The public-information lower bound also extends. In the
[whole-record comparison](prime_norm_half_square.md),
take at most 32 independent rows each of length at most
2,676,000. The per-row fourth moment, clipped-slope
error, and conditional and ordinary record bounds are
uniform at this width. Each ordinary record contributes
at most a factor \(D=1/(1-t)+2^{-100}\), with
\(t=.000023512\) at TF44. The proposed prime row
introduces the Euler ratio \(R_{44}\) and the upper
prime marginal \(v_0/2^{21}\) as before. Sum the
joint ideal histories over each menu of at most
\(2^{21}\) proposals and charge every exceptional row.
The ceiling on successful selection is
\[
   (R_{44}v_0+2^{-100}) D^{32}+32(t+2^{-100})
                       <.496388 .
\]
This applies to shorter public records by discarding
the extra reports. The selector knows the public strike
records and independent coins. Its other input-dependent
information consists solely of the private replies.
Thus 22 is necessary as well as sufficient for half
odds on the winning designs with one guess in this
model. Unrestricted computation on row integers lies
outside this bound.

## Selection and proof of the probability floor

Use the [fixed wheel progression](prime_norm_prefix.md)
and the residue three at seven from the
[half-divisor design](prime_norm_half.md). Independently
sample each equal-length row with \(K=2^{166096820}\)
anchor choices and \(J=K/2^{32}\) slope choices. Each
slot has over \(2^{166096420+377}\) eligible prime
anchors for each slope under Dirichlet GRH. Assume
zero prior exclusions. Rows can coincide. A count
within a row can have arbitrary dependencies consistent
with the [single and pair bounds](prime_norm_split.md).

Write \(Z\) for the number of primes in one row,
\(q=\Pr(Z\ {\rm odd}),\ s=\Pr(Z=1)\). First analyze
ideal prime marks. For \(L=2^{21},u_0=.2811038975,\,
v_0=.2811039304,\ c=.0790194197\), put
\[
 p=\frac{nu_0}L-\frac{n(n-1)c}{L^2},\qquad v=\frac{nv_0}L .
\]
The inequality \(4[Z=1]-3[Z\ {\rm odd}]\ge Z(2-Z)\)
is tight at 0, 1, 2, 3, and the right side is at
most \(-8\) thereafter. Hence \(4s-3q\ge p\)
and \(p\le s\le q\le v\).

Let \(A_m(q)\) denote the chance of selecting an odd
row. The row decision sees only parity flags. Given
an entire flag pattern with an odd chosen row, the
probability that row is a singleton is \(s/q\) by
independence. A singleton determines the correct
survivor rank, including rank zero. An odd count of
three can already give the wrong address. For
example \(1\oplus2\oplus3=0\).

* With an existence question on the left half at
  each stage, \(A_m=1-(1-q)^m\). For \(m=4\) the
  first answer is \(a\lor b=a+b+ab\) over the
  binary field for the first two row parities.
  The next answer is the first parity of whichever
  pair was selected.
* With pure XOR, an odd half is always preserved.
  Failure happens exactly when every left sibling
  on the all-right path and the terminal row are even.
  For \(t=1-2q\) the failure probability is
  \[
    1-A_m=(1-q)\prod_{j=0}^{r-1}(1+t^{2^j})/2^r
          =(1-q)(1-t^m)/(2qm).
  \]
  The product counts the final single row twice in
  size, once for the last left sibling and once for
  the distinct terminal row.

In both cases \(1-A_m\) is a polynomial in \(t\)
of degree at most \(m\) with nonnegative coefficients
summing to one. Therefore \(qA'_m/A_m\) is a weighted
mean of the values
\(j/(1+t^{-1}+\cdots+t^{1-j})\) for \(1\le j\le m\).
This ratio decreases with \(j\) and increases with
\(t\). On the certified grid \(q\le v<.88/m\).
At \(j=m,\ t=1-1.76/m\) the ratio is at least
\(1.76(1-1.76/m)^{m-1}>1/4\) for each tested \(m\).
Consequently
\[
 \frac{s A_m(q)}q\ge\frac{(p+3q)A_m(q)}{4q}\ge A_m(p).
\]
The last function of \(q\) before substitution is
increasing since \(p/(p+3q)\le1/4\).

For a fixed first batch of \(r\) bits that XORs all
odd row numbers instead, condition on one particular
row being odd. It wins exactly when the remaining
XOR is zero. Average the binary characters of the
row group. Each nonzero character has \(m/2\) negative
signs, losing one when the removed row has negative
sign. Averaging over removed rows gives
\[
 A_{\rm flat}=q\left(1+(m-1)(t^{m/2}+t^{m/2-1})/2\right).
\]
The guaranteed singleton contribution is at least
\(pA_{\rm flat}(v)/v\). This guaranteed value is much
smaller on the same inputs.

For four rows a separate exhaustive upper comparison
permits any first parity and any final binary question.
For each first result at most two candidate rows can be
named. A final question can succeed exactly when one
of those two is odd. The balanced split hits 4, 5,
4 and 1 patterns at weights 1 through 4. For all
\(16\cdot6^2=576\) policies every cumulative count
through weight \(j\) is at most the balanced count.
Weight these differences by \((q/(1-q))^j\) and sum
by parts. This proves optimality for finding an odd
row when \(0\le q\le1/2\) in this class. It does not
optimize the underlying law or the public sieve.

## Overflow and numerical checks

Let \(B\) be the public cutoff and \(M=2^{22}/m\).
By the [two-sided product estimates](quadratic_line_radius_strip_square_budget.md)
take
\[
 \sigma\ge\prod_{2^{25}<p'\le B}(1-1/p'),\qquad
 \sigma=\frac{1}{.03240017066179\cdot1.781
                    (\log B-1/(2\log B))}
\]
rounded upward in the replay. The reciprocal-prime sum
on the band is below .43 even at TF38. Repeat the
[clipped-slope factorial argument](prime_norm_public_sieve.md)
for a fixed prime slot and \(h\) other slots. Each
public prime forbids \(h\) distinct slopes. Truncate
inclusion and exclusion at \(4h\). The next term is
at most \((e\cdot.43/4)^{4h+1}<2^{-4h}\).
The absolute CRT loss after summing clipped origins is
at most \(2(4h+1)(2^{38}h)^{4h}/J\). For
\(512\le h\le32768,\ n<2(M-h)\), multiplying these
errors by \(2^h\) for the binomial ratio and summing
over fewer than \(2^{23}\) slots costs below \(2^{-100}\).

With \(x=n\sigma/M-1<0\), the overflow debit on all
prime-bearing rows is bounded by
\[
 B_{\rm over}=\frac{mnv_0}{L}\exp\left(
 h(x-x^2/2)+(1/M-1/n)\binom h2/(1-h/M)\right)+2^{-100}.
\]
Only the chosen row is actually screened. Subtract this,
\(mn\epsilon/L\) for any extra ordinary mark with
\(\epsilon<8.4\cdot10^{-9}\), proof-distance failure
\(2^{-60}\) and execution loss .002002. The union for
distance uses \(mn\le2^{23}\) and \(d\ge117521799\).
The replay bounds logs by the rational atanh series,
rounds the exponent up and takes the reciprocal of a
positive degree-70 Taylor sum. A follow-up minimizing
width at each crossing reached exponents below the
first replay's range. Rounding up to \(-30\) there
retains a conservative debit.

| Rows | Question | TF35 | TF36 | TF37 | TF38 |
|---:|---|---:|---:|---:|---:|
| 4 | Existence | .4945250 | .5025386 | .5103104 | .5178357 |
| 4 | XOR | .4768853 | .4842874 | .4914496 | .4983732 |
| 8 | Existence | .5209520 | .5302316 | .5392993 | .5481516 |
| 8 | XOR | .4892749 | .4973956 | .5053233 | .5130342 |
| 16 | Existence | .5313905 | .5411051 | .5506164 | .5598972 |
| 16 | XOR | .4917698 | .5000408 | .5081128 | .5159757 |
| 32 | Existence | .5356308 | .5455094 | .5551795 | .5646337 |
| 32 | XOR | .4919095 | .5002009 | .5082841 | .5161736 |

These are rounded net floors, maximized over the tested
margins. Four-row XOR falls short throughout this grid.
For the two targets below give the first passing cutoffs
in units of \(2^{29}\). The budget and widths refer to
the best floor at the .502 crossing. The search used
floating point to pick designs and exact bounds for the
reported crossings, adjacent cutoffs and integer depths.

| Rows | Question | .50 | .502 | Width | Moment | Net | Flat floor | Seconds left, high–low cost |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | Existence | 103 | 123 | 1,502,477 | 8,677 | .50208427 | .38893924 | 13,388,447–17,440,732 |
| 8 | Existence | 64 | 64 | 730,956 | 6,027 | .52095197 | .37639749 | 14,695,048–17,571,732 |
| 8 | XOR | 162 | 192 | 763,921 | 5,850 | .50205878 | .38027536 | 11,892,898–17,290,844 |
| 16 | Existence | 64 | 64 | 365,020 | 4,186 | .53139047 | .36731475 | 14,694,895–17,571,707 |
| 16 | XOR | 128 | 152 | 377,961 | 4,064 | .50206307 | .37025439 | 12,756,408–17,377,372 |
| 32 | Existence | 64 | 64 | 182,189 | 2,920 | .53563085 | .36169292 | 14,694,586–17,571,653 |
| 32 | XOR | 126 | 150 | 188,548 | 2,795 | .50207046 | .36442449 | 12,799,504–17,381,669 |

Among margins meeting .502 at those cutoffs the
smallest widths in order are 1,502,100, 720,140,
763,729, 360,070, 377,866, 180,035 and 188,454.
This saves at most 86 seconds in the respective
scenarios. The eight-row existence case at the
first tested cutoff and width 720,140 has the most
time left on this grid, 14,695,134–17,571,818 seconds.
Its guaranteed score is .51608875. Earlier cutoffs
are possible for the existence questions.

## What must be computed

Each coarse row uses the [Euler prefix](prime_norm_prefix.md).
Let \(E(z)=\prod_{j\ge1}(1+z^j)\) in characteristic two,
let \(d_s\) be the physical step divided by 24 and
\(I=(N_{n-1}-7)/24\). If the live indices are \(i_a\)
in increasing order, the last word is
\[
 [z^I] E(z)^7\sum_{a} {\bf bits}(a)\,z^{(n-1-i_a)d_s}.
\]
Use vector coefficients with scalar multiplication by
binary digits. Abort for zero or excess live positions
and for a decoded rank outside the list. All arithmetic
before the final word, including cached parities and OR
gates, is charged to the reader. A selector entitled
only to 22 bits sees only the specified replies.

For the [T4 proof and independent signed replay](prime_cube_compact.md)
price two paths of 546,863,877 squares at .0066899224 s
and 761,534,917 linear steps at zero or .001 s each.
Allow 75 days reserve, 10,800 s setup and handoffs,
4–20 s of input per row, .001 s per raw slot on all
rows, 10 ns per public odd integer and 50 ns plus
100 µs or 1 ms per sieve prime through \(B\), using
\(\pi(B)\le B(1+1.5/\log B)/\log B\). These are
projected costs. The last column must cover any
remaining construction, query evaluation, combinations,
scratch, retries and recovery within 365 days.

The four-row design takes 166,096,804 packed random
bytes and the eight-row design twice that. A packed
product tree with \(2^{19}\) leaves, 38 bits per
leaf per level and 20 levels needs 49,807,360 bytes
before scratch. Allow four levels' worth of remainder
storage (9,961,472 bytes), 84 MB for the two current
input integers, and space for segmentation, the bitmap
and rank list. The four-row and eight-row XOR examples
need at most 5,360 and 8,212 batches respectively.
Their final packed weights take 3,756,193 and 1,814,313
bytes, plus a bitmap or list for retrieval. Arithmetic
uses the [batched reductions](prime_norm_public_sieve.md)
with a widened leaf format and one selected row.

With each stage priced at one quarter of the residual,
three stages leave 3,347,111–4,360,183 seconds in
the four-row example, four consume everything, and
five or six exceed the allowance. Charging separately
for up to \(m-1\) whole-row parity evaluations and
\(22-r\) scalar address bits gives only 6.737–8.777
days per scalar in the four-row example or 5.294–7.697
in the eight-row XOR example. Batched output can still
require every scalar computation. Even one explicit
[half-divisor sweep](prime_norm_half.md) exceeds
\(2^{166096331}\) years at one bit per argument and
320 GB/s. Acquiring the coefficient implicitly is open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_rounds.py
~~~

The [replay](prime_norm_half_rounds.py) checked 197,424
binary decisions, 65,792 count words and the 576 initial
parity policies. Crediting every odd selected row as
a singleton overcounted 30,832 count words. All 256
toy rows matched their direct norm, prime inclusion,
finite geometric and four-bit address checks. Direct
gcd checks included 376 repeated strikes at one prime,
eight whole-row strikes and 88 zero-step misses.
Shortening the address gave 800 excess ranks. Raw
indices changed 233 words. There were 180 composite
ordinary marks. These are deterministic identity tests
with overlapping labels, without a fitted predictor.
The independent prime-researcher checked the moment
inequality, elasticity, flat formula and cumulative
four-row optimum. Including the intermediate exponent
range failure, the runs used 1.14 M4 CPU seconds,
1.25 summed wall seconds and 32,620,544 bytes peak RSS.
No GPU, cloud or physical search was used.
