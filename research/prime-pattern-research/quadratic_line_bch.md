# Small binary seeds for higher-moment group searches

## Protocol · 2026-12-18

The [start rank test](quadratic_line_start_sections.md)
leaves nonlinear operations on an individual draw open.
Replace each odd-affine draw in the
[23-call parity schedule](quadratic_line_fourth.md)
by a low-degree Boolean map with four or six independent
evaluations at any distinct inputs. Aim to reduce the
number of raw slots while keeping the proof, replay,
sieve, contamination charge and global mean assumption
fixed. The exact joint bit still needs to be acquired.

* Use binary polynomial-basis \(\mathbb F_{2^{22}}\)
  and the first \(n\le2^{22}\) labels \(v\) in each
  block. For order \(k=4,6\) apply an independent
  random binary linear map into the \(83388608\) index
  bits to the concatenated blocks
  \((1,v,v^3,\ldots,v^{k-1})\) with odd exponents.
  Check the Vandermonde argument, repeats, algebraic
  degree, global mean, contamination, independence
  between blocks, and the cost of generating and
  recovering a slot. Verify an irreducible polynomial
  by finite arithmetic and all subsets through size
  \(k+1\) at four-bit fields. Require explicit dependence
  examples for too few powers.
* Compare the even binomial truncations of the exact
  odd probability to the exponential approximation,
  charging truncation. Prove and test the bound over
  the whole mean band even at maximum length. Optimize
  the lower bound over balanced lengths for 2, 3, 4,
  6, 12 and 24 scans, checking log convexity, monotonicity
  after contamination and small exhaustive allocations.
  Compare the legacy 6,377,292 slots, the best former
  6,140,432-slot lower bound, and the ideal independent
  limit. Use only exact integer or rational comparisons
  for the half-odds thresholds.
* Compare field-code, binary subset and quadratic
  evaluations on complete miniature scans. Enumerate
  the full output law for a one-bit linear map at small
  field size against independent placement. Include
  two label sets of identical density with different
  additive structure, and test whether using only the
  independent-placement prediction is valid. Charge
  all upper-bound costs for the actual schedules,
  including the seed, generation, arithmetic overhead
  and the existing deterministic proof costs.
  A slot saving must beat the earlier 23-call budget
  on the same projected hardware to count as a practical
  gain. Retire any direct table of all target indices.
  Price evaluating a selected position separately from
  evaluating a full block.

Use one low-priority CPU thread, tiny binary fields and
short controls. No target arrays, PRP, GPU, cloud or
new predictive labels.

### Refinement before measurement

Compare the binary map seed with independent random
degree-\((k-1)\) field polynomials on consecutive 22-bit
output words, truncating the final word. This latter
construction needs only \(k\) padded wide coefficients.
Both maps are Boolean quadratics. Precompute their
linear and pair terms by evaluating the function at
weight at most two. For batches of 256 consecutive
labels use a table for the low eight bits plus the
affine derivatives at fixed high bits, updated in
Gray order. Check every transition on miniature
full cubes and partial final batches. Count the
wide words read and written, peak storage and all
preprocessing. Price an optimistic 320 GB/s pass
and the bandwidth required for 1 ms per slot.

For \(k=4,6\) upper bound the miss probability by
\[
 m_k(x)=\tfrac12(1+E_{k+2}(-2x))
        +\frac{(2x)^{k+1}}{2(k+1)!},\quad
 E_j(z)=\sum_{a=0}^j z^a/a!,\qquad x=np .
\]
Compare the Poisson surrogate using \(E_{14}\) with
no added error, checking the opposite bound from
\(E_{13}\) at the integer boundary. Use the Bernstein
basis on \([0,.65]\) to certify monotonicity and
log convexity of each miss factor. Include the
contamination debit .000387 per \(2^{23}\) positions.

### Sharper formula before the timing run

The prime-researcher proposed working directly with
\(B_k(n,p)=\sum_{j\le k}\binom nj(-2p)^j\), avoiding
the truncation charge and the Poisson relaxation. Check
the discrete log convexity by forward differences, test
the Bernstein check on the relaxed bounds for comparison,
and use exact \(B_k\) in the primary integer search.
Compare the ideal independent miss factors with
\(E_{13},E_{14}\) bracketing the exponential, also
charging the difference between \((1-2p)^n\) and the
exponential. Include 5- and 7-wise checks of the binary
map. A degree-\((k-1)\) polynomial needs only \(k\)-wise
independence. Verify its reduction to the same odd-power
basis by collecting binary Frobenius maps.

### Controls after the first schedule comparison

Verify the sharp \(k\)-moment construction from the
prime-researcher at orders four and six through length
32. Include the case \(n<k\). The initial independent
upper bound lost a slot at a rounding boundary, so use
the quadratic term on both sides of the log estimate.
For the six-block search charge every access on the
longest path, partial groups of 256 and one final
selected position reconstruction, including the
coefficient-to-basis preparation. Verify the visit
bound at each possible stopping block. Report the
fractional cost of the minimum and the margin at
six million slots. The latter is the more useful
budget if the evaluator itself needs an error reserve.

## A degree-two draw with six independent evaluations

On the [original line](quadratic_line_cubes.md) keep
the true prime set fixed. Suppose its fraction is
\(p=\mu/W,\ W=2^{23},\ 1.10\le\mu\le1.30\).
For \(k=4,6\), work in the polynomial basis of
\(\mathbb F_{2^{22}}\) modulo \(X^{22}+X+1\).
The [field constructor](theta_decode.py) verifies
\(X^{2^{22}}=X\) modulo this polynomial and coprimality
with \(X^{2^j}-X\) for \(j=2,11\). These tests prove
irreducibility. A separate [bitwise replay](theta_check.py)
checked all ten listed moduli.

Use distinct field elements \(v\) as addresses in a
block. For each consecutive 22-bit output word sample
an independent polynomial
\[
 F(v)=a_0+a_1v+\cdots+a_{k-1}v^{k-1}
\]
with independent uniform coefficients. Concatenate the
word outputs and truncate to the \(83388608\) bits
of the raw index. Every \(k\) distinct addresses
have independent uniform indices by the invertible
Vandermonde matrix on their first \(k\) powers.
This holds for the true prime flags even with
arbitrarily clustered primes. Use a fresh independent
seed per block. A given index can occur twice, and its
two contributions then cancel in the same parity.
The exact independent marginal calculation permits
repeats. Their probability in \(W\) slots is at most
\(\binom W2/R\), with \(R=2^{83388608}\).

For an alternative binary construction use a uniform
linear map on
\[
       (1,v,v^3,\ldots,v^{k-1}).
\]
Any binary dependence among at most \(k\) columns
gives zero sums of every power from zero to \(k-1\)
by successive squaring. The same Vandermonde
argument excludes it. An odd dependence is impossible
because of the leading one, giving \(k+1\)-wise
independence. The polynomial construction uses less
seed entropy. In both constructions multiplication
by constants and Frobenius powers are binary linear.
The powers \(v^3,v^5\) are products of two such
maps, so each output bit has degree at most two.

The stronger independence of the binary construction
does not extend automatically to eight addresses.
On the first eight four-bit tags the only relation is
the XOR of all eight. For a random four-bit output
map the eight outputs are therefore uniform subject
to total XOR zero. With four marked outputs
\(\{0,1,2,3\}\) or \(\{0,1,2,4\}\) the respective
probabilities of odd count are \(63/128\) and
\(8127/16384\), against \(255/512\) for independent
sampling. Both enumeration and the eighth moments of
the binary character transform give these fractions.

## Exact worst-case miss bound

For \(n\) slots in one scan let \(C\) count their true
prime flags and put
\[
 B_j(n,p)=\sum_{a=0}^j\binom na(-2p)^a,\qquad
 m_n=\frac{1+B_k(n,p)}2 .
\]
Then \(\Pr(C\text{ even})\le m_n\).
For each integer \(c\), \(B_k(c,1)\ge(-1)^c\).
Indeed the error \(R_j(c)=B_j(c,1)-(-1)^c\)
satisfies \(R_j(0)=0\) and
\(R_j(c+1)=R_j(c)-2R_{j-1}(c)\) for \(j\ge1\).
The nonnegative \(R_0\) starts the alternating signs.
Taking expectations uses only
\(\mathbb E\binom Ca=\binom na p^a\) through \(k\).

The prime-researcher gave a sharpness example for
these moments. Give \(C\) probability generating function
\[
        \sum_{a=0}^k\binom na p^a(z-1)^a .
\]
The coefficient at \(z^j\) through \(\min(n,k)\) is
\(\binom nj p^j\sum_{i=0}^{k-j}\binom{n-j}i(-p)^i\).
It is nonnegative by alternating decrease when \(np<1\),
and the coefficients sum to one. Give a uniform
\(C\)-subset the ones. The resulting flags are
\(k\)-wise independent by their factorial moments and
inclusion-exclusion, with even probability exactly
\(m_n\). This gives sharpness for arbitrary such flags.
A particular polynomial family can have extra structure.

For comparison \(B_k(n,p)\le E_k(-2np)\) for even
\(k\). The second forward difference in \(n\) is
\(4p^2B_{k-2}(n,p)\ge0\) by the preceding bound on
independent Bernoulli flags and \(p\le1/2\). Apply
Jensen to a Poisson variable of mean \(n\), whose
factorial moments give the right side. The initial
charged approximation adds the nonnegative degree
\(k+2\) term. Both relaxed bounds passed the
Bernstein tests. For six scans the charged, relaxed
and exact thresholds were respectively 5,847,897,
5,847,647 and 5,847,646 for four-wise sampling, and
5,844,827, 5,844,826 and 5,844,825 for six-wise.

### Optimization at a fixed maximum depth

Test each whole block until odd, assume the last if
necessary and bisect by parity. For the true bit
finding any odd block suffices. Use the
[previous capacities](quadratic_line_fourth.md) at
23 calls. The full lower bound with ordinary positive
marks for lengths \(n_i\) is
\[
 1-\prod_i m_{n_i}-.000387\sum_i n_i/W .
\]
The [contamination certificate](quadratic_line_differences.md)
requires only uniform marginals, including every
position that might be queried adaptively.

For \(n\le2^{22}\) and this mean band,
\(B_{k-1}(n,p)\ge B_3(n,p)>.178\). The fourth
and fifth degree terms together are nonnegative.
For \(x=np\le.65\), use
\(B_3\ge E_3(-2x)-2np^2\) and evaluate the decreasing
polynomial at .65. Thus
\(\partial_pB_k=-2n B_{k-1}(n-1,p)\le0\) for
positive lengths and the worst mean is 1.10.
The identity
\[
 m_nm_{n+2}-m_{n+1}^2
 =p^2\big[(1+B_k)B_{k-2}-B_{k-1}^2\big]>0
\]
follows by forward differences, since
\(0<B_{k-1}\le\min(B_{k-2},B_k)\). Balancing
lengths subject to the caps therefore minimizes the
product. One extra position reduces the clean miss
by at least \(.178p(1-p)^W\) since all other
\(m_j\ge(1-p)^j\). This exceeds the linear debit
per slot, justifying integer binary search. The
optimization concerns this particular success bound.

| Scans | Four-wise | Six-wise | Poisson surrogate | Fully independent |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 6,805,393 | 6,730,824 | 6,729,451 | 6,729,450 |
| 3 | 6,098,314 | 6,091,935 | 6,091,892 | 6,091,891 |
| 4 | 5,907,237 | 5,904,102 | 5,904,084 | 5,904,084 |
| 6 | 5,847,646 | 5,844,825 | 5,844,810 | 5,844,809 |
| 12 | 5,843,672 | 5,840,867 | 5,840,852 | 5,840,851 |
| 24 | 5,843,671 | 5,840,866 | 5,840,851 | 5,840,850 |

Each entry is the smallest total at half odds on the
corresponding bound. The last two columns use the
miss factors \((1+e^{-2np})/2\) and
\((1+(1-2p)^n)/2\). Both are decreasing and log
convex, with marginal improvement exceeding the
same debit. For independent sampling put \(t=2p\)
and bracket \(\log(1-t)\) between
\(-t-t^2/(2(1-t))\) and \(-t-t^2/2\). Taylor
orders 13 and 14 on the exponentials certified
the same integer threshold from opposite sides.

For six scans take lengths 1,873,837, 1,873,836,
1,048,576, 524,288, 262,144 and 262,144. The
six-wise floor rises from .49999995906 to
**.50000000875** on the final slot. The old
[odd-affine bound](quadratic_line_fourth.md)
needed 6,145,897 positions for the same six scans.
The saving is 301,072 slots or 4.90%. With 6,000,000
slots and first two lengths 1,951,424 each, the floor
is **.50760446**. This leaves .00760446 for any
additional total failure debit, about .0003306 per
answer if divided equally and controlled under the
actual adaptive query law. At 6,377,292 the floor
is .52521659, against .50846824 on the former bound.

## Generating the positions and paying for recovery

Each 22-bit output chunk uses one polynomial with six
independent coefficients. Packing each coefficient
across all chunks and rounding each of the six arrays
to whole bytes gives 62,541,468 bytes of seed per scan,
375,248,808 bytes in six independent scans.
For the unrestricted binary map each scan would use
67 wide binary vectors. The polynomial coefficients
can be expanded into those same 67 columns by grouping
terms \(j=2^a b\) for common odd \(b\). Apply the
resulting linear maps to each of the 22 basis elements.
A single chosen address also follows immediately by
Horner evaluation of the field polynomials.

For a full scan tabulate the constant, 22 singleton
and 231 pair terms from their 254 Boolean evaluations.
For high word \(h\) and low byte \(u\) write
\[
 F(h,u)=F(0,u)\oplus F(h,0)\oplus F(0,0)
         \oplus\bigoplus_{i<8} u_i D_i(h)
\]
where \(D_i\) uses the mixed coefficients. Store the
256 low values. Compute the high offset from at most
105 terms and the eight \(D_i\) from at most 112.
Each Gray step needs one derivative XOR, followed by
the XOR with the low table. The address order in each
batch is its reflected binary Gray order, truncated
only after taking the requested count. Contiguous
subqueries can start at any Gray rank by including
the initial low contributions directly.

The [price replay](quadratic_line_bch.py) models a
fused implementation in wide words of 10,423,576
bytes. It allows eight transfers per expanded column,
72 per quadratic term, 39 per low entry, 226 for each
high batch, five per visited slot, eight extra for each
initial Gray state and a separate seed charge. The
working arrays total about 6.20 decimal GB, storing
one scan at a time. Materializing all positions at
the six-scan threshold would take 60.92 TB. Depending
on the stopping block, prefix queries and bisection
need at most 5,844,824 slot visits before the one final
reconstruction. Include up to two partial batches in
every requested interval. The resulting traffic model
is 360.32 TB, or 1,126 seconds at a sustained
320 GB/s. Fitting just this traffic in the 1 ms per
slot allowance requires 61.65 GB/s. These are transfer
estimates. The random seed, packed field operations,
slope formation, kernel launch and coefficient
evaluation still require actual device pricing.

The [original proof paths](quadratic_line_cubes.md)
cost 25.722–42.454 T4-days each. Charging two such
paths, 75 reserve days and 1 ms per slot leaves
8.914–10.369 days per answer across all 23 calls.
At the threshold this corresponds to 3.031–3.525
seconds per position for all remaining acquisition
and recovery, or 2.952–3.434 seconds at six million.
No implementation of the joint bit meets that
budget yet. The affine-start obstruction was proved
for the old query family. The new draws have no
assumed acquisition discount.

## Replay

Run [the program](quadratic_line_bch.py) with the
[one-thread environment](quadratic_line_supply.md).
The four-bit fields gave 33,216 independent subset
checks and 188 failures after omitting the highest
odd power. All 8,704 one-bit maps gave the expected
support and multiplicities. With seed 20261218,
67,664 tested outputs agreed across direct field,
binary and quadratic methods including partial Gray
batches. The checks covered 64 extremal distributions,
2,762 allocations, 130 pointwise truncations, 520
Jensen bounds and three Bernstein certificates.
The prime-researcher independently reproduced the
six-scan thresholds and adjacent probabilities.

The final M4 run took 1.03 CPU seconds, 1.24 wall
seconds and 59,801,600 bytes peak RSS. Earlier runs
used 1.02 and 1.07 CPU seconds including the tightened
independent rounding check. The field trials used
.04 and .05 CPU seconds and independent scheduling
used .06. No target arrays, training, GPU, Colab or
new prediction holdouts. The measured change is in
the conditional sample budget. The direct estimate
for this family is still 364,394–601,461 T4-years for
half odds including proof and independent replay.
