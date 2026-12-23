# Locating a prime from imperfect parity predictions

A predictor that answers **90% of uniform masks correctly** on each
draw suffices for a search with **279 calls**, one final proof and
success above **51.979%**. The predictor can be deterministically
wrong every time on its worst 10% of masks. Each mask takes 150 bits
to specify across six affine lines of \(2^{24}\) positions each.

This is a sufficient accuracy target for a future predictor. The
[replay](grid_order_new_theta36_weak.py) uses exact small coefficients
with deliberately corrupted answers. Prime-size prediction time
and accuracy remain open.

| Accuracy per draw | Lines | Shared random masks | Max calls | Success above |
|---:|---:|---:|---:|---:|
| 99% | 6 | 1 | 31 | 53.715% |
| 95% | 7 | 3 | 96 | 52.313% |
| 90% | 6 | 9 | 279 | 51.979% |
| 85% | 8 | 21 | 693 | 50.652% |
| 80% | 8 | 93 | 3,069 | 50.244% |

## A small family of masks

Use a fresh q and draw M independent random-stride lines conditional
on q as in the [affine locator](grid_order_new_theta36_line.md#lines-and-queries).
Each has length \(L=2^{24}\). Take every raw position. Its mark is
\(b(n)=[t^{(n-13)/24}]P(t)\) over the binary field, where
\(P=E^{13}\) and \(E(t)=\prod_{r\ge1}(1-t^r)\).
Every prime marks, and every marked composite is a prime times a square.

Given 25 bits \((c,u_0,\ldots,u_{23})\) per line, include position i
on that line when
\[
          c+\sum_{j=0}^{23}u_j i_j=1\pmod2 ,
\]
where \(i_j\) is binary digit j. One prediction is the parity of marks
over **all included positions together**, counting occurrences on
overlapping lines. The true answer \(\lambda(x)\) is linear in the full
\(25M\)-bit mask x. Uniform masks use independent fair bits.

There is a short polynomial expression for this query. On one line
let d be the increment in coefficient degree and put \(z=t^d\).
Align at the line's last degree. The offset \(L-1-i\) complements
each digit of i, so the mask polynomial is
\[
 c\prod_j(1+z^{2^j})+
 \sum_j u_j\prod_{r\ne j}(1+z^{2^r}).
\]
Starting at \(G=1,\ H=c\), update simultaneously by
\[
      G\gets(1+z^{2^j})G,\qquad
      H\gets(1+z^{2^j})H+u_jG .
\]
After 24 steps H is the mask polynomial. Shift each H by the gap
from its right endpoint to the greatest endpoint T, add the results,
multiply by P, and read degree T. This describes the query with
24 binomial stages per line. The expanded mask can have millions
of terms.

Read the line parities in order by targeting their c coordinates.
For the first odd line target its 24 u coordinates to get the XOR
of its marked indices. Submit that one position for the
[order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime).
If all lines are even or the proof fails, return no answer.
When the first odd line contains one marked position and it is
prime, the exact transcript recovers it. Other odd lines are
charged as possible failures.

## Correcting fixed errors with shared randomness

Fix the whole population and any binary table f agreeing with
\(\lambda(x)\) except on at most a fraction \(\epsilon<1/4\) of masks.
The table may depend on the population. Fix it before drawing
an odd number t of independent uniform masks \(X_s\) with replacement.
Save the t answers \(f(X_s)\). For each desired query y return the
majority of
\[
                 f(X_s)+f(X_s+y)\pmod2 .
\]
Both inputs are uniform for any fixed y. Each vote is wrong with
probability at most \(2\epsilon\). Randomness comes from the masks,
so repeating a known query alone would give no correction.

For a sharper bound condition on which saved answers are wrong.
Suppose k are wrong and let \(h=(t+1)/2\). Charge them all as failed
votes. For each remaining s, conditional on its saved answer being
correct, the probability its shifted answer is wrong is at most
\(\epsilon/(1-\epsilon)\). The remaining masks are independent given
these statuses. Their errors for different targets may be correlated.
For a fixed list of D targets a lower bound on complete recovery is
\[
 R(D,t,\epsilon)=
 \sum_{k=0}^{h-1}\binom tk\epsilon^k(1-\epsilon)^{t-k}
 \left[1-D\Pr\!\left\{
 {\rm Bin}\!\left(t-k,\frac{\epsilon}{1-\epsilon}\right)\ge h-k
 \right\}\right]_+ .
\]
Here \([v]_+=\max(v,0)\). The conditional success bound decreases
in k, so using error rate \(\epsilon\) also covers smaller rates.
For adaptive reads use the fixed list on the **ideal** transcript.
If those votes succeed, induction gives precisely that transcript.
Thus a D-bit path costs at most \((D+1)t\) predictions. The replay
evaluates R using integers and rational arithmetic.

## Probability of recovering a genuine prime

Use the [affine moments and composite bound](grid_order_new_theta36_line.md#numerical-bounds)
conditional on good q. With P now denoting the prime count in a line,
\[
 E P\ge L a_-,\qquad E[P(P-1)]\le U=1.014345(L a_+)^2,
\]
where \(a_-=2.5393770\cdot10^{-8},\ a_+=2.5393771\cdot10^{-8}\).
The probability of any composite mark in a line is at most
\(F=L\cdot2.635\cdot10^{-10}\).

Let a good line have exactly one prime and zero composite marks.
It has probability at least \(p=L a_- -U-F>0.2375049\) since
\([P=1]\ge P-P(P-1)\). Any other odd line contains a composite
mark or at least three primes. Its probability is at most
\(b=U/6+F<0.0351060\). Conditional on q the lines are independent.
With eight lines the ideal probability of reaching a good line
first is at least \(p(1-(1-p-b)^8)/(p+b)>0.80294\).

If line j counting from one is the first odd line, the ideal path
uses \(24+j\) targets. A lower bound for the complete campaign is
\[
 \sum_{j=1}^{M}p(1-p-b)^{j-1}R(24+j,t,\epsilon)-2^{-52}.
\]
To justify substituting the lower and upper rates, a good outcome
now is worth at least as much as continuing, since R decreases with
path length. An unsuccessful odd outcome is worth zero. The
backward recurrence therefore increases with the good probability
and decreases with the other odd probability. The final subtraction
covers the bad-q and independent witness allowances.

If **95% accuracy holds only on average over both draws and masks**,
at most one quarter of draws can have more than 20% incorrect masks
by Markov. With eight lines, subtract \(1/4\) from the ideal lower
bound before multiplying by \(R(32,175,1/5)\). Even if every
discarded draw would have succeeded, 5,775 calls give success
above **50.147%** after the same global allowances.

## Applying the correction to the original 23 queries

For a predictor on arbitrary uniform subsets of the
[36,406,555 raw positions](grid_order_new_theta36_line.md#numerical-bounds),
encode each target y as a bit per position. XOR with any fixed y
preserves uniformity. The original adaptive path has at most
23 targets. The probability bound is \(0.50717\,R(23,t,\epsilon)\),
since the correction guarantee holds for every fixed draw and
successful ideal transcript. These masks have a different distribution
and require a full bit per position.

| Accuracy per draw | t | Max calls | Success above |
|---:|---:|---:|---:|
| 99% | 5 | 120 | 50.637% |
| 95% | 11 | 264 | 50.416% |
| 90% | 23 | 552 | 50.109% |
| 85% | 59 | 1,416 | 50.034% |
| 80% | 253 | 6,072 | 50.002% |

## Why a slight advantage over guessing can fail

In the abstract mask-only model, consider three possible populations,
each containing one affirmative at a different position. Choose three
independent inclusion bits, for example one position on each of
three lines. A fixed predictor returning their majority agrees with
each genuine parity on exactly six of eight inputs. Its entire table
is identical in the three cases. Any procedure submitting one position
has success at most \(1/3\) on at least one of the three populations,
even with unlimited mask calls. Thus **75%** is the sharp boundary
for uniform worst-case correction in this model. Above it, majority
of the independent votes succeeds with probability tending to one
on any fixed finite transcript. Additional arithmetic information
about particular labels falls outside this ambiguity example.

## Reduced checks

The replay checked all 256 masks on two overlapping eight-position
lines against the Euler coefficients and separate prime-times-square
enumeration. With 25 fixed wrong answers, five shared masks per trial
recovered the prime 284,989 in 1,722 of 2,048 trials. The final
base-two proof succeeded. On a separate four-bit domain the replay
exhausted all 560 possible three-error sets and all 4,096 ordered
triples of masks for each. The largest number of triples failing at
least one coordinate was 2,854, below the bound of 3,087.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_weak.py
~~~
