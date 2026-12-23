# How much of a prime certificate can the whole grid share?

The first **27 binary digits** of the common quarter-power exponent
give one integer fitting every [packed label](grid_axis_packed.md).
By digit 51 that integer exceeds the product of all 8,388,094
unresolved labels.

A tree can instead start with groups of any size and split them at
any time. Even allowing a different rational representative at every
step and charging just its larger component, writing all states at
320 decimal GB/s takes **over 2.6779 device-years** in the model
below. Just 66,540 pairwise coprime positions pass one year with
the same common exponent. On five reduced grids, freely timed splits
saved 0.14% to 1.14% in charged bits over the best fixed partition.
[Replay](grid_axis_prefix.py)

## Prefix limits

Write \(u\) for the odd part of the [least shared Euler exponent](grid_axis_mark.md#a-shorter-shared-jump).
The [signed prime test](grid_axis_shortproof.md) uses
\(3^{2^{k-2}u}\) with \(k=114371854\). The replay rebuilt u from
the split-prime wheel and the 23 multiplier LCMs. Its width is
226,217,600 bits. If e is the leading i-bit prefix, the shared
unreduced power is \(3^e\). The bit length of \(3^{100000}\)
gives strict lower and upper estimates for its binary logarithm.

| i | e | Lower log bound | Upper log bound |
|---:|---:|---:|---:|
| 27 | 129,500,907 | 205,253,757 | 205,255,053 |
| 28 | 259,001,814 | 410,507,515 | 410,510,106 |
| 51 | 2,172,664,692,237,210 | 3,443,586,630,608,288 | 3,443,608,357,255,211 |

The label widths run from 332,192,811 to 340,581,418 bits.
The 51st lower bound exceeds \(8388094\cdot340581418\).
For any group after this point the least nonnegative residue modulo
its LCM is shorter than storing the unreduced integer.

## What the bound charges

Consider any sequence of nonempty groups partitioning the selected
positions after each processed bit. A group can split into arbitrarily
many smaller groups. Each later group must lie inside its earlier
parent. Each group stores a rational \(X=A/B\) in lowest terms
representing the current residue on every member, with B invertible
at each member. Its charge is just
\(h(X)=\log_2\max(|A|,|B|)\). All choices of representatives and
conversions between groups are free. Exact integers and ordinary
CRT residues are allowed. The time comparison charges a single
external write of the stated bit volume per stored state.

This bounds schedules that process every specified state on every
selected position. It allows shared divisors and variable precision.
Removing composite positions early, merging previously separated
groups, skipping states, keeping intermediate data on chip and
evaluating the prime count directly each change the model.

## Bound for one path

Follow one position through S stored states. Let \(W_i\) be the log
base two of the LCM of its group at time i and put \(y_i=h(X_i)/W_i\).
The nonincreasing widths satisfy
\[
 \lambda=332192810<W_i<2^{52},\qquad
 W_1/W_S<2^{24}.
\]
The first strict lower bound holds because every odd label exceeds
the stated power of two. Write \(B_z\) for the number of constant
windows of length \(z+1\) in the S processed bits. For every
\(z\ge1\) this path obeys
\[
 \sum_i y_i\ \ge\ \frac{S-B_z}{55+z}-18-\frac{6S}{\lambda}.       \tag{1}
\]

Call an edge exact if \(X_{i+1}=3^b X_i^2\) over the rationals for
the next bit b. Always this equality holds modulo the child LCM.
For an inexact edge, clearing denominators gives a nonzero multiple
of that LCM bounded by \(4\cdot2^{2h_i+h_{i+1}}\), so
\(2h_i+h_{i+1}\ge W_{i+1}-2\). For an exact edge the cancellation
after multiplying a reduced square by three is at most three, so
\(|h_{i+1}-2h_i|<2\).

Partition the states into runs \(s,\ldots,t\) of r states linked
by exact edges. Each run ends just before an inexact edge, except
the final run. Set \(q=53+z,\ a=q/(q+2)\). Backward substitution
on the exact edges gives
\[
 \sum_{i=s}^t y_i-a y_s
 \ \ge\ \frac{2(1-(1+a)2^{-r})h_t-2(r+a)}{W_s}.                \tag{2}
\]
Indeed \(h_i\) differs by less than two from \(2^{i-t}h_t\),
and \(W_i\le W_s\).

Discount one state for every constant window of length \(z+1\)
within the run's \(r-1\) exact-edge bits, leaving \(r'\) charged
states. The total discount is at most \(B_z\).

* For \(r'\le q\) and an inexact edge following the run, add
  \(a y_{t+1}\) to (2). The coefficient
  \(\mu=\min(a,1-(1+a)2^{-r})\) is at least \(r'/(q+2)\).
  For \(1\le r\le q\) this follows by concavity and the two
  endpoints. For \(r>q\) it equals a. Applying the inexact-edge
  bound gives at least
  \(r'/(q+2)-(1-W_{t+1}/W_s)-6r/W_s\).
  A final run of this type contributes at least zero and loses
  less than one unit of the proposed bound.
* For \(r'>q\), the exact-edge bits contain both values. Their
  initial constant stretch has length at most \(z+r-r'\).
  If the edge word represents d then \(X_t=3^d X_s^{2^{r-1}}\).
  Both d and \(2^{r-1}-d\) are at least \(2^{r'-z-2}\).
  When \(X_s=\pm3^j\) for an integer j, this bounds the absolute
  exponent of three in \(X_t\) from below. Otherwise some prime
  other than three survives to multiplicity at least \(2^{r-1}\)
  in its numerator or denominator. Zero is impossible since every
  represented residue is a unit. Thus \(h_t\ge2^{r'-z-2}\).
  With \(W_s<2^{52}\), the positive term in (2) alone is at least
  \(2^{r'-q-1}\ge r'/(q+2)\).

Adding the inequalities telescopes the terms with a. The sum of
the width losses \(1-W_{t+1}/W_s\) is bounded by
\(\ln(W_1/W_S)<17\), since these drops occur on disjoint
segments. This proves (1).

## Aggregating without double counting

Assign each maximal prime power in the full selection's LCM to one
position containing that power. Weight a path by the sum of the log
base two of its assigned powers. At every group the total path weight
is at most its own W. Hence the sum of the actual charges is at least
the right side of (1) times the log of the full LCM. The assignment
is used only in the argument.

On the odd part u alone the replay found \(B_5=7074465\).
For a binary integer u, the bit mask \(u\oplus(u\gg1)\) marks
changes and the leading one. OR its shifts by zero through \(z-1\).
Its population counts all nonconstant windows plus the z high bits,
so subtracting it from the width gives \(B_z\). The replay also
checked this rule by counting runs directly on reduced grids.

Equation (1) gives a conservative **3,652,362** per path.
The [18-free-bit block bound](grid_axis_reciprocal.md#cost-on-the-8388094-survivors)
gives \(\log_2\operatorname{lcm}>59193386495965\) on the full set.
Multiplying and dividing by \(8\cdot320\cdot10^9\cdot365\cdot86400\)
gives 2.677937 device-years. For J pairwise coprime labels replace
the log bound by \(\lambda J\). Actual coprimality of the whole set
is unknown.

## Different exponents in different subfamilies

A variant can use each label's own exponent
\(e=(n-1)/4=2^{k-2}h\), or a subfamily's exponent of the same
form. In both cases h is an odd square coprime to three, hence one
modulo three. Power first at \(\lfloor e/3\rfloor\) and finish by
cubing and multiplying by \(3^{e\bmod3}\). The last \(k-2\) bits
of the divided exponent alternate zero and one by binary long
division. Thus the same argument applies on that suffix even if
the starting residues come from different prefixes. With \(B_1=0\)
it gives 2,042,333 per path and **over 1.4974 device-years** on the
full selection. This particular bound uses the divided schedule.

## Reduced experiment

At every state and every nonempty subset, the replay finds the
[minimum larger-component bit length](grid_parallel_regroup.md#optimization-experiment)
of a fraction representing the residue modulo that subset's LCM.
Work backward from the last state. For each subset, minimize the
cost of keeping one group for this step plus its optimal continuation
against splitting it into any two parts and adding their optimal costs
at this same step. Iterated binary splits cover all partitions.
For a fixed partition sum costs over time before optimizing once.

The first four grids use depth three, off multiplier one and wheel
one. The last uses depth two, off multiplier five and all split primes
through 211. All 36 decisions matched FLINT, including three prime
occurrences. The individual divided schedules gave identical decisions.
The table reports bit charges for the full common quarter-powers.

| k | Labels | Product / LCM | Separate | One group | Best fixed | Best splitting |
|---:|---:|---:|---:|---:|---:|---:|
| 36 | 8 | 13 | 10,676 | 10,127 | 10,127 | 10,012 |
| 42 | 8 | 47,125 | 13,327 | 12,334 | 12,334 | 12,229 |
| 48 | 8 | 6,409 | 16,144 | 15,188 | 15,188 | 15,081 |
| 54 | 8 | 47,125 | 19,387 | 18,169 | 18,169 | 18,112 |
| 160 | 4 | 1 | 371,926 | 370,735 | 370,735 | 370,223 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_prefix.py
~~~
