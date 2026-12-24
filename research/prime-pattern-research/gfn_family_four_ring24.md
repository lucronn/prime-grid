# How much can marginal histograms certify about panel stock?

## Protocol before the finite checks · December 24, 2026

Use the same frozen input and independent class draws as
the [shallow variance model](gfn_family_four_bucket_variance24.md).
Let $N$ count distinct input rows here. Gate $i$ has $k_i$
compatible classes with fixed nonnegative integer sizes
$a_{ic}$ summing to at most $N$. Empty classes count as
choices. The draw selects one class per gate uniformly.
Let $S$ count all strikes with repeats and $D$ the distinct
rows struck. The stock is $N-D$.

Predict that a circular arrangement of each gate's classes
certifies a lower bound on the worst possible upper tail of
$D$ over all set systems with the supplied sizes. Compare
the analytic product with every tuple of cyclic translations
for $N=2$ through 7 and one through three gates, each length
between 0 and $N$. Reject on any discrepancy in the number
of disjoint tuples. Check the coefficient recurrence for
several disjoint row banks against direct enumeration of
every class draw and placement on tiny examples. Include an
example with private allocations for the largest classes.
Reject on any violation of the stated tail inequalities or
failure of the private allocation to improve the chosen
example at its largest threshold. Use no prime labels, deep
screens, model fitting or outcomes from physical panels.

## The marginal-only guarantee and its limit

With $m$ gates let $K=\prod_i k_i$ and
$W(x)=\prod_i\sum_c x^{a_{ic}}$. For $1\le h\le N$ set
$T_h=K^{-1}\sum_{s\ge h}[x^s]W(x)$. Write $U_h$ for the
largest $\Pr(D\ge h)$ over all arrangements of these class
sizes on $N$ rows. For $0\le r\le s\le N$ put

$$
Q(N,s,r)=\prod_{j=1}^{r-1}\frac{N-s+j}{N},
$$

with empty product one. Then

$$
Q(N,h,\min(m,h))T_h\ \le\ U_h\ \le\ T_h.
$$

Thus $T_h\le\epsilon$ certifies at least $N-h+1$ distinct
survivors with probability at least $1-\epsilon$. If the
lower bound exceeds $\epsilon$, no guarantee of that size
can follow solely from these histograms and independent
draws. Apply the latter test at $h-1$ to challenge a proposed
improvement by one row. The construction allows arbitrary
assignments of rows to classes. Actual modular powers supply
additional constraints outside this comparison.

The upper bound follows from $D\le S$. For the lower bound,
place the classes of each gate consecutively on a circle of
$N$ labeled rows. Fill unused space with incompatible rows.
Rotate each gate independently by a uniform integer number of
positions. For a fixed tuple of draws the selected positive
intervals now have independent uniform starts.

Suppose $r$ positive intervals have total length $s\le N$.
Fix the first start. Each disjoint placement has one of
$(r-1)!$ cyclic orders and a weak composition of $N-s$ unused
rows into $r$ gaps. The count divided by $N^{r-1}$ equals
$Q(N,s,r)$. Zero positive intervals give probability one.
For any tuple with $s\ge h$, truncate the selected intervals
at their right ends to total length $h$. This may depend on
the tuple, independently of the rotations. There are at
most $\min(m,h)$ positive lengths left, and $Q(N,h,r)$
decreases weakly with $r$ on that range. Disjoint truncated
intervals already cover $h$ rows. Averaging first over draws
and then over rotations proves that at least one **fixed**
arrangement attains the lower bound for that threshold.

### Allowing a small overlap

After the first enumeration we checked a refinement on the
same small cases. Fix a tuple with $r\ge1$ positive lengths
summing to $s\le N$. Let $0\le t=s-h$ be strictly smaller
than every positive length. Its exact circular probability
of covering at least $h$ rows is

$$
\frac{(r-1)!}{N^{r-1}}
\left[
\binom{N-s+r-1}{r-1}+
\sum_{j=1}^{r-1}\binom{r}{j}
\sum_{u=j}^{t}
\binom{u-1}{j-1}
\binom{N-s+u+r-j-1}{r-j-1}
\right].
$$

Tied starts or an interval containing the whole next
interval already lose more than $t$ rows. In a circular
order with lengths $a_i$ and successive start gaps $g_i$,
each extension past the next start must therefore lie
within the next interval. The distinct coverage is then
$\sum_i\min(g_i,a_i)$, since each extension is also covered
by later intervals up to the gap containing its endpoint.
Conversely these disjoint pieces suffice when the positive
deficits $(a_i-g_i)_+$ total at most $t$. Choose the $j$
positive deficits, compose their sum $u$ into $j$ positive
parts and spread $N-s+u$ excess rows among the remaining
gaps. All gaps are positive under the length restriction.
The first term counts zero deficits. Larger allowed losses
can always use the formula at a smaller valid margin as a
lower bound.

## Giving the largest classes private space

Partition the rows into banks of capacities $C_b$ with sum
$N$. Assign every class wholly to one bank, requiring that
the mass assigned by **each gate** to a bank be at most its
capacity. Rotate each gate's classes independently within
each bank. For example reserve disjoint rows for selected
large classes of each gate, then share the remaining bank
among all residual classes. This can remove the most costly
collisions on a rare upper tail.

For a fixed tuple and a bank with $f$ positive selected
classes totaling $u$, each pair of lengths $a,a'$ intersects
with probability at most $(a+a'-1)/C_b$. The union bound
for any collision in that bank is at most
$((f-1)u-f(f-1)/2)/C_b$. The following polynomial recurrence
sums these costs without enumerating combinations of draws.
For one bank let $H=\sum_c x^{a_c}$ for the current gate,
$F=\sum x^{a_c}$ over its positive classes in that bank
and $Y=\sum(2a_c-1)x^{a_c}$ over the same classes. Start at
$(W,J,L,R)=(1,0,0,0)$ and update simultaneously,

$$
(W,J,L,R)\longleftarrow
(WH,\ JH+WF,\ LH+WY,\ RH+JY+LF).
$$

Here $J$ tracks $f$ and $L$ tracks $2u-f$. Each new
same-bank pair adds twice its overlap numerator to $R$.
The final $W$ is common to all banks. Writing $R_b$ for
the final fourth polynomial from each bank gives

$$
U_h\ge \frac1K\sum_{s\ge h}
\max\left(0,\ [x^s]\left(W-\sum_b\frac{R_b}{2C_b}\right)\right).
$$

A bank used by at most one gate contributes zero pair cost.
This design may be stronger or weaker than the circle.
Take the largest **whole-tail** lower bound from different
layouts. Taking the best layout separately for each sum
would require different row assignments for different draws.

## Exact checks and cost

The [small enumerator](gfn_family_four_ring24.py) passed
all 1,519 length vectors and 893 exact small-margin checks.
It also tested all 48 draw tuples in unequal banks of sizes
three and four, and 27 tuples in four equal banks of size
two. Every coefficient bound passed against the disjoint
probability averaged over all translated selected intervals.

At $N=8$ with three gates of sizes $(2,1,0)$, only the
three largest classes together reach $h=6$. One circle
gives $(3/16)/27$. Putting each size-two class in its own
bank and all singleton classes in the fourth achieves
$1/27=T_6$, proving the marginal upper bound sharp there.
In the unequal example the bank loss estimate exceeded
one at the top sum, illustrating the need to clip at zero.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B gfn_family_four_ring24.py
~~~

One low-priority M4 thread used .05 CPU and .06 wall seconds
initially, then .07 CPU and .08 wall seconds for the extended
checks. Peak RSS was 17,858,560 bytes. No GPU or cloud work.
These are exact model calculations with no measured prime
enrichment or change in testing and verification cost.
