# Fixed Gaussian factors and compatible tag blocks

## Protocol before the price sample · December 21, 2026

The [folded table calculation](gfn_gaussian_roots.md)
leaves a 12-byte record open if the entire two-table
product can work together. Try dividing each table by
the dyadic tag of its unscaled axis. Assume one fixed
ordered decomposition of each charged oriented label
\(\gamma=\alpha\beta\) into integral Gaussian factors
modulo units, with the common shift on the target side.
Permit joint selection of all labels and decompositions
after all late strikes. Keep all dyadic tags free and
the [rational parity model](gfn_gaussian_parity.md).
Charge only the one required orientation and let every
record carry its own axis identity for free.

The hypothesis is that the resulting separation and
the need to store every distinct active high axis raise
the b=12 folded record bound by at least 14.4%. Here
the high axis is the one containing the unique split
leader. The complementary low axis can have larger norm.
Retain the same 36-bit history, \(n_0=1280056\)
charged labels, J, screen budgets, 320 GB/s and full
retry, proof, recovery and verification transfer.
Take the larger of gate and table charges at each
common cut b. Reject each budget only if the overall
lower price exceeds it after all risk allowances.

* Classify labels by the signed linear part of their
  low axis tag modulo four, with sign determined by
  the side of the high axis. If the largest class has
  at most .59 of the labels, test a pointwise binary
  merge inequality with coefficient .828. Use a split
  pair with distinct classes and nonoverlapping leaders
  to bound the expected cross-block count. Omit
  orders above 256 for this lower bound. Check small
  cyclic laws and a leading-overlap counterexample.
* Otherwise count distinct active high axes in that
  class separately per side. A preliminary lattice
  check found multiplicity thresholds for three to
  seven low-axis choices of 625, 2500, 32768, 62500,
  83521. It gave at most 81,010 labels in excess of
  two per high axis on each side. Recheck with
  divisor-sum orbit counts and a separate prime sieve.
  Do not assume independence among entries at one axis.
* Apply the same deviation .0002 to two normalized,
  bounded observables over the late prime population.
  Cover all fixed ordered assignments at once and allow
  the two tests to share an arbitrary strike history.
  Draw 524,288 fresh uniform k proposals with replacement,
  Python 3.12 Random(20261221623). Confirm passing
  primality results with FLINT. Fit a lower mean at
  bounded KL log risk −14 separately for the spread,
  concentration and unsplit control scores. Require
  the same sample to support \(Q/P\le.04\) at log
  risk −14. Compare the new record floors to both
  the same-sample control and the earlier folded floor.
  No hardware tests, target primality labels or
  extrapolation to changing factorizations across q.

## The two tags of a passing edge

Use the [oriented labels](gfn_gaussian_sparse.md#a-triangular-minor-for-any-selected-list)
and [one-projection model](gfn_gaussian_parity.md#a-model-with-the-correct-norm-parities)
at \(q=1+4mk\), \(g=4\cdot2^{v_2(k)}\).
Write the dyadic character additively as \(\chi\)
with values modulo g. Let \(\tau\) be the required
tag after moving the common \((1+i)^{53}\) to the
target side. It is fixed at each q. Units have tag
zero. Include the same 290,326 free labels and the
same fully screened quota \(J=1570382\). Any qualifying
list has \(n\ge n_0=1280056\) charged labels. For a
charged label let H denote the high axis, W the low
one. Only H contains the unique leader, a split prime
of norm greater than 449. The left tag of a passing
edge is
\[
 t=\begin{cases}
 \chi(W),&W\text{ on the left},\\
 \tau-\chi(W),&W\text{ on the right}.
 \end{cases}
\]
Every record in a table belongs to one axis even
when several multipliers represent that axis. Thus
every left block t uses only the right block
\(\tau-t\), and these right blocks are disjoint.
With \(Z_t\) passing labels in this block, the
[ordered pair count](gfn_gaussian_roots.md#from-powered-keys-to-two-tables)
requires at least
\[
 2\sqrt d\sum_t\sqrt{Z_t}
\]
records in total, where \(d=2^{\max(0,b-1)}\)
after free sign folding. This argument charges no
index or multiplier bits beyond the stipulated
record width. It assumes each represented pair supplies
one oriented product and one folded target.

For each odd split prime pair let \(a,\bar a\)
denote its exponents in W, and let c denote the
exponent of an inert prime. Form the vector of
coefficients \((a-\bar a,2\bar a)\) at each split
pair and \(2c\) at each inert prime. Reduce it
modulo four and take its negative if W is on the
right. This is the signed linear part of the left
tag, after substituting the [coupled norm parities](gfn_gaussian_parity.md#a-model-with-the-correct-norm-parities).
Fixed terms including the ramified shift can only
translate the resulting distribution. Partition
the n labels by these vectors. Write \(\lambda\)
for the fraction in the largest class.

## Spread among several classes

Take \(\lambda\le.59\). At most
\((.59^2+.41^2)n^2\) ordered pairs belong to the
same class. Moving mass to the larger class until
it reaches .59 can only increase the sum of squares.
Discard pairs having the same rational leader or
a leader appearing in the other label. There are
at most \(6\cdot5101 n\) such pairs. A rational
leader has at most two groups, each of size at
most 5,101, including the [explicit census](gfn_gaussian_sparse.md#a-triangular-minor-for-any-selected-list)
and the tail cap of 53. Three large factors would
exceed U. Thus each label can involve at most one
additional large rational prime, and both orders
of this overlap contribute at most \(4\cdot5101 n\).

For every remaining pair of different classes, condition
on all generators except the two leader pairs. Each
label requires one independent uniform coordinate,
so both pass with probability \(1/g^2\) whatever the
low images. Consequently conditioning on both passes
preserves the original law of the low axes. The two
signed linear parts differ modulo four. A split
coordinate with nonzero coefficient modulo four
or a half-order coordinate with coefficient two
modulo four makes the difference uniform on a coset
of size at least two. The probability of equal left
tags is at most one half. The exclusion of overlaps
matters. For the two products \(x\cdot1\) and
\(x\cdot y\) with distinct leaders x then y, the
left tag is identical on every simultaneous pass,
although the low linear parts differ.

Write \(Z=\sum_tZ_t,\ S=Z^2-\sum_t Z_t^2\),
\(\mu=n/g\). Then
\[
 E S/\mu^2\ \ge\
 C=(1-.59^2-.41^2-30606/n_0)/2>.22994505.
\]
The [joint moment](gfn_gaussian_roots.md#counting-labels-with-a-passing-dyadic-tag)
gives \(EZ=\mu,\ \operatorname{Var}(Z)/\mu^2\le
v=(g+276)/n_0\) and \(E\sqrt Z\ge\sqrt{\mu/(1+v)}\).

For proportions of total mass one, merge any two
parts x,y with \(x+y\le1\). The decrease of the sum
of square roots divided by the increase in the sum
of squares is
\[
 \frac{\sqrt x+\sqrt y-\sqrt{x+y}}{2xy}=
 \frac1{\sqrt{xy}(\sqrt x+\sqrt y+\sqrt{x+y})}
 \ge \frac2{1+\sqrt 2}>.828 .
\]
Telescoping gives
\(\sum_t\sqrt{Z_t}\ge T=\sqrt Z+.828 S/Z^{3/2}\),
defining \(T=0\) for an empty set. To control the
denominator let \(u=Z/\mu\). For \(u\ge1\), replacing
\(S/Z^{3/2}\) by \(S/\mu^{3/2}\) can overstate it by
at most \(\sqrt\mu(u^2-\sqrt u)\). At \(u\le1\)
the replacement is conservative. Since
\((u^2-\sqrt u)_+\le(u-1)^2+2(u-1)_+\)
and \(E u=1\), the mean loss divided by \(\sqrt\mu\)
is at most \(v+\sqrt v\). Thus for \(g\le256\),
\[
 ET/\sqrt\mu\ge(1+v)^{-1/2}+.828(C-v-\sqrt v)
 \ge1.17296267>1.1729.
\]
Use zero charge above 256 in this branch.

## Concentration in one class

Take \(\lambda>.59\). Hold H and its table side
fixed. Low axes in the largest class have equal
unsigned linear vectors modulo four, since their
sides agree. The [even-divisor multiplicity test](gfn_gaussian_parity.md#a-model-with-the-correct-norm-parities)
applies with \(t=4\) to the window
\([L/{\rm N}H,U/{\rm N}H]\). In detail,
\(W=\theta(1+i)^e\zeta^2\) up to units with
\(e\in\{0,1\}\). Here \(\theta\) contains the
common odd exponents reduced modulo two, and
\({\rm N}\zeta\) has the same odd squarefree
kernel throughout the class. Use the moving window
\([\lceil sL/U\rceil,s]\) on
\(2^e({\rm N}\zeta)^2\) with
\(s\le\lfloor U/{\rm N}H\rfloor\). If the actual
window contains t entries then a window ending at
one of their attained sizes also contains t.

| At least this many low axes | Minimum s | Maximum high norm | Possible high axes |
| ---: | ---: | ---: | ---: |
| 3 | 625 | 145,599 | 66,672 |
| 4 | 2,500 | 36,399 | 13,558 |
| 5 | 32,768 | 2,777 | 500 |
| 6 | 62,500 | 1,455 | 180 |
| 7 | 83,521 | 1,089 | 100 |

There is no eighth entry. Each high-norm upper
limit B in the table is below \(457^2\). Hence
each eligible H has exactly one large factor. To
count it use \(2\sum_p c(\lfloor B/p\rfloor)\)
over split rational primes \(449<p\le B\), with
c the cumulative number of Gaussian unit orbits
excluding common three. The factor two distinguishes
the two orientations. A preliminary direct lattice
enumeration with an Eratosthenes sieve and the
[independent replay](gfn_gaussian_blocks.py) with
\(\sum_{d\mid n}\chi_4(d)\) for \(9\nmid n\)
and FLINT primality agreed on every threshold and
count. Their sum \(A=81010\) bounds the total
excess over two per H on one table side.

Keep at most two labels at each H on each side
in this class. At least \(.59n-2A\) remain.
If V counts active retained labels then at least
\(V/2\) distinct high-axis records are necessary.
Each passing label needs its high axis present
even if every multiplier can be shared elsewhere.
Thus the expected number of these records is at
least \((.59n-2A)/(2g)\). All g are included here.

## Simultaneous selection and sampling

For the spread branch use the observable
\(T1_{g\le256}/(2\sqrt n)\le1\). For concentration
use \(V/(2n)\le1\), with deterministic tie breaking
on the retained labels. All bounds above apply to
each fixed list and assignment. The event of a
downward deviation exceeding .0002 on either
observable over all Q prime positions has log risk
at most
\[
 \log2+(J+1)\log(9676776\cdot10^8)
     -2Q(.0002)^2<-296366980 .
\]
Use the [previous lower Q](gfn_gaussian_sparse.md#bounding-character-coincidences).
Each assignment takes up to J labels with one
choice of the left factor per label, determining
the other factor modulo units. There are fewer than
\(10^8\) possible first factors since its norm is
at most U. The simultaneous bound allows arbitrary
choice of those factorizations upon seeing every
strike, provided the chosen assignment is then the
same across q.

Let P be the number of k positions, composite
proposals included. The new sample had 18,255 prime
occurrences. The accepted k, little-endian uint64
in draw order, have SHA-256

~~~text
9228b8eed7937c96bbd072a02519a30a24093c4f0b3bf1975a531af34a1ee72b
~~~

Use the following [bounded KL test](gfn_gaussian_roots.md#weighted-prime-count)
with zero score on composites. The upper test for
\(Q/P\le.04\) gave log risk −191.38888. The three
lower endpoints use log risk −14 each. Even charging
all four at \(e^{-14}\), the additional risk is
below .000003327 including the selection event,
well inside the .50 gate after the [prior
allowances](gfn_gaussian_roots.md#weighted-prime-count).

| Score on prime positions | Sample mean | Lower endpoint |
| --- | ---: | ---: |
| \(2/\sqrt{g(1+(g+276)/n_0)}\) | .026902964 | .025737342017 |
| \(2\,1_{g\le256}/\sqrt g\) | .026885671 | .025720419064 |
| \(4/g\) | .023189418 | .022106465822 |

Let \(h_0,h_s,h_c\) denote these endpoints. With
\(\epsilon=.0002\) and \(p=.04\), the two branches
give respective record floors
\[
 R_s=2\sqrt{d n_0}P(1.1729 h_s/2-2\epsilon p),
 \quad
 R_c=P((.59n_0-2A)h_c/8-n_0\epsilon p).
\]
The concentrated expression increases with n by
the positive slope check in the replay. Use
\(\min(R_s,R_c)\). The unsplit control is
\(2\sqrt{d n_0}P(h_0/2-p/32000)\) using the
previous control event and this sample's upper Q.

## Price and scope

At b=12 there are 2,048 folded targets. A 12-byte
off-chip write and read per record gives the following
lower prices at nominal 320 GB/s.

| Case | T4-years for traffic |
| --- | ---: |
| Same-sample unsplit control | 2,256.513941 |
| Spread | 2,642.376029 |
| Concentrated | 2,789.687001 |

The new lower bound is **17.099920%** above the
same-sample control and **15.758628%** above the
earlier estimate of 2,282.660112. Both clear the
14.4% test. For every smaller common b the [gate
floor](gfn_gaussian_roots.md#off-chip-prices-and-the-sign-control)
is at least 2,673.450247. For larger b the new
record charge is nondecreasing. Taking the maximum
of the two charges and minimizing over all cuts
gives b=12, at 2,642.376029 T4-years, above
2,608.845598 / 2,334.307361.

Adding the same initial job floors, retry, proof and
independent replay gives **112,387.153348 /
126,216.044583 T4-years**, increases of .029844% /
.244678% (.999702× / .997559×). The conclusion
requires the modeled image distribution, the
proportional nonlinear price, one common cut,
one fixed ordered factorization per charged label
and two explicit off-chip tables. It charges no
extra index traffic. Further economies from smaller
encodings, on-chip joins, changes of decomposition
across positions or multiple factorizations covering
different targets require a separate calculation.
These bounds concern inventory. No prime yield or
device rate was measured.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_blocks.py
~~~

The script includes 448 different-class comparisons,
12 overlap counterexamples and 1,521 binary merge
checks. It took 2.60 M4 CPU / 3.42 wall seconds
with peak RSS 53,985,280 bytes. Two preliminary
lattice and prime counts used .14 CPU / .24 wall
seconds combined, peak RSS 18,317,312 bytes. No GPU
or cloud resources were used. The next test could
bound the gain from choosing among several alternative
factorizations per label at each q.
