# Fourth moment for the five-factor octet survivors

## Comparison fixed before the incidence checks · December 21, 2026

Use the [5,300-key grid](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
and [fixed quota pricing](gfn_aligned_octet_quota.md#quota-at-81773-bits).
Test whether three distinct rows have independent strikes under
the prescribed-sign lift model, with all four-row exceptions
confined to tuples of empty symmetric difference. Reject the
bound on a failed incidence or translated-target check. Require
expected shortfalls below .011 and .082 jobs at the revised
nominal and .99-density thresholds. Keep the original mean,
odds, execution costs and recovery assumptions. Reprice the
same equally screened population. There is no fitting, feature
ranking, new sieve or primality label in this comparison.

## Which repeated residues matter

The [shallow census](gfn_aligned_octet_axes.md#screening-cost-and-census)
leaves a family \(\mathcal F\) of \(L=4{,}301{,}440\)
distinct five-sets of odd fields. For each \(A\in\mathcal F\)
the base is \(512\prod_{p\in A}p\). Use the
[fixed-sign model](gfn_aligned_octet_supply.md#conditional-deep-supply)
for progression primes \(q=1+2^{22}k>2^{32}\).
At q, a sign mismatch prevents a strike. For a compatible
A the strike is one affine equation modulo k on independent
uniform higher lifts of the field logarithms. Its coefficients
are the incidence row of A. The common power of two acts as
a translation. Use fresh lifts at each q. The model already
allows coincident powers and overlapping row supports.

Two distinct rows have an identity minor. Three distinct rows
are linearly independent modulo two. A zero sum of any pair
would repeat a row and the sum of three rows has odd weight.
Consequently some three-column determinant is odd. The largest
absolute determinant of a binary matrix of size three is at
most two, so this minor is a unit over every modulus. For the
determinant bound at size d, border the binary matrix M by a
top row and left column of ones, replacing the lower block by
\(1-2M\) entrywise. Subtract the top row from each other row
and apply Hadamard before subtraction to get
\[
 |\det M|\le (d+1)^{(d+1)/2}/2^d.
\]

Consider four distinct rows A, B, C, D whose symmetric difference
is nonempty. Their independence modulo two follows by the same
three-row argument. An odd four-column determinant has absolute
value one or three by the displayed bound. If the rank were
deficient modulo three, a dependence would have all coefficients
nonzero, hence each is \(+1\) or \(-1\) there. Summing the
columns gives five times the sum of these coefficients equal
to zero modulo three. There must be two of each sign. Thus
each column's signed sum is between \(-2\) and \(2\) and
vanishes modulo three, forcing it to vanish over the integers.
This would make every column even in weight, a contradiction.
The maximal minors therefore have gcd one. Smith reduction
gives a surjection over every \(\mathbb Z/k\mathbb Z\), even
for composite k. These four equations have independent uniform
values.

If \(A\triangle B\triangle C\triangle D=\varnothing\), at a
single q the difference between actual joint no-strike probability
in the model and the product of the marginals comes entirely
from the four-strike term by inclusion-exclusion. All terms up
to order three agree. Both four-strike probabilities are in
\([0,k^{-3}]\) by the triple result. A telescoping product across
q thus bounds the absolute error in joint survival by
\[
 \sum_{k\ge1024} k^{-3}\le\frac{1}{2\cdot1023^2}.
\]
This covers rectangles with a genuine integer relation as well
as rank defects confined to even k.

## Counting exceptions without enumerating the grid

Let \(c_Z\) count ordered pairs in \(\mathcal F^2\) with
\(A\triangle B=Z\). For \(|Z|=2t>0\), split Z into ordered
t-sets R and T. Write \(a_R\) for the count of members of
\(\mathcal F\) containing R. The pairs contributing to this
split have the form \(R\cup I,T\cup I\) with the same I
disjoint from Z. Their count is at most
\(\sqrt{a_Ra_T}\) by Cauchy–Schwarz on their two indicators
over I. Apply Cauchy–Schwarz again over the splits. Summing
over Z and allowing all pairs R,T in the upper bound gives
\[
 \sum_{|Z|=2t} c_Z^2
 \le {2t\choose t}\left(\sum_{|R|=t}a_R\right)^2
 ={2t\choose t}{5\choose t}^2 L^2 .
\]
Every exceptional ordered tuple of four **distinct** rows
appears at some \(1\le t\le5\) since the first pair and
second pair have the same nonempty difference. The sum of
the five coefficients is \(50+600+2000+1750+252=4652\).
Including some repeated rows here can only enlarge the bound.

Let X be the survivor count, \(\mu=E X\). Expand the fourth
power of the sum of centered indicators. Repeated-index terms
with a singleton vanish by independence up to order three.
Each single-row fourth moment is at most its variance, at most
\(1/4\). Each double pair contributes at most \(1/16\).
On four distinct indices the centered expectation is precisely
the joint survival error because all lower-order products agree.
Consequently
\[
 E(X-\mu)^4\le
 \frac L4+\frac{3L(L-1)}{16}+
 \frac{4652L^2}{2\cdot1023^2}
 =\frac{30360764507929960}{8649}.
\]
The last term alone is \(355673967001600/8649\). The argument
holds for any fixed subfamily of the distinct five-sets after
replacing L. A separate mean bound is needed on each subfamily.

## Shortage and matched prices

Use the same [sampled mean floor](gfn_aligned_octet_axes.md#conditional-means-and-uncertainty)
\(\mu_0=1{,}632{,}829.50\) at 81.773 bits rounded to complete
windows, with the previous combined sampling risk below
\(10^{-10}\). For quota \(m<\mu_0\), set \(h=\mu_0-m\).
On a shortfall \(u=m-X>0\), \(\mu-X\ge h+u\) and
\(u/(h+u)^4\le27/(256h^3)\), maximized at \(u=h/3\).
Thus
\[
 E(m-X)_+\le\frac{27}{256h^3}\frac{30360764507929960}{8649}.
\]
The [driver](gfn_aligned_octet_moment.py) changes only this
shortage allowance in the fill fraction. It reuses the same
retry rule, prefix recovery, proof, audit and 164 independent
replays. The two earlier shortage bounds at their own quotas
were 8.19271968 and 16.15576455 jobs.

| Density | Jobs | Retry starts | Expected shortage upper | Score one below | Score |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,003 | 3,187,191 | .01046639 | .50008814961867 | .50008836680687 |
| .99 | 1,616,166 | 3,219,311 | .08001510 | .50008829367108 | .50008850868132 |

Even zero shortage with one fewer primary gives .50008815290941
and .50008831857482, below .500088250031 and .500088407582.
Further improving only the supply tail cannot save that next job
under the fixed scoring rule. The nominal and stressed plans
remove 12 and 23 primaries and 24 and 46 retry starts respectively.

The [screen sensitivity](gfn_aligned_octet_screen.md#matched-carry-check-and-sensitivity)
uses a .62 late-band multiplier and the original early charge.
All prices below are T4-years. Savings compare the two shortage
bounds with the same phase assumptions and costs.

| Density | Phase model | Two moments | Four moments | Saved | Saved % | Speedup |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Unchanged | 114,292.636 | 114,291.792 | .844 | .0007383 | 1.00000738× |
| 1 | Forward | 112,016.263 | 112,015.436 | .827 | .0007381 | 1.00000738× |
| 1 | Local | 112,278.736 | 112,277.907 | .829 | .0007381 | 1.00000738× |
| .99 | Unchanged | 115,429.918 | 115,428.300 | 1.617 | .0014012 | 1.00001401× |
| .99 | Forward | 113,130.535 | 113,128.950 | 1.585 | .0014007 | 1.00001401× |
| .99 | Local | 113,395.660 | 113,394.072 | 1.588 | .0014008 | 1.00001401× |

The conditional prime floor after earlier misses and the
unmeasured native timings still enter these prices. The gain
comes from charging fewer reserve jobs. The proof gives no
prime enrichment or guarantee of the actual deep count.

## A separate check on the prime dependence assumption

Extend the [local replacement model](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
past the deep sieve. Assume fresh higher lifts, fixed signs,
independent terminal thinning, and a separately calibrated
marginal prime probability at least p on each intended job
conditional on the selected list and fixed signs, averaging
over the fresh later gates. In each replacement, additionally
condition on the other gates. Replacing
one q by independent strikes with the same marginals changes
the probability of zero winners only if q must strike every
member of a remaining set of at least four. For zero to three
members, the probability agrees exactly. For four or more,
either all-strike probability is at most \(1/k^3\) by taking
any triple. This argument applies to each fixed prefix without
a factor for its length. The 234,858,361,249 windows give
\(K=985067364020125696\) as a lower bound on unscreened k.
The telescoping error for each prefix is at most
\(1/[2(K-1)^2]<5.153\cdot10^{-37}\).

For a prefix of size r in a quota m with t actual jobs,
the independent comparison gives at least
\(1-(1-p)^{\min(t,r)}\ge (t/m)[1-(1-p)^r]\) by concavity.
Taking expectations gives the same fill chord. The alternate
suffix expression in the [recovery price](gfn_prefix_recovery.py)
is at most that chord, since the fill fraction is at most one
and the shorter-candidate rate is at least p. The prefix weights
are nonnegative and sum to at most one. Subtracting the error
once from the final score leaves both quotas sufficient.
This alternative still requires a correct marginal calibration,
the fresh-lift law through later factors, and the existing
execution assumptions. It cannot establish the physical prime
rate from local survival probabilities alone.

## Checks and reproduction

A singleton column extends a unit minor on the other rows.
For the remaining cases enumerate multisets of nonzero column
masks of weight at least two with row sums five, rejecting
repeated rows. This exhausts the labeled-row incidence types up
to permutations of fields. Both three-row types had unit Smith
factors. On four rows the final Smith entries 0, 1 and 2
occurred 30, 224 and 10 times. Every earlier entry was one.
Every exceptional type and only those types had empty symmetric
difference. Direct convolution of uniform field images at
\(k=3,4\) checked 1,011 translated targets across the three
representative Smith cases. A genuine relation reached the
\(1/k^3\) bound. For all 252 five-sets on ten symbols the
63,504 ordered pairs gave total squared multiplicity 7,939,008
and passed every difference-size bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_moment.py
~~~

The final low-priority M4 run used 1.10 CPU / 1.21 wall seconds,
peak RSS 77,627,392 bytes. Including the first replay before
the zero-shortage and replacement checks gives 2.35 CPU /
2.76 wall seconds, peak RSS 78,151,680 bytes. No GPU, cloud
or target-size primality work. The more consequential uncertainty
is now the physical rate per arithmetic phase and the prime
density on the selected candidates.
