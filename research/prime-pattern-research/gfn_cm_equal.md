# What a half-length power retains about the neighbors of three

## Protocol · December 21, 2026

For \(p=M^2+1\) prime with \(4\mid M\), put \(X\) equal
to the nonsquares. Use the two branches
\(\chi(1-x)=\chi(1+x)=\eta\) on X. At the physical
grids three belongs to the positive branch, unlike the
[opposite-sign branches](gfn_cm_cosets.md). A rule
proved from the equal signs alone would have to work on
this whole branch. A rule specific to three can have
other information.

* For any positive e predict total variation at most
  \(2/\sqrt h\) between the distribution of \(x^e\)
  from a uniform point of either branch and that from
  uniform X, where \(h=\gcd(e,(p-1)/2)\). Derive a
  sharper bound from disjoint cosets. Predict at most
  five missing values at \(h=M\) for \(M\ge8\), and
  none for \(h\ge3M\). Check every divisor h of
  \((p-1)/2\) in every eligible field through M=256.
  Use a second calculation by direct powers at all
  fields through M=40. Keep the M=4 boundary.
* At \(e=M/2\) estimate the loss at a prime from keeping
  either sign of \(\chi(x^e-a)\), allowing zeros through.
  Take \(a=3^j u,\ u\in\mu_M,\ 0\le j<2^{s-1}\),
  \(s=v_2(M)\), assuming three is a nonsquare. For
  positive j seek a minimum loss above 18% on the
  physical lists, enough to fail the split arithmetic
  price at half composite acceptance. For j=0 try
  downward propagation under squaring for a 4% floor.
* At \(e=M\), let \(u\in\mu_{M/2}\). For
  \(0\le j<2^{s-2}\) try to show **at most one** j
  can lose less than .49%, even allowing different
  choices of u, branch and sign. Use second and fourth
  moments in the Fourier comparison. Check all pairs,
  powers and shift classes for \(8\mid M\) through
  M=800. Exercise both sine and cosine, the frequency
  collision at ratio three and the internal coset.
  Verify the Fourier estimates before applying the
  variation error. Check the nearest four moving
  powers on the equal-sign branches as an independent
  transfer of the [rotation bound](gfn_cm_lags.md).
* All finite fields are arithmetic checks. The cost
  gate concerns only the uniform branch at a prime
  and the stated hypothetical composite rate. A
  measured saving needs an actual proof or held-out
  predictive rule on the fixed input and a priced
  schedule. Use no accelerator or physical powers.

### Additional trial after the first power-family checks

There were no constant signs among 257,680 branch and
coefficient choices. Strengthen the Fourier argument
to arbitrary field coefficients. At \(e=M/2\), hope
to show more than 17.6% loss on all external cosets
when \(3\nmid M\). At \(e=M\) seek at most **one**
exceptional orbit under scaling by \(\mu_{M/2}\)
and inversion, apart from the coset allowing zeros.
Test every pair of external orbits and every combination
with the two internal cosets for \(4\mid M\) through
M=128 including the small orders 3, 4 and 6. Test all
single coefficients by coset sums through M=800 in the
earlier fields. Verify the parity of the autocorrelation
and its fourth-moment bound under all sign choices.
Keep the order-four degeneracy as a negative control.

### Moving the coefficient with the seed

The first four offsets passed the quantitative checks.
For a real shift \(a=\pm1\), now check both branches
and every \(0<|k|\le2^{s-1}\) through M=256. Predict
that each loss at a given exponent and coefficient
equals the other branch's loss, with sign reversal for
odd exponents. In the even case test equality of the
minority with that on the opposite-neighbor branches
when the induced map on the squares of nonsquares is
a permutation. Preserve any small-field constants.
Try to extend the physical nonconstancy proof to the
entire range by translating the union of both branches.

## Distribution after an arbitrary power

Let \(f(x)=\chi(1-x),\ n=(p-1)/2\), and
\(A_\eta=\{x\in X:f(x)=f(-x)=\eta\}\). Both sets have
size \(n/4\). Indeed \(f(x)f(-x)=f(x^2)\) is balanced
on X by the [earlier branch count](gfn_cm_points.md).
Inversion interchanges the two equal-sign branches.
For any e put \(h=\gcd(e,n)\), and take the distributions
of \(x^e\) under uniform \(A_\eta\) and uniform X. Then
their total variation satisfies
\[
 {\rm TV}^2\le
 \begin{cases}
 (3p-4h)/(h(p-1)) & h\text{ even},\\
 2(p-2h)/(h(p-1)) & h\text{ odd}.
 \end{cases}
\]
This bounds the difference in acceptance probability for
**any** decision depending only on that value. At \(h=M\)
at most five values of the unrestricted image can be
missing on either branch. For \(h\ge3M\) none are missing.

### Coset energy

Let g generate the multiplicative group, take a subgroup
\(K=\mu_l\) of squares and put \(d=(p-1)/l\). Write
\(v_i=\sum_{x\in g^i K} f(x)\) for i modulo d. Then
\[
 v_{-i}=(-1)^i v_i,\qquad
 \sum_i v_i v_{i+t}=p[t=0]-l(1+(-1)^t).
\]
The first identity is inversion, using \(\chi(-1)=1\).
For the second, sum over the ratio \(a\in g^t K\) of
the two inputs. For each a the complete correlation on
nonzero x is \(p[a=1]-1-\chi(a)\), by the elementary
quadratic sum. In particular the energy is \(p-2l\)
and the unnormalized Fourier magnitudes are \(\sqrt p\)
except at frequencies 0 and d/2, where they are one.

### Applying the energy to the branches

The fibers of \(x^e\) on X are cosets C of \(\mu_h\)
because ratios lie in the group of n squares. Define
\[
 S_C=\sum_{x\in C} f(x),\quad
 T_C=S_C+S_{-C},\quad
 R_C=\sum_{x\in C} f(x^2).
\]
Then \(4|C\cap A_\eta|-h=\eta T_C+R_C\).
The cross term sums to zero since inversion reverses
T and preserves R.

For even h put \(u_C=R_C/2\), a sum over the distinct
squares in C. Splitting C into two cosets of
\(\mu_{h/2}\) gives \(S_C^2/2\) bounded by their combined
energy. These cosets are nonsquares, whereas \(C^2\)
is a coset of squares. All \(C^2\) are distinct since
\(-1\in\mu_h\). Thus
\[
 \sum_C(S_C^2/2+u_C^2)\le p-h,\qquad
 \sum_C S_C^2\le p-2h.
\]
As \(T_C=2S_C\), the sum of the squared count
discrepancies \(4|C\cap A_\eta|-h\) is at most
\(6p-8h\). For odd h the squares of C run through
a coset of \(\mu_h\) exactly once, with C and −C
giving the same coset. Thus
\(\sum_C(T_C^2+2R_C^2)\le4(p-2h)\) by the same
disjointness and \((a+b)^2\le2(a^2+b^2)\). Apply
Cauchy–Schwarz over \(n/h\) fibers and divide the
sum of absolute discrepancies by \(2n\) for TV.
Every missing fiber costs \(h^2\) in squared discrepancy,
giving the stated support bounds. The support need
not be full at the midpoint, for example at M=16.

## A sign one square before the midpoint

Now \(e=M/2\), so the image of X is
\(V=\mu_{2M}\setminus\mu_M\). At a prime on the current
grids \(M=B^{2^{22}}>2^{40}\), \(s=v_2(M)\ge2^{22}\)
and \(3\nmid M\). The variation error here is below
.000003. Let \(a\ne0\). Up to a fixed sign,
\(\chi(x^e-a)\) tests f on the coset \(V/a\).
All the following loss bounds are for either retained
sign at a prime with a uniform equal-sign seed.

* If \(a\notin\mu_{2M}\), the loss is **over 17.6%**.
  For the subset \(a=3^j u,\ u\in\mu_M,\ 1\le j<2^{s-1}\)
  it is **over 18.16%**.
* For \(a\in\mu_M\) it is **over 4.99%**.
* The remaining shifts \(a\in V\) permit a zero and
  are outside these two bounds.

To prove the first claim take \(l=M,d=M\) in the
coset calculation. Let i index \(V/a\) and let
\(D=d/\gcd(i,d)\) be its order in the quotient.
For external shifts \(D>2\). Fourier inversion, averaged
with the reciprocal coefficient, gives
\[
 |v_i|\le\sqrt p\,\mathbb E_\theta
 \begin{cases}|\cos\theta|&i\text{ even},\\
               |\sin\theta|&i\text{ odd},
 \end{cases}
\]
where the angles are equally spaced on D-th roots.
For odd i, D is divisible by four so both means agree.
Summing the finite geometric series on either side of
a sign change, with \(b=D/\gcd(2,D)\), gives
\[
 \frac1b\begin{cases}
  \cot(\pi/(2b)) & b\text{ even},\\
  \csc(\pi/(2b)) & b\text{ odd}.
 \end{cases}
\]
For even b this is below \(2/\pi\). For odd b it
decreases with b, since \(\sin t/t\) decreases on
\((0,\pi/2)\). Here \(3\nmid M\), so the least
possible odd b is five. This gives a bound below
.647214. For the stated positive j the index is
\(M/2-j\log_g 3\bmod M\) with odd \(\log_g 3\)
by quadratic reciprocity. Its order is divisible by
four, yielding the stronger estimate. The uniform
loss is \((1-|v_i|/M)/2\). Subtract TV.

### The two internal cosets

For \(a\in\mu_M\), put \(b=|\mathbb E_V f|\).
Squaring pairs \(x,-x\) and uses
\(f(x^2)=f(x)f(-x)\). If one sign has minority
fraction \((1-b)/2\) on V, at most \(1-b\) of the
squares have negative sign. At the j-th descent the
mean is at least \(1-2^j(1-b)\) as long as each
layer consists of elements of a common nontrivial
two-part. The first k such layers have respective
weights \(2^{-j}\) inside \(\mu_M\). Charge the
remaining \(2^{-k}\) entirely as negative, giving
\[
       \mathbb E_{\mu_M} f\ge1-2^{1-k}-k(1-b).
\]
At \(b\ge.9,\ k=4\), this gives at least .475.
But the two coset energies require
\(b^2+(\mathbb E_{\mu_M} f)^2\le(p-2M)/M^2<1\).
Hence \(b<.9\). The small variation error gives
the stated loss. The descent also applies starting
one layer lower, as used below.

## At most one exceptional orbit at the midpoint

Take \(e=M,\ r=M/2,\ H=\mu_r,\ Z=\mu_M\setminus H\).
Then \(x^M\) is uniform on Z before branching. Among
all nonzero \(a\notin Z\), identify a with \(aH\)
and \(a^{-1}H\). At most **one** such orbit can
lose less than .49% on either branch with either
retained sign, even after choosing the shift within
the orbit. For \(a=3^j u,\ u\in H,\ 0\le j<2^{s-2}\)
this leaves at most one j, since the index
\(i=M-j\log_g3\bmod 2M\) of \(Z/a\) is distinct
up to sign for these j by reduction modulo \(2^{s+1}\).
The actual j=0 choices \(1,-1,M,-M\) lie in H.

Use the coset calculation at \(l=r,\ d=2M\).
The index zero corresponds to the excluded zero-hole
case. Inversion pairs the remaining noninternal
indices i and −i, giving the same absolute bias
\(|v_i|/r\). TV is below .000003, so every exceptional
orbit would have \(|v_i|/r>.99\).

### Two external pairs

For distinct \(1\le i,k<M\), take the Fourier polynomial
P with coefficients at \(i,-i,k,-k\) equal to
\(\epsilon_i,(-1)^i\epsilon_i,\epsilon_k,(-1)^k\epsilon_k\),
where the signs pick the absolute values of the v's.
On uniform d-th roots write \(Y=|P|^2/4\). Then
\[
  2(|v_i|+|v_k|)\le 2\sqrt p\,\mathbb E\sqrt Y,
 \quad \mathbb E Y=1,\quad 0\le Y\le4.
\]
By Parseval \(16\operatorname{Var}Y\) is the sum of
squares of all nonzero-lag cyclic autocorrelations of
the four coefficients. It is at least four.

Indeed, if \(2i=\pm2k\bmod d\), one pair of frequencies
is the other translated by M. The parities agree,
so P vanishes on half the roots, implying variance
at least one. Otherwise, when all four lags
\(\pm2i,\pm2k\) are distinct, each has odd coefficient
because cross terms occur twice with the same parity.
If one doubled index equals M, its autocorrelation is
±2 and no cross term can have this lag. This proves
the lower bound without any spacing condition.

For \(0\le Y\le U\) with mean one, use
\[
 \mathbb E\sqrt Y=1-\tfrac12\mathbb E(\sqrt Y-1)^2
 \le 1-\frac{\operatorname{Var}Y}{2(1+\sqrt U)^2}.
\]
This gives \(\mathbb E\sqrt Y\le71/72\). Thus the two
absolute biases cannot both exceed .99 at physical M.

### The internal index and an external pair

If \(|v_M|/r>.99\), apply the descent above from Z
to H with k=6. It gives \(v_0/r>.90875\). Add the
coefficients at 0 and M with signs chosen to take
absolute values, and just one external pair at
\(i,-i\). The same Fourier calculation bounds
\[
       |v_0|+|v_M|+2|v_i|\le2\sqrt p\,\mathbb E\sqrt Y.
\]
For odd i the two internal terms are real and the
external pair imaginary. Thus \(Y\le2\). The
autocorrelation at M contributes four and the two
lags \(\pm2i\) contribute one each to the variance
numerator. This gives \(\mathbb E\sqrt Y<.968\).
For even i with \(2i\ne M\), the four cross lags
\(\pm i,M\pm i\) each contribute coefficients ±2
before collisions. The two lags \(\pm2i\) have unit
coefficients and can cancel at most one unit at two
of the cross lags. The lag M contributes four as
before, giving at least \(4+4+4+1+1=14\) in total.
The bound with \(U=4\) now gives less than .952.
At \(2i=M\) the autocorrelations can cancel completely.
Here the two external cosets form V, and their means
agree by inversion. The bound \(b<.9\) above suffices.
In all other cases simultaneous biases above .99
would require \(3(.99)+.90875\le4(.968)\sqrt p/M\),
impossible at this size. This proves the claim.

## Moving shifts on the equal branches

For \(e=M+k,\ 0<|k|\le2^{s-1}\), the signs of
\(x^e-1\) and \(x^e+1\) each take both values on
**each** equal branch at the physical grids.
Thus this result includes testing \(x^M\pm x^j\)
at the small positive j used by the earlier screen.
The extra factor \(x^j\) has known sign. The result
is about a variable x on the branch.

Here are the changes to the [moving-shift proof](gfn_cm_moving.md).
Write \(Y=X^2\) and \(D=A_+\cup A_-\). Now D is
the positive half under \(x\mapsto f(x^2)\), and
negation preserves each branch. Inversion interchanges
them. For either shift, inversion multiplies the
tested sign by \((-1)^e\). Zeros are impossible by
the two-part of e. Thus for even e the two branches
have identical outcomes in distribution. For odd e
the distributions are reversed.

* For even e, a selection losing a fraction \(\beta\)
  on one branch loses that same fraction on D. It
  gives \(f(\pm y^{e/2})\) on the positive half of Y.
  At kernel two this map is a permutation of Y, so
  by balance the fraction of errors in the induced
  relation \(f(Ty)=\sigma f(y)\) on all Y is exactly
  \(\beta\). The same [even iterate](gfn_cm_moving.md#kernel-size-and-the-exceptional-iterate)
  excludes zero errors. For kernel at least four,
  adjoin a translate of D by a kernel element w with
  \(w^2\ne1\). The union has size \((3n-C)/4\)
  for the same correlation C as in the earlier proof.
  The two translates therefore give the same bound
  with the two input signs exchanged.
* For odd e of kernel one write \(T(x)=x^e\).
  Negation absorbs the coefficient −1. Inversion
  gives \(f(Tx)=\sigma f(x)\) on D except at
  \(2b\) positions, \(b=\beta n/4\). Multiplying
  the relations at x and −x gives \(f(Ty)=f(y)\)
  on the positive half of Y with at most \(2b\)
  exceptions. Balance extends this with error fraction
  at most \(2\beta\) on Y. Apply the even iterate
  again. For odd kernel at least three, the three
  branch translates in the earlier proof use distinct
  shifts, so the unchanged Weil estimates apply.

For \(k=\pm2\), the [rotation argument](gfn_cm_lags.md)
now gives \(\beta>1/30\). For \(k=\pm1\), the guard
for staying in D, the number of errors and the
permutation of Y are the same. In the final estimate
on X replace \(f(x)-f(-x)\) by \(f(x)+f(-x)\).
It equals \(2f(x)\) on D and zero elsewhere. The
two correlations now add and \(2(A^2+B^2)\ge(A+B)^2\)
gives the same lower bound **\(\beta>.04279\)**.
These two quantitative statements require only
\(32\mid M,\ M\ge1024\).

## Replay and cost implication

The [checker](gfn_cm_equal.py) examined 546 power
partitions and 605,385 fibers across 21 fields through
M=256. The 160 literal branch comparisons passed.
At e=M the only missing values were one per branch
at M=4 and 16. The 896 moving offset and sign checks
gave four constants, all at M=4, and all 232 balanced
permutation checks passed. Among 112 nearest-offset
checks the smallest losses were 49.3408% odd and
49.3815% even. Small fields are controls outside the
size range of the physical theorem.

Over 20 fields with \(8\mid M,\ \chi(3)=-1\) through
M=800, none of the 257,680 shifted branch signs was
constant. There were 2,265 pairs of exponents including
38 with ratio three. The all-coefficient checks included
10,406 external cosets and 58,186 fourth moments for
28,464 index pairs. The order-four control had zero
variance 22 times. A separate direct implementation
checked 25,671 fibers, 464 shifts and 1,977 exponent
pairs, plus 82 positive j on the two internal cosets
and the neighboring pair. All bounds passed.

At a checkpoint \(x^{M/2}\), continuing by exponent
\(M/W\) reaches the [split endpoint](gfn_cm_base_three.md#price-sensitivities).
Relative to using \(x^M\), the first exponent drops
one trailing square and the second adds one. With
the same width-seven tariff and half of composites
continuing, even a free screen would need prime recall
above .8255 at shift four or .8291 at shift one.
The 17.6% loss floor puts the rare-prime speed ratio
below \(.824/.8255<1\) for any external shift under
the uniform branch law. The physical arithmetic prices
are borrowed from the base-three examples. This is
a conditional comparison. The specific seed three
may have extra structure, and neither its recall nor
composite pass rate follows from the theorem. The
[fixed-seed transfer](gfn_cm_yield.md) remains a separate
experiment. No campaign credit or exclusion follows.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_equal.py
~~~

Final M4 run .67 CPU / .85 wall seconds on one
low-priority thread, peak RSS 51,232,768 bytes.
All four parent runs used 2.14 CPU seconds and
peak RSS 51,527,680 bytes. Independent controls
used .17 CPU / .19 wall seconds and peak RSS
25,133,056 bytes. No GPU, cloud or target power.
