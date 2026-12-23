# One uniform draw from a progression with a deep prime screen

For this progression the first integer b giving at least 50% success in
one uniform draw is **93,159,591**, when the generator excludes every
prime divisor through \(2^b\). The 52% threshold is **96,878,845**.
The extra two percentage points allow a generator within 0.02 in total
variation distance of the desired law. These are conditional targets
for generating a candidate. Producing such a distribution efficiently
remains open.

The [random walk](grid_rough_paths.md#counting-abandoned-walks) reaches
the 52% target at a cost of about 547 million whole-label primality
calls per output. A [restriction on every prime divisor](grid_rough_class.md)
lowers the required depth, but the grid supplies only the label residue.
[Reusing the previous screen](grid_rough_recycle.md) covers positions
in the overlap of two blocks.

With fourteen checks, the first cutoff for independent screened draws
is \(2^{9009473}\). The [finite walk analysis](grid_rough_budget.md)
also bounds the false positives allowed from an alternative filter.

The [split generator](grid_half_selection.md) reached 45.70% on a
small instance with 105 states. The exact small target gave 49.85%.
At prize size even 47,700,000 bits of state between the two output
halves are insufficient for 0.02 accuracy in that model.
[Threshold replay](grid_rough_draw.py) · [Previous screening moments](grid_affine_depth.md)

## Which candidates and which probability?

Use the [full interval](grid_select_fourier.md#full-interval), with
\(N=332192810,\ X=2^N\). Draw the [certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes under the stated sampling law with
duplicate abort. Write \(m=2q,\ n_0=1+m(\lfloor X/m\rfloor+1)\).
Let M be the largest power of two for which \(V=n_0+m(M-1)\le2X\).
The labels are all \(n\equiv1\bmod m\) in \(X<n\le V\). Here
\(M\ge2^{221243944},\ V-X>X/3\). Each label has 100,000,001 digits
and is below \(q^3\).

Set \(Y=2^b\). Keep labels having no prime divisor at most Y.
Take one uniform label among those kept and try the
[order and discriminant certificate](grid_radial_order_tree.md#certificate)
with an independent random base. The table rounds the success bounds
outwards. It charges \(2^{-60}\) in each direction for exceptional q,
abort and witness failure. The probability is over fresh draws.

| b | Lower | Upper |
|---:|---:|---:|
| 93,159,590 | 0.499999997432 | 0.499999998948 |
| 93,159,591 | 0.500000002834 | 0.500000004350 |
| 96,878,844 | 0.519999998291 | 0.519999999851 |
| 96,878,845 | 0.520000003638 | 0.520000005198 |
| 98,000,000 | 0.525981065771 | 0.525981067342 |
| 110,600,000 | 0.589996757199 | 0.589996758777 |

The prime fraction is increasing in the weak sense throughout this
range and down to b = 0. Every removed label is composite. Bounding
the adjacent integer cutoffs therefore locates each crossing. The
lower bounds still hold after subtracting the total variation error
of a generator, provided it meets that error for each good q.

## Counting the surviving composites

Write \(P(z)\) for the sum of \(\log n\) over prime labels through z,
and \(C(z)\) for the corresponding sum over surviving composite labels.
Use \(X\le z\le V\). Logs are natural. The
[uniform prime estimate](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
at the scale X gives
\[
 |\varphi(q)P(z)-(z-X)|<2^{-110}X.
\]
Sum the reduced classes of the fixed wheel above the class modulo two.
Every prime in the interval exceeds 19. The discrepancy bound applies to
each endpoint separately, including prefixes much shorter than X.

Call an integer rough if all its prime divisors exceed Y. Put
\[
 T_j(z)=\sum_{\substack{d>1\ {\rm rough},\ p>Y\ {\rm prime}\\
                   X<dp\le z,\ dp\equiv1\bmod j}}\log p .
\]
For every b in the table,
\[
  |\varphi(q)T_m(z)-T_2(z)|<2^{-86}X.                    \tag{1}
\]
This follows from the [bilinear bound](grid_affine_weighted.md#bilinear-sums-for-the-large-cofactors)
with the two coefficient sequences \(1_{d>1,\ d\ {\rm rough}}\)
and \(1_{p>Y,\ p\ {\rm prime}}\log p\). Both variables exceed
\(2^{93000000}\), and their coefficients are independent of q and z.
Every product is coprime to q since its prime divisors exceed Y.
The character expansion therefore gives both signs of the estimate.
The fixed modulus two requires just one twist.

For clarity, the dyadic mean-square factors divided by the respective
box lengths are each below \(2^{135}\). The common endpoint bound
costs \(2^{30}\) and the numbers of variable boxes and conductor
scales are below \(2^{58}\) and \(2^{27}\). Using the looser lower
endpoint \(2^{34000000}\) in the linked calculation, the mean error
divided by X is bounded by
\[
 2^{257}\left(2^{-0.85\cdot511}
 +2\,2^{0.15\cdot110948864-17000000}
 +2^{1.15\cdot110948864+1-N/2}\right)<2^{-177}.
\]
Markov's inequality and the common prime-window failure allowance
give total risk below \(6\cdot2^{-91}+2^{-74}<2^{-70}\).
The replay checks the numerical hypotheses of both estimates.

Each distinct prime in a surviving composite contributes once to
\(T_m\). The missing weight from repeats, times \(\varphi(q)\),
is below \(\log(2X)(X/Y+q\sqrt{2X})<2^{-1000}X\). Indeed the
count of multiples of \(p^2\) in the progression is at most
\(X/(mp^2)+1\), and \(p\le\sqrt{2X}\).

For \(T_2(z)\) the inner prime sum runs from \(\max(Y,X/d)\)
exclusive to \(z/d\) inclusive, skipping empty intervals. The
[fixed wheel estimate](grid_radial_smooth_pnt.md) summed over odd
classes gives \(|\theta(t;2,1)-t|<2^{-1000}t\) for \(t\ge Y\).
Summing the endpoint errors costs below \(2^{-950}X\).
For \(d\le X/Y\) the main term is \((z-X)/d\), and for
\(X/Y<d\le 2X/Y\) it lies between zero and that value. Thus the
composite ratio comes from a harmonic sum of rough d.

## An explicit harmonic sum

For \(v=\log D/\log Y\) in \([2,2.6]\), define
\[
 H(v)=1+\log v+\int_2^v\frac{\log(t-1)}{t}\,dt .
\]
Then \(\sum_{1\le d\le D,\ d\ {\rm rough}}1/d\) differs from
\(H(v)\) by less than \(2^{-900}\). Each d is one, a prime, or
a product of two primes counted with multiplicity. Partial summation
of the fixed wheel estimate against \(1/(t\log t)\) gives
\(\sum_{Y<p\le Y^u}1/p=\log u+O(2^{-990})\) for \(1\le u\le2.6\),
with absolute error below \(2^{-990}\). The endpoint and integral
errors together cost at most \(2^{-1000}(3+2\log 2.6)\).
For unordered pairs take half the ordered sum and add half the
diagonal, which is at most \(1/(2Y)\). Applying the same harmonic
estimate first to the inner sum and then by partial summation against
the decreasing function \(\log(v-s)\) gives
\[
 \tfrac12\int_1^{v-1}\log(v-s)\,\frac{ds}{s}.
\]
This function is zero at two and its derivative is \(\log(v-1)/v\).
The replay checks the integral by a series and a dilogarithm identity.

Take \(H_-=H(N/b-1)\), \(H_+=H((N+1)/b-1)\). Combining (1) and
the prime estimate bounds \(\varphi(q)C(z)\) between
\((H_\pm-1)\varphi(q)P(z)\) with additive error \(2^{-84}X\)
on either side. To keep the narrow threshold rigorous, remove the log
weights on both sides with the same positive functional
\[
 W\longmapsto \frac{W(V)}{\log V}+\int_X^V\frac{W(z)}{z\log^2 z}\,dz .
\]
It maps a constant to that constant divided by \(\log X\).
The unweighted prime count times \(\varphi(q)\) exceeds \(X/(4\log X)\).
The ratio of **all** survivors to primes is therefore between
\(H_- - 2^{-70}\) and \(H_+ + 2^{-70}\). Taking reciprocals gives
the stated bounds.

## Cost of ordinary rejection and a reduced replay

At b = 98,000,000, independent raw draws until the first survivor
need **60,555,808 to 60,555,809 proposals on average**, using the
[raw prime rate](grid_select_fourier.md#full-interval). Capping the
number at 183 million still gives success above 50.036% if the screen
and final proof finish. This uses \(1-(1-u)^k\ge1-\exp(-ku)\)
for survivor rate u. A one-year cap allows only 0.1724 seconds per
raw draw before accounting for the final proof. Even with unbounded
retries and every prime retained, the margin for extra composites
admitted per raw draw is about \(8.58\cdot10^{-10}\) at this cutoff.
The exact test would have to handle divisibility through \(2^{98000000}\).

I checked all 16,384 positions at \(X=2^{25}, q=29\cdot31\).
A progression sieve and independent products of small primes agreed
on the survivors. Counting prime powers recovered the logarithm of
each screened label, including seven repeated-prime cases at b = 7.
The certificate and FLINT agreed on every label. The finite controls
check the identities on smaller inputs.

| b | Survivors | Primes | Two prime factors | Three prime factors |
|---:|---:|---:|---:|---:|
| 7 | 3,986 | 1,987 | 1,881 | 118 |
| 8 | 3,523 | 1,987 | 1,525 | 11 |
| 9 | 3,140 | 1,987 | 1,153 | 0 |
| 10 | 2,833 | 1,987 | 846 | 0 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_rough_draw.py
~~~
