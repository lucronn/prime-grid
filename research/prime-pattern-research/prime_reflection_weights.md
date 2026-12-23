# Sampling from scores that mix every reflected parity

## Protocol · 2026-12-19

Offer a joint method using one common length across
all \(2^{24}\) slots. Apply a Walsh–Hadamard transform
to the vector of [original overlap signs](prime_reflection.md),
square its coordinates and use them as weights for
sampling candidate tags. Individual weights can see
every slot, cross terms include equal-length pairs,
and the sum is known exactly. Permit learned weights
on the transform rows and rotations of the basis.

Combine the [full-vector expansion](prime_reflection_grid.md)
with the [new small-subset estimate](prime_reflection_runs.md)
to test whether the chance of a prime in six draws
can exceed half. First target .04 for any fixed
rounded grid with constant normalization and arbitrary
quadratic scores. Then allow total weight to vary
by a factor of 20,000. Try a degree-220 nonnegative
Chebyshev approximation after multiplying by each
score. Use actual uniform anchors and charge any
bad grids or small denominators. Check constants
by rational recurrence. Try to remove all even
products of size at most 222 from the condition for
unrestricted processing.

For small powers of two enumerate every binary
sign vector. Compare a fast transform to all direct
character sums, recover normalization and the complete
degree support including cancellations. Check ties,
a zero score, concentration at a single tag and
a spectrum spread over several tags. Include a
nonconstant weighted sum and the ratio outside the
claimed range. Use no fitted prime labels. Count the
transform, feature and normalization costs separately.

## A full-grid score and the result

Use the actual [rounded labels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
and the common length \(l=83048426\).
Write \(t=2^{24}\), and let \(v_e=(-1)^{T_e}\)
where \(T_e\) is the parity of paired ones.
For each 24-bit tag \(s\) compute
\[
       Z_s=\sum_e (-1)^{s\cdot e}v_e,\qquad
       f_s=w_s Z_s^2,\qquad p_s=f_s/\sum_i f_i .
\]
The dot in the exponent is binary. When all weights
are one, \(\sum Z_s^2=t^2\) by orthogonality.
A complete basis pattern can put all mass on a
single label. A learned real orthogonal basis with
the same scaling has the same normalization.
Each position of the all-failure list may have a
different distribution. Couplings among positions
are allowed, provided each marginal satisfies its
condition. No extra data about the anchor are given.

**On every fixed rounded grid**, six draws from any
constant-normalized quadratic scores give a prime
chance below **.039652**. This includes arbitrary
nonnegative quadratic scores whose sum is a positive
constant on the sign cube. The same bound holds if
there are higher terms of odd degree only.

**On the random grid** of the [run calculation](prime_reflection_runs.md)
under its prime-pool assumption, arbitrary nonnegative
quadratic scores with total varying by a factor of
20,000 give a ceiling below **.378621**. In particular
the \(w_s\) in the explicit construction can vary
between 1 and 20,000, chosen after seeing the grid
and independently of the anchor. The top six by
deterministic sorting of these squared values would
require a separate argument. Sampling repeatedly
until six *distinct* tags are obtained also changes
the marginals.

## Small even products at the full ambient dimension

Let \(B_s(v)\ge0\) be weights with \(\sum_s B_s(v)\le1\)
everywhere on the sign cube. Suppose their expansions
in multilinear monomials have no nonempty **even**
terms above degree 222. Odd terms can have any degree.
Fix the grid outside the union of the first four bad
events in the [separation estimate](prime_reflection_runs.md).
The risk of this union is below .016744.

Consider a nonconstant sieve frequency \(h/q\) and
the function of the whole sign vector
\[
        F(v)=\sum_s B_s(v)\,\mathrm e(hA_s/q),
             \qquad N_s=A_s+ma .
\]
It has magnitude at most one on every cube point.
With respect to uniform cube measure its squared
Walsh coefficients sum to at most one. The true
vector may have a different law. Each nonempty even
product in this expansion has correlation with
\(\mathrm e(hma/q)\) at most \(2^{27+8-3577}\).
Indeed there are at most 222 participating labels,
so the [interval and reindexing cost](prime_reflection_pair.md)
is at most \(2^8 2^{27}\), and (3) of the run
calculation gives at least 3,577 bits on the
extended rectangle. This uses the size of the
participating product, independent of the number
of available measurements.

The number of such terms is at most
\[
        222\binom t{222}
       \le222(3t/222)^{222}<2^{4004}.
\]
Cauchy–Schwarz thus charges at most \(2^{2002}\).
For **all odd terms** use the [uncancelled leading
bit](prime_reflection_grid.md), costing at most
\(2^{808+(t-l)/2}\) after Cauchy–Schwarz. The
constant Walsh coefficient costs at most \(2^{2z-n}\)
from the incomplete anchor period, \(n=2l+1\).

Apply the same [Ramanujan square](prime_reflection.md)
to the original labels, with \(z=710\). The
nonconstant absolute coefficient sum times \(G\)
is below \(2^{2z+48}\). After multiplication the
even terms contribute at most
\(2^{2z+48+2002+27+8-3577}=2^{-72}\).
The other two errors are smaller. The constant
sieve term costs at most \(1/G\) directly, since
the total weight is at most one pointwise.
Thus on any such grid
\[
   \mathbb E_a\sum_s B_s(v(a)){\bf1}_{N_s\ {\rm prime}}
       \le (1+2^{-64})\frac{12.59690}{710\log2}.              \tag{1}
\]
For six normalized distributions add the grid
risk once, giving **.170325** as a strict ceiling.

If nonempty even terms occur only at degree two,
the [fixed-grid result](prime_reflection_pair.md)
allows 5,823 bits at every product. Replace the
factor \(2^{2002}\) by \(t\), and \(2^8\) by
four. Now \(z=2750\) works with no bad grids, since
\(2z+48+24+27+2-5823=-222\). This proves the
fixed-grid result above.

For the unrestricted [weight-distribution
condition](prime_reflection_grid.md), at \(z=512\),
\(H=t+8192\) and zero exceptions, it now suffices
on good grids to bound the sum of squared
small-weight probabilities **only over even sets
of size at least 224** by \(2^{-2200}\).
Apply the direct estimate to the smaller sets,
adding less than \(2^{-400}\) to the normalized
error, and add .016744 for bad grids. The resulting
six-choice ceiling is below .231. The remaining
condition on the large sets is unproved.

## Normalizing polynomial weights

Let \(f_s(v)\) be nonnegative scores of multilinear
degree at most \(D\). After a fixed common rescaling
suppose \(1\le Z=\sum f_s\le R\) on the sign cube.
Take \(j=\lfloor111/D\rfloor\ge1\) and use the
Chebyshev polynomial \(T_j\) of the first kind.
Write
\[
 H(z)=1-\left(
    \frac{T_j((R+1-2z)/(R-1))}
         {T_j((R+1)/(R-1))}\right)^2,\qquad
 \lambda=1-T_j((R+1)/(R-1))^{-2}.
\]
For \(R>1\), \(H(0)=0\), so \(H(z)/z\) is a
polynomial of degree at most \(2j-1\).
For \(1\le z\le R\) its numerator \(H(z)\)
lies between \(\lambda\) and one by
\(|T_j(x)|\le1\) on \([-1,1]\). On \([0,1]\)
it lies between zero and one by monotonicity
of \(T_j\) above one. Hence
\[
             B_s=f_s\,H(Z)/Z
\]
has degree at most \(2jD\le222\) after reducing
\(v_i^2=1\). Its polynomial extension to \(Z=0\)
gives zero since all scores vanish there.
These weights sum to at most one and dominate
\(\lambda p_s\) when \(Z\ge1\). Divide (1) by
\(\lambda\) and sum over the six proposals.
The following ceilings include the bad-grid risk.

| Degree \(D\) | Ratio \(R\) | \(j\) | \(\lambda\) above | Six-choice chance below |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 100,000 | 111 | .36681 | .435429 |
| 2 | 20,000 | 55 | .42439 | .378621 |
| 4 | 4,096 | 27 | .47310 | .341367 |
| 8 | 1,024 | 13 | .45039 | .357737 |

One can retain only the upper bound \(Z\le R\)
on the entire sign cube if the probability that
any of the six normalizations falls below one
on the actual draw is charged separately. Without
the upper bound \(H\) can turn negative. For
example \(R=20000,\ j=55,\ z=20002\) fails.

## Costs and controls

The common-length input uses \(t l\) bit pairs
in direct scans, plus grid setup and shift arithmetic.
A packed sign vector is 2,097,152 bytes. A standard
in-place Walsh–Hadamard transform requires
\(24t=402653184\) signed additions or subtractions
and a 67,108,864-byte array at four bytes per
coordinate. All intermediate magnitudes are at
most \(2^{24}\). Add \(t\) squarings and the
normalization and sampling work. With integer row
weights up to 20,000 the sum is at most \(20000t^2\)
and fits in 63 positive bits. Independent selectors
can require separate transforms. The ceilings grant
all these computations for free, along with any
training and proofs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_reflection_weights.py
~~~

The [rational replay](prime_reflection_weights.py) checked
the normalization polynomials, endpoints and the
out-of-range counterexample. Direct character sums
and the fast transform agreed on all 272 sign
vectors of lengths four and eight. Twenty-four
vectors selected a single tag, 120 tied at the
maximum and 584 individual scores vanished. Both
ends of the weighted sum were attained 20 times.
All 2,112 expansion coefficients had exactly the
predicted support. The replay used .07 M4 CPU
seconds, .09 wall seconds and 26,148,864 bytes peak
RSS. No training, proof runs or new holdout were used.
