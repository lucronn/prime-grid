# Can a predictor choose just the right part of each ellipse?

On the [two-line sampler](grid_order_new_theta36_circle.md), a prime
has one positive pair \(x^2+12y^2=n\). A search that needs to retain
the pair for at least one prime needs **over 4.004% coverage** for a
50% chance in one batch, for the filters defined below. Retaining
one part in 110,000 gives a success ceiling of **0.011352%**.
These are bounds on selecting regions. A method summing the entire
ellipse symbolically would face a different question.
[Numerical bounds and experiments](grid_order_new_theta36_regions.py)

## Test on new numbers

For \(W=6,\ S=24q,\ r=1+12q,\ K=\lceil X/S\rceil\), take all
\(K\le A<2K\) and \(n_i=r+S(A+2Ki)\). Screen through 251 and
enumerate the positive pairs by matching \(x^2\bmod S\) against
\(r-12y^2\bmod S\). FLINT classified all survivors independently.
Every prime had exactly one pair. All labels satisfy \(X<n_i<q^3\).

At a chosen prime \(p\mid q\), group the pairs by the slope
\(y/x\bmod p\), including the vertical direction. The possible
directions on \(x^2+12y^2=1\bmod p\) each cover two residue pairs.
Use the 88 bins given by \(n_i\bmod23\) and
\(\lfloor4(A-K)/K\rfloor\). In each bin at position zero, learn
the directions with the most prime hits, breaking ties by increasing
slope with infinity last. Retain one of 24 directions at 47, or two
of 48 at 97. Freeze the choices before using subsequent positions.

| q | p | X | Test positions | Training hits | Test hits | Random mean on test | Odd test flags |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5,311 | 47 | \(2^{35}\) | 1 | 2,129 | 1,363 | 1,355.25 | 3,413 |
| 5,723 | 97 | \(2^{35}\) | 1 | 2,362 | 1,323 | 1,255.54 | 3,162 |
| 9,917 | 47 | \(2^{37}\) | 1, 2 | 3,867 | 5,308 | 5,455.79 | 14,156 |
| 10,379 | 97 | \(2^{37}\) | 1, 2 | 4,226 | 5,172 | 5,198.92 | 13,492 |

The first two tests were 2.88% above the uniform mean. The larger
replication was 1.64% below. In 2,778,138 test visits across the four
experiments, the predictor kept **13,166 of 318,372 primes** against
13,265.5 expected. Within each experiment the positions use disjoint
intervals. Counts across q are visits, with no independence assumption.

Taking the parity of retained pairs flagged 34,223 visits, including
21,057 composites. For D directions with d odd counts, choosing
\(c\in\{1,2\}\) uniformly without replacement flags the label with
probability \(d\binom{D-d}{c-1}/\binom Dc\).
Summing gives 34,279.54 expected flags for random directions. The
observed fraction of prime flags was 38.47%, compared with 38.70%
from the ratio of the two random means.

## Rules and coverage

Use \(X=2^{332192810}, W=9699690, S=4Wq, r=1+S/2\),
\(K=\lceil X/S\rceil,\ L=22500000\) with any allowed product q
of 216,697 distinct 512-bit primes. For each of two independent
uniform starts \(A_j\in[K,2K)\) use \(n_{j,i}=r+S(A_j+iB)\),
\(0\le i<L\), at any fixed integer \(2K\le B<3K\).
Set \(Y=2^{24}, T=\prod_{19<p\le Y}p,\ H=ST\).

Focus on one position. Fix q, B, the entire other start, any
independent coins and \(A_j\bmod T\). This gives the screen results
for all 45 million positions. Skip this position if it fails. There
are m possible starts in this class and their labels are
\(n_0,n_0+H,\ldots,n_0+(m-1)H\), with \(n_0\) the least.
Use the positive quadrant of the annulus
\[
 \mathcal A=\{(x,y): n_0\le x^2+12y^2<n_0+mH,\quad x,y>0\}.
\]
For every residue pair \(\rho\bmod H\) of norm \(n_0\bmod H\),
choose a measurable region \(E_\rho\) inside this annulus. Retain
its lattice points in that residue class. One such rule must cover
all m possible starts simultaneously. Each line in the plane
must meet each region in at most \(J=2^{540000}\) intervals,
counting isolated points. This allows angles, bands, and nonlinear
decision boundaries. For example a Boolean combination of polynomial
signs of total degree sum D, including the annulus constraints, takes
at most \(2D+1\) pieces on every line after ignoring identically zero
restrictions.

Coverage is the mean area fraction over all compatible residue
pairs. Average this over positions and conditions with their actual
probabilities, conditional on a uniformly chosen position passing the
screen. Call the result f. For a purely modular selector, assign each
label the shell of squared width H starting at that label. Selecting
whole shells for each residue pair makes f exactly the mean fraction
of local pairs selected. Each run of consecutive selected labels in
one residue class needs at most two intervals per line. Up to
\(2^{539999}\) runs per pair are allowed, even if the list of pairs
changes with the label.

## Sieve on one region

Let \(Q(x,y)=x^2+12y^2,\ U=\sqrt X/H>2^{30950395}\).
The bound uses the exact 24,197,120-bit T and \(S<2^{110948890}\).
We have \(mH\ge SK-H>X/2\). In coordinates \((x,\sqrt{12}y)\)
the outer radius \(R<2^{14}\sqrt X\). In the original coordinates
the reference area per class is
\[
 D_0=|\mathcal A|/H^2=\pi m/(4\sqrt{12} H)>U^2/16 .
\]

For a squarefree d coprime to H, expand \(d\mid Q\) as a signed
sum of at most \(3^{\omega(d)}\) lattices. At a split prime use
the two lines through zero minus their intersection. At an inert
prime only the zero pair qualifies. Intersect with the specified
H-class by CRT. Every nonzero difference in one coset equals H
times a nonzero integer vector whose norm is divisible by d.
Its length in the scaled plane is at least \(H\sqrt d\).

Orient one lattice along a shortest vector of length \(\lambda\).
The row spacing is at least \(\sqrt3\lambda/2\) by subtracting
multiples of that shortest vector from the next basis vector.
Rounding horizontal intervals costs at most J per row on at most
\(4R/(\sqrt3\lambda)+1\) rows. Replacing the sum of row lengths
by area divided by the spacing costs at most \(2RJ/\lambda\)
in the point count, by integrating the vertical interval rounding
error. The total discrepancy per coset is thus at most
\(J(1+5R/(H\sqrt d))\).

Write \(\chi=(-3/\cdot)\), \(w_p=(1-1/p)(1-\chi(p)/p)\).
The fraction with zero norm at \(p\nmid H\) is \(1-w_p\).
Use the [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
at \(z=2^{30400000}\), omitting primes dividing H. The prime
count on \(E_\rho\) is bounded above by
\[
 \frac{|E_\rho|}{H^2 G}+\epsilon D_0,\qquad
 G=\sum_{\substack{d\le z,\ d\ {\rm squarefree}\\(d,H)=1}}
       \prod_{p\mid d}(w_p^{-1}-1).
\]
The coefficients have magnitude at most one. There are at most
\(3^{\omega(d)}\) ordered pairs of indices with lcm d. As in the
[sector sieve](grid_affine_sectors.md#lattice-counts-for-the-sieve),
bound \(9^{\omega(d)}\) on squarefree d by the nine-fold divisor
function and sum eight variables harmonically. This gives
\[
 \epsilon\le J(1+2\log z)^8(z^2+10Rz/H)/D_0<2^{-10000}.
\]
For arbitrary points, using just the original coset gives main
term \(|E_\rho|/H^2\) and normalized error below \(2^{-30410000}\).

## From area to probability

Let \(F=\prod_{p\mid H,p>3}(1-\chi(p)/p)\),
\(C(t)=t/\varphi(t)\). Each supported prime has one positive
pair by the [Eisenstein count](grid_order_new_theta36_line.md#which-coefficient-to-read).
The local count of pairs for any reduced norm in our class is
\(96\prod_{p\mid H,p>3}(p-\chi(p))=4HF\), by the 24 classes and
the nonsingular conics at odd primes above three. Multiplying
\(D_0\) by this count and dividing by m gives \(\pi F/\sqrt{12}\).

For \(b(n)=\sum_{d\mid n}\chi(d)\ge0\) the reciprocal sum on
powers of p equals \(w_p^{-1}\). Grouping by the radical outside
H and dropping the size restriction within each group gives
\[
 G\ge\prod_{p\mid H}w_p\sum_{n\le z} b(n)/n
 \ge \frac{\pi F}{\sqrt{12}\,C(H)}(\log z-2).
\]
Indeed the harmonic sum is \(\sum_s\chi(s)H_{\lfloor z/s\rfloor}/s\)
with harmonic numbers \(H_0=0\). Pair \(a=3j+1\) with \(a+1\).
Their contribution is at least \(\log(z/a)/(a(a+1))\), even
when \(a>z\). Summing the coefficients gives
\(L(1,\chi)=\pi/(3\sqrt3)\) and the subtracted constant is at most
\(\int_3^\infty \log(t)t^{-2}\,dt<0.7\).
The factor at 2 in the character product is \(3/2\).

Each position survives with probability at most
\((1+2^{-1000})/C(T)\), since \(T/K<2^{-190000000}\).
Sum over positions, using \(C(H)=C(W)C(q)C(T)\) and
\(C(q)<1+2^{-492}\). The finite products and rounding errors give
\[
 \Pr(\text{a retained prime pair})\le 12.487 f+2^{-9900},
 \qquad
 \Pr(\text{any retained pair})\le 8880320 f+2^{-30400000}.
\]
The second bound counts only screened positions. A small exact
rational check on a disconnected region gave 2,203 points, 468
primes and 994 survivors at sieve level 43. Direct squared weights
and all 89 lcm terms agreed at 1,163.1857294.

## Projection queries

At each screened position consider tests \(ax+by=c\bmod q\), with
\(\gcd(a,b,q)=1\). Each test fixes a, b and c across the compatible
pairs for that label. Each local line meets a nonzero norm conic in
at most two points, including the case of a tangent. One query
therefore covers at most
\[
 \prod_{p\mid q}\frac{2}{p-\chi(p)}
 \le (1+2^{-492})2^{-110515470}
\]
of the compatible pairs. The same holds for one projective slope.
Under the run restriction above, 50% prime coverage requires more
than \(2^{110515465}\) such queries on average per screened position.
Even \(2^{80}\) per position gives probability below \(2^{-30000000}\)
of reaching any screened point, including composite representations.
For adaptive queries that return zero on an empty region, apply this
last bound to the union of the regions on the all-zero path, provided
that union meets the same restrictions. This bounds the chance of a
first nonempty observation.

The prime bound concerns retaining an actual prime representation.
Decoding a prime from incidental cancellations between unrelated
composite positions would need a separate argument.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_regions.py
~~~
