# A comparison bound for one sign in the root clock race

For the first two roots of the [triangular sampler](prime_norm_window_sampler_triangle.md),
even a tree of 135 adaptive comparisons of arbitrary local real
functions has error probability **above .003310** on inputs where
the sign matters to the stated oracle specification. This counts only
errors with total energy at most 14 and margin strictly greater than
\(2^{-8}\). The proof uses Dirichlet GRH for the progression counts.
The event is disagreement on this query. A later decision can still
select a prime.

## Population and comparison model

Use the [unwrapped harmonic line](prime_norm_window_sampler_bulk.md)
with wheel through \(2^{20}\), level \(2^{109499900}\), uniform
independent start and slope in \([0,2^{219000000})\), zero prior
exclusions, and rounded scores in units of the prime score.
There are \(N=2^{24}\) positions in 32 blocks of \(n=2^{19}\).
Write \(T\) for the sum of squared scores over the whole panel.
For the first two blocks write their score arrays as \(a,b\) and
their independent real binary quadratic masks as \(s,t\). Consider
\[
 Z=\sum_{j<n}s_j a_j+h\sum_{j<n}t_j b_j,\qquad |h|\le1 .
\]
The bound holds uniformly in fixed \(h\). Independent clocks can
choose the order of the two blocks and the value of \(h\), including
either sign. Write \(\eta=2^{-8}\).

In the [calendar calculation](prime_norm_window_sampler_triangle.py)
these parameters give cap \(14.5907566354\), so the cutoff 14 is
inside the required region. The modeled four-draw schedule uses
324 sign calls and 328,506,300 packed input bytes. Its conditional
floor exceeds .59309 if the calls meet the precision and time
requirements. After proof costs, replay, positions, inputs, setup
and reserves, 3,072,206 whole seconds remain for the other work,
an average of 9,482 seconds per sign.

Split the start as \(x=l+Jr\), \(J=2^d\), \(d=109500000\).
Both indices are uniform and independent. Fix the slope and
all randomness independent of \(x\), including the mask and
rounding seeds. A prediction \(C\) takes values in \(\{-1,1\}\).
At each node allow a comparison \(f(l)<g(r)\) or \(f(l)\le g(r)\)
with arbitrary local functions, arbitrary precision and dependence
on previous answers. Reversing sides is allowed. A leaf can output
a fixed sign or one side's local sign. Allow at most 135 comparisons
on each path. Any calculation mixing the two start halves must fit
this model. The theorem grants unlimited separate local computation.

## A prime position predicts the sign

The zero addresses of both blocks have sign one. Combine them into
the single coefficient \(a_0+h b_0\). Use a target \(i\ne0\) in
the first block. When its label is prime, \(a_i=1\) and
\[
 s_i Z=1+R_i,\qquad
 H_i=\mathbb E_s R_i^2=H_i^0+2h a_0 b_0,\qquad
 H_i^0=\sum_{j\ne i}a_j^2+h^2\sum_j b_j^2 .
\]
Here and below a mask average includes both independent blocks.
The signs multiplying the remaining coefficients in \(R_i\) are
four-wise independent.

Indeed, for bit vector \(v\), let \(L(v)\) consist of its bits
and distinct degree-two products over \(\mathbb F_2\). Any four
or fewer distinct nonzero \(L(v)\) are linearly independent. If
their sum vanishes, the underlying bits sum to zero. Pad a triple
with the zero vector. Four distinct vectors with zero sum form
\(w,w+u,w+v,w+u+v\) for independent \(u,v\). Some two coordinates
give a nonzero minor of \(u,v\), so the corresponding quadratic
terms sum to one. Singletons and distinct pairs fail the linear
test already. The blocks use disjoint seed coordinates. Multiplying
each remaining character by \(s_i\) adds the target vector only
for a relation of odd length, giving at most four nonzero vectors
in the putative relation. The two constants had to be merged
before this step.

The residual has zero first and third moments and fourth moment
at most \(3H_i^2\). Write \(Y=R_i/(1-\eta)\) and
\(v=H_i/(1-\eta)^2\). Then
\[
 \Pr(Y\le-1)\le v/\sqrt3 .
\]
For \(0<v<1\) use
\[
 Q(y)=1-y/v+(1-v)(y^2-v)/(2v^2).
\]
It is decreasing on \(y\le-1\), and
\(\mathbb E Q(Y)^2\le Q(-1)=(1+3v^2)/(2v^2)\).
This gives \(2v^2/(1+3v^2)\le v/\sqrt3\). For \(v\ge1\)
Cantelli gives \(v/(1+v)\le v/\sqrt3\). At zero the claim
holds directly.

Define \(c_i=\mathbb E_s[s_i C]\) at fixed line, rounding and
independent auxiliary coins. For every mask,
\[
 s_i C\ \ge\ 1-2[s_i Z\le\eta]-2[C Z<-\eta] .
\]
Consequently a prime at \(i\) gives
\[
 c_i+2\Pr_s(CZ<-\eta)\ge1-\kappa H_i,\qquad
 \kappa=\frac{2}{\sqrt3(1-\eta)^2}.
\]
If there is another prime among the nonzero first-block positions,
then \(H_i\ge1\). Dropping the entire left side in this case still
leaves a valid inequality. This gives disjoint events \(E_i\)
requiring \(T\le14\) and \(i\) the unique such prime. Repeated
labels count by position.

### Paying for the energy cutoff

Write \(u\) for the weighted second-moment bound in the
[energy calculation](prime_norm_window_sampler_bulk.py).
Conditional on a prime at \(i\), put
\[
 A=(N-1)u/.04,\qquad M=(2n-1)u/.04,\qquad e=2u/.04 .
\]
These bound the respective means of \(T-1,H_i^0,|2ha_0b_0|\).
Let \(m_*=\mathbb E[H_i^0[T\le14]\mid i\text{ prime}]\le M\).
Since \(H_i^0\le T-1\), the discarded probability is at most
\((A-m_*)/13\). This charges the energy used on the retained
panels just once. The conditional lower bound is therefore
\[
 1-(A-m_*)/13-\kappa(m_*+e)
 \ \ge\ L=1-(A-M)/13-\kappa(M+e)>.192646 .
\]
Using the earlier progression bounds
\(\rho_-=1/(.041\cdot332192840\log2)-2^{-180}\) and
\(\rho_+=1/(.04\cdot332192806\log2)+2^{-180}\), summing over
the disjoint events gives
\[
 2\Pr(T\le14,\ CZ<-\eta)
 \ge (n-1)\rho_- L-\sum_{i=1}^{n-1}\mathbb E[[E_i]c_i].
 \tag{1}
\]

## Comparing the two halves

Use \(\gamma_2(B)\), the infimum over representations
\(B(l,r)=\langle u_l,v_r\rangle\) of the product of the
largest row and column vector norms. Concatenation after balancing
the two norms gives subadditivity. Tensor products give
submultiplicativity for entrywise products. The nuclear norm of
\(B/J\) is at most \(\gamma_2(B)\) by the Frobenius bounds on the
two factors.

After sorting the columns, each row of one comparison is a prefix.
Sort in reverse for the complement. Represent the prefix by its
at most \(d+1\) disjoint dyadic nodes, and the column by its
\(d+1\) ancestors including the leaf. The inner product of the
indicator vectors is the comparison result, so each branch costs
at most \(d+1\). This handles tied values with either stated
convention. Multiply branch indicators along a path. A local
output sign costs a factor of one. Summing over at most \(2^{135}\)
leaves shows
\[
 \gamma_2(C)\le[2(d+1)]^{135}.
\]
For two copies with different masks the entrywise product thus
costs less than \(2^{7560}\). Averaging those products with signs
\(s_i s'_i\) gives \(c_i^2\), so the same bound holds for that
matrix. Orthonormality of the individual \(s_i\) gives
\(\sum_{i=1}^{n-1}c_i^2\le1\) at every start by Bessel's inequality.

### Limiting overlap with the prime locations

Apply the [two-sided Selberg square](selector_sieve.md) with
\(X=2^{8192}, Z_0=2^{50000000}\), using squarefree \(b\le Z_0\)
with all prime factors above \(X\), including \(b=1\).
For a candidate label \(v\), use the nonnegative majorant
\[
 U(v)=\left(\frac1G\sum_b\frac{\mu(b)c_b(v)}{\varphi(b)}\right)^2,
 \qquad G=\sum_b1/\varphi(b),
\]
where \(c_b(v)\) here denotes the Ramanujan sum. At every prime
label \(U=1\). The constant Fourier term is \(1/G\), bounded by
\(1.782(t+1/(2t))/\log Z_0\), \(t=\log X\), by the
[prime product bound](quadratic_line_radius_strip_square_budget.md).
For each slot the two slopes in \(l,r\) are units at all retained
denominators. Thus the matrix of \(U-1/G\) divided by \(J\)
has operator norm at most \(3/(GX)\).

In detail, the coefficient for each nonconstant reduced frequency
is at most \((X+1)/(GX^2)\) and at most
\(q^{-1+2/8192}/G\) at denominator \(q\).
The additive large sieve through \(q\le2^{d/2}\) costs at most
twice the first bound. Above it the band \(2^j<q\le2^{j+1}\)
costs at most \(2^{3-d+(1+2/8192)j}/G\).
Summing fewer than \(2^{27}\) bands through \(j=100000000\)
fits within the stated bound.

Pair the oscillating matrix with \(c_i^2/J\) using nuclear and
operator norm duality, then sum the constant terms by Bessel.
This gives
\[
 \sum_i\mathbb E[[i\text{ prime}]c_i^2]
 \le\beta=\frac{1+3(n-1)2^{7560}/X}{G}<.000291963 .
\]
The argument fixes each slope and the auxiliary coins before
averaging. Cauchy bounds the last sum of (1) by
\(\sqrt{(n-1)\rho_+\beta}<.004077\), even after restricting
to the good panels with a unique prime. Inserting this in (1)
proves the stated lower bound for the first root pair with
independent masks. Later tournament winners have a different
conditional law.

## Checks

The [replay](prime_norm_window_sampler_witness.py) checked
56 relative character systems, including controls with duplicated
constants and omitted mixed terms. On 625 small coefficient
profiles the 40,000 mask pairs included 2,144 margin equalities
and 1,760 zero ties. It checked all 1,056 dyadic prefix entries
at width 32 and 16,384 adaptive leaf products with 459 comparison
ties on the direct paths. The calendar and numerical inequalities
use 200-bit interval arithmetic. Two low-priority offline M4 runs
used .99 CPU seconds, 1.16 summed wall seconds and 72,302,592 bytes
peak RSS.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_witness.py
~~~
