# Sampling the shortlift roots on a fresh affine prime grid

Even trying **every integer** \(|x|<2^{166096100}\) gives probability
below \(2^{-134}\) of reaching a nonzero root at any prime label of
the [shortlift grid](grid_sphere_shortlift.md). The probability is
over the choice of grid. Correlated probes that use the much larger
grid labels directly also have small success probability under the
arithmetic conditions below. [Checks](grid_sphere_liftsample.py)

## The observation being estimated

Write \(T=2^{127}\), \(b=332192810\), \(n=5715127\), and
\[
 p=N_a=A+\delta av,\qquad
 \delta=2^{R+11}3^{16},\qquad R=166096403.
\]
Here a ranges over the n viewer primes in \((110000000,218000000]\),
and p denotes a label that is prime, so \(2^b<p<2^{b+1}\).
The shortlift randomness is the independent triple \((\beta,h,v)\).
Conditional on \(\beta,h\), the intercept A is fixed and v is a
uniform unit modulo \(Wq\).

By the shortlift bound, with probability above \(1-2^{-71}\) every
prime divisor of a composite label fails to be one modulo \(2T\).
On this event any nontrivial local solution, whether for the simple
root, the lifted root or the pair formulation, requires
\[
                          x^T=-1\bmod p.                         \tag{1}
\]
At all other components there is only the known zero branch unless
another prime label satisfies (1). In particular, for a subset
product P and arbitrary probes \(x_i\),
\[
 \gcd\!\left(P,\prod_i (x_i^T+1)\right)
      =\prod_{\substack{p\ {\rm prime\ label\ in\ }P\\
                         \exists i:\, x_i^T=-1\bmod p}}p.
\]
Distinct prime labels are too large to divide any other label.
Giving the sampler all the local hit bits for every probe includes
the information in such grouped gcds, overlaps, masks, or their
weighted sums. Trivial zero tests are available separately.

Run the sampler with all (1) replies replaced by misses, keeping
its inputs and random coins. Its first actual hit must occur on this
sequence. All bounds below apply to the probes on that path, so they
allow adaptive use of previous replies, early stopping, and arbitrary
correlation between probes or addresses. If the bound is \(\epsilon\),
the sampler's chance of a correct count or empty-set decision can
differ from that of the same procedure with only misses by at most
\(\epsilon+2^{-71}\). The extra term accounts for the possible
composite contributions when using the actual shortlift tests.
Other information, such as an independently computed primality test,
can still decide the answer. No distribution of the prime count is
assumed.

## Small representatives and precomputed lists

At a fixed a, p uniquely determines the random triple as proved in
[the grid construction](grid_sphere_shortlift.md#probability-of-an-extra-divisor).
There are more than \(2^{R-11}/198>2^{166096384}\) equiprobable
triples. For an integer \(x\) in the stated range, \(x^T+1\) is
positive and has log base two below \(166096100T+1<b2^{127}\).
Thus it is divisible by fewer than \(2^{127}\) distinct primes
above \(2^b\). Since T is even, signs duplicate the probes. The
union bound over all such x and all addresses costs less than
\[
              2^{166096100+127+23-166096384}=2^{-134}.
\]
This includes any procedure selecting from that range using the
entire grid. It also bounds the chance that a prime label has a root
whose least absolute representative lies in this range.

More generally, take a fixed codebook of at most \(2^L\) rational
probes \(X/Y\), with \(Y\ne0\), each numerator and denominator of
at most \(B=2^{52}\) bits. Test where the denominator is a unit.
The positive integer \(X^T+Y^T\) has log base two at most
\(TB+1<b2^{151}\). Thus even selecting arbitrarily from the
codebook, the probability is below \(2^{L-166096210}\).
The same bound holds for independent random codebooks by conditioning.

## Arithmetic probes with grid-dependent inputs

Fix \(\beta,h\) and random coins independent of v. On the path of
misses, allow K probe vectors with separate expressions at every
address. Allow up to \(2^S\) possible such lists selected using v,
for example by extracting S extra bits, table choices or branch
outcomes. Each expression may use v, **all labels**, and arbitrary
constants independent of v. The recursive operations are binary
addition, subtraction, multiplication and division, with arithmetic
depth at most M. The inputs after the substitution below have
numerator and denominator of at most B bits. This allows constants
as long as the entire squared grid product. Computations can reduce
modulo the target p or a multiple of it at any step. Divisions
require units at that p. Integer rounding and reductions at other
moduli require a separate representation or payment in S.

At address a, substitute
\[
        v\longmapsto -A/(\delta a),\qquad
        N_c\longmapsto A(a-c)/a.
\]
These rationals have the same reductions modulo p as the inputs,
since \(\delta a\) is a unit there. Their sizes are far below B.
If two rationals have numerator and denominator bounded in absolute
value by \(2^j\), one operation gives bounds \(2^{2j+1}\) by
cross multiplication. Thus the final rational \(X/Y\) has log
height at most \((B+1)2^M\) in base two. A singular denominator
cannot give a valid unit division. For a valid probe (1) implies
\[
       p\mid X^T+Y^T,\qquad
       \log_2(X^T+Y^T)\le T(B+1)2^M+1 < b2^{M+151}.
\]
For fixed a the different v give distinct labels. The recorded
158,689,623-bit W and \(W/\varphi(W)<11\) imply
\(\varphi(Wq)>2^{158689673}\), since \(q=47524000000000063\).
Summing over addresses, vectors and choices gives
\[
 \boxed{\Pr[\text{any prime-label hit}] <
                   K\,2^{M+S-158689499}.}                        \tag{2}
\]
For example \(M=1000000,\ S=100,\ K=2^{100}\) gives less than
\(2^{-157689299}\). This counts depth of the probe generator,
before the final 127 squarings of (1). The result concerns the
specified arithmetic representation. It permits reusing intermediate
expressions and choosing different formulas at different addresses.

A version for randomized importance sampling requires no fixed bit
cap S. Let E be the whole list of arithmetic descriptions along
the misses path, including any chosen constants. Under a comparison
law keep \((\beta,h)\), then draw v and E independently from their
conditional marginals. By (2) with \(S=0\) the hit probability in
that law is at most \(2^{-d}\) with
\(d=158689499-M-\log_2 K>0\). If the actual hit probability is u,
binary relative entropy, in bits, gives
\[
              I(v;E\mid\beta,h)\ge ud-1.
\]
Indeed projecting onto the hit event can only decrease relative
entropy, and the binary entropy of u is at most one. With the same
M and K, a half chance of a hit requires over 78,844,698 bits of
dependence in these descriptions. This quantifies the side
information needed to escape (2), independently of its compute cost.

## Fresh field samples

There is a complementary bound even at a single fixed grid, allowing
coefficients depending on the whole grid. Suppose that at a prime
label p a probe is a **nonconstant** rational function \(F/G\)
of field seeds with numerator and denominator of total degree at
most D. Under uniform independent seeds in \(\mathbf F_p\), (1)
has probability at most \(TD/p\) by the polynomial zero bound:
\(F^T+G^T\) is nonzero since its vanishing identically would make
the ratio constant over an algebraic closure. Poles are excluded.
If the marginal seed density is at most \(\kappa\) times this
uniform law, the probability is at most \(\kappa TD/p\).
Only the marginal for the seeds of each individual probe is needed.
Correlations across the K probes and n addresses are unrestricted.
With \(D=2^{1000000}\), \(K=\kappa=2^{100}\), the total is below
\(2^{-331192460}\). Concentrating all the mass on a known root
escapes the hypothesis and requires having that root.

If a nonzero quantity C is estimated without bias by a weighted
correction Z that vanishes whenever there is no hit, then
\[
        \operatorname{Var}(Z)/C^2\ \ge\ 1/\Pr[\text{hit}]-1
\]
by Cauchy–Schwarz, at fixed grid. This applies to the entire
correlated batch, including importance weights. An independently
available estimate can of course contribute on misses.

For the power proposal \(x=g^d\) with uniform nonzero g, cyclicity
gives exactly \(\gcd(Td,p-1)/(p-1)\) when that gcd divides
\((p-1)/2\), and zero otherwise. Half probability needs
\(d\ge(p-1)/(2T)\). Choosing equality and replacing g by the known
nonresidue three always succeeds on a prime. Raising this witness to
T for (1) completes the original base-three primality test.

## Replay

The visualizer checked both reflections of 11, 13 and 65,537.
For \(p=65537,\ T=8\) a single seed g was shared between the 13
probes \(g^{2^j},\,0\le j\le12\). Their hit sets are disjoint
because the seed orders differ. Exhausting all seeds gave
8, 16, up through 32,768 hits, for a union of 65,528.
This attains the sum of the individual degree bounds.

With \(r=36,\ Y=7,\ U=14\), three ternary digits, \(\beta=1,h=0\)
and \(T=8\), the two addresses have 833 prime cells across all
4,704 units. The ordinary base-three witness agreed with FLINT on
all 9,408 cells. A shared rational probe
\((v^2+cv+1)/(v+1)\) with c chosen to hit the first prime
hit that prime alone. The two substituted integers predicted every
hit by divisibility, with a height cap of 21 possible hits each.
At \(T=2^{17}\), 128 grids were factored directly. There were
105 empty grids, 22 with one prime and one with two. All individual
and grouped gcd masks, including the expensive positive controls,
agreed with the local prime hits.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftsample.py
~~~
