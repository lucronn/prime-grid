# From low digits to a point on the exact shell

[Protocol](quadratic_walsh.md) · [Lattice replay](quadratic_lift.py) ·
[Collision checks](quadratic_collision.py)

## Results

Set \(X=2^n,\ n=166096422,\ h=2^{55365475}\) and
\(T=\sqrt X/h=2^{27682736}\), so \(h=8T^2,\ h^3=8X\).
Keep the [original uniform accepted starts](quadratic_single.md)
and the [canonical orientation](quadratic_reverse.md). Let
\[
 \lambda=(a,b,c,d),\quad Q(\lambda)=a^2+b^2+c^2+d^2,\qquad
 D(\lambda)=a(b-d)+c(b+d).
\]
At signed slope \(s\) the requested equations are \(Q=A\)
and \(D=z=Zs\). Call \(r=\lambda\bmod h\) a full seed.
There are \(h^2/16=2^{110730946}\) canonical full seeds.

* A supplied full seed gives a four-dimensional affine
  lattice search. The mean number of points in the search
  ball is below 16 over uniform seeds for every prescribed
  target. The mean includes skew lattices. The search
  also pays for reduction and internal nodes.
* Deterministically there are at most **two** genuine
  completions per full seed and slope. At \(A=3071,z=800\)
  the bound is attained.
* With probability exceeding \(1-2^{-2682544}\) over the
  accepted starts, each slope has at most one genuine
  completion of **any** prescribed seed modulo
  \(g=2^{27682739}\). There are just \(2^{55365474}\)
  such partial seeds. This is a uniqueness theorem.
  The affine search above needs the full seed.
* Even given the entire first coordinate \(A\), a decision
  tree seeing \(q\) arbitrary bits of information about the
  second coordinate, returning at most \(l\) full seeds,
  hits any true representation with probability below
  \(l\,2^{q-31397133}\) on the original start law. A
  predictor with richer access, or a method that obtains
  parity without recovering a point, lies outside this bound.

### Exact affine recovery

Use \(0\le r_i<h\) with \(a=1\bmod4,\ c=2\bmod4,\
b+d=2\bmod8,\ Q(r)=-1\bmod2h,\ D(r)=0\bmod h\).
Write \(\lambda=r+ht\). At the first two quadratics' next
digits the necessary and sufficient conditions modulo \(h^2\)
are
\[
 r\cdot t=(A-Q(r))/(2h)\pmod {h/2},\qquad
 \nabla D(r)\cdot t=(z-D(r))/h\pmod h.
\]
The gradient is \((b-d,a+c,b+d,c-a)\). The coefficient
rows modulo two are \((1,1,0,1),(0,1,0,1)\). Their first
minor is odd. Invert it modulo \(h\), reducing the first
coordinate of the solution modulo \(h/2\), valid because
\(b-d\) is even. This gives a translate and a triangular
kernel basis of determinant \(h^2/2\). The [implementation](quadratic_lift.py)
reuses the existing [exact LLL](root_scale_lattice.py)
once per seed, translates for every requested \(z\),
enumerates the closed ball \(\|r+ht\|\le\sqrt A\) in
Gram–Schmidt order with integer endpoints and tests both
equalities. The conversion to the positive pair is
\[
 (|2(a^2+c^2)-A|,\ |a(b+d)-c(b-d)|/2).
\]
Every solution is reached. The full procedure generates
the four legal children at every seed doubling before
this search. It can also be used on a single supplied seed.

### Cost of skew kernels

Use \(\mathcal O=\mathbb Z[\zeta]\) for a primitive
eighth root of unity, identifying four coordinates with
coefficients in the power basis. Complex conjugation gives
\(\lambda\bar\lambda=Q(\lambda)+\sqrt2D(\lambda)\).
Put \(\pi=1-\zeta\), so \((2)=(\pi)^4\) and the residue
field has order two. A seed is a unit here with
\(r\bar r=-1\bmod h\).

Any difference of two possible lifts in \(t\)-space is
a kernel vector \(w\) of length at most \(R_0=2\sqrt A/h\).
For nonzero \(w=2^j v\) with \(v\) primitive at two put
\(h'=h/2^j=2^k\). The kernel equations give
\(v\bar r+\bar v r=0\bmod h'\). Reducing both rows modulo
two forces \(v=(0,b,c,b)\bmod2\). Two nonzero patterns
have \(c=1\) and \(e=v_\pi(v)=0\). The remaining pattern
has \(e=2\) since \(\zeta+\zeta^3=i\sqrt2\).

For two compatible seeds \(r,r'\), put \(x=v\bar r\)
and \(x'=v\bar r'\). The identity
\(x\bar x'-\bar x x'=x\,\mathrm{Tr}(x')-x'\,\mathrm{Tr}(x)\)
has \(\pi\)-valuation at least \(4k+e\), where the trace
is to the real subfield. Dividing by \(v\bar v\) shows
\(u=\bar r r'\) satisfies \(u=\bar u\bmod\pi^{4k-e}\).
Also \(u\bar u=1\bmod h'\), hence
\(u^2=1\bmod\pi^{4k-e}\). At most one of \(u-1,u+1\)
has valuation greater than four. Thus
\(r'=\pm r\bmod\pi^{4k-e-4}\), and the canonical
first entry fixes the sign at the target size because
\(h'\ge4T\).

For \(e=0\) this leaves at most four seeds modulo \(h'\)
by the four-child rule. For \(e=2\) they agree modulo
\(h'/4\), and the first difference digit lies in the
ideal \((\pi^2)\) modulo two. Its span is
\((1,0,1,0),(0,1,0,1)\), intersecting the two seed
tangent equations in a line. This gives at most two
then four lifts, or eight seeds modulo \(h'\). Lifting
to \(h\) costs \(4^j\) in each case.

For each of the three parity classes, the number of
possible \(v\) is at most
\(\pi_{\rm circ}^2(R_0/2^j+2)^4/32\) by disjoint side-two
cubes and the four-ball volume. Here \(\pi_{\rm circ}\)
is the usual circle constant. Divide by \(h^2/16=4T^4\)
and add the zero vector. The mean number of short kernel
vectors, hence also the mean translated ball count, is
at most
\[
 1+\frac{\pi_{\rm circ}^2}{8T^4}
 \sum_{0\le j\le\log_2 R_0}4^j(R_0/2^j+2)^4 <16 .
\]
For the finite inequality use \(R_0^2\le(3+2^{-28})T^2\).
With \(J=\lfloor\log_2 R_0\rfloor\), the sum is bounded by
\(4R_0^4/3+16R_0^3+(24(J+1)+64+64/3)R_0^2\).

Let \(l_i\) be the four Gram–Schmidt lengths after
reduction with Lovász parameter \(3/4\). Size reduction
and \(l_i^2\ge l_{i-1}^2/2\) give
\(\|b_i\|\le2^{(i-1)/2}l_i\). At most
\(5\prod(1+R_0/l_i)\) recursion nodes are visited including
the root. The homogeneous ball contains at least
\(\prod\max(1,R_0/(4\cdot2^{(i-1)/2}l_i))\) combinations
by taking bounded integral coefficients. The ratio is below
18,450. Thus even including empty branches the average
node count is below 295,200. This is an arithmetic node
bound over uniform seeds. An algorithm generating only
occupied seeds needs its own work bound. Each reduction,
large-integer operation and exact comparison is extra.

### At most two exact completions

Write \(\alpha=A+\sqrt2z,\ N_s=A^2-2z^2\). The absolute
norm of a solution is \(N_s\). For distinct solutions
\(\lambda_i,\lambda_j\) equal modulo \(h\), let
\(\mathfrak g_{ij}\) be the gcd of their principal ideals.
Since \(N_s\) is odd, \((h)\mathfrak g_{ij}\) divides
\((\lambda_i-\lambda_j)\). In every embedding the two
solutions have the same magnitude, so
\[
 h^4\,\mathrm N\mathfrak g_{ij}\le
 |\mathrm N(\lambda_i-\lambda_j)|\le16N_s .
\]
Consequently \(d_{ij}=\log_2(N_s/\mathrm N\mathfrak g_{ij})
\ge4\log_2 h-4=4n/3\). At a conjugate pair of prime ideals
occurring to exponent \(e\) in \((\alpha)\), a solution
allocates exponents \(j_i,e-j_i\). The contribution to
\(d_{ij}\) is \(|j_i-j_j|\log_2\mathrm N\mathfrak p\).
At fixed prime ideals the allocation is forced. For three
solutions the sum of pairwise differences per conjugate
pair is at most \(2e\). Thus the three distances sum to
at most \(2\log_2 N_s<4n\), a contradiction.

The example at \(h=32,A=3071,z=800\) consists of
\((-15,-29,-22,39)\) and \((-15,35,10,39)\).
Their positive pairs are \((1653,823),(2421,535)\).

## How hard is it to specify an occupied seed?

For fixed rough \(A\) and a fixed full seed, choose \(b,d\)
first. Holding them fixed leaves a circle of radius below
\(T\) in the remaining two translated integer coordinates.
There are at most two points. Indeed three noncollinear
points imply, by subtracting the circle equations and using
Cramer's rule, that their difference determinant is divisible
by \(h/2\), because the first coordinate of \(r\) is odd.
Both chord lengths are strictly below \(2T\), giving
determinant below \(4T^2=h/2\). A line already meets a
circle at most twice.

At each prime \(p\mid L\), put \(q=b^2+d^2\bmod p\).
If \(q\ne0\), imposing \(D=0\) gives
\((a,c)=t(b+d,d-b)\) and \(A-q=2qt^2\). Exactly
\((p-\chi_{-1}(p))/2\) nonzero values of \(q\) work
since \(A/q-1\) must be a square different from \(-1\)
and 2 splits. Each has \(p-\chi_{-1}(p)\) preimages
\((b,d)\). For \(q=0\) only the origin works, as a
nonzero isotropic pair forces \(A=0\). The total
\(1+(p-\chi_{-1}(p))^2/2\) is at most
\(p^2(1-1/p)^{-2}/2\). Thus CRT over the 1,031,727
split primes costs a factor below \(256\cdot2^{-1031727}\).
Combining the two coordinates' intervals and the circle
bound gives fewer than
\[
 2(2T+1+L)^2\cdot256\cdot2^{-1031727}
 <2^{54333757}
\]
possible points, since \(\log_2 L<24659582\).
A point determines at most one slope and start. The
intervals \(m[Z_0,Z_0+\Delta Z)\) for distinct odd
\(m<2R\) are disjoint by \(2R\Delta Z<2Z_0\).

The original second interval has at least \(2^{85730891}\)
choices before gcd rejection and retains over half at
every rough \(A\). A tree with at most \(2^q\) leaves
and \(l\) full seeds per leaf therefore has the stated
upper bound by counting their union. The bound includes
arbitrary nonlinear queries and free processing of \(A\).
It concerns explicit seed prediction only.

A second consequence uses the [reverse average](quadratic_reverse.md).
Fix the leading bins and low residue data there. For
an arbitrary prescribed subset of the canonical seeds
the reverse upper bound has its **main term** multiplied
by the fraction of seeds retained: all local densities
are unchanged and the Fourier errors were summed in
absolute value. Thus predicting one syndrome of 25
independent bits of the free seed digits per slope
from those data hits any representation in the whole
block with probability below
\(1.00004R/2^{25}+2^{-100}<0.398\). The two free
digits per doubling parametrize the normalized seeds,
so any full-rank binary linear syndrome has exactly the
required fraction. This conclusion requires the specified
partial input data.

## Reproduction and timing

Use [quadratic_lift.py](quadratic_lift.py) with the
[one-core command](quadratic_prefix.md). The final replay
processed 1,092 bases, 6,600 translations and 13,920
recursion nodes. Of these translations 6,053 were empty.
There were 559 ball points and 12 genuine solutions,
including the double seed. All agreed with independent
positive pairs. At the two smaller sizes, 16,448 direct
box trials checked every lift. The projected-wheel
test made 214,240 comparisons. An independent agent
compared 269 eligible slots at \(h=8,16,32,64\)
and recovered 211 positive pairs.

At \(T=4\), scanning all seeds used 0.297 CPU seconds
against 0.099 for direct square pairs, with only seven
exact results among 518 ball points. The target has
\(2^{110730946}\) full seeds before any slope loop.
Uniformly cheap completion leaves the main selection
problem open.

[The collision estimate](quadratic_collision.md) shows
how far the seed can be shortened if only uniqueness
is required.
