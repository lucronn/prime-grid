# One elliptic trajectory across 32 layers and 1,057 labels

For the square class \(A=5r^2\) in the [32 layers](grid_proth_windows.md),
one point trajectory can certify individual primes among **33,824**
candidates. It uses the same curve, seed and scalar before testing 32
successive positions. A hit proves primality. A miss depends on the seed.

In the smaller replay four trajectories found all nine primes among
256 candidates. Each trajectory took about 131 ms. Separate Proth
tests took about 4.1 ms for the full batch. The cost of the shared
modulus outweighs the saved steps in this implementation. At full size
the direct product alone needs over 1.40 TB. A height bound below
also limits replacing that product by a single small pair of coordinates.

[Replay](grid_fold_curve.py) · [Individual elliptic certificate](grid_layers_norm.md)

## The joint test

Let \(u=93482100\) and \(L\) be the lcm of all positive integers
through 50,331,647 coprime to six. For \(5r^2\le50331647\) with
\((r,6)=1\), the candidates are
\[
 n_{r,t}=1+10S_{r,t}^2,\qquad S_{r,t}=2^{u+t}L/(5r),
 \qquad 0\le t<32.
\]
For any subset of these candidates let \(V\) be their product.
Work in \((\mathbb Z/V)[w]/(w^2-5)\) on
\[
 E:\quad y^2=x(x^2+12x+B),\qquad B=18-8w.
\]
Both \(B\) and \(144-4B\) are units since their norms are 4 and 64.
For \(v=16(144-4B)/B=10304+4608w\), the invariant
\(j=(v+16)^3/v\) and its 2-isogenous neighbor \((v+256)^3/v^2\)
are roots of \(H_{-40}\). The replay checks this by a polynomial gcd.

Choose any integer abscissa \(x\) coprime to \(V\). Use a differential
ladder to compute \([L]P\) from \(x(P)=x\). Double \(u\) times, then
read the projective abscissas \((X_i:Z_i)\) of \([2^{u+i}L]P\)
for \(0\le i<32\). Each doubling is
\[
 (X:Z)\mapsto ((X^2-BZ^2)^2:4XZ(X^2+12XZ+BZ^2)).
\]
For two ladder points \(P_1,P_2\) whose difference has abscissa
\(x\), the sum has coordinates
\[
 ((X_1 X_2-BZ_1 Z_2)^2:x(X_1 Z_2-X_2 Z_1)^2).
\]
The fixed finite nonzero difference keeps this pair well defined.
Compute
\[
 G=\gcd\left(V,\prod_{i=0}^{31}
   \operatorname{Norm}\big(X_i(X_i^2+12X_iZ_i+BZ_i^2)\big)\right).
\]
Report each individual candidate \(n\) with \(n\mid G\).
A proper gcd at a candidate is insufficient.

## Why a hit proves primality

Suppose a composite \(n\mid G\) has smallest prime divisor
\(p\le\sqrt n\). It avoids \(2,3,5\), and \(-10\) is a square
modulo \(p\) by the expression for \(n\).
Some norm factor vanishes at one image of \(w\) in
\(\mathbb F_{p^2}\), including when 5 is a nonsquare modulo \(p\).
The abscissa defines a point over that field on the curve or its
quadratic twist. Both have the same abscissa formulas. A vanishing
factor is a finite nonidentity 2-torsion point, forcing the initial
point's order to be divisible by \(2^{u+1}\).

Ordinary CM reduction at the split prime \(p\nmid40\) gives exact
endomorphism order \(\mathbb Z[\sqrt{-10}]\).
The \(p^2\)-power Frobenius is \(a+b\sqrt{-10}\) with norm \(p^2\)
and \(b\ne0\) by ordinarity. Put
\(h=\min(v_2(a-1),v_2(b))\). Its rational point group contains
full \(2^h\)-torsion and its order \((a-1)^2+10b^2\) has valuation
at most \(2h+1\). Thus its exponent has valuation at most \(h+1\),
giving \(2^u\mid b\). Now
\[
                     (p-a)(p+a)=10b^2.
\]
Both factors are positive even integers and exactly one has valuation
one since their sum is \(2p\). The other is at least \(2^{2u}\).
The [bit bound on the common numerator](grid_layers_norm.md) gives
\(n<2^{332192840+2t}\). Thus
\(2p\le2\sqrt n<2^{166096452}<2^{2u}\), a contradiction.

## Probability over the choice of seed

At a prime \(p=n_{r,t}\) both orientations of \(w\) are in
\(\mathbb F_p\). Fix either. The twist with Frobenius
\(1\pm S_{r,t}\sqrt{-10}\) has order \(p-1\). Its odd exponent
divides \(L/r\) and its two cyclic 2-primary factors have orders
\(2^{u+t},2^{u+t+1}\). The opposite twist has order \(p+3\)
of valuation two.

On the first twist every point outside the kernel of
\([2^u L]\) reaches nonidentity 2-torsion in the 32 positions.
The fraction inside the kernel is \(2^{-2t-1}\).
Each eligible abscissa has exactly two points. A uniformly chosen
nonzero integer residue modulo \(p\) therefore succeeds with
probability
\[
                   \tfrac12-4^{-(t+1)}
\]
for the fixed orientation. Testing both orientations by the norm
gives at least this probability. Their outcomes can be dependent.
These probabilities apply to a uniform draw, while the replay
uses four fixed small seeds.

## Why a single bounded trajectory loses sharing

Consider storing each ladder point as two coordinates in
\(\mathbb Z[\sqrt5]\), each integer coefficient of absolute value
below \(2^W\), \(W=332192904\). Allow projective rescaling at
every step. If the same coordinates represent the trajectory in
the full quadratic rings for any six candidates, the first sixteen
bits of the ladder already force a contradiction for each tested seed.

For distinct candidates the gcd divides
\(\lvert4^{t'-t}A-A'\rvert<2^{88}\) when \(t'\ge t\). Hence their
six-way lcm exceeds \(2^{6\cdot332192815-15\cdot88}\).
Cross-multiply each proposed output with the corresponding projective
formula. Both coefficients of this difference must be divisible by
the lcm. Under either real embedding an input has magnitude below
\(2^{W+2}\) and \(0<B<36\). The formulas have degree four and
the seeds are at most six, so the coefficients of the difference
have magnitude below \(2^{5W+40}\), smaller than the lcm.
The start and every transition must therefore hold exactly over
\(\mathbb Q(\sqrt5)\).

For a projective pair define \(h\) as the base-two logarithm of the
product of the two real maximum norms divided by the norm of the
common coordinate ideal. All multiples of the positive starting
abscissa stay on the unbounded real component at both embeddings.
At an embedding normalize \(X,Z\ge0\) to maximum one. The maximum
of the doubling forms lies between \(2^{-8}\) and \(2^{11}\).
For the lower bound use the first form if the smaller input is at
most \(1/16\), using \(B>1/10\), and the second otherwise.
The homogeneous resultant is
\(4^4 B^4(4B-144)^2\) of absolute norm \(2^{36}\).
At each finite prime, normalize one input to a unit. The resultant
then bounds the common valuation of the two output forms. Thus
\[
                    4h(P)-52\le h(2P)\le4h(P)+22.
\]
The limit \(H(P)=\lim_j4^{-j}h(2^jP)\) is between
\(h(P)-52/3\) and \(h(P)+22/3\). It satisfies
\(H(mP)=m^2H(P)\) by the usual height formula for the degree-\(m^2\)
abscissa map, whose bounded error disappears in the limit.

Three integer doublings from each seed give \(h(8P)\) at least
238, 328, 397 and 355 respectively. The replay uses the gcd of the
two coordinate norms as an upper bound for the common ideal norm.
Consequently \(H(P)>1\). The first sixteen scalar bits represent
an integer \(m\ge2^{15}\), so \(h(mP)>2^{30}-8\). The proposed
coordinates allow at most \(2W+4\), a contradiction. This bound
concerns one fixed group and the displayed projective representation.

## Checks

For 641 all 640 nonzero abscissas were tried. Each orientation
accepted exactly 160, 280 and 310 for windows ending at the third
doubling and starting at the third, second and first respectively.
The longest window accepted 474 seeds across both orientations.

The scaled batch used \(L=5005,\ u=50\), all eight divisors \(r\)
of 1001, and all 32 layers. FLINT and separate Proth tests agreed
on nine primes. Seeds 2, 3, 5 and 6 found 5, 7, 7 and 6 primes,
respectively, with all nine represented. The shared runs took
130.2–133.0 ms each using FLINT integers, against 4.0–4.2 ms for
the complete separate tests using Python integer powers. The
single-thread replay took 0.67 seconds elapsed and 34,439,168
bytes peak resident memory. Full-size candidate primality remains
unresolved.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_fold_curve.py
~~~
