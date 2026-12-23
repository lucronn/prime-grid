# Sampling a point of a complete wheel block

## Result · 2026-12-19

Fix a legal slope and an interior slot \(i\) on the
[two-band row](prime_scalar_bands.md). Write
\[
 k=166096420,\quad X=2^{2k},\quad K=2^{k+400},\quad
 h=55535036,\quad m=2^{2h}W,\quad G=m/96.
\]
The [wheel census](prime_shared_inverse.md) gives
\(2^{k-457}\le m<2^{k-456}\). In a complete block starting
at raw anchor \(a_0\) set
\[
 N=A_0+ma_0+i s,\qquad M=mG,\qquad Q(x,y)=4x^2+3y^2.
\]
Sample positive integer points in
\[
    N\le Q(x,y)<N+M,\qquad Q(x,y)=N\bmod m .              \tag{1}
\]
Each returns its exact address \(a_0+(Q(x,y)-N)/m\).
The algorithm below has total variation error below
\(2^{-160}\) from uniform **on points**, including after
both guard checks. It uses fewer than 20 tile proposals
in expectation per raw sample and one congruence on
1536-bit offsets after the large-integer setup. It needs
no list of the base classes.

An address with \(j\) positive representations receives
weight \(j\). This is a way to obtain an occupied example.
It leaves the count at a supplied address unknown.

## Selecting one tile

Use squares of side \(C=m/2^{640}\) aligned to the origin
in the positive quadrant. Their normalized shell area is
\[
   \mathcal A=\frac{\pi M}{8\sqrt3 C^2}
             =\frac{\pi\,2^{1280}}{768\sqrt3}>2^{1271}.
\]
The two monotone arcs have both coordinates below \(2^k\),
also when the last block extends slightly past \(K\).
The area of all boundary tiles is at most \(64\cdot2^k C\),
by counting horizontal and vertical grid crossings.
This is less than \(2^{-168}\) of the shell area, using
\(\pi M/(8\sqrt3)>m^2/512\). Only full tiles are needed.

Scale once, taking
\[
 n_0=\lceil N/C^2\rceil,\quad n_1=\lfloor(N+M)/C^2\rfloor,
 \quad S=\lceil\sqrt{n_1}\rceil,\quad D=n_1-n_0 .
\]
The lower corner \((u,v)\) in tile units must satisfy
\[
     Q(u,v)\ge n_0,\qquad Q(u+1,v+1)\le n_1 .            \tag{2}
\]
The upper corner is excluded from the half-open tile.
Choose one of the two axes for the smaller index, giving
the first axis ties. Write \(a,b\) for the coefficients
of the smaller and larger indices, so they are 4 and 3 in
one order. Choose the smaller index \(z\) uniformly in
\([0,S)\). Choose the other index uniformly among
\(\lceil 2D/S\rceil+2\) consecutive integers starting at
\[
           \left\lfloor\sqrt{\max(0,n_0-az^2)/b}\right\rfloor .
\]
Reject unless (2) and the chosen order hold. Every
eligible tile occurs exactly once. In fact the larger
index is at least \(\sqrt{n_0/7}>S/4\), since
\(N>X/2^{27}\) and \(M<X/2^{918}\). Its excess above
the unrounded starting value is at most \(4D/(3S)\)
by the difference of squares. Here
\(S<2^{1098}\) and \(2^{1273}<D<2^{1274}\).
There are at most \(4D+6S\) proposals against at least
\((1-2^{-168})\mathcal A\) full tiles, giving success
above \(1/20\). The scaled calculations need fewer than
2,210 bits. The initial endpoint divisions use the
physical-size integers.

## Sampling a coarse residue

Put \(F=2^hW\). Draw \((x_0,y_0)\bmod F\) uniformly subject
to \(Q(x_0,y_0)=N\bmod 2F\). This is well defined since
changing either coordinate by \(F\) preserves the norm
modulo \(2F\).

* At the dyadic part choose \(t=x_0/y_0\bmod2^h\)
  uniformly odd. The equation
  \(y_0^2=N/(4t^2+3)\bmod2^{h+1}\) has a right side
  one modulo eight. Its four roots project to two
  distinct classes modulo \(2^h\). Choose one uniformly
  and set \(x_0=t y_0\bmod2^h\). Each \(t\) has the same
  number of choices.
* At three take either sign of one for \(x_0\) and any
  \(y_0\). At each remaining \(q\mid W\) choose \(x_0\)
  uniformly modulo \(q\). Try a square root for
  \(y_0^2=(N-4x_0^2)/3\). Reject nonsquares, take a
  random sign on a nonzero square, and accept zero half
  the time. Each solution has probability \(1/(2q)\)
  per proposal. Retry separately at each prime.
* Combine the local choices by CRT. There are
  \(2F\mathcal G\) coarse classes, where
  \(\mathcal G=\prod_{q\mid W,\ q\ge5}(1-\chi_{-3}(q)/q)\).
  Indeed the dyadic count is \(2^h\), the count at three
  is six and the others are \(q-\chi_{-3}(q)\).

There are 2,252,760 primes at least five in this wheel.
At most \(5/2\) proposals are needed in expectation per
prime, giving at most 5,631,900 small root proposals for
a fresh sample by this method.

### Rotation at the full odd modulus

For repeated sampling of one slot the odd task admits
a single group action. Cache any solution at \(W/3\)
and regard \(2x_0+y_0\sqrt{-3}\) as its element. Multiply
it by
\[
                 \frac{u+v\sqrt{-3}}{u-v\sqrt{-3}},
\]
where \(u,v\) are uniform modulo \(W/3\), rejecting
unless \(u^2+3v^2\) is a unit there. At an inert prime
the map \(z\mapsto z/\bar z\) on the quadratic field's
units has kernel of order \(q-1\) and image of order
\(q+1\), the norm-one subgroup. At a split prime it
maps a pair of units to their ratio and inverse ratio.
Both images are uniform, and multiplying the seed
reaches the entire unit conic. CRT preserves uniformity.
The modulus three is still handled separately.

The exact acceptance is
\(\prod_{q\mid W,\ q\ge5}(1-1/q)\mathcal G>3/29\).
For the last inequality the [older count](prime_cache_edges.md)
gives the product through \(2^{20}\) above 1.10
before the factor \(\pi/(2\sqrt3)\). The additional
base factors retain at least \(1-73586/2^{20}\),
and the inert guard factors exceed one. The full
inverse wheel ratio is below 29. Thus fewer than
ten trials are needed on average, each involving
arithmetic and a gcd at the 55-million-bit scale.
The seed depends on the slot and its wheel residues.

## A short affine calculation for the remaining offsets

Write \(x=x_0+FU,\ y=y_0+FV\) in the chosen tile.
The two integer intervals for \(U,V\) each contain
exactly \(2^{h-640}\) entries. Since \(m\mid F^2\),
the remaining congruence is exactly
\[
       4x_0U+3y_0V=(N-Q(x_0,y_0))/(2F)\bmod 2^{h-1}.
\]
Divide out the uniquely forced \(V\bmod4\), writing
\(V=v_0+4V'\). Translate the two intervals to start
at zero. There are now \(2^{h-640},2^{h-642}\) entries
and the equation is
\[
      V'=aU+\beta\bmod 2^{h-3},\qquad a=-t/3\bmod2^{h-3}.
\]
Only the intercept changes with the translations. The
odd \(a\) is uniform. The intercept can depend on it.

Set \(D_0=2^{1536}\), \(T=2^{h-3}/D_0\). Choose
\(U\bmod T\) uniformly, fixing \(V'\bmod T\). Divide
the remaining equation by \(T\), keeping the carry.
The two high parts obey
\[
       0\le j<2^{899},\qquad 0\le k'<2^{897},
       \qquad k'=a j+\beta'\bmod D_0.                     \tag{3}
\]
Count the valid \(j\)'s in a prefix using the difference
of the two sums of
\(\lfloor(aj+\beta')/D_0\rfloor\) and
\(\lfloor(aj+\beta'-2^{897})/D_0\rfloor\).
Choose a uniform rank and find its \(j\) by bisection.
This takes at most 900 prefix counts, each two Euclidean
floor sums. On an empty set restart the raw sampler.
Recover the point by the inverse translations.

### One Euclidean pass on the usual case

There is a shorter exact sampler for (3). Let
\(J_1=2^{899},\ J_2=2^{897}\). Start with the two
integer vectors \((0,D_0),(1,a)\) for the homogeneous
congruence. Use the Euclidean recurrence on the second
components, subtracting the same multiples on the
first components. Stop at the first remainder at most
\(\sqrt{D_0}\). Its vector \(v\) has first component
of magnitude at most \(\sqrt{D_0}\) as well. Indeed
the two consecutive vectors have opposite first signs
or a zero, determinant of magnitude \(D_0\), and the
preceding remainder exceeds \(\sqrt{D_0}\).

If \(\lambda=|v|<2^{676}\), use the prefix method.
This fallback has probability at most \(2^{-180}\)
under uniform odd \(a\). For a nonzero vector
\((u,v')\) inside that small box neither component
vanishes and their two-adic valuations must equal
some \(j\). For fixed components the probability of
the congruence is \(2^{j+1}/D_0\). There are at most
\((2\cdot2^{676-j})^2\) such choices. Sum over \(j\ge0\).

Otherwise subtract the nearest integer multiple of
\(v\) from the preceding vector to reduce its component
along \(v\) to at most \(\lambda/2\). Its perpendicular
component has magnitude \(D_0/\lambda\). Both resulting
basis lengths are below \(2^{861}\), and the sine of the
angle is at least \(1/\sqrt2\) since \(\lambda^2\le2D_0\).

Translate the target rectangle by \(-(0,\beta')\).
Apply the inverse basis to its four corners and take
the bounding intervals on both axes. Sample the two
integer coefficients uniformly in these intervals
and accept precisely when the mapped point, translated
back, belongs to (3). Each point has one coefficient
pair. Before integer rounding the product of interval
lengths is at most
\((J_1^2+J_2^2)\sqrt2/D_0\), by the two row norms
of the inverse basis. Both lengths exceed \(2^{35}\),
since each is at least \(J_2\) divided by the longer
basis length. On the other hand the number of genuine
points is at least
\((J_1-2^{863})(J_2-2^{863})/D_0\). The inner rectangle
after those side reductions is covered by fundamental
parallelograms based at points of the target rectangle.
Thus even after rounding the expected number of trials
is below seven. The output conditional on the chosen
class remains uniform.

## Error and the two guards

For a modulus \(D_0=2^{1536}\) and intervals of lengths
\(J_1,J_2\le D_0\), the number \(Z\) of pairs in (3)
has expected **absolute discrepancy**, uniformly over
all intercepts, bounded by
\[
     E_{a\ {\rm odd}}\sup_{\beta'}
     |Z-J_1J_2/D_0|\le 2(1+\log D_0)^2<2^{23}.
\]
Expand the interval indicator on the cyclic group.
At frequency \(0<j<D_0\) its unnormalized transform
has magnitude at most \(D_0/(2\min(j,D_0-j))\).
The other geometric sum has magnitude at most
\(1/(2\|ja/D_0\|)\), with distance to the nearest
integer. The reduced numerator of \(ja/D_0\) is
uniform odd modulo \(D_0/\gcd(j,D_0)\). Averaging the
reciprocal distance gives at most \(2(1+\log D_0)\)
for this second bound by the harmonic sum. Add the
first bounds with Fourier normalization \(1/D_0\).
Translations contribute only a phase.

The reference size of (3) is \(2^{260}\). Its mean
absolute relative error is therefore below \(2^{-237}\)
over the proposal classes, including the random low
part. The probability of an empty class is at most
this error. A uniform point would choose a class with
probability proportional to its size. If a nonnegative
size has mean absolute discrepancy at most \(\delta\)
relative to a fixed reference, normalizing the sizes
gives variation distance at most \(\delta/(1-\delta)\)
from uniform classes. Discarding the empty classes adds
at most \(\delta\). This argument also works jointly
over tiles since all have the same reference size.

Each full tile contains
\((1\pm 2^{-237})4\mathcal G C^2/m\) points, by
multiplying the coarse count, \(T\), and the reference
size. Bounding partial boundary tiles by the same full
tile count gives
\[
     \#(1)=(1\pm 2^{-166})\mu G,\qquad
     \mu=\pi\mathcal G/(2\sqrt3).
\]
This also bounds the mass missed by taking full tiles
only. It does not depend on the location of the shell.

For each failed guard condition the label must be in
one specified class modulo \(mq\), where \(q\) is its
guard prime. Repeat the count at modulus \(mq\) in the
same physical shell using \(Wq\) and tiles of side
\(mq/2^{667}\le C\). Odd lifting at \(q\) multiplies
the local count by \(q\), since the target is a unit.
The two high interval lengths now have exponents
872 and 870, so the reference size is \(2^{206}\).
The relative discrepancy is below \(2^{-183}\).
This gives at most \((1+2^{-166})\mu G/q\) points
for the failed condition. Summing both conditions
over all guards of [total reciprocal mass](prime_scalar_bands.md)
below .110 gives a pass probability above .779.
Rejection therefore costs less than 1.285 raw samples
on average. The omitted boundary and class bias still
give total variation below \(2^{-160}\) after conditioning.

## Descending through prescribed low bits

Fix an even \(r\) between zero and 37,000,000 and any
\(0\le z<2^r\). Keep the original shell of width \(M\)
but impose \(Q(x,y)=N+mz\bmod m'\), \(m'=2^r m\).
This selects exactly \(a-a_0=z\bmod2^r\) and \(2^r\mid G\).
Use the same tiles \(C=m'/2^{640+r}\). The lifting
parameters become
\[
        h'=h+r/2,\qquad \log_2 D_0'=1536+2r,\qquad
        \log_2 T'=h-1539-3r/2\ge33497 .
\]
The high box has side lengths \(2^{899+r},2^{897+r}\).
Its reference count is still \(2^{260}\), and the
absolute discrepancy bound is now below \(2^{53}\).
For a guard refinement \(m'q\), add 27 to the tile
exponent and 54 to \(\log_2 D_0'\). This keeps the
same high-box reference count and leaves ample low
bits. Thus each prescribed suffix has
\((1\pm2^{-166})\mu G/2^r\) raw points, with the
same .779 lower guard acceptance and \(2^{-160}\)
variation bound on point sampling. The two choices
at the next even precision can also be combined to
prescribe an odd number of low bits.

This gives a partial descent for a supplied address.
At the largest stated \(r\), the high congruence
alone has 74,001,536 bits. Over \(2^{129095000}\)
accepted addresses remain in the selected progression,
since the guard period divides \(G/2^r\) and the
accepted fraction of addresses exceeds .803.
The estimates concern uniform point samples and
relative counts, with no exact individual address
count recovered this way.

## Partial block, timing and interpretation

To cover \([0,K)\), choose uniformly among
\(\lceil K/G\rceil\) full blocks, always sampling the
extended last block at full size. Reject addresses
at least \(K\). The probability cost is at most
\(G/K<2^{-862}\). The full-block counts just proved
are equal within relative \(2^{-166}\), so the same
\(2^{-160}\) variation allowance covers the mixture
after guard rejection. This covers the full population.
A request confined to the final partial block would
need a separate estimate of its acceptance.

The sampler needs the scaled endpoints, one large
dyadic square root and CRT, the odd sampling work,
the high-part counts, exact norm and address arithmetic,
and the two guard tests. These are operation counts.
There is no measured prize-size timing here.

For the full anchor range, prime labels have exactly
one positive point. The prime probability of an ideal
uniform accepted point equals the accepted anchor
prime probability divided by the accepted mean number
of points at this slot. The latter is within \(2^{-65}\)
of \(\mu\) by the [accepted mean proof](prime_norm_budget.md).
Under Dirichlet GRH the prime probability in this
point sample is thus below \(.26347593000/(l(\mu-2^{-65}))\),
up to the variation allowance. The prime supply and
proof costs apply to the original anchor law.

For a supplied target drawn independently and uniformly
from the accepted addresses of one complete block,
any independent sample hits that address with probability
at most \(1/(.803G)\). The guard period divides \(G\).
This gives no shortcut by repeated independent sampling
to read a prescribed lift. A joint calculation exploiting
the requested address could behave differently.
