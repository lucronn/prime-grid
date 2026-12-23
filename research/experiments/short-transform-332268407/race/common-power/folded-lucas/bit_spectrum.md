# Which bits of the square measurement can predict the signal?

At \(p=337223773\), suppose \(N=2^p-1=qr\) for distinct odd primes
\(q<r\). Compare the [experiment and control](keep_square.md) on the
same \(N\), with one classical output \(z=k^2y\bmod N\). The gap is
the absolute difference in acceptance probabilities. Before predicting,
one may apply any fixed invertible affine transformation modulo \(N\)
to that label.

* A rule reading **159 million bits** adaptively has gap under
  **0.000956**, or 0.0956 percentage points. This also covers any
  predictor given by a real multilinear polynomial of degree
  at most 159 million with values in \([0,1]\) on the entire cube,
  even one involving all input bits.
* A linear threshold using every bit has gap below **0.000491**.
  The same holds for any Boolean rule monotone in each bit with
  independently chosen directions of monotonicity.
* The degree result also covers 79.5 million quantum bit queries to
  the classical label. It gives the algorithm arbitrary processing
  between queries and no other access to the underlying experiment.

These are limits for one random measurement. The [prefix decoder](prefix_factor.md)
uses an exact rule at specially chosen inputs. A predictor's performance
on those inputs can differ from its performance on random draws.

## The contrast on binary strings

Use \(e_l(v)=\exp(2\pi i v/l)\). For \(l=q,r\), write \(m=N/l\) and
\(c_l=2m^{-1}\bmod l\). Define the real-valued functions
\[
 R_l(z)=\#\{t\bmod l:t^2=z\},\qquad
 C_l(z)=\sum_{t^2=z\bmod l}e_l(c_l t).
\]
The two linear phases of equation (1) in the [retained-square calculation](keep_square.md)
are each active at exactly one prime, with local coefficient \(c_l\).
Consequently the signed mass difference at \(z\) is \(F(z)/N\) with
\[
 F=C_qR_r+R_qC_r.
\]
The complete local means of \(C_l^2,R_l^2,C_lR_l\) are respectively
\(1-1/l,2-1/l,-1/l\). For the first, the equal squares pair \(t\)
with \(t\) and \(-t\), counting zero once. For the other two, every
nonzero square has two roots. Thus \(|F|\le8\), the mean is zero and
the mean square is \(4-3/q-3/r+4/N<4\).

Take \(G(x)=F(ax+b)\) on all \(2^p\) binary strings, with
\(\gcd(a,N)=1\) and \(a,b\) describing the inverse of the chosen
preprocessing. This includes one extra label \(x=N\). On the cube use
uniform expectations, inner products and norms. For any acceptance
function \(0\le D\le1\) defined on the whole cube, including the extra label,
\[
 |\delta|\le(1+1/N)|\langle G,D-1/2\rangle|+4/N.
\]

## A cancellation estimate without an arithmetic conjecture

For distinct positions \(i,j\) let \(\oplus\) denote bitwise XOR.
At the benchmark we will show
\[
 \mathbb E_x G(x)G(x\oplus 2^i\oplus 2^j)<2^{-21076000}.       \tag{1}
\]
An upper bound suffices. Conditioning on the two selected bits
changes the argument of \(F\) by \(d=a(\pm2^i\pm2^j)\), with signs
fixed on each of the four cases. This is a unit modulo \(N\).
At either prime the order of 2 is exactly the odd prime \(p\), so
no smaller positive power is \(1\) or \(-1\).

**Local sums.** At an odd prime \(l\), every nonconstant sum
\[
 \sum_{v\ne0}e_l(A v^2+Bv+C/v+D/v^2)
\]
with coefficient tuple other than zero has magnitude at most
\(4l^{7/8}\). To see this, sum the eighth powers of the magnitudes
over all four coefficients. Orthogonality gives \(l^4\) times the
collision count of ordered quadruples of nonzero elements with equal
sums of powers \(1,2,-1,-2\).

Write \(s_j\) for the elementary symmetric functions of a quadruple.
Those sums specify \(s_1,s_2,s_3/s_4,s_2/s_4\), since 2 is invertible.
If \(s_2\ne0\), all four elementary symmetric functions are fixed,
hence at most 24 ordered quadruples share the data. At \(s_2=0\)
there are at most \(24(l-1)\) per fiber, and at most \(24l^2(l-1)\)
exceptional tuples overall by choosing \(s_1,s_3,s_4\). This bounds
ordered collisions by \(600l^4\). Dilation \(v\mapsto uv\) gives at
least \((l-1)/2\) distinct coefficient tuples with the same sum,
as a nonzero coefficient has weight \(\pm1\) or \(\pm2\). Taking
eighth roots gives the stated bound.

The complete additive transform of any product of a local table at
\(z\) and another at \(z+d\) therefore has this same bound, except
at zero twist for \(R_lR_l\). Indeed put \(t^2=z,\ y^2=z+d\).
For \(v=t-y\ne0\), \(t+y=-d/v\). Substitution in
\(ut+u'y+k t^2\), where \(u,u'\) equal zero or \(c_l\), gives the
four indicated powers and a constant. All nonconstant coefficients
can vanish only if \(u=u'=k=0\). That sum is \(l-1\). At zero twist
for \(C_lC_l\) the sum is exactly \(-1\), since \(t+y\) runs over
all nonzero residues.

**Large-prime contribution.** Subtract
\((1-1/r) C_q(z) C_q(z+d)\) from \(F(z)F(z+d)\). This removes
the exceptional constant at \(r\). Each unnormalized additive
Fourier coefficient of the remainder is bounded by
\(64q r^{7/8}\), summing four terms with local bounds \(4q\) and
\(4r^{7/8}\). Substitution \(z=ax+b\) permutes the frequencies and
changes only phases.

On the cyclic group of size \(N\), the indicator of any prescribed
bit has normalized Fourier absolute sum at most \(B=3+2\ln N\).
For the leading bit the geometric sum bounds each nonzero centered
frequency \(u\) by \(1/|u|\), and powers of two rotate the bits.
A product of two indicators costs at most \(B^2\) by convolution.
Summing the four bit patterns bounds this part of (1) by
\(256 B^2 r^{-1/8}\), using the labels \(x<N\).

**Remaining small-prime contribution.** Rotate the two selected
positions into the high \((p+1)/2\) bits. The shorter arc between
the positions has at most \((p-1)/2\) steps. This rotation amounts to
multiplication by a power of two modulo \(N\), including the two
representatives of zero. The low \((p-1)/2\) bits are now free.
For each fixed high part, the argument modulo \(q\) advances by
a unit along a block of \(H=2^{(p-1)/2}\) labels. Each complete
period of \(C_q(z)C_q(z+d)\) has sum \(-1\). On the incomplete
block, the zero-frequency contribution is \(-|\text{block}|/q\le0\).
Each nonzero normalized Fourier coefficient of the block indicator
is bounded by \(1/(2|u|)\) at centered frequency \(u\), by the
geometric sum. Their absolute sum is bounded by the harmonic number
through \((q-1)/2\), at most \(1+\ln q\). Applying the local bound,
the small-prime contribution to (1) is at most
\(4(1+\ln q)q^{7/8}/H\).

This part includes the padded label. Its remaining correction to
(1) is at most \(68/2^p\), since the omitted remainder is a
difference of two products, one bounded by 64 and the other by 4.
Together these bounds give (1) using \(q<2^{p/2}\) and \(r>H\).

## Consequences for predictions

Let \(A G(x)=\sum_i G(x\oplus2^i)\). Expanding the square, using
the mean square on the cube at most \(4+64/2^p\) and applying (1),
gives
\[
 \|AG\|_2^2<4p+2^{-21075000}.
\]
For the Walsh sign on a set \(T\) of bit positions, flipping one bit
changes its sign precisely for \(i\in T\). The corresponding eigenvalue
of \(A\) is \(p-2|T|\). Thus for degree at most \(w<p/2\), Parseval
and \(\|D-1/2\|_2\le1/2\) give
\[
 |\delta|\le(1+1/N)\frac{\sqrt{4p+2^{-21075000}}}{2(p-2w)}
                +4/N.
\]
A classical decision path of length \(w\) has an indicator that is
a product of at most \(w\) bit literals. Random mixtures preserve
the bound. With a quantum oracle for individual classical bits,
each query raises amplitude degree by at most one. Squaring and
summing amplitudes gives acceptance degree at most twice the number
of queries.

For a Boolean decision monotone in each coordinate after chosen bit
complements, the sum of the single-bit flip probabilities is at most
\(\sqrt p\). Each probability is the absolute first-degree Walsh
coefficient of \(2D-1\), so this follows by Cauchy–Schwarz and
Parseval. Replace \(D\) by \(AD/p\) in the inner product. The error
is at most \(8/\sqrt p\) by averaging the flips. The remaining
centered inner product is bounded by \(\|AG\|_2/(2p)\) since \(A\)
is symmetric. This covers every threshold of an affine score with
arbitrary real weights on the binary digits.

## Checks

[Code](bit_spectrum.py) · [Results](bit_spectrum.json)

At 2047, deciding by a majority of the 11 bits gave a gap of 0.025261,
against 0.405285 with the optimal table. Three small Mersenne examples
used the actual square-fiber quantum transforms and the independent
local character formulas. The program checked 460,614 centered
frequencies against direct hyperbola sums assembled separately at
the two primes. It verified 7,728 Walsh coefficients and the squared
norm identity both by bit flips and by explicit pairs. At the two
composite exponents it used only invertible offsets for the local
sum checks. Multiset enumeration checked the collision argument on
437,072 ordered quadruples over eight primes. The small controls test
the identities. The numerical bounds use interval arithmetic at the
benchmark. A low-priority Mac replay took 5.47 seconds wall time.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B bit_spectrum.py
