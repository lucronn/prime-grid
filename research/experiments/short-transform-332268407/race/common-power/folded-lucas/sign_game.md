# Predicting one hidden sign from a number paired with its inverse

The [Riesel screen](paired_band.md) can ask for one sign using only a
**128-bit parameter** and two reduced residues. A perfect prime response
would leave **2.110 seconds per pair of calls** in the one-year model.
The three approximations below passed only 49.8% to 51.1% of prime
trials. The full-power control passed all 4,096. A calculation of the
sign fast enough for discovery remains open.
[Replay](sign_game.py) · [Counts](sign_game.json) · [Budgets](sign_budget.md)

## What to predict

Write \(\chi(x)=(x/n)\) for the Jacobi symbol. The sampler draws
uniform units \(t,u\) and a random 128-bit prime \(b\nmid n\), and sets
\[
 d=\chi(b)b,\qquad X=u(t^2+d)\bmod n,\qquad Z=ut\bmod n.
\]
Since \(n\equiv7\bmod8\), \(\chi(-1)=-1\) and \(\chi(d)=1\). Given
only \(n,d,X,Z\), predict the sign of \(\chi(t)\). The ratio
\(y=X/Z=t+d/t\) hides which root of \(T^2-yT+d\) was sampled.
The [shared implementation](sign_draw.md) generates the residues
directly, without dividing. Independent masks hide the denominator.

On a prime \(p=n\), both roots have the same quadratic character.
Given \(r^2=d\bmod p\), the prediction is particularly simple.
\[
 \chi\big(Z(X+2rZ)\big)=\chi\big(u^2t(t+r)^2\big)=\chi(t)
\]
unless \(t=-r\), when replacing \(r\) by \(-r\) works. The direct
method uses \(r=d^{(p+1)/4}\bmod p\). If one can cheaply produce the
root itself, squaring it to verify \(d\) already tests whether any
prime divisor makes \(d\) a nonsquare.

## Scoring without a long Jacobi calculation

For independent unit \(w\), signed prime \(a=\pm b_0\) and
\(t'=aw^2t\), generate the second challenge with fresh \(d',v\).
The sampler passes the candidate when the product of the two answers
is \(\chi(a)\). All symbols needed **by the scorer** reduce to
128-bit arithmetic by reciprocity, since \(n\bmod b\) follows from
\(k\,2^{332192808}-1\bmod b\). The predictor sees one challenge per
call. Independent private randomness is allowed.

For \(G(t)=\mathbb E_{u,b} F(n,d,X,Z)\) on units, the character
expansion in the [budget proof](sign_budget.md#obtaining-the-composite-ceiling)
gives
\[
 2\Pr(\mathrm{pass})-1=\sum_{\psi^2=1}
 |\widehat G(\psi)|^2\,\mathbb E_a(\chi\psi)(a).
\]
On a prime, the independent sign of \(a\) removes the trivial
character. The pass probability is exactly
\((1+(\mathbb E F\chi(t))^2)/2\). Thus 95% trial success needs
absolute single-call correlation at least \(\sqrt{0.9}\), equivalent
to 97.4342% correct up to a consistent reversal. This relation assumes
fresh independent parameters and uniform units.

On a composite, swapping \(t\) with \(d/t\) at a single prime power
preserves the labels if the mask changes to \(ut^2/d\) there. The
hidden sign flips if this prime has odd multiplicity and makes \(d\)
a nonsquare. For at least two such odd-multiplicity factors, the
[short-prime bias bound](twist_bias.md) under the generalized Riemann
hypothesis gives \(|\widehat G(\chi)|\le(1+2^{-30})/2\).
Other frequencies contribute at most \(2^{-30}\) by Parseval.
This gives an upper bound of 62.500001% on units. Even crediting
every nonunit draw as a success gives at most 64.047% on independent
uniform residues, using the sieve cutoff. A [componentwise calculation](sign_draw.md#allowing-nonunits)
improves the bound to 62.500001% even on those uniform residues.
Shared seeds give the additional error quantified in the budget proof.

Composites \(q b^2\) for prime \(q\) can pass perfectly. On 63 and
175 the exhaustive table did exactly that. The [cost model](sign_budget.md#allowing-exceptional-composites)
reserves extra full tests for specified numbers of such exceptions.
The final [deterministic Lucas proof](proof.md) and independent
verification are required for any discovery.

## What an approximate shift loses

The signed distribution of \(y\) has a useful exact identity. Write
\(\chi\) for the Legendre symbol at an odd prime \(p\). For \(d=r^2\ne0\),
\[
 \sum_{t\ne0:\ t+d/t=y}\chi(t)=\chi(y+2r)+\chi(y-2r).
 \tag{1}
\]
The two terms agree when the discriminant is a nonzero square. They
cancel for a nonsquare discriminant. At a double root one term vanishes
and the other is the character of the root. Thus for any constant \(c\),
\[
 (p-1)\mathbb E_t\chi(t)\chi(y+2c)=
 \begin{cases}
 p-2 & c=\pm r,\\
 -2 & c\ne\pm r.
 \end{cases}
\]
Indeed two different translates of the Legendre symbol have inner
product \(-1\) in counting measure by the linear fractional change
of variable. A translate has squared norm \(p-1\). Filling the zero
of an incorrect shift with a second guess changes the numerator by
at most two. **Even an error of one in the shift loses the signal**
whenever the new value misses both roots. This includes randomized
guesses made independently of \(y\), allowing dependence on \(Z\)
since \(Z\) is uniform independently of \(t\).

A larger family of attempted predictors can be ruled out as well.
Grant a predictor \(p,d,Z\) for free. Its only access to \(y\) on
a path of a binary decision tree consists of the following operations.

* Test membership of any affine function of \(y\) in an interval
  modulo \(p\).
* Read \(\chi(P(y))\) for any polynomial \(P\) over the prime field.
  Allow a separate zero branch. The sum of degrees on a path is at
  most \(D\), ignoring identically zero queries.

Coefficients and intervals may depend on previous replies. If a
nonzero \(P\) vanishes at just one of \(\pm2r\), taking its gcd with
\(Y^2-4d\) gives that point. The same holds if their multiplicities
differ, by cancelling common copies of the quadratic first. Stop with
mean answer zero when such a split occurs. The resulting prediction
has absolute correlation at most
\[
       2^{30h+6}(D+1)/\sqrt p                                  \tag{2}
\]
for depth \(h\). Thus a useful original predictor in this model must
encounter a root-revealing query with at least its absolute correlation
minus (2) probability. The reduction describes a polynomial gcd with
the supplied probe, whose cost depends on its representation.

To prove (2), condition on \(Z,d\) and all independent coins. Ignore
zero branches initially by replacing a sign condition with
\((1\pm\chi(P))/2\). Work separately along each ordinary leaf.
Restoring the zero cases costs at most \(4D/(p-1)\) per leaf in (1),
since their union along a path has at most \(D\) elements and the
signed density has magnitude at most two. For example one can charge
each first zero to a binary continuation, counting any resulting
response and the original zero-branch response.

Expanding the sign conditions costs total absolute coefficient weight
at most one. Every product of selected polynomials has equal
multiplicities at both branch points. Multiplying it by either linear
factor in (1) leaves odd multiplicity at one of the two. Its squarefree
part modulo squares is therefore nonconstant. The [mixed Weil estimate](affine_gap.md)
bounds its character sum at any additive frequency by
\((D+1)\sqrt p\) plus at most \(D+1\) for removed zeros. The interval
conditions cost at most \(2^{29h}\) in Fourier absolute sum by the
[interval bound](power_readout.md). Summing both terms in (1) and at
most \(2^h\) leaves proves (2). For \(h=5000000\) and \(D+1\le
2^{1000000}\) it is below \(2^{-15096000}\) at target size. This
restriction concerns the stated operations on the ratio. Other
arithmetic or simultaneous access to the two challenges needs its own
analysis.

## A quantum consequence

A successful sign predictor also gives a quantum procedure for extracting
the modular root of the short parameter. Fix \(d,Z\) and coins. Prepare
the uniform superposition of \(y\) and apply the clean phase
\(f(y)=F(p,d,Zy,Z)\). Define the predictor on every residue, including
those never sampled. The matrix \(M_{a,y}=\chi(y-a)/\sqrt p\) obeys
\(M^*M=I-\mathbf1\mathbf1^*/p\). Its zero-frequency component can
go to a failure flag. The other eigenvalues are a common Gauss phase
times the Legendre symbol of the frequency, so two full-field Fourier
transforms with a character phase implement the operation.

The two amplitudes at \(a=\pm 2r\) sum to
\((1-1/p)\mathbb E_t f(t+d/t)\chi(t)\) by (1). Their combined probability
is at least half the square of this sum. Check whether \(a^2=4d\)
and return \(a/2\) on success. Averaging by convexity gives at least
\(0.45(1-1/p)^2\) success for a random challenge parameter if the
prime trial pass rate is 95%. This uses an assumed clean predictor and
a full-width quantum register. It bounds the power of a working oracle
and leaves its construction open.

## Checks

Four primes from 63 to 87 bits used a reproducible pool of 128 distinct
128-bit primes. Euler's criterion on the hidden unit independently
checked each prediction. The scale adjustment uses \(H=2^{m/2}\)
and \(kH^2=1\bmod p\).

| Proposed shift | Correct signs of 8,192 | Passing pairs of 4,096 |
| --- | ---: | ---: |
| Full \(d^{(p+1)/4}\) | 8,192 | 4,096 |
| Integer square root of \(d\bmod p\) | 4,152 | 2,092 |
| \(H\) times the integer square root of \(kd\bmod p\) | 4,015 | 2,067 |
| One squaring early | 4,149 | 2,041 |

For eight small moduli the replay selected the best single sign in
each label class by exhaustive counting, then checked the paired trial
probability by both enumeration and character expansion. The two
prime controls passed every pair. The four composites with two or more
odd-multiplicity factors passed 29/49 or 25/49 of pairs. Separate
checks verified 7,386 shift correlations and 252 exact quantum matrix
tests over six small primes, including deliberately flipped answers.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B sign_game.py
