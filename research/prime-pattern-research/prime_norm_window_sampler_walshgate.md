# Compulsory errors in the first signed admission bit

For the [signed admission schedule](prime_norm_window_sampler_admission.md),
the first reply on each row must equal
\(\lfloor \widetilde Z+1/2\rfloor\bmod2\) for some
\(|\widetilde Z-Z|\le1/32\). Under the same Dirichlet GRH supply
assumption, even one row has probability above **.00245668** of
an impossible reply for each of these classes.

* A Boolean decision using up to 17,100 binary nonlinear gates and
  unrestricted XOR, copying, constants and negation
* A Boolean polynomial over \(\mathbb F_2\) with up to 10,750
  terms, each a conjunction of arbitrarily many affine parities
* An arbitrary function of 34,200 fixed affine parities, or a
  decision tree of depth 17,100 querying affine parities adaptively
* A Boolean decision with real multilinear degree at most 1,870
  or at most \(2^{34200}\) nonzero Walsh coefficients

For 300 row-local first replies, the chance of **at least one**
impossible bit exceeds **.520328**. The claim concerns fidelity to
the requested oracle. A wrong reply can still leave a winning row,
and a larger circuit can fit the proposed time budget. In particular,
17,101 nonlinear gates alone give no meaningful timing obstruction.

## Inputs and estimates

The variables are the \(n=219000000\) bits of the start \(x\)
on one ideal row, with uniform \(0\le x<2^n\), slope \(y\),
and labels \(N_i=o+m(x+iy)\), \(0\le i<w=32767\).
All bits may occur together in a single parity, in any order.
Fix the slope, sign mask, rounding seeds, independent training and
other auxiliary coins before bounding dependence on \(x\). The
decision may use these fixed data freely. Charge the **entire**
remaining Boolean dependence, including any preprocessing of
the start and use of TF32 strike information. A rule granted an
arbitrary free strike list has a separate
[progression analysis](prime_norm_window_sampler_resonant.md).

For the multirow statement each invocation uses only that row's
inputs. Allow separate local coins and independent shared randomness,
with the conditions holding after fixing the shared randomness.
The ideal row inputs, including the rounding words, are four-wise
independent as in the admission schedule. We subtract \(10^{-9}\)
from the multirow bounds for the cubic and tape coupling.

Let \(S\subseteq\{0,\ldots,n-1\}\), let
\(\chi_S(x)=(-1)^{\sum_{j\in S}x_j}\) and use the normalized
Walsh transform \(\widehat f(S)=\mathbb E_x f(x)\chi_S(x)\).
Write \(B(f)=\sum_S|\widehat f(S)|\). For the first row of this
table let \(F\) denote the proposed bit. Approximations are under
the ideal row law, conditional on shared randomness.

| Model | One-row error lower | At least one in 300 lower |
|---|---:|---:|
| \(B(F)\le2^{17100}\) | .00245668 | .520328 |
| \(0\le f\le1,\ B(f)\le2^{17100},\ \mathbb E|F-f|\le.0001\) | .00235180 | .505308 |
| Real degree-880 approximation of \(F\) with RMS error at most .01 | .00162916 | .386642 |
| Estimate \(Y\) with \(B(Y)\le3750\), error measured modulo two | .00251428 | .528351 |

The last row measures the event \(\operatorname{dist}(Y-Z,2\mathbb Z)>1/32\).
This directly tests a producer that approximates the signed sum
before reading the bit. The first three rows test the bit itself,
even allowing different choices of the authorized perturbation
on different inputs.

## A uniform bound for every parity

Use the [Selberg square](selector_sieve.md) on the original
wheel \(W=2^{20}\), at level \(D=2^{49000000}\). Use squarefree
\(d\le D\) with all primes above \(W\), including \(d=1\).
Let \(c_d\) be the Ramanujan sum and put
\[
    U(N)=\left(\frac1G\sum_d\frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2,
    \qquad
    G=\sum_d1/\varphi(d)\ge V\log D,\quad V=\varphi(m)/m.
\]
This is nonnegative and equals one on prime labels. The
[wheel calculation](prime_norm_window_sampler_log.py) gives
\(V>.04049846092781\). Expanding the square gives constant
\(1/G\) and terms \(\gamma_q c_q(N)\) at squarefree \(W<q\le D^2\)
coprime to \(m\). For a retained prime \(p\), it can occur
on either side or both, with combined absolute coefficient at
most \(3/(p-1)\), by \(c_p^2=(p-1)+(p-2)c_p\). The primes
canceled into constants contribute at most \(G\) before
normalizing. Thus \(|\gamma_q|\le q^{-.9}/G\), since
\(3p/(p-1)<4\le p^{.1}\).

For each slot and every parity we claim
\[
 \left|\mathbb E_x\chi_S(x)\big(U(N_i)-1/G\big)\right|
                                    <2^{-17160}/G .           \tag{1}
\]
Group primitive frequencies by \(2^{j-1}<q\le2^j\).
The step \(m\) permutes their numerators and the fixed offsets
give phases of modulus one. The frequencies have circular spacing
at least \(2^{-2j}\). Multiplying the whole set by any power of
two permutes it, since each denominator is odd.

For one normalized average against a frequency \(a/q\), the
absolute value factors over bit positions \(t\). The factor is
\(|\cos(\pi 2^t a/q)|\) off \(S\) and \(|\sin(\pi 2^t a/q)|\)
on \(S\). Two adjacent factors in **every** block of \(j\) bits
have product at most \(4/(3\sqrt3)<2^{-3/8}\), uniformly in the
parity. Indeed, start at the second bit of the block. The distance
of its phase to the nearest integer is at least \(1/q>2^{-j}\).
While below \(1/4\), that distance doubles. By the last bit it
has reached at least \(1/4\). At the preceding bit the distance
\(b\) to the nearest half-integer, allowing integers too, lies
in \([1/8,1/4]\). The two larger choices of absolute factor
have product
\[
      \cos(\pi b)\sin(2\pi b)
      =2\sin(\pi b)(1-\sin^2(\pi b))\le4/(3\sqrt3).
\]

Reserve two disjoint windows of \(\ell=\min(2j,n/2)\) bits,
one at each end. On each, after shifting to zero, a normalized
Walsh polynomial has degree below \(2^\ell\) in the additive
character and squared coefficient sum \(2^{-\ell}\). The
[additive large sieve](https://doi.org/10.1112/S0025579300004708)
therefore bounds its squared values summed over the band by
\(1+2^{2j-\ell}\). Apply Cauchy–Schwarz to these two windows
and the adjacent-factor bound to the middle. The band's
contribution to (1), multiplied by \(G\), is at most
\[
     2^{-.9(j-1)}(1+2^{2j-\ell})
     2^{-(3/8)\lfloor(n-2\ell)/j\rfloor}.
\]
For \(j\le n/4\) its binary logarithm is at most
\(3.775-.9j-(3/8)n/j\le3.775-2\sqrt{.9(3/8)n}<-17190\).
For larger \(j\le98000000\) it is at most
\(1.9+1.1j-n/2<-1699998\). There are fewer than \(2^{27}\)
bands, proving (1).

## From correlation to forced errors

Write \(E\) for at least one prime on the row. For any
nonnegative \(f\), expand in Walsh characters at fixed auxiliary
data and sum (1) over the slots. Averaging back gives
\[
 \mathbb E[f\,1_E]\le
     \lambda\left(\mathbb E f+2^{-17160}\mathbb E B(f)\right),
 \qquad
 \lambda=\frac{w}{.04049846092781\log D}<.023822 .            \tag{2}
\]
This estimate uses no prime supply hypothesis. The lower bound
on the frequency of forced answers below uses Dirichlet GRH.

Use \(\delta=1/32\), a masked row sum \(Z=\sum_i s_i a_i\)
and the [rounded harmonic scores](prime_norm_window_sampler_admission.md).
One score has second moment at most
\(u=3.281278\cdot10^{-7}\), also conditional on a prime at
another slot. Prime scores equal one, and each slot is prime
with probability at least \(\rho=1.07\cdot10^{-7}\).
The admission proof gives a guaranteed prime win event
\(G_0\subseteq E\) of probability above \(p=.00326141\),
on which the first bit must be one. Let \(A\) be the event that
one is possible. It requires \(|Z|\ge1/2-\delta\).

On rows without primes all the energy is composite energy.
Orthogonality of the mask columns gives
\[
 \mathbb E[Z^2\,1_{E^c}]\le\sum_i\mathbb E[a_i^2\,1_{N_i\text{ composite}}]
       \le w(u-\rho),\qquad
 \Pr(A\cap E^c)\le b=\frac{w(u-\rho)}{(1/2-\delta)^2}.
\]
These estimates hold as well when scores at TF32-eliminated
positions are zeroed before applying the independent mask.

Let \(h=\Pr(F=1,E)\). Write \(r\) and \(v\) for the probabilities
of an impossible answer on a prime-bearing row and a prime-free
row, respectively. Then \(p-r\le h\) and
\(\mathbb E F\le h+b+v\). Any upper bound
\(h\le c\,\mathbb E F+e\) with \(0\le c\le1/2\) implies
\[
                   r+v\ge p-\frac{cb+e}{1-c}.                 \tag{3}
\]
The first model uses \(c=\lambda, e=\lambda 2^{-60}\)
from (2). For the bounded approximation add
\((1+\lambda)\mathbb E|F-f|\) to \(e\).

For the RMS model let \(g\) be the approximating polynomial.
Degree 880 uses at most \((en/880)^{880}<2^{17100}\) Walsh
terms, so \(B(g^2)\le B(g)^2\le2^{17100}\mathbb E_x g^2\).
Use (2) on \(g^2\), setting \(c_0=\lambda(1+2^{-60})\).
For \(\epsilon=\|F-g\|_2\),
\[
 \sqrt h\le\sqrt{c_0}\sqrt{\mathbb E F}+(1+\sqrt{c_0})\epsilon.
\]
Squaring gives (3) with \(c=4c_0/3\) and
\(e=4(1+\sqrt{c_0})^2\epsilon^2\).

## From a numerical estimate to a smooth decision

Put \(f=(1-\cos(\pi Y))/2\). It lies in \([0,1]\), and
\(B(f)\le(1+\exp(\pi B(Y)))/2<2^{17100}\) for \(B(Y)\le3750\)
by the power series and submultiplicativity. The same argument
applies whenever the displayed bound on \(B(f)\) holds directly.
Now take \(h=\mathbb E[f\,1_E]\), and let \(r,v\) count violations
of the numerical modulo-two tolerance on the same two events.

On a good estimate, \(f\le(\pi^2/4)(|Z|+\delta)^2\). Thus
\(\mathbb E f\le h+v+b'\), with
\[
                  b'=\tfrac{\pi^2}4(\sqrt{w(u-\rho)}+\delta)^2 .
\]
At a prime slot \(i\), put \(R_i=Z-s_i\). A good estimate gives
\[
        f\ge \left(1-\tfrac{\pi^2}4(|R_i|+\delta)^2\right)_+ .
\]
The right side is at most one, so adding the violation indicator
on the left makes the inequality universal. Conditional on that
prime, the mean square of \(R_i\) is at most \(a=(w-1)u\).
Take the maximum of the right sides over prime slots, bounded
below by their sum minus the number of unordered prime pairs.
Given a prime at \(i\), the expected number of other primes
is at most \(a\) since each has squared score one. Consequently
\[
      h+r\ge p'=w\rho
        \left(1-\tfrac{\pi^2}4(\sqrt a+\delta)^2-a/2\right).
\]
Use (3) with \(p',b'\) in place of \(p,b\).

For every model, independently thin the local violation events
down to the common lower probability \(d\) in (3). The resulting
events are four-wise independent. The multirow column uses
\(\sum_{j=1}^4(-1)^{j+1}\binom{300}j d^j-10^{-9}\), the
fourth-order Bonferroni lower bound with the tape charge.

## Translating the spectral budget into circuit sizes

Parseval gives \(B(F)\le\sqrt m\) for a bit with \(m\)
nonzero Walsh coefficients. A function of \(k\) fixed affine
parities has at most \(2^k\) coefficients. Degree 1,870 has
at most \((en/1870)^{1870}<2^{34200}\) terms. In a parity
decision tree each accepting leaf is an affine subspace or
empty. Its indicator has Walsh norm at most one, giving a
bound by the number of leaves.

For a circuit write each bit as a sign and eliminate gates
in reverse topological order. In every Walsh monomial using
the eliminated wire, substitute its gate's Walsh expansion.
Combining repeated wires only merges terms. The total norm
increases by at most the sign norm of that gate, including
with arbitrary fan-out. An affine gate costs one, any binary
gate at most two by Parseval, and a \(k\)-input AND costs
\(3-4/2^k\) by subtracting twice the all-ones indicator from
one. Converting the final sign to a bit keeps the norm within
the same budget. Thus 17,100 binary nonlinear gates or
10,750 unbounded-input ANDs with unrestricted affine logic
both fit. This includes the stated sparse Boolean polynomials.

## Reproduction

The [replay](prime_norm_window_sampler_walshgate.py) checks
the numerical bounds with 160-bit intervals. It checks 824
small primitive phases, compares 12,288 factorizations with
direct Walsh transforms to within \(1.02\cdot10^{-15}\),
and enumerates all 16 binary gates, 10 conjunction sizes and
256 circuits with shared wires. The scalar controls cover
2,574 event inequalities and 7,695 smooth phase bounds.

Two low-priority offline M4 runs used 1.00 CPU second, 1.18
summed wall seconds and peak RSS 72,892,416 bytes. No physical
labels, accelerator or cloud resources were used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_walshgate.py
~~~
