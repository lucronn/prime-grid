# Prime selection by real thresholds and exact integer features

On 262,144 small labels, sixteen comparisons of byte scores reproduced
the full effect of eight new trial primes. These comparisons improved
the prime fraction on held-out inputs by **1.354×**. Learning which
remaining score patterns to favor gave 6,653 primes against 6,755.30
expected from the selected counts.

At 100,000,001 digits, a new family lets us bound the prime fraction
for **arbitrary Boolean combinations of real threshold tests**. The
thresholds can use information from an exact prime table. A draw is
uniform among the inputs accepted by the classifier. The table bounds
actual counts, with no assumption about the distribution of primes.

| Bits per group | Real threshold tests | Minimum fraction accepted | Prime fraction below | Chance in 14 draws below |
|---:|---:|---:|---:|---:|
| 1 | 64 | \(2^{-1024}\) | 0.32384% | 4.440% |
| 1 | 1,024 | \(2^{-1024}\) | 3.40023% | 38.389% |
| 8 | 16 | \(2^{-512}\) | 1.06114% | 13.874% |
| 16 | 8 | \(2^{-256}\) | 1.39274% | 17.828% |

Each test thresholds a sum of arbitrary real scores, one score per
group of input bits. Single-bit groups give arbitrary affine thresholds.
The eight-bit row also applies to an **arbitrary classifier on 1,408
bits of exact additive features**, including 44 independently chosen
32-bit modular sums. The proof below explains how to count feature bits.

The lower bound on acceptance is essential. A single linear threshold
can isolate any chosen input by counting its matching bits. The table
allows a new classifier after each draw, provided the next draw is
uniform among its accepted inputs conditional on the preceding history.
If each conditional chance of success is at most p, the chance of
failure through fourteen draws is at least \((1-p)^{14}\).
These bounds concern the new family and this selection rule.

[One-thread replay](grid_parallel_pelldiskmiddenserectselect.py) ·
[Earlier conditions on bit polynomials](grid_parallel_pelldiskmiddenserectodds.md)

## Prescreening an entire cube

Take
\[
 P=\prod_{5\le p\le 2^{24},\ p\ {\rm prime}}p,\quad
 w=\operatorname{bitlength}(P),\quad
 M=166096402-w,\quad a=166096406 .
\]
Let \(\sigma\in\{1,5\}\) be the residue of P modulo six. Use
\[
     0\le x<2^M,\qquad
     k=P(6(2^M+x)+\sigma),\qquad N=1+2^a k .
\]
Every input survives trial through \(2^{24}\). Indeed N is one
modulo all primes in P and five modulo twelve since
\(k=1\bmod6\). Also \(k<2^a\), and
\(6\cdot2^{332192807}<N<12\cdot2^{332192808}\). All labels have
100,000,001 digits. Base three is a quadratic nonresidue at every
prime label, and \(3^{(N-1)/2}=-1\bmod N\) proves primality. On
a pass every prime divisor is one modulo \(2^a\), ruling out any
product of two such divisors.

There are at least \(M_0=132000000\) free bits. On each dyadic
interval \((n,2n]\) the product of primes divides \(\binom{2n}n<4^n\).
Summing the resulting bit bounds gives \(w\le2\cdot2^{24}\).

## What the trained classifier found

Use \(P=5005=5\cdot7\cdot11\cdot13,\ M=14\). Train at each
\(a=30,34,\ldots,58\) and evaluate at \(a+2\), with all 16,384 inputs
per panel. FLINT tested every label. Separate base-three proofs
verified all 27,021 primes.

For each \(p=17,19,23,29,31,37,41,43\) write \(N=c+sx\bmod p\).
Divide the bits into groups of width one or eight, and express x as
the sum of the groups' integer contributions. Multiply each contribution
by s, add c in the first group, and take the centered residue of each
term modulo p. Let the resulting ordinary integer sum be \(T_p\).
Two threshold tests record whether it is positive, negative or zero.
Eliminate every input with at least one zero.

For eight-bit groups there are two terms in the sum, and
\(|T_p|\le p-1\). Thus \(T_p=0\) exactly when \(p\mid N\).
For single-bit groups a nonzero multiple of p can also occur.
The replay checked every comparison against independent modular
substitution. The held-out panels started with 131,072 inputs and
13,305 primes. The byte comparisons left 96,839 inputs and kept all
the primes, giving the \(131072/96839\) improvement.

Among inputs passing the comparisons, record the eight signs.
For each training exponent, order these cells by their exact fraction
of primes and retain the leading whole cells through half of the
eligible inputs. Break ties by increasing binary cell index.
Carry the resulting Boolean lookup table to the next exponent,
recomputing the scores there from the known coefficients c and s.

| Group width | Panels | Eligible | Selected | Selected primes | Matched expectation |
|---:|---|---:|---:|---:|---:|
| 1 | Training | 108,320 | 55,449 | 8,439 | 7,024.80 |
| 1 | Held out | 109,533 | 47,690 | 5,807 | 5,801.16 |
| 8 | Training | 96,843 | 48,588 | 8,791 | 6,882.13 |
| 8 | Held out | 96,839 | 48,961 | 6,653 | 6,755.30 |

The expected count sums each panel's selected size times its eligible
prime fraction. Independent uniform selections of those sizes would
have standard deviations 52.64 and 53.42 in the two held-out rows.
The reduced experiment checked the value of the learned selection
once the explicit divisibility information was already used.

## Turning a classifier into a sum of phases

Fix a partition of the bits into groups I of sizes at most W.
A threshold compares \(\sum_I s_I(x_I)\) with a constant.
Scores can differ between tests and can be arbitrary functions
of their own groups. A tree may choose the next test from the earlier
answers. It suffices to have a common partition for the tests on each
root-to-leaf path. Write g for the maximum depth, and assume an accepted
fraction at least \(2^{-R}\).

Put \(e(t)=\exp(2\pi i t)\). The acceptance indicator divided by its
mean is a linear combination of functions
\[
                  \prod_I e(\eta_I(x_I))
\]
with coefficient absolute sum at most \(2^C\), where
\(C=(36+W)g+R\). Here is a proof for unrestricted real weights.

Give each possible pattern in each group an indicator coordinate,
and adjoin one constant. There are at most \(2^{29+W}\) coordinates
since \(M<2^{28}\). On the finite input set a threshold can be put
at positive margin by breaking any boundary ties toward its prescribed
outcome, then scaling. With the rows signed according to the desired
output, the system \(At\ge\mathbf1\) is feasible and A has entries
zero and \(\pm1\).

Keep a column basis of rank r, preserving feasibility. A solution
with r independent tight rows exists. If there are fewer, move in a
direction preserving the tight rows until an independent row first
becomes tight. Some direction and sign permit this since the columns
are independent. Cramer's rule now gives integer weights of magnitude
at most \(r!\) after clearing the determinant. The integer score has
absolute value at most \(r\,r!\), and its sign is an interval decision
modulo \(m=2r\,r!+1\).

The normalized discrete Fourier coefficients of a cyclic interval
have absolute sum at most \(2+\log m\). Each nonzero frequency j
contributes at most \(1/(2\min(j,m-j))\) by summing a geometric series.
For \(W\le16\), \(2+\log m<2^{35+W}\). Each Fourier mode factors
over the groups. Multiplying at most g interval indicators per path,
summing at most \(2^g\) paths, and dividing by the accepted fraction
gives the claimed budget.

For exact features, instead let the input to any Boolean decoder be
\(\sum_I s_I(x_I)\) in a finite abelian group of size at most
\(2^D\). This includes simultaneous modular sums and bounded integer
sums whose ranges fit their respective moduli. Fourier expansion
of the decoder has absolute coefficient sum at most \(2^{D/2}\)
by Parseval and Cauchy–Schwarz. Thus \(C=D/2+R\) suffices. Taking
\(D=1408,\ R=512\) gives \(C=1216\), the byte row.

## Removing an arbitrary phase twist

For one product of phases, let
\[
 K(t)=\prod_I\left|\mathbb E_{x_I}e(tX_I+\eta_I(x_I))\right|,
 \qquad X_I=\sum_{j\in I}2^j x_j .
\]
The expectations use independent uniform bits. In a bin of all
reduced fractions \(h/q\) with odd denominator
\(2^{r-1}\le q<2^r,\ 0<h<q\), choose \(t_*\) maximizing K.
For \(t\) in the bin,
\[
 K(t)\le \sqrt{K(t)K(t_*)}
 \le \prod_{j=0}^{M-1}
        \cos\!\left(\tfrac{\pi}{2}\|2^j(t-t_*)\|\right)^{1/W},
\]
where the double bars denote distance to the nearest integer.

Indeed, for a single group the two factors are absolute inner
products of a common unit vector with two unit vectors u and v.
Their product is bounded by half the sum of the squared magnitudes,
at most \((1+|\langle u,v\rangle|)/2\) by the two-vector Gram
matrix. The overlap is
\(\prod_{j\in I}|\cos(\pi 2^j(t-t_*))|\).
Bound it by any one factor and apply the half-angle identity.
Take the geometric mean over j in I, then use \(|I|\le W\).
This step allows arbitrary nonlinear score tables within each group.

Use the [binary transition estimate](grid_parallel_pelldiskmiddenserectodds.md#an-estimate-from-successive-binary-digits)
on each consecutive block of \(2r\) factors. For h transitions in
the first \(2r\) binary digits of the shifted difference the block
costs at most \(2^{-h/(6W)}\). Multiplication by two modulo one
permutes the fractions of the bin. At every binary shift, subtracting
the shifted \(t_*\) preserves circular separation greater than
\(2^{-2r}\). Thus the words distinguish the fractions, including
the exceptional zero difference. The number of possible words
with h transitions is \(2\binom{2r-1}h\).

Apply Hölder to \(l=\lfloor M_0/(2r)\rfloor\) full blocks with
exponent l for each block. Discard other factors of modulus at most
one. The sum of K over the bin is at most \(2(1+z)^{2r-1}\)
where \(z=2^{-l/(6W)}\). Taking the linear combination of phases
therefore gives, for \(\Phi(t)=\mathbb E[e(tx)\mid\text{accepted}]\),
\[
    \sum_{q\text{ in bin}} F(q)\le 2^{C+1}(1+z)^{2r-1},
    \qquad F(q)=\sum_{0<h<q,\ (h,q)=1}|\Phi(h/q)|.
\]
The largest frequency can vary with the bin and the product of phases.

## Counting actual primes

Ignore potential divisors through \(Y=2^H\) for the upper sieve.
Use the Selberg square through \(Z=2^J\) supported on squarefree
integers with all primes above Y. Every modulus used is coprime to
the slope of N. The [divisibility-error calculation](grid_parallel_pelldiskmiddenserectodds.md#turning-the-error-bound-into-an-actual-prime-fraction)
then bounds the entire error by
\[
 (1+\log Z)^3
 \sum_{Y<q\le Z^2,\ q\ \mathrm{odd}}
                    \frac{3^{\omega(q)}}q F(q).
\]
Here \(\omega\) counts distinct primes. Indeed Fourier inversion
costs \(\sum_{q\mid m,q>1} F(q)/m\) at modulus m. When m is the
least common multiple of two squarefree indices, each prime of q
can be assigned to their gcd or one of the two coprime quotients.
After removing q, three harmonic sums remain.

Use \(3^{\omega(q)}\le2^{130}q^{1/4}\) since only primes below
81 could cost more than their fourth root. Put
\(c(r)=2\log_2(1+2^{-\lfloor M_0/(2r)\rfloor/(6W)})\).
In a bin the log-base-two contribution before the harmonic factor
is at most \(C+132-(3/4-c(r))r\). Split at \(r_0=600000/W\).
For the lower range use \(c(r_0)\) and \(r\ge H\).
For the upper range use \(c(2J)\) and \(r\ge r_0\).
Both rates are below \(3/4\). The table includes
\(\log_2(2J(1+\log Z)^3)\) in each estimate, allowing all bins
at the larger bound.

| W | g | C | H | J | Upper log₂ error, low bins | Upper log₂ error, high bins |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 64 | 3,392 | 5,000 | 2,750,000 | −140 | −60,077 |
| 1 | 1,024 | 38,912 | 52,500 | 2,750,000 | −245 | −24,557 |
| 8 | 16 | 1,216 | 2,048 | 343,750 | −115 | −6,539 |
| 16 | 8 | 672 | 1,344 | 171,875 | −135 | −3,107 |

The remaining main term is \(1/G\), with \(G=\sum 1/\varphi(d)\)
on the Selberg support. The harmonic sum through Z is at most
\(G\prod_{p\le Y}(1-1/p)^{-1}\). Split each integer into its parts
supported on primes below or above the cutoff, then group the large
part by its squarefree support. For support d the unrestricted sum
of reciprocals of those powers is \(1/\varphi(d)\). Every candidate
exceeds Z. Its prime fraction among the accepted labels is at most
\[
 \frac{e^\gamma(\log Y+0.2/\log Y)}{\log Z}+2^{-100}.
\]
The replay checked the inequalities with 160-bit interval arithmetic.
[Selberg weights and square identity](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes) ·
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectselect.py
~~~
