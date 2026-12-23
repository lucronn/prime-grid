# Limits of adaptive binary predictions after sieving

In two grids of 100,000,001-digit candidates, suppose that after a free
divisibility screen we make up to 16,384 adaptive binary parity queries
per input and rank candidates arbitrarily from the results. Even with
unlimited independent inputs, the following bounds hold. Rates and
percentages are rounded upward. The test counts are necessary for a 50%
chance under this model. [Interval checks and reduced experiments](grid_scan_walsh.py)

| Grid | Probability per pick | Chance in 14 picks | Necessary tests |
|---|---:|---:|---:|
| Proth | 0.000003896326 | 0.00545472% | 177,898 |
| Certified step | 0.000002927964 | 0.00409908% | 236,734 |

The 14 picks are a budget for comparison. Computing the screen and
testing these numbers would each have their own cost. These bounds
do not cover the Mersenne family, unrestricted models that can read the
whole word, or multiple nonlinear screening reports about a shared input.

## Inputs and observations

Put \(X=2^{332192810}\). Each input is an independent uniform B-bit
integer u with \(n=A+Cu\) odd in \((X,2X]\).

* For Proth take \(B=166096403\) and
  \(n=1+2^{166096406}(2^{166096404}+1+2u)\).
  The B bits are variable bits of n. Proth's theorem gives the final
  proof. For instance when \(n=17\bmod24\), a prime passes
  \(3^{(n-1)/2}=-1\bmod n\) and a pass proves primality.
* For a certified step q use any product of 216,697 distinct proven
  512-bit primes. Write \(h_0\) for the smallest even h with
  \(1+qh>X\). Put \(B=\lfloor\log_2(X/(2q))\rfloor\ge221243945\) and
  \(n=1+q(h_0+2u)\). The queries refer to the bits of u.
  Here \(q^3>2^{332192854}\), so the order and discriminant
  certificate applies. [Proof](grid_circle_certified.md)

Grant the full residue of n modulo the 989-bit product K of odd primes
through 719 and whether n survives division by every prime through
\(Z=2^{84}\). Every prime candidate passes. Reveal any parity of any
subset of u's bits, adaptively. For an affine form over binary bits the
query also determines its value. In an XOR/AND circuit we can freeze
one affine input of each AND in topological order with one query,
leaving the output affine. Charge the remaining linear output rank
as well. Arbitrary postprocessing of revealed data is free.

Fix the coins and every other candidate word, allowing cross-word
parities. A transcript selecting an untested index cuts its word down
to an affine binary space of codimension at most 16,384, a particular
unit residue and its survival bit. The rank budget includes information
from all earlier queries involving that word. Test outcomes on other
indices are fixed. The bound below is uniform on each such leaf, so it
holds after mixing over transcripts and other words. Iterated
conditioning bounds the chance of at least one success in t fresh index
tests by \(1-(1-r)^t\) for the stated per-pick cap r. Reusing the same
random word under many maps could expose additional information.

## Two joint probabilities

Take \(D=2^b\) with \(b=38400000\) for Proth and \(51100000\) for the
certified step. In formulas put \(q=1\) for Proth. Work on any affine
leaf before conditioning on the residue or sieve bit. Fix a unit class
\(r_0\bmod K\), and let \(M(x)=\prod_{p\le x}(1-1/p)^{-1}\).
Each of the two expansions below differs from its uniform-residue
main term by less than \(\epsilon=2^{-1300}\), proved below.

For the prime numerator use the Selberg square with odd squarefree
indices \(d\le D\) coprime to Kq and one forbidden class per prime.
Weights have absolute value at most one. The main term for the square
times the class indicator is \(1/(KG)\), with
\(G=\sum_d1/\varphi(d)\). Group the harmonic sum through D coprime to
\(2Kq\) by radical d. Each group's full infinite sum is
\(1/\varphi(d)\). Removing multiples of each successive prime p from
the harmonic sum costs at most a fraction \(1/p\), so
\(G\ge\log D\cdot\varphi(2Kq)/(2Kq)\). Every prime label exceeds D.
Consequently
\[
 \Pr(n\text{ prime},\,n\equiv r_0\bmod K)
 \le \frac{2q/\varphi(q)}{\varphi(K)\log D}+\epsilon .
\]
[Square and weight identities](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)

For the denominator apply the lower Bonferroni truncation through
127 primes to exclusions at \(719<p\le Z\). In the ideal independent
residue calculation the next elementary symmetric sum is at most
\(4^{128}/128!\) since \(\sum_{3\le p\le Z}1/p<\log(M(Z)/2)<4\).
All q factors exceed Z. Thus
\[
 \Pr(n\text{ survives},\,n\equiv r_0\bmod K)
 \ge \frac{2}{\varphi(K)M(Z)}-\frac{4^{128}}{K\,128!}-\epsilon .
\]
Divide the bounds using \(q/\varphi(q)<1+2^{-492}\) and
\(M(x)<e^\gamma\log x(1+0.2/\log^2 x)\) for \(x\ge2973\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## Uniform error on every affine leaf

After collecting the square by \(\ell=[d,e]\), the magnitude of each
coefficient is at most \(3^{\omega(\ell)}\). For each prime there
are three choices of membership in d, e or both. The Bonferroni
coefficients obey the same bound with \(\ell\le Z^{127}<D^2\).
The joint event \(\ell\mid n,\ n\equiv r_0\bmod K\) is one residue in
u modulo \(K\ell\) since \(C\) is invertible there. Expand that class
by finite Fourier inversion. For a reduced nonzero frequency \(a/g\)
we must have \(g\mid K\ell\). Summing the absolute coefficients
\(3^{\omega(\ell)}/(K\ell)\) over such terms gives at most
\[
 M(D^2)^3\frac{3^{\omega(g)}}g .
\]
Indeed \(g/(g,K)\mid\ell\), and the remaining factors cost at most
\(\prod_{p\le D^2}(1+3/p)\le M(D^2)^3<2^{81}\).
The zero frequency gives the uniform main term.

The normalized indicator of an affine leaf is a sum of at most
\(2^{16384}\) signed binary characters, from expanding its independent
equations. For each fixed mask w the normalized response at x equals
\[
 F_w(x)=\prod_{j=0}^{B-1}(1+(-1)^{w_j}\exp(2\pi i 2^j x))/2.
\]
Keep that same mask across the sum over frequencies.

Group all odd denominators by \(2^{k-1}<g<2^k\), where
\(2\le k\le 2b+1024\). The distinct reduced fractions in the group
are separated on the circle by more than \(2^{-2k}\). Multiplication
by a power of two permutes this group. Use two consecutive blocks
of \(m=\min(2k,\lfloor B/2\rfloor)\) bits. After the permutation
each block gives a polynomial P in \(\exp(2\pi i x)\) with \(2^m\)
coefficients of magnitude \(2^{-m}\). On a disjoint interval of length
\(2^{-2k}\) about each point, bound the central squared magnitude by
its average plus the integral of its absolute derivative. Summing and
using Parseval gives
\[
 \sum_x |P(x)|^2
 \le 2^{2k-m}+2\|P\|_2\|P'\|_2
 \le 2^{2k-m}+4\pi .
\]
By Cauchy–Schwarz the sum of absolute products of the two blocks
is at most \(14\cdot 2^{2k-m}\).

### When \(4k\le B\)

Each remaining full block of \(k+40\) bits has magnitude at most
\(2^{-0.6}\). Write \(d_j=\|2^ja/g\|\) for distance to the nearest integer.
The largest magnitude at bit \(j-1\) is \(\cos(\pi d_j/2)\).
Every k consecutive distances contain one at least \(1/4\), by
doubling from \(d_j\ge1/g>2^{-k}\).

Reserve four initial positions in the block. If any subsequent distance
reaches \(63/128\), its four predecessors are bounded below by
successive halvings. Their five factors have product at most
\(\prod_{i=1}^5\cos(63\pi/(128\cdot2^i))<0.647\).
Otherwise after reaching \(1/4\) the next distance is at least \(1/64\),
so another hit occurs within five steps. Six hits fit in the block
and give at most \(\cos(\pi/8)^6<0.622\). Both bounds are below
\(2^{-0.6}\).

The product over odd primes below 243 of \(3/p^{0.2}\) is below
\(2^{18}\), giving \(3^{\omega(g)}/g\le2^{18}g^{-0.8}\). By the floor
bound and arithmetic–geometric mean inequality,
\[
 0.8k+0.6\left\lfloor\frac{B-4k}{k+40}\right\rfloor
 \ge 2\sqrt{0.48B}-35 .
\]
Including the masks and fewer than \(2^{27}\) denominator groups, the
log base two of the total early error is bounded by
\(16384+81+27+4+18+0.8+35-2\sqrt{0.48B}<-1308\).

### When \(4k>B\)

Here \(k>41500000\). Writing \(v=\omega(g)\) gives
\(g\ge 2^v v!\ge(2v/e)^v\), hence \(v\le k/20\) since
\(k/(10e)>2^{20}\). Thus \(3^{\omega(g)}/g\le2^{1-0.92k}\).
Using the shorter blocks, the log base two of the total late error
is bounded by
\[
 16384+81+27+4+1+1.08(2b+1024)-\lfloor B/2\rfloor<-86598 .
\]
Together the errors are below \(2^{-1300}\) before conditioning on K.

## Cross-checks and interpretation

The replay verifies the numerical inequalities with 180-bit Arb
intervals. It checks 13,230 reduced fractions in seven groups, including
the shortened blocks. At 14 input bits per family it enumerates eight
adaptive leaves. Fourier inversion of 416 joint class probabilities
agreed with enumeration within \(1.1\cdot10^{-16}\). The two reduced
certificate rules agreed with FLINT on all 10,923 labels in the
specified class. There were 723 and 731 primes. These checks exercise
the finite calculations. The size-independent argument above supplies
the large-input guarantee.

For a fresh certified step satisfying the previous discrepancy
condition, the screened uniform rate lower bound also applies here.
Use endpoints \(1+q(h_0-2)\) and \(1+q(h_0-2)+2q\,2^B\). The interval
length exceeds \(X/2\), the endpoint sum is at most \(3X\), and the
prime numerator per proposal doubles because all h are even. For the
denominator the odd-prime survival main term doubles as well. For
example, the even Bonferroni truncation at 128 terms adds at most
\(4^{129}/129!\) plus a residue endpoint error at most
\(Z^{128}/2^B\). Both fit the previous relative slack. The per-pick
ceiling divided by this screened lower bound is below **6.51**.
This comparison uses the good-step condition. The absolute ceilings
in the table hold for every allowed fixed step.
[Discrepancy and probability calculation](grid_flat_transfer.md#prime-numerator)
