# A shifted low-conductor projection of the Gaussian scan

For the [Gaussian scan](proth_cm58wraplogscan.md), average the
characters from a smaller dyadic conductor after multiplying all
of them by a fixed high-order character. The smaller Fourier
transform is exact for this average. The unwanted terms still
have unit magnitude at each individual character phase.

Write \(M=332192807,\ Q=2^M,\ D=3Q,\ a=1+2Q,\ P=3\cdot2^t\).
The following errors concern the required **scaled complex
frequencies**, whose tolerance in the scan is \(2^{-100}\).

* Starting from just the integers below P, every \(1\le t<M\)
  and every fixed shift has error greater than 1/8 at some
  frequency from 0 through 2,304.
* Folding the full input below D instead, the same conclusion
  holds for \(1\le t\le513\) and \(M-3\le t<M\).
  For the first 513 levels the lower bound is in fact greater
  than \(0.94(D/2^{525})^2\).

At reduced exponent nine the [replay](proth_cm58wraplogcoset.py)
tried 74 different shifts across three conductors. None recovered
the correct index seven, even when paired with its conjugate.
At exponent seven several estimates returned the correct index
despite large frequency errors. The bounds leave open direct
estimation of the final scan or cancellation across several shifts.

## Which terms survive a coset average?

Put \(s_h=2+2\pi i h/L,\ L=56\).
For \(X=P\) or D let \(A_X=\sum_{d<X,(d,6)=1}[d]\), with the
formal product \([u][v]=[uv]\), and let \(b_X(n)=[n]\log A_X\).
Let \(\eta\) be any character modulo D and let \(\chi\) range
over all characters modulo P. The proposed reading is
\[
 F_h^{X,t,\eta}=\frac{D^{s_h}}{\varphi(P)}
 \sum_\chi\overline{(\eta\chi)(a)}
 \log\left(\sum_{d<X,(d,6)=1}(\eta\chi)(d)d^{-s_h}\right)
 =\sum_{n=a\bmod P} b_X(n)\eta(n/a)(D/n)^{s_h}.
\]
Here \(n/a\) uses the modular inverse of a. The Euler expansion
converges absolutely because the starting norm away from one is
below 0.1. Character orthogonality gives the second equality.
The desired reading \(F_h\) uses \(b_D\) at \(n=a\bmod D\).
Any common correction subsequently applied to both readings
leaves their discrepancy unchanged.

There are \(K=D/P\) cosets. For \(t\ge2\), let \(N=Q/4\)
and \(J=2^{t-2}=N/K\). In the cyclic exponent of 5, the
chosen character indices have the form \(k+Kj,\ 0\le j<J\).
Using the negative Fourier sign, the data for this axis are
\[
 \widetilde v_b=\sum_{\ell=0}^{K-1}
             v_{b+\ell J}e^{-2\pi i k(b+\ell J)/N}.
\]
A length-J transform returns precisely the selected frequencies.
The sign channels modulo three and four are retained. This saves
a factor K in the number of logarithms and reduces the transform
length by K. Literal folding of the full table still reads
\(\varphi(D)\) input entries. At zero shift each folded input
sum admits a difference of Hurwitz zeta values over one progression.

## A certificate using only the frequencies already requested

Set \(H=2304\). For a positive log separation \(\delta<L/2\)
define
\[
 W(x)=e^{-\pi i Hx/L}
 \frac{T_H(\rho\cos(\pi x/L))}{T_H(\rho)},\qquad
 \rho=\sec(\pi\delta/L).
\]
The [Chebyshev expansion](proth_cm58wraplogflow.md) gives
\(W(x)=\sum_{h=0}^H w_h e^{-2\pi i hx/L}\) with nonnegative
weights summing to one. Indeed the frequencies of the numerator
before translation run from \(-H\) to H by twos, with
nonnegative coefficients from the derivatives at \(\rho=1\).
Thus \(|W|\le1\), and for \(\delta\le |x|\le L-\delta\)
we have \(|W(x)|\le2e^{-\pi H\delta/L}\).

Choose a witness p in the coarse residue but outside the target.
Write \(E_h=F_h^{X,t,\eta}-F_h\). In
\[
              \sum_{h=0}^H w_h (p/D)^{s_h} E_h
\]
the witness has value \(b_X(p)\eta(p/a)\). Every other term
has acquired the factor
\((p/n)^2 W(\log(n/p))\). If the sum of their absolute values
is bounded by B, then
\[
          \max_{h\le H}|E_h|
          \ \ge\ (D/p)^2(|b_X(p)|-B).
\]
The filter is only a proof device. Any fixed convex mixture of
cosets satisfies the same bound after replacing \(|b_X(p)|\)
by \(|b_X(p)|\) times the magnitude of the average phase at p.

## Signed witnesses for every shortened conductor

Write \(n_i=1+(r_t+3i)2^t\), with \(r_t=1+(t\bmod2)\).
These are exactly the positive integers congruent to a modulo P.
For \(t\ge2\) choose \(1\le i\le8\) such that \(n_i\) has
a proper factor in \(\{5,7,11\}\) exceeding i and no divisor
from 2 through i. Such a choice exists for every t. The replay
checks all 60 residue classes, sufficient because the only
possible smaller prime divisors are 5 and 7 and the powers of
two modulo 5, 7 and 11 have periods dividing 60. It checks
the small sizes separately as well.

Here \(p=n_i<9P<P^2\), so the [short-cofactor formula](proth_cm58wraplogscan.md)
gives \(b_P(p)=[p]\log A-\sum_{d\mid p,d\le i}\mu(d)=-1\).
Indeed p is composite and any proper prime power would have
odd exponent and base one modulo \(2^t\), making its cube
too large. For \(t=1\) use the prime \(p=5<P\) with coefficient
one. When \(M-t\ge4\), all these witnesses are below a.
For the final three levels use the following explicit choices.

| Bits omitted \(M-t\) | Short input i, factor | Full input i, factor |
|---:|---:|---:|
| 1 | 4, 17 | 4, 17 |
| 2 | 1, 13 | 7, 11 |
| 3 | 1, 5 | 8, 401 |

Each entry lies outside the target residue modulo D. For the
full input the indicated p exceeds D, and there is no nontrivial
divisor through \(\lfloor p/D\rfloor\le i\), so \(b_D(p)=-1\)
also. In both columns \(p/D<12/5\).

For the leakage estimate let \(v=3/2,\ \alpha=\zeta(v)
(1-2^{-v})(1-3^{-v})\). Both X choices satisfy
\[
        \sum_{n=a\bmod P}|b_X(n)|(P/n)^v <16 .
\]
For \(P\ge12\), write \(U=A-A_X\) for the omitted terms
of the complete series. Use the expansion
\(\log A_X=\log A-\sum_{j\ge1}(UA^{-1})^j/j\).
The absolute Dirichlet norm of U at v is bounded by
\(V=(P-6)^{1-v}/(3(v-1))\) by integration on two progressions.
Fixing all but one U factor requires that last factor to be
in a single unit residue modulo P and above P. Thus the sum
is at most
\[
 3^v+\zeta(v)\left(1+\frac{\alpha}{1-\alpha V}\right)
 <13.475
\]
as in the [projected tail estimate](proth_cm58wraplogflow.md).
At \(P=6\) use the global absolute norm
\(-\log(2-\alpha)<1/2\), times \(6^v\).

Distinct coarse candidates are P apart. Since \(p<9P\),
their log separation from p exceeds
\(\log(10/9)>1/10\). No lower candidate lies as far away as
the first periodic image, since \(n>P/3\).
With \(\delta=1/10\) apply the filter up to \(n=pe^{L-\delta}\)
and use the extra half power of decay thereafter. The total
in both series outside the witness is bounded by
\[
 32\left(81\sqrt3\cdot2e^{-\pi H\delta/L}
           +27e^{-(L-\delta)/2}\right)<0.023 .
\]
This proves the 1/8 error claim with room to spare.

## Low-order cosets of the full input

For each \(1\le t\le513\), the replay enumerates primes in
the coarse class through a suitable consecutive pair. Use
p for the first member of that pair, q for the next prime
and c for the preceding prime if present. Set
\[
 \delta=\min(1/2,\log(q/p),\log(p/c)),
 \qquad S=p/P+\sum_{p'<p}(p/p')^2 ,
\]
omitting the c term when absent. The sum includes only the
earlier primes in the coarse class. The replay selects p
when \(2S e^{-\pi H\delta/L}<1/20\).
Across all levels the largest final multiplier was 2,786,
the witness was among the first seven primes, the minimum
separation was 0.0531 or greater, and the largest bound was
0.04555 or less. The search used exact base-three Proth tests
on eligible inputs, small divisor checks and FLINT. For
\(t\le32\) FLINT also checked the whole selected prime prefix.

The next prime is below \((1+2^t)^3\), excluding proper powers
up to q by the same odd-power argument. Below \(D/2\) all
coarse coefficients are the ordinary prime-power terms and
the target series is empty. For terms above p in the class,
even summing every position gives
\(\sum_{j\ge1}(p/(p+jP))^2\le p/P\) by integration.
This proves the S bound inside the filter interval. Terms
past \(pe^{L-\delta}\) but below \(D/2\) contribute at most
\(e^{-111}+1000e^{-55.5}<2^{-69}\) by the same integral,
since \(p/P<1000\).
For \(n\ge D/2\), the global norm at \(3/2\) used above gives
an aggregate bound \(p^2\sqrt{2/D}<2^{-500}\) for both
series together, since \(p<2^{525}\).
Hence the isolated witness has leakage below 0.06 independently
of the shift.

## Reduced scans

The trial supplied each coset's nonnegative frequencies to
the original width \(1/21\) readout. A second trial averaged
the two cosets of opposite phase before the readout. The
paired counts below use the same list of starting shifts,
including repetitions of the same pair in opposite order.

| m | t | Input | Shifts | Smallest maximum scaled error | Correct single | Correct paired |
|---:|---:|---|---:|---:|---:|---:|
| 7 | 3 | Full | 16 | 630.43 | 8 | 14 |
| 7 | 3 | Short | 16 | 554.31 | 9 | 11 |
| 9 | 3 | Full | 64 | 10,037.70 | 0 | 0 |
| 9 | 3 | Short | 64 | 8,854.95 | 0 | 0 |
| 9 | 6 | Full | 8 | 54.29 | 0 | 0 |
| 9 | 6 | Short | 8 | 4.88 | 0 | 0 |
| 9 | 8 | Full | 2 | 36.62 | 0 | 0 |
| 9 | 8 | Short | 2 | 38.77 | 0 | 0 |

The target indices were zero and seven respectively. Averaging
all full-input cosets recovered each target. Separately folding
one selected shift before the transform agreed with computing
it from the complete transform within \(1.97\cdot10^{-10}\).

The replay used 0.9326 internal CPU seconds, 1.23 elapsed
seconds and 71,778,304 peak resident bytes on one low-priority
CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogcoset.py
~~~
