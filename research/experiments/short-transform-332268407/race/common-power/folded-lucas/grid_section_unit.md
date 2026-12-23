# A shared binary stream for the first prime-grid coefficient

The [first read](grid_joint_diagonals.md) is exactly the parity of a
single stream of tests for a square gcd. Replacing the square test by
equality to one gives the parity of the actual prime count, encoded by
the product of the [unit signs](proth_unit.md). The two questions can
give different answers.

The common length permits a factor-free synchronization. At the binary
split induced by the spacing of these inputs, the synchronized raw
stream has **full rank \(2^{332192805}\)**. A separate recurrence
bound below applies to a shorter scan after removing smooth contributions.
Both bounds concern intermediate streams. Direct evaluation of the
final parity remains open. [Checks](grid_section_unit.py)

## Two selectors

Take \(n=17\bmod24\), \(T_n=(n+1)/6\), and write
\[
 U_n(j)=[\gcd(j,n)=1],\qquad H_n(j)=[\gcd(j,n)\text{ is a square}].
\]
For \(0\le t<T_n\), the substitution \(6x-n=6t+1\) runs through
\(n/6<x<n/3\) and preserves the gcd with \(n\). Hence
\[
 \bigoplus_{t<T_n} U_n(6t+1)=[n\text{ is a prime power}],\qquad
 \bigoplus_{t<T_n} H_n(6t+1)=\tau(n)/2\bmod2 .
\]
The first equality is the unit-sign theorem. For the second, the
square test is the parity of the number of common divisors. For each
\(d\mid n\), put \(v=n/d\). The number of \(6t+1<n\) divisible
by \(d\) is \((v+1)/6\) for \(d=1\bmod6\) and \((v-1)/6\) for
\(d=5\bmod6\). The contributions at \(d,v\) sum to \((d+v)/6\),
odd since \(d,v\) agree modulo four. All divisor pairs are distinct
since \(n=2\bmod3\).

Equivalently, partitioning the interval by \(\gcd(x,n)=d^2\) gives
\[
  \tau(n)/2\bmod2=\bigoplus_{d^2\mid n} [n/d^2\text{ is a prime power}].
\]
For example \(425=5^2\cdot17\) contributes one to the raw question and
zero to the unit question.

## Synchronizing all labels

Write \(B=2^{332192806}\), \(N_u=1+B(3u+1)\) on the 254,672 labels.
A prime power in this family must be prime. Its exponent would be
odd, forcing its base to be one modulo \(B\), too large to occur
twice. Thus the product of the signs equals
\((-1)^{\#\{u:N_u\text{ prime}\}}\).

Let \(P=\prod_u N_u\), or take their least common multiple. Use the
least positive \(T=6^{-1}\bmod P\). Then \(T=T_{N_u}\bmod N_u\)
for every label. The stream \(H_n(6t+1)\) repeats after \(n\) steps
with even weight, since the total of the common-divisor counts over
one period is \(\sum_{d\mid n}n/d\), even for these odd nonsquares.
The unit stream also has even weight \(\varphi(n)\). Consequently
\[
 \bigoplus_{t<T} G(t)=\bigoplus_u \tau(N_u)/2\bmod2,\qquad
 G(t)=\bigoplus_u H_{N_u}(6t+1).
\]
Replacing every \(H\) by \(U\) gives the prime-count parity with the
same endpoint. Constructing the product or stepping to this length
would be expensive. The replay uses the length only on small controls.

## Exact recurrence and binary cuts

Over the algebraic closure of the binary field, the sum of \(\zeta^j\)
over all \(d\)-th roots of unity for odd \(d\) equals \([d\mid j]\).
A root of exact order \(e\mid n\) thus occurs \(\tau(n/e)\) times in
\(H_n(j)=\bigoplus_{d\mid n}[d\mid j]\). Its coefficient is one
exactly when \(n/e\) is a square. For \(U_n\) the sum runs over
squarefree divisors only, leaving exactly order \(\operatorname{rad}n\).
Substituting \(6t+1\) permutes frequencies within each order and gives
nonzero weights.

The [divisor checks](grid_joint_witness.md) ensure that the part of
each modulus supported on primes through \(2^{34}\) is square. At
least one larger prime has odd exponent. Such a prime divides a
single modulus, since otherwise it divides a nonzero label difference
below \(2^{34}\). Every surviving order at that modulus retains this
prime. The orders are therefore disjoint across labels.

The minimal recurrence polynomial for \(G\) is precisely
\[
   \prod_u\prod_{d^2\mid N_u} \Phi_{N_u/d^2}(X)\pmod2 .
\]
For the unit stream use one factor \(\Phi_{\operatorname{rad}N_u}\)
per label. Distinct nonzero frequencies are independent by the
Vandermonde determinant, so every annihilator must vanish at each.
Any separate shifts or steps coprime to the respective moduli preserve
these orders. Summing successive blocks of a power-of-two length
also preserves all frequencies, since the geometric sum is nonzero
at every nontrivial odd-order root and the block stride is invertible.

Let \(D\) be the degree. In the finite table \(G(a+2^j b)\),
\(0\le a<2^j,\ 0\le b<D\), the rank is \(\min(2^j,D)\). Factor
this table into a Vandermonde matrix on the frequencies, a nonsingular
diagonal weight matrix and a square Vandermonde on the frequencies
raised to \(2^j\). Extending the field preserves rank. The same proof
at stride one gives a nonsingular \(D\)-square Hankel matrix.
These tables fit inside the synchronized interval for \(j=332192805\).
Indeed \(T\ge P/6\), the 232,138 ordinary moduli are pairwise coprime,
and \(P>B^{232138}\), while \(D\le\sum N_u<2^{43}B\).

For the raw stream, the primitive \(N_u\)-th roots alone give
\(D\ge\sum_u\varphi(N_u)\). Every ordinary modulus has at most
\(r=\lfloor(332192806+25)/34\rfloor\) distinct prime factors,
each above \(Z=2^{34}\). The replay finds
\(\sum_{\rm ordinary}(3u+1)=2,433,187,278,004\). Thus
\[
  D > (1-r/Z) B \sum_{\rm ordinary}(3u+1)
    > 2,431,803,498,141\,B .
\]
For the unit stream each ordinary modulus is prime or has at least
two distinct primes above \(Z\), giving \(D\ge232138 Z^2>2^{85}\).
At the natural split \(2^j=B/2=T_{N_{u+1}}-T_{N_u}\) the raw rank
is full and the unit rank exceeds \(2^{85}\). A linear product of
digit matrices in either end-to-end order must have at least that
many coordinates at the cut to represent the corresponding table.

## A bound without extending the intervals

Let \(S_u\) be the full smooth part of \(N_u\) through \(Z\). Consider
the residual stream, with the original per-label endpoints,
\[
 A(t)=\bigoplus_{u:\ t<T_{N_u}}\bigl(H_{N_u}(6t+1)+H_{S_u}(6t+1)\bigr).
\]
When the \(S_u\) are given, each smooth contribution is simple to
restore. The count at divisor \(d\) above is odd for \(d=\pm1\bmod12\).
Since \(S_u\) is square, \(d\) and \(S_u/d\) agree modulo 12, so only
the central divisor \(\sqrt{S_u}\) contributes that test.

For \(6t+1\le Z\) the residual vanishes. It must become nonzero
before even the first endpoint. Let \(q\) be the smallest prime
above \(Z\) dividing any of the moduli. Label 19,433 is present,
and direct modular powering gives \(751^2\mid N_{19433}\), hence
\(q\le N_{19433}/751^2\). At every label one of 5, 11 and 17 is
coprime to the modulus, verified by modular arithmetic. If \(q=5\bmod6\)
choose such a multiplier \(c\) at the unique label carrying \(q\).
Otherwise use \(c=1\). Then
\[
   cq=1\bmod6,\qquad cq\le 17N_{19433}/751^2<N_2=\min_u N_u.
\]
At this argument exactly one summand changes, since \(q\) occurs
once in \(cq\) and it is the only prime above \(Z\) in that argument.

There are at least **2,863,311,531 initial zeros** followed eventually
by a one. A homogeneous fixed linear recurrence of order at most
this many, applied from the beginning of the stream, would force all
later bits to vanish. This bound uses the smooth-subtracted stream
and a fixed transition per step. It leaves direct aggregate algorithms
and position-dependent recurrences open.

## Replay

Across 416 moduli below 10,000 the selectors agreed with independent
divisor-pair and prime-power counts. They differed from each other on
21 inputs. For 40 joint streams, direct synchronized XOR, binary
Berlekamp–Massey and finite cut elimination agreed with the formulas.
The tests include overlapping orders on 17 and \(833=17\cdot7^2\),
with equal orders canceled before comparison. The largest degree
was 1,096. Another 1,456 reduced groups checked the first residual
event and the finite recurrence bound on the shorter intervals.

The low-priority run used one CPU thread and 0.856 CPU seconds
excluding subprocesses. The actual-label checks reuse archived
divisors and modular powers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --python 3.12 --with python-flint==0.9.0 --with numpy==2.5.5 python -B -u grid_section_unit.py
~~~
