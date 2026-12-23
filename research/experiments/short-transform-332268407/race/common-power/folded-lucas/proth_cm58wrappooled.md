# Recovering twelve prime indices with a shared modular power

The [weighted count](proth_cm58wrapgate.md) can be computed from
three sums over a product of unfactored labels. The calculation
uses a short modular power at each label, one shared chain of
\(M-1\) squarings and a GCD. It works with repeated prime factors
and overlaps between different labels. On the 20-label control it
recovered all twelve prime indices in **3.188 CPU ms**. Separate
base-three Proth tests took **0.428 CPU ms**. The width of the
shared power dominates the prize-scale cost. [Replay](proth_cm58wrappooled.py)

## A quotient protected against shared factors

Take any nonempty set of distinct indices from the quadratic list.
Use odd \(M\ge3\), \(s_i=3073+6i\), \(k_i=29s_i^2<2^M\) and
\(n_i=1+k_i2^M\). Thus every label is 17 modulo 24. Define
\[
 H=\prod_i n_i,\qquad F_i=H/n_i,\qquad D=\sum_i F_i,\qquad
 G=\prod_{i:\ n_i\ {\rm prime}} n_i .
\]
For \(0\le j\le M-1\) leave \(j\) squarings for the shared step.
With \(\ell=2^j\) form
\[
 a_i=3^{k_i2^{M-1-j}}\bmod n_i,\qquad U_j=\sum_i a_iF_i .
\]
For every \(j\ge1\),
\[
 \boxed{G=\frac{\gcd(H,U_j^\ell+D^\ell)}{\gcd(H,D^\ell)}} .
\]
At \(j=1\) this uses quarter powers and two squares. At \(j=M-1\)
all the initial exponents are just \(k_i\). The linear case uses
\[
 G=\frac{\gcd(H,D(U_0+D))}{\gcd(H,D^2)} .
\]

For a prime \(p\mid n_i\), the condition \(a_i^\ell=-1\bmod p\)
forces the order of three to have two-part \(2^M\). Hence
\(p\equiv1\bmod2^M\). The cofactor \(n_i/p\) is also one modulo
\(2^M\), and \(n_i<2^{2M}\) forces \(n_i=p\). Conversely, at a
prime label \((3/n_i)=-1\), so Euler's criterion gives the condition.
The same cofactor argument makes every prime label private to its
own index.

Fix \(p\mid H\), \(E=\nu_p(H)\), \(b=\max_i\nu_p(n_i)\) and
\(c=E-b\). Every \(F_i\) is divisible by \(p^c\). When \(2c\ge E\),
both GCDs in either formula include the entire \(p^E\). When
\(2c<E\), exactly one index attains \(b\). Then \(D/p^c\) is a
unit modulo \(p\), and \(U_j/p^c\) is \(a_iD/p^c\bmod p\) for
that index. For a proper factor, the numerator and denominator
GCDs have equal valuation \(\min(E,\ell c)\) in the power formula
and \(2c\) in the linear formula. For a prime label \(E=1,c=0\),
only the numerator GCD gets \(p\). This proves the two identities.

### Why the extra linear factor matters

At \(M=395\) take indices 46 and 194. Both labels have valuation one
at 37. The two values of \(n_i/37\bmod37\) are 11 and 26, giving
\(37^2\mid D\). Their Euler powers \(a_i\bmod37\) at \(j=0\) are
16 and 9. Consequently
\[
  (U_0+D)/37\equiv(16+1)26+(9+1)11\equiv34\bmod37 .
\]
The bare ratio \(\gcd(H,U_0+D)/\gcd(H,D)\) has valuation \(-1\)
at 37. Multiplication by \(D\) and division by the GCD with \(D^2\)
restore the correct answer one.

## One shared chain and the weighted readout

A prime divides both \(D\) and \(H\) exactly when it divides at
least two labels. Indeed a private prime leaves just one nonzero
term in \(D\bmod p\). Put
\[
 b_* = 1+\max_i\operatorname{bitlength}(n_i),\quad
 C=\gcd(H,D^{b_*}),\quad J=H/C .
\]
At a shared prime \(\nu_p(D)\ge c\ge1\), so \(b_*c\ge c+b=E\).
Thus \(C\) takes every shared prime power in full. With \(D\)
invertible modulo \(J\), use
\[
 R=U_{M-1}D^{-1}\bmod J,\qquad G=\gcd(J,1+R^{2^{M-1}}).
\]
Each remaining prime sees exactly its own short power in \(R\).
The order argument proves this version as well. Take \(G=1\) if
\(J=1\). Compared with the [common exponent](proth_cm58wraplcm.md),
this construction permits distinct odd exponents without building
their LCM.

For any nonnegative integer weights with \(\sum_i w_i<2^M\), form
\(V=\sum_i w_iF_i\). The four quantities \(H,D,U_{M-1},V\)
accumulate together. Appending a label \(n\) replaces \(H\) by
\(nH\), and each numerator \(T\) by \(nT+cH\) with its new
coefficient \(c=1,a_i,w_i\), using the old product on the right.

For \(G>1\), take the least nonnegative residue
\[
 Z=\big[V(H/G)^{-1}\big]_G
   =\sum_{i:\ n_i\ {\rm prime}} w_i G/n_i,\qquad
 Z\bmod 2^M=\sum_{i:\ n_i\ {\rm prime}} w_i .
\]
Indeed the prime labels are private, so the inverse exists and
the composite terms vanish modulo \(G\). The displayed sum for
\(Z\) is below \(G\) since \(\sum_i w_i/n_i<1\). Each \(G/n_i\)
in it is one modulo \(2^M\). Use zero for an empty prime set.
The readout uses only the integer GCD and modular arithmetic.

The [same weights and Newton decoder](proth_cm58wrapgate.py) use
a low 24-bit count and twelve 30-bit sums of powers of the index
modulo 67,108,879. Every weight is below \(2^{384}\).
For fewer than \(2^{24}\) labels, \(M\ge408\) suffices. At
\(M=395\) the smaller control sets also meet the bound. Up to
twelve primes the power sums determine all indices, and above
twelve the count still decodes. Prize submissions require direct
primality proofs.

## Reduced benchmarks

All three quotient choices \(j=0,1,M-1\), the single-chain GCD,
the weighted readout and ordinary Proth tests agreed with FLINT
primality checks. The timed pooled path includes the short powers,
accumulation, removal of shared factors, shared power, GCD, readout
and decoding. The direct path selects indices by separate base-three
Proth tests. Each entry is the median of five CPU timings on the
same prebuilt labels. Quotient cross-checks and FLINT reference
checks ran outside those timings.

| \(M\) | Input indices | Labels | Bits in \(J\) | Primes | Pooled ms | Direct ms |
|---:|---|---:|---:|---:|---:|---:|
| 395 | 9, 46, 34345 | 3 | 1,256 | 0 | 0.120 | 0.061 |
| 395 | Add 83 to previous | 4 | 1,674 | 0 | 0.201 | 0.082 |
| 395 | Gate control | 20 | 8,750 | 12 | 3.188 | 0.428 |
| 395 | Gate control plus the four above | 24 | 10,424 | 12 | 4.126 | 0.517 |
| 395 | Add 2027 to previous | 25 | 10,852 | 13 | 4.362 | 0.529 |
| 431 | 0 through 31 | 32 | 14,658 | 2 | 7.973 | 0.743 |
| 511 | 0 through 63 | 64 | 34,366 | 2 | 30.078 | 2.227 |

At 37 the first two sets exercise a dominant valuation of three
against totals five and six. Both 12-hit runs recovered indices
54, 69, 353, 483, 770, 851, 910, 1120, 1164, 1253, 1844 and 1971.
The two intervals returned 19 and 24, then 11 and 16.

At \(M=332192807\) the [11,275,849 survivors](proth_cm58wrappartition.md)
are pairwise coprime, so \(J=H\). Since every label exceeds
\(2^{M+28}\), dense storage of one full-width residue exceeds
468 decimal TB. Writing that many bytes once per shared square
at 320 GB/s would take over 15,412 years, even granting free
arithmetic and reads. This estimate concerns a full-width
implementation. The reduced measurements establish the readout
and show a higher cost than direct testing in these samples.

The replay used 0.422 internal CPU seconds on one low-priority
thread, 0.71 seconds elapsed and 58,408,960 peak resident bytes.
Exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrappooled.py
~~~
