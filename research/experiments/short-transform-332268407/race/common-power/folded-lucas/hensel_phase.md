# Can a root computed in 29 precision doublings supply the phase?

On the [Riesel block](sieve.json), a modular square root by powering
uses almost 332 million squarings. There is a fast related operation.
Given the canonical square \(z=t^2\bmod n\), solve
\[
                  w+2w^2=z\bmod 2^b,\qquad b=332192839.
\]
This computes a square root of \(1+8z\) in the binary arithmetic since
\((1+4w)^2=1+8(w+2w^2)\). Its derivative \(1+4w\) is odd. Starting
with \(w=z\bmod 2\), one Newton step doubles precision. Updating the
reciprocal of the derivative alongside the root gives 29 steps at full
size. Each step includes multiple operations at increasing width.

The cheap root lost the signal. The [CPU replay](hensel_phase.py)
tested four additional primes and three composites with the same
[shifted comparison](shift_test.md) and [six-qubit probabilities](phase_screen.md).
The table gives the range on the four primes over every start and shift.

| Input to the sign | Pair pass | Six-qubit hit |
|---|---:|---:|
| Full root modulo the candidate | 95.312%–95.313% | 96.291%–96.292% |
| Binary root \(w\), two cosine signs | 49.995%–50.009% | 1.611%–1.669% |
| Parity of all bits of \(w\) | 49.994%–50.016% | 1.601%–1.686% |
| Two cosine signs on \(w^2\bmod n\) | 49.972%–50.004% | 1.608%–1.653% |
| Jacobi symbol of \(w+1\) with zero mapped to positive | 49.998%–50.002% | 1.615%–1.693% |

A bound below covers the middle three methods at prize size, even
when combining many such features. The Jacobi row is an empirical
test of a different operation. [Exact observations](hensel_phase.json)

## What one-way processing can retain

Let \(p=k2^m-1\) be a prime from the block, \(m=332192808\). Allow the
input to be \(z=A t^2+B\bmod p\) for arbitrary \(A\ne0,B\). Use bit
positions starting at zero. Set aside the \(j\) bits at positions
\(m-j,\ldots,m-1\), denoting their value by \(y\). Let \(x\) be the
rest of the word with those positions cleared. Both sides know the
modulus. One side sees \(x\) and sends a single message. The other side
uses that message and \(y\) to return the sign. Computation on each
side is unrestricted. The following message sizes all force the
**prime pair pass below 50.004%** and the **six-qubit hit below 1.600%**.

| Bits set aside \(j\) | Classical bits or qubits without prior entanglement | Qubits with prior entanglement |
|---:|---:|---:|
| 192 | 100,012,999 | 50,006,499 |
| 100,000 | 165,867,199 | 82,933,599 |

This is a restriction on the information flowing across the specified
split. For instance, a one-pass low-to-high reader may send its whole
working state and the 31 bits above the split for the final processing.
Allowing the second side to send the index back before the first side
does its computation changes the model. The index qubits of the
interference test and the qubits representing a summary of \(x\) have
different roles.

The six-qubit bound concerns clean sign phases realizable by these
functions. The pair calculation permits independently sampled sign
outputs, represented by their means. It also permits conditioning on a
fixed choice of public coins. Entangled joint measurements across
different calls would require a separate argument.

## Why the fast binary root fits

Put \(R=2^{m-j}\), \(Y=2^j\), \(z=x+Ry\) and \(h=b-m+j=j+31\).
Both splits have \(2^b\mid R^2\). Consider any integer polynomial
\(F(w,z)\) and a root \(w_0\) at \(z=x\) with odd \(F_w(w_0,x)\).
Fix the branch modulo two from \(x\). Taylor expansion with all
quadratic increments zero modulo \(2^b\) gives
\[
 w(x+Ry)=w_0+Rcy\bmod 2^b,\qquad
 c=-F_z(w_0,x)/F_w(w_0,x)\bmod 2^h.
\]
The odd derivative gives unique lifting on the chosen branch. For
\(F=w+2w^2-z\) there is only one branch. The same affine update holds
through addition, multiplication and inversion of odd words in this
binary ring, by the same vanishing of products of increments.

The low \(m-j\) output bits are fixed by \(x\). Sending the upper
\(h\) bits of \(w_0\) and \(h\) bits of \(c\) recovers every upper
output bit. For a full parity send one extra bit, the low parity.
At \(j=192\) this costs 447 bits per feature. Thus even an arbitrary
Boolean combination of **223,742 lifted parities** obeys the bound.
The signs of the first two cosines on \(w/2^b\) need only high bits
with a fixed convention at quarter turns. For the strict interval
convention used by the code, the extra bit can instead specify whether
the low part is zero.

Even reducing a quadratic expression in a lifted word modulo \(p\)
can fit. Write \(w=l+Ru\) with the low part \(l\) fixed by \(x\) and
the high part \(0\le u<2^h\) known after the two messages of \(h\)
bits. For a quadratic in \(w\), the two cosine signs are determined by
the fractional part of
\[
                         a_0+a_1 u+a_2u^2
\]
with \(a_i\in[0,1)\) obtained by reducing its three coefficients
modulo \(p\) and dividing by \(p\). For a given \(u\) there are six
boundaries per unit interval, at the quarter and odd eighth turns.
The expression lies in \([0,3\cdot2^{2h})\). For the at most \(Y\)
values of \(u\) from the fixed high intercept and slope, fewer than
\(H=2^{j+2h+5}\) planes in coefficient space specify all the boundaries.
No input hits one since \(p\) is odd. The number of regions of this
arrangement is at most \(\sum_{i=0}^3\binom Hi\le H^3\), by adjoining
the planes successively. The sender can specify the region in
\(3(j+2h+5)\) bits. This is an existence bound on message length.
The region enumeration itself can be very expensive.

In total this costs at most 2,375 bits per quadratic feature when
\(j=192\). Even **42,110** such features followed by any common
lookup on their results and \(y\) fall under the limit.

## Matrix moment proof

Let \(e_p(a)=\exp(2\pi i a/p)\). At a fixed nonzero frequency \(a\) put
\[
 U(z)=\sum_{t:At^2+B=z} e_p(at).
\]
This is real by symmetry and bounded by two. Write \(\mathcal X\) for
the base words \(x=v2^m+l\) with \(0\le v<k,\ 0\le l<R\).
They are precisely \(kx\bmod p<kR\) since \(kx\bmod p=v+kl\).
They give an interval mask after dilation, of normalized Fourier
absolute sum at most \(2+\ln p<2^{29}\). The pairs \((x,y)\)
cover \(0,\ldots,p\) exactly once. The extra label \(p\) is a copy
of zero in field arithmetic.

Let \(O_y\) be a Hermitian contraction for the final sign measurement.
For a fixed positive trace-one matrix \(\tau\), define
\[
       S_x=Y^{-1}\sum_{y=0}^{Y-1} U(x+Ry) O_y .
\]
For \(1\le 2r<2^{38}\) the following bound is uniform in \(\tau\).
\[
  \mathbb E_{x\in\mathcal X}\operatorname{Tr}(\tau S_x^{2r})
     \le (8r/Y)^r + 2^{2r+70}Y/\sqrt p.               \tag{1}
\]

Expand the moment in ordered tuples of \(2r\) indices. Noncommuting
products are allowed since
\(|\operatorname{Tr}(\tau O_{y_1}\cdots O_{y_{2r}})|\le1\).
If all multiplicities are even, pair equal occurrences. There are
at most \((2r)^rY^r\) such tuples by counting pairings and labels.
Their contribution is bounded by the first term since \(|U|\le2\).

In any remaining tuple let \(s\le2r\) be the number of distinct
indices \(y_i\), with multiplicities \(c_i\). Consider the simultaneous
equations
\[
              At_i^2+B=x+Ry_i,\qquad 1\le i\le s .
\]
For a slot of multiplicity \(c\), sum over \(t_i\) and the
\(2^{c-1}\) choices of signs of the other roots. Its phase coefficient
is \(a(1+\epsilon_2+\cdots+\epsilon_c)\). This expands \(U^c\)
exactly except at a zero root. At least one \(c_i\) is odd, so that
coefficient is nonzero modulo \(p\) for every sign choice since \(2r<p\).

The [multiquadratic curve calculation](section_rank.md) applies to
the \(s\) distinct linear factors. In detail, their simple zeros are
distinct because \(R(Y-1)<p\). Over the algebraic closure the
independent square classes give degree \(2^s\) and independent sign
flips on the cover of the \(x\)-line. Ramification of index two at
each zero and at infinity gives \(2g-2=(s-3)2^{s-1}\).
At the \(2^{s-1}\) geometric points above infinity the \(t_i\)
have pole order one and \(x\) order two. The sum of phases remains
nonconstant after adding any multiple of \(x\), by a sign flip at
an active coefficient. Some pole has order one or two, excluding
Artin–Schreier degeneracy. The affine additive Weil bound is therefore
\((2g-2+3\cdot2^{s-1})\sqrt p=s2^{s-1}\sqrt p\).

Insert the base mask by Fourier expansion at cost \(2^{29}\). The
\(2^{2r-s}\) sign choices give an error at most
\(2^{2r-s}2^{29}s2^{s-1}\sqrt p\) in the unnormalized sum.
At the at most \(s\) exceptional values of \(x\) with a zero root,
the absolute correction is at most \(s2^{2r+1}\) in total.
Divide by \(|\mathcal X|=(p+1)/Y\) and use \(s<2^{38}\).
The resulting bound is below \(2^{2r+70}Y/\sqrt p\) per tuple.
Averaging over the tuples proves (1).

### From messages to Fourier coefficients

Without prior entanglement a \(d\)-qubit or \(d\)-bit message gives
a state \(\rho_x\) in dimension \(D=2^d\). All local processing on
the receiving side is included in \(O_y\), so
\(f(x,y)=\operatorname{Tr}(\rho_x O_y)\). By convexity on the spectral
decomposition of \(S_x\),
\[
 |\mathbb E_x\operatorname{Tr}(\rho_x S_x)|^{2r}
 \le\mathbb E_x\operatorname{Tr}(\rho_x S_x^{2r}).
\]
Use \(\rho_x\le I\) and (1) with \(\tau=I/D\). This multiplies the
right side of (1) by \(D\).

With prior entanglement the receiver also has a system whose marginal
\(\sigma\) before the message is independent of \(x\). The joint state
satisfies \(\rho_x\le D I\otimes\sigma\). Indeed, removing off-diagonal
blocks of the message register dominates the original positive matrix
after multiplication by \(D\), by Cauchy–Schwarz on the \(D\) block
components. Each diagonal block is at most their sum \(\sigma\).
Use (1) with \(\tau=I/D\otimes\sigma\), giving multiplier \(D^2\).

Let \(d_*\) be \(d\) without prior entanglement and \(2d\) with it.
For \(g(t)=f(A t^2+B\bmod p)\) the duplicate label costs at most \(2/p\).
Thus every nonzero normalized Fourier coefficient satisfies
\[
 |\widehat g(a)|\le
 (1+1/p)\left[2^{d_*}\left((8r/Y)^r+
                       2^{2r+70}Y/\sqrt p\right)\right]^{1/(2r)}+2/p .
\]
For \(j=192,r=971000\), the two summands before multiplication by
\(2^{d_*}\) are at most \(2^{-164099000}\) and \(2^{-164154157}\).
For \(j=100000,r=1660\) the exponents are \(-165976760,-165993029\).
These use \(\sqrt p\ge2^{166096419}\). At the tabulated limits
the bracket is at most \(2^{-66r}\), hence \(|\widehat g(a)|<2^{-32}\).

### Consequences for both screens

For the central shift transform \(K_J(a)\) of width \(J\),
\(\sum_{a\ne0}|K_J(a)|\le(p/J)(1+\ln p)\).
At width \(L=(p+1)/2^{20}\) this is below \(2^{49}\). The constant
coefficient contributes nonnegatively to the pair correlation, so the
pass probability is at most \(1/2+2^{-16}\).

For the six-index-qubit test use \(W=L/4\) and multiplier
\(((1-K_W)/2)^6\). Its value at \(K_W=0\) is \(1/64\), and the absolute
derivative on \([-1,1]\) is at most three. The frequency zero has
multiplier zero. Parseval and the same sum bound at width \(W\) give
\[
        \Pr(\text{all ones})\le 1/64+3\cdot2^{51-64}<0.016 .
\]
The full Fourier test's hit probability is below \(2^{33-64}\)
by counting the nonzero frequencies in its band.

## Replay

The inputs are \((k\ll10)-1\) for \(k=41,65,83,101,107,113,143\).
Exact direct polynomial inversion checked Newton lifting and
reconstruction on 668,672 labels including the terminal labels.
The toy examples set aside one or two bits so \(R^2\) vanishes at
their working precision. For each method the shift count covers
2,217,160,288 pairs using prefix sums and the wider \(L=(n+1)/32\).
The six-qubit calculation uses exact integer averaging at \(W=L/4\).

For the moment check the four observables were the Pauli matrices
\(X,Z,-X,-Z\). The replay formed the moment by squaring the matrix
sum via anticommutation. Independently it enumerated ordered matrix
products and 772,400 signed terms, comparing all integer coefficients
in the cyclic group ring at primes 31, 47, 79 and 127 for two affine
maps. A separate calculation checked 1,016 signed expansions including
the zero-root correction. The initial run took 4.48 seconds on one
low-priority CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B hensel_phase.py
