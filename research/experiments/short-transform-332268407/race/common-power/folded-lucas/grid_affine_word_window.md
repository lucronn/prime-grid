# Rejecting a Proth label just before the last square

The [two-digit criterion](grid_affine_word_orientation.md) allows one
more short check. In 417 reduced tests it rejected 411 of 413
composites while retaining all four primes. On a synthetic dense
16,777,216-digit state the check took 0.021831 CPU seconds, compared
with 0.612282 seconds for one complete [split square](grid_affine_word_split.md).
The 28.05× ratio applies to this single terminal step. Even eliminating
the step would save less than **3.1 parts per billion** of the binary
squaring count. The search still needs a faster way to reach that state.

[Replay](grid_affine_word_window.py) · [Four native diagonals](grid_affine_word_window.cpp)

## Necessary condition

Write \(n=1+b^D 2^s,\ d=\gcd(D,s)\). For a surviving grid label,
primality requires \(3^{(n-1)/(4d)}=T\bmod n\) for the prescribed
signed pair of digits \(T_i\). Since \(v_2(b)D+s>2+v_2(d)\), the
terminal binary operation is squaring with multiplier one. Let
\(X=3^{(n-1)/(8d)}\bmod n\) with digits \(x_i\) in the [shift
layout](grid_affine_word_shifts.md). Define

\[
 e_i=\lceil is/D\rceil,\quad W_i=b^i2^{e_i},\quad
 g_i=De_i-is,\quad B_i=W_{i+1}/W_i=b2^{[g_i<s]} .
\]

For \(k=(i-j)\bmod D\), the sum \(g_j+g_k\) is \(g_i\) or \(g_i+D\),
with the latter exactly when \(g_j>g_i\). Thus
\(X^2-T=\sum_i z_i W_i\bmod n\), where

\[
 z_i=-T_i+\sum_{j=0}^{D-1}
       (-1)^{[j>i]}(1+[g_j>g_i])x_j x_{(i-j)\bmod D}.
\]

For native inputs \(|x_i|\le B_i/2+3\). Both input radices can double
only when both gaps are below \(s\le D/2\), preventing a third doubling
from the product weight. Consequently

\[
 |z_i|\le C=4D(b/2+3)^2+b.
\]

For a match, \(\sum z_i W_i=q n\) for some integer q. Put
\(r_{-1}=-q\) and divide successively by the radices, starting with
\(\sum z_i W_i-q=qW_D\). This yields integers
\(z_i+r_{i-1}=B_i r_i\) with \(r_{D-1}=q\). Taking the largest
carry magnitude gives \(\max |r_i|\le R=\lfloor C/(b-1)\rfloor\).
With \(P=W_4,\ S=\sum_{i=0}^3 z_i W_i\), telescoping now gives

\[
 S=Pr_3-r_{-1},\qquad
 \boxed{\min(S\bmod P, -S\bmod P)\le R}.
\]

A violation at the exact prefix proves compositeness. A pass still
requires a complete terminal square and a comparison with both signed
target digits, including their equivalent half-radix representations.

For \(D=2^{24}, b=913408, s=32\), the allowed interval covers
\(2.202\times10^{-11}\) of all residues mod P. Three diagonals give
\(2.011\times10^{-5}\). These are fractions of residue space. The
actual distribution of the prefix on candidate labels is unknown.

## How far can raw powers extend this check?

The same interval argument using one universal magnitude bound for all
unnormalized coefficients loses all rejection power by 23 skipped
squares. To see this, evaluate the formal place polynomials at
\(\beta=2^{-s/D}\exp(\pi i/D)\), where \(W_D(\beta)=-1\) and
\(1\le |W_i(\beta)|<2\) for \(0\le i<D\). The allowed input with
every \(x_i=b/2\) satisfies

\[
 |X(\beta)|\ge \operatorname{Im} X(\beta)
 \ge (b/2)\cot(\pi/(2D))>2^{42}
\]

at all grid bases. For \(Q=2^{23}\), folding \(X^Q-T\) without
intermediate carries preserves its value at \(\beta\). The triangle
inequality requires any universal coefficient bound to satisfy

\[
 C_Q \ge \frac{2^{42Q}-4b}{2D} > 2^{352321500}.
\]

The resulting carry radius \(\lfloor C_Q/(b-1)\rfloor\) exceeds
\(W_D<2^{343932928}\), so even a window of D digits would accept
everything. The argument only concerns bounds covering **all**
permitted input vectors in this raw-power construction. Restricting
inputs to reachable powers or normalizing between steps changes the
problem.

## Experimental checks

The independent ordered-pair calculation used ceiling exponents on
132 boundary and random inputs and all 417 reduced Proth prefixes.
GMP supplied independent modular powers and FLINT decided primality.
Twelve native binary chains took 9,211 operations including confirmation.
Their four prime prefixes had 64/64, 64/64, 127/128 and 128/128 nonzero
digits. Every full final decision agreed with FLINT.

Another 567 checks used the 81 original bases with \(D=64,128,256\)
and every positive multiple of 32 through \(D/2\) for s. The check
rejected all 565 composites and retained both primes. Both had
\(D=128,\ s=32\), with \(b=935936\) and \(951296\) respectively.
These have 774 and 775 decimal digits. FLINT and a separate base-three
Euler test agreed on every label. The two false passes in the first
sample still require full confirmation for any potential match.

The reported full-size timings use five window calls on the same seeded
dense input and one native square on that input. A second synthetic
input supported only at indices 3 through \(D/2-1\) produced a zero
window. It passed and then failed the complete square as intended. A
boundary case yielded coefficient \(-13834950303390105550\), verifying
the signed accumulator beyond 64 bits. The full-size tests evaluated
synthetic states only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_window.py --full
~~~
