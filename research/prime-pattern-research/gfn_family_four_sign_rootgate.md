# A sparse endpoint for the signed Euler test

## December 23, 2026

The known roots let us remove **24 final squarings** from
the base-three Euler screen on either sign. On a chain of
over 332 million squares the gross saving is below
**0.0000073%**, even with a free endpoint. Retire this
route for campaign acceleration.

Use the [weighted sign representation](gfn_family_four_sign_units.md)
with $n=m/2$, $m=2^{22}$, $J^n=-1$, $W=J^{n/4}-J^{3n/4}$,
$S=-\sigma W$, $\alpha=x+yS$, $\Delta=\alpha^8=A+BS$.
In the quotient by $\Delta-J$ of index P we have
$\alpha^{4m}=-1$ and $\alpha^{8m}=1$. If P is prime the
quotient is a field, so these powers exhaust all $8m$-th
roots of unity.

Compute $z=3^{(P-1)/(8m)}$ with the usual scale
$\eta^k=(1+S)^k$, $k=0,1,2$. For prime P the result
must be one of the signed rotations

$$
\eta^k z=\pm J^i\eta^k\alpha^r,\quad
0\le i<n,\quad 0\le r<8.
$$

Raising the unscaled equality to $4m$ gives $(-1)^r$.
Require odd r for $P\equiv2\bmod3$ and even r for
$P\equiv1\bmod3$ by quadratic reciprocity since
$P\equiv1\bmod4$. This implies the Euler sign in the
quotient even for a composite pass. On a composite the
quotient may have smaller characteristic than P. A pass
still requires the [curve proof](gfn_family_four_dual_norm.md).

## Detecting the rotation

Each target T has at most three occupied positions, since
before rotation it has the form $u+vW$ with $u>0$.
Let d be the stored digits with $\|d\|_\infty<2^{162}$.
For a valid match $d-T=(\Delta-J)c$ with integral c.
The [radix bound](gfn_family_four_sign_units.md#revised-sufficient-guards)
gives $L=\|\Delta^{-1}\|_\infty<1.673\cdot10^{-47}$ in
the negacyclic coefficient basis. Put $C=12(1087000)^7$.
Both embeddings and the two coefficients give
$\|T\|_\infty<C$. Thus

$$
\|c\|_\infty\le L(2^{162}+C)/(1-L)<100,\qquad
\|\Delta^{-1}d-c\|_\infty\le L(C+100)<1/2.
$$

Round $(A-BS)d/(A^2-2B^2)$ to the nearest integer
coefficientwise. Subtract $(\Delta-J)c$ and compare the
remaining polynomial exactly. Try only its occupied
positions for the center of a rotated template. This
uses one linear scan and a bounded set of comparisons.
An out-of-range input needs fallback or replay.

## Checks

The [offline check](gfn_family_four_sign_rootgate.py)
tested both signs at $m=8$, even $2\le x\le32$ and
$1\le y\le12$. FLINT proved 41 primes among 384 inputs.
The rotation and ordinary Euler tests passed precisely
those 41 examples. A second check used the eight existing
host geometries, both signs and all 256 rotations and
residues at $n=16$. All 4,096 synthetic representatives
were recovered with the correct parity. Every wrong
parity and one-word perturbation failed. These are reduced
checks. They establish no device timing or prime yield.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_rootgate.py
~~~

One low-priority M4 thread used .97 CPU / 1.06 wall
seconds with 79,937,536 bytes peak RSS.
