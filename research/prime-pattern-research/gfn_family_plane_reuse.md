# How much of the next square can a cached transform determine?

## Protocol before replay

Keep the scaled inputs, both multipliers and guard of the
[priced family](gfn_family_column_middle.md). Give a decoder every
old residue in k fields, their transforms and squares, the old parity
map, all scales, the draw table and the multiplier. Ask how much
additional information it needs to recover the next k planes. Use
synthetic inputs with valid digit bounds. Check the physical bounds
analytically and replay the existing carry at reduced lengths with the
public d = 484 and 538 plans. Compare the modular square, digit
parity, shifted carry and a prediction which reuses the old planes.
Check both signs at the wrap and the six-field threshold. No new
outcome data, GPU runs or timing credit.

## What can change when the cache stays fixed

Work in the integer ring with $J^N=-1$, $N=2^{21}$. The five
variable primes have product S, the six fixed primes product T and
$C=dS$. Use the [physical bounds](gfn_family_five.md)
$S>2^{149}$, $C<2^{159}$, $458\le d\le638$, $ST\ge5450C^2$ and
$810000000<q<1104000000$. Let Q be the product of any k of the
eleven primes. Assume $C^N+1$ is coprime to Q, as on the screened
grid. Then $J-C$ is invertible modulo Q by the geometric sum identity.
The residue scales and the invertible transform do not change the
number of possible planes. The cache stores field elements.
Extra bits carried in redundant machine representations would
count toward the additional message.

For each subset of fields and multiplier we choose a legal draw
table, then hold it and the input parity fixed. The following
are lower bounds on the number of possible next Q images for one
old Q image. The one-field construction fixes output parity too.

| Cached fields | Possible next images |
| ---: | ---: |
| 1 | $q^N$, the entire space |
| 2 | $Q^{N/2}$ |
| 3 | $(2^{49}+1)^{N/2}$ |
| 4 | $(2^{19}+1)^{N/2}$ |

For one through five fields, differences of next images also span
the entire N-coordinate module modulo Q, even for a single fixed old
image per test. Six fields determine the input uniquely since their
product exceeds $2C$. This last fact permits reconstruction, with its
own cost.

Thus a single-plane cache still needs at least
$\lceil N\log_2 q\rceil$ extra bits in a fixed-width message, even with
arbitrary nonlinear decoding. Since $q^2>2^{59}$, that exceeds
7.375 MiB compared with 8 MiB for a full 32-bit plane. A fixed
linear correction with fewer
than N scalar inputs modulo Q cannot work for any of the five smaller
cache sizes. This tests replacing a forward transform by copying
old spectral data plus a short correction. It gives no lower bound
on the time of a full-rank algorithm or on the statistics of a
particular witness trajectory. The
[multi-candidate bounds](gfn_family_pairs_bound.md) instead ask when
different moduli can use the same arrays.

## Carry identity

Let $c=X^2$, $r$ be the variable-field reconstruction, $b=(c-r)/S$,
and $a=1,3$. The [guarded carry](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks)
uses $D=dr+Jb$, output $Z=aD+(J-C)h$ and the rounded projection
$h=\lfloor aD/C+\theta+\epsilon\rfloor$ coordinatewise. Here
$\theta$ is the draw divided by 65536, $|\epsilon|<4/65536$
and $|r|<65S$ in each position. Write $H=h+ab$. Then

$$
 H=\lfloor ac/S+aJb/C+\theta+\epsilon\rfloor,\qquad
 Z=ad c+(J-C)H.
$$

The [script](gfn_family_plane_reuse.py) checks the following uniform bounds with rational
arithmetic. Every construction has $|X_i|<C/4$ and
$\|c\|_\infty<24 S^2<.995 ST$. Thus a redraw with $1/4<\theta<3/4$
retains X. The previous quotient contributes at most
$3(\|c\|_\infty/S+65)/C$ to the floor argument.

## Many independent outputs

Use $X=A+2Qe$ and the legal draw 32764 at every position. The old
Q image and parity are constant. Expand
$c=A^2+4AQe+4Q^2e^2$.

For k = 1 choose $M=\lfloor S/(16q^2)\rfloor$ and A the nearest
integer to $\sqrt{MS}$. Thus $|A-S/(4q)|\le4q+1$ and
$|A^2/S-M|\le1/(4q)+1/S$. Choose each $e_i$ independently among
the q even integers from $1-q$ through $q-1$. The total error in
$c/S-(M+e)$ in sup norm is bounded by

$$
 1/(4q)+1/S+4q^2(4q+1)/S+4Nq^4/S.
$$

Even tripled, with $aJb/C$ and the projection error included, this
is below $1/4$. Hence $H=a(M+e)$. These e give every residue mod q,
so differences of Z from the zero-mask case give all
$a(J-C)e\bmod q$. The output parity is fixed because the differences
of e are even.

For k = 2, 3 or 4 take $A=[S/(4Q)]$ rounded to nearest. Use only
odd positions of e. The square $e^2$ has only even positions, even
after wrapping. Let E be $Q-1,2^{49},2^{19}$ respectively. Allow
every even integer from $-E$ through E. On odd indices
$|c_i/S-e_i|\le2QE/S$. Put $\rho=1/(4Q)+1/S+2QE/S$.
Then $\|c\|_\infty\le N\rho^2 S^2$ and

$$
 3(2QE/S+(N\rho^2+65/S)/d)+4/65536<1/4.
$$

Thus $H_i=ae_i$ at those indices. Knowing Z and the old Q image
recovers H modulo Q. The odd entries already distinguish the
stated number of masks.

## Full rank up through five fields

Use $A=[S/(4Q)]$ for one through four fields and $A=1$ for five.
For each j compare $X_+=A+2QJ^j$ and $X_-=A-2QJ^j$. The whole
collection has one cached image. The squares are
$A^2\pm4AQJ^j+4Q^2J^{2j}$, including the negacyclic signs.

Choose a single draw from 16388, 24580, 32772, 40964 and 49148.
Require distance greater than $1/64$ from integers for
$\theta+a u/S$ at $u=A^2,4Q^2,-4Q^2,A^2-4Q^2$. Each u excludes
at most one choice by the spacing. At even positions other than j
the coefficient is one of these four or zero. Its predecessor is
odd and has magnitude at most $4AQ$. Consequently the previous
quotient term plus the projection error is below $1/64$ there.
At odd positions other than j the coefficient is zero and the
same perturbation is below $1/6$ by the general bound. All these
positions therefore have equal H in the two cases.

At j the ideal arguments differ by $8aAQ/S$. This lies between
$4/3$ and 56 by the field and radix bounds. Each perturbation is
less than $1/6$. The two floors thus differ by a positive integer
below 60, a unit modulo Q. The output differences are unit multiples
of $(J-C)J^j$ modulo Q. These N columns form a basis. The argument
concerns the complete guarded digit domain, including legal
redraws. It does not assume these examples occur on the scheduled
base-three path.

## Checks and reproduction · December 24, 2026

The [exact checks](gfn_family_plane_reuse.py) use rational upper
bounds on floor errors. For one through four fields the bounds
for the dense construction are respectively .052447381,
.000061048, .068339880 and .072057783, rounded up. For the
spikes the general bound is .138439273. At a nonvarying even
position the odd predecessor has $4AQ/S<10$ as an upper bound
on its scaled magnitude. This gives the stronger $1/64$ bound
used above.

On **each** plan, all 2,046 choices of one to five fields and
multiplier passed the physical draw and spacing checks. Each
of the 462 six-field products exceeded $2C$. For the reduced
replays choose the first k and last k fields separately. Use
16 positions, both multipliers, and the same field sizes and
coefficients as the physical plan. The replay synthesizes legal
inverse representatives from integer convolution and exercises
the actual [parity carry](gfn_discovery_parity_check.py).
It compares both the full integer residue and every shifted
coefficient in the H identity.

| d | Inverse words | Squares | Dense masks | Equal-cache pairs with different results |
| ---: | ---: | ---: | ---: | ---: |
| 484 | 123,904 | 704 | 64 | 320 |
| 538 | 123,904 | 704 | 64 | 320 |

Flipping the quotient parity broke reconstruction at every one
of the 11,264 positions per plan. Using the current position
for the predecessor tag would have changed 2,124 and 2,010
bits respectively. Reversing the wrap sign would have changed
100 and 99 incoming residues. These controls exercise the
reduced square and carry. The physical-size conclusions use
the inequalities above.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
with `--with sympy==1.14.0` before `--python` in the definition
of probe. A low-priority M4 run took 2.35 CPU / 2.41 elapsed
seconds with 77,234,176 bytes peak resident memory. No GPU
or cloud use.

~~~sh
probe gfn_family_plane_reuse.py
~~~
