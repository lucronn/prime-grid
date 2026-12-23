# Can the four-prime L exclude a generalized Fermat candidate?

**The [L obstruction](prime_thirteen_positions.md) eliminates zero
prize candidates.** The ordinary proof uses 17 and 19. Neither
can divide any value of F(B) = Bᴺ + 1 with N = 2²¹. Even the entire
13 × 13 pattern, mapped to even bases, admits a translation that
avoids every divisor in any specified finite prime screen.

## Why a fixed divisor cannot cover the pattern

An odd prime q dividing F(B) gives B order 2N modulo q, since N is
a power of two. Thus q = 1 + 2Nk. At such q there are exactly N
roots in the cyclic multiplicative group. For an affine base
B = u + vt with v nonzero modulo q, exactly N values of t modulo q
are excluded. A collection of m bases excludes at most mN values.
Use even bases throughout to handle 2.

The first eligible prime is 104,857,601 = 50N + 1. Hence no group
of at most 50 such bases can exhaust the translations at any prime.
This includes all 16 center positions plus the L, or all 35 marks.
The bases may be translated together by adding 2t. For the entire
square take B = a + 2(30,030r + x), with a even, 0 ≤ r ≤ 12 and
−6 ≤ x ≤ 6. Only q ≤ 169N need a separate check.

| Eligible q in increasing order | Even a avoiding q at all 169 sites |
| ---: | ---: |
| 104,857,601 | 68 |
| 113,246,209 | 110 |
| 138,412,033 | 84 |
| 155,189,249 | 158 |
| 163,577,857 | 82 |
| 167,772,161 | 176 |
| 230,686,721 | 100 |

The Chinese remainder theorem combines the separate local choices
and parity for any finite list of primes. This establishes local
admissibility. Simultaneous primality remains open.

## The actual 61 multipliers

For [B = dS](gfn_discovery_parity_grid.md), take all even d from 458
through 638 coprime to three. Allow S to range over units modulo q.
Only q with q−1 ≤ 61N need checking. Among the (q−1)/N values of
Sᴺ, the forbidden ones are −d⁻ᴺ. At the first two primes in the
table, 37 of 50 and 35 of 54 classes are forbidden. S = 1 works
at both. Every other eligible prime has more than 61N units. The
congruence S ≡ 1 modulo 2¹⁹ is compatible with these local choices.
The fixed menu of five-field products has further restrictions.

## Cost implication after the 42-bit cut

For any q > 2⁴² and m affine bases whose slopes are nonzero modulo
q, the safe fraction of a free parameter's residues is at least
1−mN/q. This exceeds 24.5494% for the [1,582,313 primary jobs](gfn_family_intervals.md)
and 24.5360% for the [1,582,593-job proposal](gfn_family_shared.md).
One can preserve every earlier cut in the additive example by
taking t ≡ 0 at the earlier primes. Each bound concerns one prime.
It gives no lower bound on the share of the fixed inventory surviving
a deep sieve. Varying t changes the candidates themselves. The
argument saves zero tests and earns zero T4-years in the cost model.

## Reproduction

Run `/usr/bin/time -l nice -n 19 python3 -B prime_thirteen_gfn_local.py`
in the project directory. The [script](prime_thirteen_gfn_local.py)
checks the progression sieve by trial division, all 1,183 witness
cells by modular powers and 21 separate squarings, and the two
class counts by direct evaluation at representatives generated
by 3 and 7. It verifies that these exhaust the image in each case.
Python 3.14.6, standard library and the local sieve. The final
M4 run used 0.09 CPU / 0.15 elapsed seconds and 18,366,464 peak
resident bytes on one low-priority thread. No reserved labels,
GPU or Colab.
