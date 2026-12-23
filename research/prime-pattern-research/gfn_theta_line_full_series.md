# A diagonal after the full binary projection

## Protocol before scaled checks · December 21, 2026

Use the [1,562-band start and shift](gfn_theta_line_dyadic.md)
but take the odd and positive even coordinates of the
two-square series as separate inputs. For any one physical
slot predict an identity submatrix larger than
\(2^{94380}\) after all of the following checks.

* Keep both continuous panel endpoints and require distance
  to this slot below \(2^{-18}H\).
* Match its norm modulo \(3\cdot2^{s+1000000}B\), where
  \(s=234050032\) and B is **any** odd integer below
  \(2^{7000000}\) supported on the odd part of H. Include
  the case of repeated prime factors.
* Exclude norm multiples of every prime through \(2^{26}\).
  Require the two coordinates to be coprime as well. Check
  the ordinary mask with that last restriction removed.

Test the construction with small exponent bounds on t,
through 12 bits for development and 15 bits for transfer.
Use odd moduli 5, 25 and 35 and then 49 and 55. Compare
the linearized binary condition, the odd lift and the gcd
condition with direct norms. At the scaled widths check
the sign of endpoint clipping, distinct rows and columns,
and all entries of the resulting small submatrices.
Include wrong binary and odd residues and a point surviving
the clipped relation but missing the selected norm. Check
the original prime and divisor parity interpretation on
disjoint small intervals by trial division and literal
circle enumeration. Reject on any arithmetic disagreement.
No fitted rule, GPU, cloud or physical candidate. Budget
under .8 CPU seconds on one low-priority M4 thread.

The first run caught a missing restriction on the high
coordinate. An odd r can still be zero modulo three.
Before replay require r one modulo six and allow a full
spacing of six times B in the endpoint argument.

## Interval coefficient and its intermediate matrix

For a fixed start put \(N_k=1+Hk,\ k=1+3j,\ 0\le j<5420000\),
\(K=16259998,\ H=2^sG,\ E=166096404\). The two series over
characteristic two are
\[
 F_c(q)=\sum_{\substack{x>0\ {\rm odd}\\y>0\ {\rm even}}}
         c(x,y)q^{x^2+y^2},\qquad c=1\ \text{or}\ [\gcd(x,y)=1].
\]
For h consecutive slots ending at k the answer is
\[
 [q^{N_k}]\, F_c(q)\,(1+q^{3H}+\cdots+q^{3H(h-1)}).
\]
The last factor equals \((1+q^{3H})^{h-1}\) when h is a
power of two. The [ordinary parity](gfn_theta_line_linear.md#exact-answer-from-one-low-threshold)
can err on nonsquarefree inputs. For the primitive
series, if all prime divisors split in the Gaussian
integers, each complete prime power must go to one of
the two conjugates. Up to units and conjugation this
gives \(2^{\omega(N_k)-1}\) positive odd-even pairs.
An inert divisor forces a common factor, and an inert
prime power cannot be a nonsquare one modulo four.
These inputs are nonsquares by their residue at three.
A proper odd power \(p^e=N_k\) would have
\(p=1\bmod 2^s\), since the geometric quotient is odd.
This is impossible as \(2^s>\sqrt{N_k}\). Thus primitive
parity gives the exact prime XOR.

For one k take the matrix with rows indexed by x and
columns by y. Its entries equal c when the norm survives
all the tests in the protocol, zero otherwise. B can
depend on the fixed start. For instance take w times
the product of the primes from five through \(2^{22}\).
The [product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md#results)
has at most 6,048,103 bits. The [odd primorial](quadratic_heath.md#full-target-size-preparation)
through \(2^{25}\) has 48,402,919 bits, so even after
removing three the lower wheel exceeds \(2^{48402916}\).
The [fixed factors of H](gfn_theta_line_dyadic.md#physical-support-and-annual-prices)
then give
\[
 \log_2 w <332192809-127096404-156025032-48402916.
\]
The indicated B fits. Other choices may use arbitrarily
high powers within the bit limit, provided each prime
dividing B divides G.

## A large diagonal in a narrow window

Take
\[
 a=74953664,\quad b=159096367,\quad a+b+1=s,\quad
 U=8094518,\quad m=1000000 .
\]
Let \(Z=N_k\) except at \(k=K\), where \(Z=N_K-H/2^{19}\).
Choose the least r with
\[
    2^b r\ge\sqrt Z,\quad r=1\bmod 6,\quad 2^b r=-2\bmod B .
\]
For \(1\le t<2^U\) set
\[
    x_t=2^{2a-1}t^2-1,\qquad y_t=2^a t+2^b r .
\]
The gap from \(\sqrt Z\) to \(y_t\) is positive and
below \(6B2^b+2^{a+U}<2^{E-34}\). Also
\(x_t<2^{E-41}\), \(y_t+\sqrt Z<2^{E+14}\) by
\(H<2^{2E}(1+2^{-26})\) and \(K<2^{24}\).
Consequently the norm \(D_t=x_t^2+y_t^2\) lies strictly
between Z and \(Z+H/2^{19}\). This preserves both panel
endpoints and gives an explicit **false match** at every
retained t, even for the last slot.

The exact identity
\[
        (D_t-1)/2^s=rt+2^{2b-s}r^2+2^{4a-2-s}t^4
\]
gives the binary test \(rt=Gk\bmod 2^m\), since both
extra exponents exceed m. Require \(t=0\bmod3\), which
gives \(D_t=2\bmod3\). For every \(p\mid B\), start at
\(2^a t=2\bmod p\). There \(x_t=1,\ y_t=0\bmod p\),
so \(D_t=N_k\bmod p\), and the derivative of \(D_t\)
is \(2^{a+2}\bmod p\). This simple root lifts uniquely
in that branch to every required prime power, regardless
of the power in G. The three restrictions jointly select
one class modulo \(3B2^m\). It has more than \(2^{94516}\)
members in the t range, by \(U-m-7000000=94518\).

### A finite sieve preserving primitivity

The exact common divisor is
\[
 \gcd(x_t,y_t)=
 \gcd\!\left(t+2^{b-a}r,\; 2^{2b-1}r^2-1\right).
\]
Indeed \(x_t\) is odd, and substituting
\(t=-2^{b-a}r\) into it gives the second argument.
That argument has fewer than \(2^{29}\) bits by the
bound on \(y_t\). Sieve the progression at all primes
through \(2^{26}\) and all prime divisors of this one
fixed integer. There are fewer than \(2^{30}-4\) primes
in the union. Two, three and prime divisors of B
cannot divide the norm. At every remaining wheel prime
remove the zeros of \(D_t\), at most four classes by
its unit leading coefficient. This includes every gcd
failure there. At larger primes in the union the gcd
restriction removes a single class.

Index the remaining primes increasingly, with
\(f_i\) the fraction removed at the i-th. Since
\(f_i\le 4/(i+4)\), for their number n,
\[
  \sum_i f_i<88,\qquad
  \prod_i(1-f_i)\ge 1/\binom{n+4}{4}>2^{-120}.
\]
Use inclusion-exclusion through degree 511 for a lower
bound. At the level of densities the loss from truncation
is at most \(88^{512}/512!<2^{-128}\) by the next
Bonferroni term and \(512!>(512/3)^{512}\). The sum
of rounding errors on the finite progression is below
\(\sum_{j=0}^{511}\binom nj4^j<2^{16384}\), by CRT on
each tuple of forbidden classes. Hence **more than
\(2^{94380}\)** distinct t remain. This counting proof
needs no factorization of the large fixed integer.

Both coordinates increase strictly with t. For two
surviving indices t and u, if \(x_t^2+y_u^2=1\bmod2^s\)
then \(x_t^2=x_u^2\bmod2^s\). For odd x this implies
\(x_t=\pm x_u\bmod2^{s-1}\), since one of their sum
and difference is two modulo four. The positive sizes
exclude the minus sign and force equality. Thus these
rows and columns give an identity submatrix of the stated
size **over every field**, for either c. This also works
for the union of the filters over the slots of any
nonempty interval, since every slot requires the same
initial binary congruence.

## What the rank costs

Any representation of this intermediate mask as a sum
of products of a row function and a column function
needs more than \(2^{94380}\) terms. Even writing one
term per contribution at that scale misses the
[remaining budget](gfn_theta_line_dyadic.md#physical-support-and-annual-prices)
of 13,561,951.903 seconds for 25 replies and setup excess
after one deterministic proof, independent replay and
the 75-day allowance for generation, incidents and handoff.
The constructed diagonal itself contributes zero to
the exact interval. Testing the entire odd multiplier,
using another representation, or taking a scalar XOR
without producing this mask falls outside the rank
argument. The new result gives 0% campaign savings and
1.0000× against direct testing. Next test whether an
aggregate coefficient can eliminate these false matches
without a separable expansion of the intermediate mask.

## Scaled tests

The [checker](gfn_theta_line_full_series.py) used
\(E=320\) and the wheel through 19. For each row it
compared the binary condition and the chosen lifted odd
branch with literal norms, and the fixed gcd formula
with direct coprimality. The entire submatrices matched
for both choices of c. Wrong binary and wrong odd count
indices passing the other condition and the multiple-of-
three restriction, before the remaining sieve.

| t bits | B | k | Diagonal size | Wrong binary | Wrong odd |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 5 | 1 | 10 | 51 | 68 |
| 11 | 25 | 4 | 5 | 21 | 164 |
| 12 | 35 | 64 | 8 | 29 | 321 |
| 14 | 49 | 16,259,998 | 14 | 84 | 1,310 |
| 15 | 55 | 1 | 43 | 149 | 2,582 |

Two final-board hits failed primitivity. Every retained
point missed the exact slot, as designed. Separate direct
circle and divisor enumerations agreed on all 170 integers
equal to 17 modulo 24 below 4,096 and all 342 from 4,096
through 12,287. They included 71 and 110 primes. Ordinary
parity gave nine and 17 composite positives. Primitive
parity gave zero and one, with proper powers possible at
these smaller shifts. These checks supply no physical
prime labels or fitted enrichment. A second reading checked
the endpoint slack, simple lift, gcd and sieve bounds and
the off-diagonal binary obstruction.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_full_series.py
~~~

The first control and corrected replay used .03 and .21
CPU seconds, .05 and .23 elapsed M4 seconds, peak
19,267,584 bytes. No GPU or cloud use.
