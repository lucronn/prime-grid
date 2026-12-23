# Whole-label square corrections on signed cells

## Protocol · 2026-12-19

Use the initial [quartets](quadratic_line_radius_strip_singular_grid_quartet.md)
and [folds](quadratic_line_radius_strip_singular_grid_fold.md). Test
whether the ordinary marker can stand in for the prime or primitive
marker after a correction using only small square-divisor flags.
Count whole positive labels in each signed cell after deleting
the proper lifts. Require all estimates to include the common
trial screen through \(B=2^{25}\).

* For uniform draws in each 31- or 32-bit cell, predict an upper
  bound of .001 on any wrong mark in \(2^{23}\) draws, using
  single-prime square-divisor corrections through \(2^{31}\).
  Charge multiple square hits and all larger primes, including
  the end of the row. Give separate bounds at the proof depth,
  recording any uncontrolled tail.
* For exact XOR over a cell, test the stronger prediction that
  every pattern of square hits in \(B<p\le 2B\) occurs even at
  proof depth. Count the terms required to enforce the resulting
  mask pointwise in a linear combination of divisibility tests
  on products of the indicated primes. Separate this computation
  from learning the ordinary marker restricted to such products.
* On odd prime heights 19, 23, 29 then fresh 31, 37, 41, take
  every signed class of \(w^2=1\bmod 2^6\). Apply the common trial
  screen through 7. Compare the ordinary marker, the ordinary
  marker XOR its single-prime restrictions through 31, removing
  every square hit through 31, and genuine primality. Compare the
  exact primitive marker too. Reject exact parity transfer at one
  failure. Look for a collision in one height and signed class
  with the same ordinary mark and all small divisibility flags
  through 31 but opposite primality. As an unweighted control
  compare the parity of square hits with the parity of marked
  square hits. Check root counts by an independent progression
  calculation. No fitted model, search over cutoffs, target powers
  or cloud work.

## Conditional square tails for whole labels

Write \(A=2^{n+2}\), \(N=A-w^2\) and use the ordinary bit
\(f(N)=\tau(N)/2\bmod2\). A signed square cell of precision
\(s\ge4\) is the union of two progressions modulo
\(9\cdot2^{s-1}\). Indeed choose the root \(1\bmod4\) of the
specified odd square modulo \(2^s\). This determines it modulo
\(2^{s-1}\). Combine with its tag modulo nine and then include
the negative progression. Each progression has \(H\) terms in
\(0<w<\sqrt A\). Restrict to in-band positions of exact order,
using the [trace deletion](quadratic_line_radius_strip_singular_grid_order.md)
and at most one size loss per row. For the five original multipliers
the deletions cost fewer than \(T=2^{5500000}\) positions even
if charged in full to each progression. The same estimates below
apply to each union by weighting its constituent populations.

Only primes \(p=\pm1\bmod8\) can divide a label, since \(A\)
is twice a square and \(w\) is odd. Each such prime gives two
simple roots modulo every power. Apply the common wheel through
\(B=2^{25}\), with product \(L\) of its split primes and
\(r=\prod_{p\mid L}(1-2/p)\). The [wheel counts](quadratic_choice_minor.md)
give \(L<2^{25\cdot1031727}\), and \(rL\ge1\).
The number of remaining positions is at least \(r(H-L)-T\).
If \(g\) is a squarefree product of \(j\) split primes above \(B\),
the count with \(g^2\mid N\) is at most
\[
                      2^j r (H/g^2+L).
\]
These two inequalities charge the endpoints of each CRT class.

For \(Y\ge B\) the [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
gives \(\pi_{\rm split}(t)\le t/\log(t/8)\). Partial summation,
dropping the negative lower endpoint, gives
\[
 \sum_{p>Y,\ p\ {\rm split}}2/p^2
 \le 4\int_Y^\infty\frac{dt}{t^2\log(t/8)}
 \le b(Y):=\frac4{Y\log(Y/8)} .
\]
Use the single-prime correction over the binary field
\[
 F(N)=f(N)\left(1+\sum_{B<p\le Y}[p^2\mid N]\right).
\]
It agrees with primality on a squarefree input. A single detected
square forces zero. For comparison to the [primitive bit](quadratic_line_radius_strip_singular_grid_deeppath.md),
which detects prime powers, an extra complication would be a
power of a detected prime. All labels are \(7\bmod24\), so such
a power would have odd exponent and squarefree core \(p\le Y\).
The exact-order lower bound \(P>2^{54}\) excludes this when
\(Y\le2^{54}\). The following estimates therefore work for both
comparisons.

If \(F\) is wrong, there are two detected square primes or an
undetected one. Up to \(U\ge Y\), the pair sum costs at most
\(b(B)^2/2\) in the main term and the single tail costs \(b(Y)\).
Beyond \(U\) write \(N=Pz^2\) with positive squarefree \(P\).
Then \(P<A/U^2\). Each core, including a composite core, occurs
[at most once per height](quadratic_line_radius_strip_singular_grid_order.md)
by uniqueness up to signs and conjugation of the generator of the
corresponding pure ideal power above two. Thus for a uniform
survivor in a progression the probability of disagreement is at most
\[
 \frac{rH(b(Y)+b(B)^2/2)+rL(2U+4Y^2)+A/U^2}
      {r(H-L)-T}.
\]
This estimate counts all possible mistakes without an independence
assumption on divisors or on the primality of residuals.

At \(s=31,32\) take \(U=2^{\lfloor(n+2)/3\rfloor}\).
Each \(H\ge2^{\lfloor(n+2)/2\rfloor-35}\). The replay checks
\(H/L>2^{80000000}\max(U,A/U^2)\) at all 20 heights.
The correction to the two main terms is below \(2^{-79000000}\).
The pair term is below \(3.056\cdot10^{-17}\). At \(Y=2^{31}\)
the total is below \(9.598\cdot10^{-11}\) per draw and
**.000806 for \(2^{23}\) draws** by a union bound. This requires
uniform marginal draws from the screened population. The earlier
choice \(Y=B\) with no correction gives an upper bound of .06558
per block. None of these probabilities apply to an adaptively
chosen mark or to the XOR of an entire cell.

At the [proof depths](quadratic_line_radius_strip_singular_grid_quartet.md)
the same two main terms and an error below \(2^{-4000000}\)
cover pairs through \(Y\) and single hits up to \(U=2^{80000000}\),
using \(H\ge2^{110712666}\). The larger-prime contribution
\(A/U^2\) is uncontrolled there. Even at the smallest height a
cutoff making that term small relative to \(H\) would make the
endpoint bound \(2rLU\) too large. The seven-position endpoints
allow no such averaging argument.

## Pointwise mask cost

After the same wheel take all split primes in \(B<p\le2B\).
There are \(m=1978665-1031727=946938\). The joint period of
the wheel and their square tests is less than
\[
           2^{25\cdot1031727+52m}=2^{75033951}.
\]
Every vector of \(x_p=[p^2\mid N]\) occurs in each period.
At each new prime choose a root or a nonroot independently,
and avoid the two forbidden classes at each wheel prime. At least
\(2^{35678715}-1\) positions per vector exist in a progression
even at the proof depth before deletion. The total deletion bound
\(T\) leaves every vector represented.

In an XOR of tests \([g^2\mid N]\), with \(g\) ranging over
squarefree products of these \(m\) primes including 1, each test
is a monomial in the \(x_p\). The exact no-square mask is
\(\prod_p(1+x_p)\). Its unique multilinear polynomial on the full
Boolean cube uses **all \(2^{946938}\) terms**, by subset Möbius
inversion. This is a bound for a pointwise mask in that linear
basis. An OR can evaluate the mask cheaply on one known label.
The restriction to positions with \(f=1\) may admit additional
relations, as may a computation of only their aggregate parity.

The first-order approximation through \(2^{31}\) would need one
restricted ordinary count per added split prime in a direct sum.
The counts through \(4B\) alone already require 2,769,714 such
terms, with two roots per prime. No method here acquires those
counts. For a known position a conventional trial sieve to the
same cutoff also removes every square hit through it and every
simple hit. Comparing on that equally sieved pool gives identical
ordinary and corrected marks. No extra predictive lift is credited.

## Finite checks and price

The [replay](quadratic_line_radius_strip_singular_grid_squareloss.py)
compares exact FLINT factorization with proved primality and counts
the union of square hits independently by CRT inclusion-exclusion.
At these prime heights the only proper lift has square nine modulo
16, outside the tested class. Each group contains 18 signed cells.
Entries in parentheses count cells whose XOR differs from prime
parity.

| Heights | Positions | Primes | Ordinary | Single terms | All small square hits removed | Primitive |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 19, 23, 29 | 1,595 | 390 | 404 (8) | 395 (5) | 394 (4) | 390 (0) |
| 31, 37, 41 | 113,093 | 20,756 | 21,279 (9) | 20,911 (7) | 20,909 (7) | 20,756 (0) |

On the fresh heights 1,441 positions have a detected square.
Only 370 of these carry an ordinary mark. Using the unweighted
square count for the correction fails on 9 of 18 cells, following
6 of 18 initially. Five fresh positions have two or more square
hits, of which two retain an incorrect first-order mark. At
\(n=31\), tag 29, the two positions \(w=353,10433\) both mark
and both avoid every prime through 31. Their labels are the prime
8,589,809,983 and \(8,481,087,103=41^2\cdot5045263\) respectively.
Trial division through each residual square root checks this pair.
Thus even the ordinary bit together with all these small valuation
flags cannot distinguish the pair. These are exhaustive finite
counts for the chosen rows. No extrapolated population estimate
or fitted classifier enters the bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_squareloss.py
~~~

The run used .45 M4 CPU, .47 wall seconds and peak RSS 26,968,064
bytes. No training, large powers, GPU or cloud. The projected
initial quartet proof and independent replay cost 171.70–286.64
T4-days on the prior assumptions. Acquiring the required weighted
counts and localizing an individual prime have no demonstrated
price. The [direct comparison](quadratic_line_deep.md) remains
252,934–253,125 T4-years at half odds. The next test would require
a weighted parity identity for even one prescribed square prime
that survives the signed height transfer and costs less than
adding the full residue classes of that prime to its state.
