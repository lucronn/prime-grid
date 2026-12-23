# Accepted inputs at one fixed stride

## Protocol · 2026-12-19

The [joint-degree minors](quadratic_line_radius_strip_singular_cube_cross.md)
admit a separate common gcd check that discards
all crossed inputs. Fix the stride first. For
any prescribed residue and \(R=2^k,\ k\le24\),
seek one identity submatrix on which **every**
cell has \(\gcd(N_0,S)=1\). Require an actual
prime at the first slot on each diagonal, no
other marks through 8,192 slots and all zero
off the diagonal. Predict this works on at
least .995 of strides under Dirichlet GRH for
each fixed choice of residue and decimation.

Use a separate auxiliary prime for each slot
in an orientation block, excluding every prime
dividing the stride. Use 389 blocks on the
two halves of the translation and 274 at the
actual coefficient cut. Debit composite marks
on crossings by an independent set as in the
joint argument. Partition residues of small
prime factors of the stride by random colors.
Charge the large factors separately. Test an
exponent above 170 at the literal degree even
after this charge. Compare with charging a
worst-case number of stride primes and with
requiring square moduli throughout. Test the
limitation at the actual first row of length
\(2^{22}\). Count over both direct binary input
words and unprojected addresses.

* Miniature checks at \(d=35,37\), then fresh
  \(39,41\), \(D=2^d,\ m=3D,\ X=2^{52}m\),
  \(C=X+D(2D^{-1}\bmod3)-1\), 25 bits per side.
  Use \(S/m=23^{12}\) and \(23^{11}29\),
  \((R,a)=(1,0),(2,1)\). Take three blocks
  of two primes from 5 through 19. Test all
  eight orientations and require an accepted
  identity of size at least four at both prefix
  lengths including after each degree carry.
  Compare divisor parity with proved primality,
  test the block divisibility and seek failures
  of automatically accepting a crossing from
  two individually accepted endpoints. Test
  the color probability exactly on a small
  auxiliary prime. Reject any identity mismatch.
  No production powers or accelerator use.

Before replay add a prime-researcher's refinement.
Restrict the orientations by one parity and nine
syndrome bits, so distinct choices differ on
at least four blocks. Test the full union debit
over these distances and predict an exponent
above 210 at the literal degree. Verify the
syndrome on all words through eight blocks.
Use all eight unthinned orientations on the
two-slot miniature to exercise bad short distances.

## The common-factor screen can be external

Fix \(R=2^k,\ k\le24\) and \(0\le a<R\) in
the [one-deletion grid](quadratic_line_radius_strip_singular_cube_grid.md).
Under Dirichlet GRH, for at least **.997097687410**
of the strides, the following holds simultaneously
for every prefix of length 1 through 8,192 at
this \(R,a\). The deletion \(M=RS/24\) is fixed.

* Splitting \(u\) at bit 83,049,000 gives rank
  above \(2^{331}\).
* Splitting the actual requested degree \(A\) at
  bit 224,846,492 gives rank above \(2^{215}\).

Every cell in the constructed rectangle passes
\(\gcd(C+mu,S)=1\). The diagonal has a genuine
prime at the first position, with no other mark.
Every crossed position is composite and unmarked.
The same lower bounds apply to the actual prime
parity. The probability is over the original
uniform stride draw for each prescribed \(R,a\).
No simultaneous assertion over all residues is
needed. The ranks concern exact separation across
the indicated cuts.

### Uniformity needed from the stride

Use the wheel, \(J,B,\ell,h,e,\epsilon\) of the
grid proof with worst height \(k=24\), and set
\(n=8192\). At fixed \(b\), let \(g_b\) be the
probability over \(u\) of a prime first label and
no other mark in the row of length \(n\). The
single-label GRH estimate gives \(g_b\le h\).
The pair estimate, averaged also over \(b\), gives
\[
 \mathbb E g_b\ge\ell-(n-1)(h^2+\epsilon)-ne
       >1.33872567776\cdot10^{-7}.
\]
Thus \(g_b<h/2\) costs at most .002510190144 by
Markov on \(h-g_b\).

Count distinct primes \(Y<p\le2^{512}\) dividing
\(S/m\), where \(Y=2^{25}\). The
[Rosser–Schoenfeld product bound](https://doi.org/10.1215/ijm/1255631807)
used in the [earlier cut](quadratic_line_radius_strip_singular_cube_input.md)
bounds their full reciprocal sum before divisibility
by
\[
 \log\left(\frac{512(1+\delta)}{25(1-\delta)}\right)<3.1,
 \qquad \delta=\frac1{2(25\cdot .693)^2}.
\]
For any set of 13 primes, divisibility on the
\(B\) consecutive stride quotients has probability
at most the reciprocal product plus \(1/B\).
Taking the union over sets of 13 costs at most
\(3.1^{13}/13!+2^{-200}<.000392122447\).
The [exact rational replay](quadratic_line_radius_strip_singular_cube_accepted.py)
subtracts both debits before rounding. Fix any
remaining stride. At most 12 of these primes
will need separate residue colors.

### One prescribed divisor per slot in a block

Write \(u=u_l+2^f u_m+2^c u_h\). Use
\((c,f)=(83049000,83049000)\) for the translation,
or \((107335550,58761300)\) for the literal
degree. Draw the common middle block uniformly.
The [prime stock and product estimates](quadratic_line_radius_strip_singular_cube_cross.md)
allow 3,190,000 or 2,250,000 successive primes
above the wheel, respectively. All are below
\(2^{27}\), so excluding divisors of \(S/m\)
removes at most 12. This gives \(s=389\) or
\(274\) blocks, each containing \(n\) different
primes. All primes are distinct across the blocks.
Their product \(P\) is smaller than each free
side by a factor above \(2^{100}\), with
\(P^2<2^{-200}J\).

In block \(d\) assign one prime \(p_{d,j}\) to
each \(0\le j<n\). At this prime define
\[
 L=C+mu_l+(a+jR)S,\qquad
 H=m(2^fu_m+2^cu_h).
\]
Draw two independent uniform residues. Assign
them to \(L,-H\) in the order given by orientation
bit \(d\). For each orientation independently
choose uniform lifts of its two CRT classes to
the allowed intervals. In any cross between
orientations differing on a set \(D_*\), **each**
slot \(j\) is divisible by
\(P_j=\prod_{d\in D_*}p_{d,j}\). The primes
can differ between slots. No such prime divides
the stride.

Use just the binary orientations of even parity
with XOR of the indices of set bits equal to zero.
The indices are distinct nine-bit words. These
ten linear equations leave at least \(2^{s-10}\)
orientations. No nonzero word of weight below four
satisfies them. This spacing was suggested by a
prime-researcher.

### Crossings with extra marks or common factors

For a fixed orientation pair at distance \(r\),
let \(P_*=\prod_j P_j\). With the common random
bands and CRT lifts averaged, a crossed input
has probability at most
\[
 (1-2^{-100})^{-2}P_*/J
\]
at each \(u\) satisfying the prescribed congruences,
zero elsewhere. In fact the low and high residues
are paired on the differing blocks and independent
elsewhere, giving \(P^2/P_*\) equiprobable residue
assignments. This is the scalar version of the
joint argument.

If slot \(j\) is marked then at most one prime
valuation is odd. For some \(p\mid P_j\) the
additional factor \(P_j/p\) must divide its
label after removing \(P_j\). Thus all the linear
congruences on \(u\) specify one class modulo
\(P_*P_j/p\le P^2\). This gives probability at
most \(2p/P_j\) for that case. The sum over all
possible ordered neighbors of one orientation,
using the minimum distance four, is at most
\[
 2n\sum_{r\ge4}\binom sr rY^{1-r}
 \ \le\ \frac{2ns(s/Y)^3}{6(1-s/Y)} .
\]
It is below \(1.656\cdot10^{-9}\) at 389 blocks
and \(4.075\cdot10^{-10}\) at 274.

For a prime \(q>2^{512}\) dividing \(S/m\), the
extra condition \(q\mid C+mu\) specifies one
class modulo \(qP_*\). The same density bound
gives probability at most
\((1-2^{-100})^{-2}(1/q+P_*/J)<2^{-511}\).
Here \(P_*<\sqrt J\). There are fewer than
\(2^{29}\) stride primes and at most \(2^s\)
neighbors. This costs less than \(2^{-90}\)
per orientation.

A random orientation has clean diagonal probability
at least \((1-2^{-90})h/2\) by the lift counts.
Discard each orientation with a bad **outgoing**
cross, charging even neighbors with bad diagonals.
Subtract the two previous costs. The expectation
of the surviving fraction exceeds \(2^{-24}\)
at both cuts. Fix a realization attaining that
fraction. The retained crosses all have zero
marks and no large common prime.

For each of the at most 12 remaining stride primes
color all residues independently red or blue.
Keep a diagonal when its low value \(C+mu_l\)
is red and its \(-H\) is blue at each such prime.
The two residues differ because a prime diagonal
cannot have a common divisor with the stride.
At each prime the retention probability is \(1/4\).
By averaging keep at least \(2^{-24}\) of the
diagonals. All crosses now pass the common gcd
check. Primes already covered by the wheel cannot
occur in a label. Thus there is an accepted
identity of size greater than \(2^{s-10-24-24}\).

For each prefix separately, the low contribution
to the literal degree is \(mu_l/24\), below the
power \(2^{117510942+c}\) at the second cut.
High increments are multiples of that power.
Retaining the larger of the two carry classes
loses at most one bit of rank exponent. This
gives 331 and 215 as claimed. The same translation
minor works at every listed prefix length. The
retained carry class can depend on the length.

## Limits and controls

Using squared auxiliary moduli to eliminate marks
directly would permit just 194 and 137 complete
blocks with these stocks. Coloring every possible
stride prime using only the worst bit-length
bound loses more bits than the construction has.
The finite stride estimate and the distance-four
restriction avoid both losses. Even one explicit
bit per mode at \(2^{215}\) and 320 decimal GB/s
would take over \(2^{148}\) years. This is a
traffic bound for explicit separated terms.

The largest row of the grid contains \(2^{22}\)
positions. The current prime stocks cannot supply
even one such block. The small-prefix result can
apply late in a descent, including the first
8,192-term prefix when requested. Descent depends
on earlier answers, so the unconditioned frequency
of hard strides cannot be transferred to a
particular adaptive path. The result supplies
no added discovery probability. The existing
15,576,637–17,646,626-second acquisition allowance
still includes every stage, deterministic proof
and replay having already been charged separately.

The replay found 156 distinct codeword pairs
through eight blocks and checked 42 color pairs.
All 16 miniature eight-orientation minors passed,
with 1,024 cells, 3,072 prescribed divisibilities
and 247 retained diagonals summed over 32 degree
cuts. Candidate selection encountered 141 crossed
common factors despite individually accepted
diagonals, and 25 crossed extra marks before
retaining the compatible pairs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_accepted.py
~~~

The initial replay used direct divisor counts on
every miniature label. It took 8.97 M4 CPU seconds,
9.20 wall seconds and 44,974,080 bytes peak RSS.
The stored version caches values and uses the fact
that at a prime of valuation one the remaining
quotient must be square for the divisor parity
to be odd. It tries primes through 256 then falls
back to the previous count. This reproduced every
count in .61 CPU seconds, .63 wall and 44,990,464
bytes peak RSS. The production wheel already
removes these small factors. No target powers,
GPU, cloud or fitting.
