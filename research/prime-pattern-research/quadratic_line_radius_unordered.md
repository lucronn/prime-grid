# Strict order and a single common nonsquare residue

## Protocol · 2026-12-18

The [planted contribution](quadratic_line_radius_wheel_plant.md)
is an artifact of the orientation off the target.
Replace it by \(d<e\) everywhere, including the
\(d=1\) shell unless explicitly deleting terminal
pairs. Use product precision \(c\ge14\) to remove
every alias at drop seven and omit the character
weights. Keep both split classes modulo eight,
the unit test at three and the original 8,192
tags. Try to retain nonzero power-basis support
at every center through \(r=104125000\).

* At the center take \(p=11\cdot19\) or
  \(11\cdot59\) and require \(m_t=pf^2\).
  Force every \(m_s\) to be a nonsquare modulo
  seven and each other slope to have two assigned
  prime divisors to exponent one with equal
  Legendre signs at seven. Predict that these
  suffice even for arbitrary remaining powers.
  Check the prime supply by averaging signed
  squarefree discriminants in a parity class
  near \(2^{32}\). Use interval logarithms to
  verify the 64-bit prime ceiling, lift count
  and both ends of the usable precision range.
* Use odd \(a=29,31,33,35\), \(U=7,21\),
  slopes 1 and 3, both centers, and \(r=0,1,2\).
  Use \(c=4\), a wide displacement window
  \((-X^2/256,0)\), and \(h\) the first power
  of three above \(X^2/8\). Take the first two
  matched auxiliary primes above seven through
  127 avoiding \(pU\), one CRT class, up to 128
  successive lifts and at most three successes
  per case. Compare strict pair parities by
  explicit divisor lists with and without the
  trivial pair. Test the active-class shift and
  the exact displacement valuation. Check for
  an alias on losing one bit by a separate
  product-window test on the production constants.
* Exhaust the nonsquare-residue implication on
  all odd products \(1\bmod8\) below 65,536
  with unit at seven. Seek failure when the
  two Legendre signs differ or the common
  residue is square. Check the earlier planted
  example 2,465 and the center with just its
  two prime factors. One thread, no target
  powers, accelerators or predictive data.

## Result for the unweighted expression

Use \(a=166096417,\ X=2^a,\ A=X-1,\ U=Lu\)
and all \(N_s=A^2-XU^2s^2\) of the
[complete radius](quadratic_line_radius.md).
Take \(h=3^{209590335}\) with \(\zeta\) of
order \(3h\) and \(\omega=\zeta^h\). On the
symmetric [boxes](quadratic_line_radius_ternary.md)
with or without the trim take
\[
 V=\sum_s\beta_s
 \sum_{\substack{d<e,\ d=e=\pm1\bmod8\\
                  3\nmid de,\ de=1\bmod 2^c}}
                \zeta^{de-N_s}.
\]
Use all positive factors, including \(d=1\).
Here \(14\le c\le a\), and the low bits and
\(\zeta\) are shared by all the labels. Since
\(2^{14}h>2X^2\), every term in the final
scalar projection satisfies \(de=N_s\).
Hence the [scalar answer](quadratic_line_radius_wheel_chart.md)
is unchanged by this choice of orientation.
The same argument using only the product
window loses its guarantee at 13 bits, since
\(2^{13}h<23X^2/16\).

Take the trace down by \(3^r\) to the degree
\(H=h/3^r\) extension of \(F=\mathbb F_{2^{32}}\).
For **every seed, every one of the 8,192 centers**
\(t\) and every indicated \(r\), set
\[
 E(r,c)=a-26-c-64\cdot16382-
                   \lceil(r+1)\log_2 3\rceil.
\]
Whenever \(E\ge20\), more than \(2^{E-1}\)
indices prime to three have coefficient exactly
\(\omega^{-1}\beta_t\). The table gives lower
bounds uniform from zero to the stated depth.

| Last depth | Support exponent at \(c=14\) | Largest \(c\) covered |
| ---: | ---: | ---: |
| 0 | 165,047,926 | 165,047,921 |
| 30,000,000 | 117,499,051 | 117,499,046 |
| 102,000,000 | 3,381,751 | 3,381,746 |
| 104,000,000 | 211,826 | 211,821 |
| 104,125,000 | 13,706 | 13,701 |

In these ranges the element has full degree
\(H\), and each fixed nonzero binary linear
projection applied coefficientwise has more
than \(2^{E-1}\) nonzero bits. The optional
small-prime exclusions in the previous work
would kill the center used here. This argument
uses just the stated filters.

### Two primes per inactive slope

For a displacement \(-X^2/2^{20}<v<0\)
divisible by \(2^c\), put \(m_s=N_s+v\).
Each lies in \((1,X^2)\). Require
\(v_3(v)=r\), so that the [trace formula](quadratic_line_radius_wheel_support.md)
gives index \(H+v/3^r\) prime to three and
phase \(\omega^{-1}\). Since \(2^ch>2X^2\),
the products at this index are exactly \(m_s\).
All their unordered pairs fit, including the
terminal pair in the restored first shell.

Choose \(p=11\cdot59\) or \(11\cdot19\)
and set \(m_t=pf^2\), with \((f,7p)=1\).
Both choices are one modulo eight. Use the
first for required center class one modulo
three and the second for class two. Both
are nonsquares modulo seven. Because \(7\mid U\)
all \(m_s\) have the **same nonsquare value**
at seven. Thus no diagonal occurs. Both primes
in \(p\) have \((2/p_i)=-1\), so counting
positive split pairs at the center gives
\(\tau(f^2)\), odd.

For another slope assign two distinct primes
\(q_1,q_2>2^{20}\) which divide \(m_s\) exactly
once and satisfy
\[
 (q_1/7)=(q_2/7).
\]
The quotient \(m_s/(q_1q_2)\) is nonsquare
modulo seven. Consequently a third distinct
prime has odd exponent. For each of the three
primes pair the allowed divisor exponents
\(0,1\), then \(2,3\), and so on. Every cube
of eight choices has zero, four or eight split
divisors by multiplicativity of \((2/d)\).
Dividing by two gives an even number of split
pairs. This proof permits higher odd exponents
on the third prime and gives zero also if the
unit test at three removes the product.

### Auxiliary primes below \(2^{64}\)

At each inactive \(s\), set
\(\Delta=2(s^2-t^2)\). Find three fresh
primes at which \(p\Delta\) is a nonzero
square, then retain two with matching signs
at seven. Exclude primes through \(2^{20}\),
all prime divisors of \(U<\sqrt X\), and all
previously chosen primes. The count is below
\(2^{20}+a/40+3\cdot8191<2^{23}\). There
is no need to exclude the divisors of \(A\).

Let \(D\) be the signed squarefree part of
\(p\Delta\), with \(0<|D|<2^{39}\).
Every prime of \(p\Delta\) is below \(2^{20}\)
by factoring \(s^2-t^2\). Use all \(z\)
opposite in parity to \(D\) in
\[
         3\cdot2^{30}\le z<2^{32}-65 .
\]
There are at least \(T=2^{29}-33\) of them.
The odd integers \(z^2-D\) lie strictly
between \(2^{63}\) and \(2^{64}\), including
negative \(D\). At an odd prime dividing \(D\)
there is at most one root modulo the prime
and none modulo its square. At other odd
primes there are at most two roots at each
power by simple lifting.

Use the [factorial argument](quadratic_line_radius_wheel_support.md)
at \(M=2^{30}\). The integer factorial part
costs at most \(30M\) bits before removing
the prime two. Each prime through \(M\)
costs at most 30 bits for the floor errors
and 60 more for the geometric tail. Larger
primes have \(\log_2 q/(q-1)\le30/(M-1)\).
Subtract the contribution one of the prime
two from the full sum. The odd forbidden
primes therefore satisfy
\[
        \sum\frac{\log_2 q}{q-1}
            \le30+2^{23}(90/M+30/(M-1))-1<30.
\]
The progression step two is invertible at
every such prime. Their mean contribution
with multiplicity to \(\log_2(z^2-D)\)
is below \(60+128\cdot2^{23}/T<63\).
Thus some value has a fresh prime divisor,
at which \(p\Delta\) is a nonzero square.
Repeat the proof, discarding also the unused
third prime at each slope. This is an existence
argument, with no large list needed in the test.

### Lift count and active tags

For fixed \(t\) solve one class of \(f\)
at each of the following coprime moduli.
\[
 \begin{array}{ll}
 pf^2=1 &\pmod {2^c},\\
 pf^2=N_t+3^r &\pmod{3^{r+1}}\quad(r\ge1),\\
 pf^2=2N_t &\pmod3\quad(r=0),\\
 pf^2=XU^2(s^2-t^2) &\pmod q
        \quad(q\text{ assigned to }s).
 \end{array}
\]
The dyadic root exists since \(p=1\bmod8\).
The odd unit at three is square after dividing
by the chosen \(p\), and the auxiliary condition
follows from \(X=2(2^{(a-1)/2})^2\).
The real interval
\(\sqrt{(N_t-X^2/2^{20})/p}<f<\sqrt{N_t/p}\)
has length greater than \(X/(2^{21}\sqrt p)>
2^{a-26}\). Thus it contains at least \(2^E\)
consecutive progression members.

For each auxiliary \(q\) just one class of
the progression index makes \(q^2\mid m_s\),
by the nonzero derivative after removing \(q\)
from the step. Each prime of \(7p\) also
forbids one class. On a block of \(2^E\)
the total fraction lost is at most
\[
 1/7+1/11+1/19+16382/2^{20}
                   +(16382+3)/2^E<.32.
\]
Distinct positive \(f\) give distinct indices
since the displacement interval is shorter
than \(h\).

Deleting all terminal pairs changes the
coefficient to
\(\omega^{-1}(\beta_t+\sum_{s\in S}\beta_s)\).
Here \(S\) is the entire list for \(r\ge1\),
or the slopes with \(N_s=N_t\bmod3\) at
\(r=0\). This follows directly from the
three-unit condition. A correction at coordinate
zero cannot change these other coordinates.
The [rank tests](quadratic_line_radius_wheel_plant.py)
verify shift nonmembership and rank 32 on
each of the three possible classes. Multiplying
by \(\omega^{-1}\) preserves rank. Any nonzero
linear bit therefore detects at least one
center, and the nonmultiple-of-three indices
preclude the unique maximal proper subfield.

## Replay and scope

The [single-thread replay](quadratic_line_radius_unordered.py)
uses the [standard command](quadratic_line_supply.md).
Its 7,021 products gave 1,673 sufficient
prime pairs, 46 with a higher odd exponent.
With mismatched signs 1,214 wrong parities
occurred, and with a square common residue
1,172. At 2,465 the strict count is even
while the old selector is odd. There were
100 CRT witnesses on 41 of 48 miniature
classes and 3,476 split pairs. The seven empty
classes were retained in the count. The tests
rejected 36 nonunits and nine repeated factors.
There were 52 centers of class two at three,
and 19 cases with an inactive slope at three.
The M4 used .60 CPU seconds, .64 wall seconds
and 61,882,368 bytes peak RSS. A prime-researcher
independently checked the odd-exponent argument
and sharpened the prime supply to 64 bits.

Even at depth 104,125,000 and \(c=14\),
one bit per indicated index takes over
\(2^{13639}\) years at 320 GB/s. The next
trace discards these specific witnesses.
The bound applies to materializing this
representation. Direct aggregation of the
scalar and seed selection remain separate
problems. No label enrichment or end-to-end
saving follows from this calculation.

## Follow-up protocol · any binary subset

The [new probability bound](quadratic_line_radius_moments.md)
permits a single untwisted parity and up to 13
descent calls. Set all selected slope weights
to one. Check the original 8,192 slopes, both
three-unit classes and every nonempty subset
including arbitrary singletons. Predict that
deleting terminal pairs loses exactly two
dimensions from the previous witness family
at depth zero when \(3\nmid u\). Try to
replace these two dimensions by making
**every** shifted product have even split-pair
parity. Require the same uniform support
exponent for every nonempty subset. Compare
the result with an arbitrary simultaneous
change of basis among the label outputs.

At \(a=41,43,45\), \(U=7,21\), take four
slopes 1, 3, 5, 7 and depths zero through
two. Use every possible active three-unit
class, three fresh small primes above seven
per slope, \(c=4\) and \(h\) the first power
of three above \(X^2/8\). Use the first
admissible lift among at most 128 in the
interval \((-X^2/256,0)\). Verify direct
unordered split-pair parity, the column after
terminal deletion, and the binary rank with
and without the extra columns. Check every
nonzero mask on these four positions. This
replay uses small exact controls only.

### Every nonempty subset has the same support guarantee

Form a matrix over \(F\) with one row per
slope containing its untagged power-basis
coefficients at the indicated relative level.
The result is stronger than the guarantee for
individual bits after tagging. Before tagging
or selecting, this matrix has **rank 8,192**,
and every nonzero linear combination of its
rows has more than \(2^{E-1}\) nonzero
entries. This holds even with terminal
pairs deleted. It includes every nonempty
parity subset that can be chosen during
descent, at the full range of \(r,c\) above.

Divide the known columns by \(\omega^{-1}\).
With terminal pairs the constructed columns
are the standard basis vectors \(e_t\).
Without them, partition the slopes into
the active sets \(S\) as above. There is a
single block of 8,192 except at \(r=0\)
and \(3\nmid u\), where the blocks have
sizes 2,731 and 5,461. The columns then
are \(e_t+\mathbf1_S\) for \(t\in S\).
The matrix on a block is identity plus the
all-ones matrix. In characteristic two its
kernel is zero for an even block and the
span of \(\mathbf1_S\) for an odd block.

To restore the missing directions, choose
one displacement class per block. Prescribe
\(v=0\bmod2^c\), the same ternary condition
as before, and \(v=-N_s\bmod q\) at three
distinct fresh primes for each slope,
24,576 in all. The [binomial count](quadratic_line_radius_wheel_plant.md)
supplies these in \((2^{20},2^{29})\).
In the same negative displacement interval
there are at least \(2^{E'}\) consecutive
CRT lifts for
\[
 E'=2a-20-c-29\cdot24576
             -\lceil(r+1)\log_2 3\rceil>E .
\]
At each assigned \(q\) reject the one
class modulo \(q\) of the lift index that
would give a second power. Even allowing
one endpoint per exclusion, fewer than
\(24576(2^{-20}+2^{-E'})\) of the lifts
are lost. This is below one half.
Every product has even split-pair parity
before deleting its terminal pair. Thus
after deletion the column is precisely
\(\mathbf1_S\). This also works on a singleton
block. The resulting column types span all
rows. Each type used has more than \(2^{E-1}\)
copies, so some type must be detected with
at least this multiplicity by any nonzero
linear combination. In particular even choosing
a new basis of the label outputs before
materializing the columns cannot give a
sparse nonzero row in this range.

The added test called **subset_checks()**
in the [same script](quadratic_line_radius_unordered.py)
verified 21 supplemental columns on 2,408
split pairs, with 11 second-power rejections.
Of 270 nonzero mask tests, nine needed the
extra columns. The M4 used .46 CPU seconds,
.50 wall seconds and 68,583,424 bytes peak RSS
on this addition. This checks the strict-order
representation only. A method computing the
final parity directly need never read any of
these nonzero columns.
