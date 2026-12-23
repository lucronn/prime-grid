# Trading start width for two unrestricted dilation layers

## Protocol · 2026-12-19

Try to reduce the [unrestricted dilation count](quadratic_line_radius_strip_singular_grid_cmspinliftgcd.md)
to two layers while retaining 24 answers with a modeled
floor above one half. Identify the **whole label** parity
for depth \(r\), rather than charging every occurrence
of a high prime power. Predict that the only extra marks
at \(L=2^{r+1}\) have the shape \(P^a b^L\), where
\(P\) is prime, \(a\) odd, \(b>1\) and \(P\nmid b\).
Remove small \(P\) by the pure power above two and large
\(b\) by direct congruences. For \(1<b\le2048,L=8\)
try the existing odd ideal upper sieve on the residual
\(P^a\). Require a total debit below .001 across all five
groups with no assumptions on where the false marks lie.
Test if the same width argument could cover one layer.

Keep the [24-question plan](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
and its conservative adverse prime moments. Check TF40
with widths 2,753,536, 5,130,000, 10,100,000, 19,600,000
and 37,000,000, and TF42 with widths 1,180,672 and
1,310,000. Keep the old theoretical sieve levels for
the terminal loss bounds. Charge chunked start reduction,
one hour of projected setup, proof and replay, 75 days
reserve and the original .002 acquisition debit in addition
to the new one. Compute the required overall evaluation
rate before recommending any further work.

Test the parity criterion at every small signed label
at heights 3–7 then 8–11 against explicit one-sided
divisor sums. Include constructed powers and repeated
cores spanning several multiples of \(L\), using small
exponents independently of the actual height. Price the
analytic endpoints by rational arithmetic and compare
the old floor calculation with the existing code.
Check the failure of the coarser all-eighth-powers debit
and of dropping the core exponent test. No production
powers, fitting, timing extrapolation from tiny marks
or physical sieve.

## What can actually change a parity

Use \(K=166490646,\ H=2K+3\) and the selected labels
\(N=2^H-w^2>0\), \(w=1\bmod4,\ N=2,3\bmod5\).
Each prime dividing \(N\) is one or seven modulo eight.
For \(r\ge0\), let \(L=2^{r+1}\). In the
[one-sided formula](quadratic_line_radius_strip_singular_grid_cmspinliftgcd.md)
use the integer histogram
\[
 F_r(N)=\sum_{\substack{d\mid N\\ d=1\bmod8}}\chi_{-40}(d)
 \#\{a_1,\ldots,a_r>0:a_1^2a_2^4\cdots a_r^{2^r}\mid d\}.
\]
Set the value to zero off selection. In particular the
two-layer calculation uses only \(a_1^2a_2^4\mid d\).
It can also be written as a sum of ordinary counts on
\(N/(a_1^2a_2^4)\). Both [reverse anchors](quadratic_line_radius_strip_singular_grid_cmspinlateanchor.md)
are zero for this histogram, since an inert prime of
exponent one at the literal zero address remains present.

For every selected label the following is exact:
\[
 \boxed{F_r(N)=1\bmod2
 \iff N=P^a b^L,\quad P\text{ prime},\quad P\nmid b,\quad
            a\text{ odd},\quad \lfloor a/L\rfloor\text{ even}.}      \tag{1}
\]
Indeed the local series of the tuple count modulo two is
\((1+x)/(1+x^L)\). For \(p^e\parallel N\) the allowed
exponents of \(p\) in \(d\) are zero or one modulo \(L\).
There are \(t_p=2\lfloor e/L\rfloor+1+[L\nmid e]\)
choices. At least one prime seven modulo eight has odd
exponent in \(N\). Its list consists of complete even/odd
pairs, so exactly half the choices have \(d=1\bmod8\).
The parity is that of \(\prod t_p/2\). There must be
exactly one exponent outside \(L\mathbb Z\), necessarily
odd, and the corresponding \(t_P/2\) must be odd.
This proves (1), including the case \(P\) itself repeats.

Every prime is marked. The [scheduled windows](quadratic_line_radius_strip_singular_grid_cmlength.md)
exclude proper powers. Thus a wrong mark there requires
\(b>1\). The direct union over all eighth powers at a
lag-22 root gives an unusable leading term
\(2\cdot28471879/7^8>1\). Requiring the residual to be
a power of one large prime reduces that bound.

## A uniform estimate at two layers

Use \(W=37000000,\ M=W-75=36999925\) and \(0\le v<2^M\)
uniformly. The coordinates are
\[
 w_i=1+(27+90v)2^{K-W-1}+i2^{K-a_0-1},\quad a_0=22,21,20.
\]
Selection at five is independent of \(v\). The slope in
\(v\) is a unit at every possible prime factor.

**Small cores.** At a fixed lag the expected number of
marks with \(P<2^{M-64}\) is at most \(2^{-64}\) per
group. Write \(N=P u^2\) with \(u=P^{(a-1)/2} b^{L/2}\).
By the [pure-power argument](quadratic_line_radius_strip_singular_grid_cmdebris.md)
there is at most one such label for a given \(P\).
Indeed \(P=7\bmod8\), so two splits and
\((w_i+u\sqrt{-P})/2\) generates a pure power of a prime
over two of norm \(2^{H-2}\), by its odd trace.
Conjugation and the two units leave \(|w_i|\) fixed.
The sign convention and disjoint starts fix the slot
and start. Divide the number of possible cores by \(2^M\).

**Large cofactors.** For the rest
\[
   b<2^{(H-M+64)/L}\le 2^{M-128}                              \tag{2}
\]
as \(9M-H-64-8\cdot128=16942\) at \(L=8\).
Let \(a(b)=2^{\omega(b)}\) on active support, zero
otherwise. Every \(b^8\mid N\) has exactly \(a(b)\)
root classes by CRT. At a single slot the charge above
\(b=2048\) is bounded by
\[
 \sum_{2048<b\le2^{M-128}}a(b)(b^{-8}+2^{-M})
          \le 1/(6\cdot2048^6)+2^{-128}.
\]
Use \(a(b)\le b\) for the main term and the
[active-root bound](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md)
for the endpoint term.

**Small cofactors.** For \(1<b\le2048\) factor out
\(s^2=b^8\) in each root class. The quotient \(P^a\)
avoids all primes up to \(2^J\), \(J=\lfloor M/2\rfloor-512
=18499450\). This remains true for \(a>1\). In the
progression parameter of this root class, at \(p\mid b\)
the quotient polynomial has a single root with nonzero
linear coefficient, since \(p\) is odd and both the slope
and \(w_i\) are units. At all other active primes it
has the usual two roots. As \(s=b^4\le2^{44}\), the
[odd ideal upper sieve](quadratic_line_radius_strip_singular_grid_cmdebris.md)
gives a denominator at least
\[
        I/1.861,\qquad I=.6232\cdot.6931\,(J-20)/2
                      =3995321.1571228 .
\]
The prime support bound for \(s\le2^{46}\) applies.
The combined extra one per class and the Selberg endpoint
terms are below \(2^{-920}\) per slot since
\(2J-M+46+2\cdot26+1\le-920\) and
\(1+J\log2<2^{26}\). Thus the short charge per slot
is at most
\[
 \frac{1.861}{I}\sum_{1<b\le2048}\frac{a(b)}{b^8}+2^{-920}.
\]
The finite sum is .000000347248045206854 to the displayed
precision. At the largest group the short charge is below
.000004606 and the large-cofactor charge below
\(6.44\cdot10^{-14}\). Summing over **all five groups**,
85,415,635 selected slots and five small-core charges
gives **less than .000013816**. This bounds any incorrect
mark in the entire schedule, including adaptive subqueries.
It uses no stochastic assumption on prime occurrence.

For the other rows below satisfying (2), \(L\ge16\).
The simpler union over prime divisors of \(b\) charges
at most \(2\cdot7^{-L}(1+7/(L-1))+2^{-128}\) per slot
after small cores. The two baseline rows can instead use
the stronger earlier high-power bounds. For \(r=1,L=4\)
even \(5M\ge H\) is impossible under \(3W\le K-7\).
This is a limit on the present endpoint argument.

## Conditional price on one T4 and one M4

Keep the conservative [24-answer plan](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
at TF40 with \(\delta=672\) or TF42 with \(\delta=288\).
For each new width retain the corresponding theoretical
Selberg level \(Y=2048\delta\) in the terminal loss
calculation. Its proof needs \(W\ge2Y+1024\), since
the rounding term is proportional to \(2^{75-W+2Y}\).
The relative slot displacements, the unit slope at active
primes, the three classes at five, and the size and
distance bounds still hold. Every tested \(W\) is divisible
by four and satisfies \(K-W>2W+7\). Use five independent
starts at lags 22, 22, 21, 20, 20. The 5% adverse genuine
prime moment hypotheses must hold **on the chosen new
start population**. The conditional floors below subtract
.002 once for acquisition and the separate error above.

Use one physical sieve of the reached bin, with the
[chunked start model](quadratic_line_radius_strip_singular_grid_cmstretch.md)
for widths above seven million bits. For \(c\) chunks
charge \(2c+2+[c>1]\) microseconds per active prime,
plus the generation, strike and list costs of the
[earlier sieve](quadratic_line_radius_strip_singular_grid_cmdeep.md).
Allow one hour for all address and decoder setup and
75 reserve days. The setup and recombination rates are
assumptions. Keep the proof and independent replay model
with the height adjustment, .0066899224 seconds per square
equivalent and zero to .001 seconds per linear operation.
Annual allowances pool the 24 queries. Floors and
per-answer allowances are rounded down.

| Sieve | Width | Layers | Conditional floor | M4 sieve days | Proof and replay T4-days | T4-days per answer |
|---|---:|---:|---:|---:|---:|---:|
| TF42 | 1,180,672 | 8 | .50059821 | 5.954 | 52.97–61.22 | 9.2827–9.6264 |
| TF42 | 1,310,000 | 7 | .50059821 | 5.954 | 53.11–61.41 | 9.2745–9.6205 |
| TF40 | 2,753,536 | 6 | .50100608 | 1.547 | 54.68–63.62 | 9.3663–9.7388 |
| TF40 | 5,130,000 | 5 | .50100608 | 1.547 | 57.26–67.25 | 9.2150–9.6312 |
| TF40 | 10,100,000 | 4 | .50100608 | 2.632 | 62.66–74.84 | 8.8535–9.3610 |
| TF40 | 19,600,000 | 3 | .50099854 | 3.355 | 72.98–89.35 | 8.2188–8.9007 |
| TF40 | 37,000,000 | 2 | .50099227 | 5.525 | 91.89–115.93 | 7.0209–8.0225 |

The last row buys a two-layer target at the cost of a
larger input and longer proof chains. The absolute time
for computing the restricted sum is unknown. An explicit
loop over \(a_1\) alone still takes at least \(2^K\)
iterations on some first norms of every unsieved root,
by the [seven-divisor construction](quadratic_line_radius_strip_singular_grid_cmspinliftgcd.md).
These projections concern computation through proof and
independent replay. No journal time is included.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspindilationprice.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspindilationprice.py)
matched 13,872 explicit one-sided sums at 3,468 selected
labels. Relative to the prime-power bit, the counts of
disagreements at zero through three layers were 104, 2,
0 and 0. On 24,759 constructed \(7^a41^b\) exponent
pairs all predictions matched and dropping the core
exponent condition gave 252 errors. The price replay
reused the existing conservative primality recursion
and reproduced its baseline costs after the setup
adjustment. Independent review checked the whole-label
test, core uniqueness, endpoint inequality and the
rough quotient argument. Timed **.22 M4 CPU seconds**,
.23 wall and 23,527,424 bytes peak RSS. No full powers,
GPU, cloud or training.

## Follow-up protocol · removing the norm orientation

Try a different scalar with a fixed four-bit modulus for
the two-layer plan. Predict that for \(N=7\bmod8\) on the
selected shell, \(F_r(N)\bmod2\) is the bit of the
\(L\)-fold ordered divisor function at \(L=2^{r+1}\),
after dividing by \(L\). Check by direct divisor convolution
on all nonsquare odd integers through 4096 where the
local test makes sense, on the same signed shells by the
binomial product, and on the constructed core powers.
Include depth zero and at least two lifts. Independently
examine the first exponent at which a truncated product
of fewer unrestricted tuple variables could differ on
the entire class \(N=7\bmod8\).

### A single ordered divisor sum modulo sixteen

Write \(\tau_L(n)\) for the number of ordered factorizations
into \(L\) positive factors, including ones. On every
selected label,
\[
       \boxed{\tau_L(N)=L F_r(N)\pmod {2L}}.                    \tag{3}
\]
For a local exponent \(e\) the factor
\(\binom{e+L-1}{L-1}\) has valuation given by the carries
in adding \(e\) to \(L-1\) in binary. There are no carries
exactly when \(L\mid e\). For odd \(e\) there are at least
\(\log_2 L\) carries, with equality just when the next
digit of \(e\), the parity of \(\lfloor e/L\rfloor\), is
zero. Every nonsquare has an odd exponent. Thus
\(\tau_L(N)\) is divisible by \(L\), and the remaining
bit is exactly (1). This carry proof of the local criterion
also works for nonsquares outside the shell.

In particular the 37,000,000-bit width requires only
\[
     \sum_{\substack{w=w_0\bmod 2^{m+2},\ w^2<2^H\\
                     2^H-w^2=2,3\bmod5}}
                    \tau_8(2^H-w^2)\pmod {16}
\]
for any requested parity. The result is zero or eight.
It needs neither divisor orientation nor a coprimality
test. The short modulus applies to the complete parity
sum. Substituting four bits in intermediate integer
divisions of a difference decoder would need a separate
argument. The binomial formula proves the identity and
does not provide a cheap way to obtain the whole sum.

### Minimality within unrestricted tuple products

Consider on the full congruence class the same one-sided
sum with \(u\) arbitrary fixed positive exponents
\(\lambda_i\) in the tuple divisibility test.
On \(7\cdot41^e\), \(0\le e<L\), selection is automatic.
Only the divisors \(41^j\) have the first orientation.
Requiring the bit one at zero and zero through \(L-1\)
gives the formal series condition over \(\mathbb F_2\)
\[
 (1+x)^{-2}\prod_{i=1}^u(1+x^{\lambda_i})^{-1}
        =1\bmod x^L .
\]
One geometric factor counts the unused exponent of 41,
the other the final sum over \(j\). Inverting gives
\(\prod_i(1+x^{\lambda_i})=\sum_{j<L/2}x^{2j}\bmod x^L\).
There are at most \(2^u\) subset terms. Thus \(u\ge r\).
Equality forces distinct subset sums exactly the even
integers from zero through \(L-2\); sorting the exponents,
each must be the first missing even integer, hence
\(2,4,\ldots,2^r\). In particular two tuple variables
are minimal for this eight-exponent requirement on all
such labels. This says nothing about an approximation on
a smaller screened population.

The follow-up checked 8,064 ordered convolution cases
through 4096 and the binomial version on the same 13,872
label tests and 24,759 exponent pairs. Independent review
also reproduced the .000013815667342 total debit, the
5.5253265 sieve days and the 7.0209848–8.0225668
T4-day allowances. Additional replay **.25 M4 CPU seconds**,
.26 wall and 23,838,720 bytes peak. Both runs together
used **.47 M4 CPU seconds**, .49 wall.
