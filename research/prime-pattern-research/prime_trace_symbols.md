# A common period for the signed trace comparisons

## Protocol · 2026-12-19

On the [same grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) try the Jacobi
symbols of both sums and differences of \(U_i,U_j\)
at every slot for all \(0\le i,j\le J\). Include single
traces, both overall signs and all zero answers. A zero
symbol is a different observation from a [whole-label
collision](prime_trace_collisions.md). It can certify
compositeness for small nonzero arguments. Determine
the actual scope of the rejection rule.

First test whether all \(J(J+1)\) signed comparisons
with \(i>j\) can be reconstructed with at most \(4J\)
Jacobi evaluations per label even on composites. Look
for one common period of the entire symbol array on
the original anchor. Exploit the divisor structure of
the Pell sequence, estimate the period via homogeneous
cyclotomic factors and compare to multiplying all
the arguments separately.

* For \(J=8192\) try a **uniform** upper bound below
  .000066 for finding a prime in six attempts. Allow
  independent redrawing, retaining or rejecting draws
  on the available data and the same per-anchor residue
  budget. If it works, give a necessary list size and
  price full proof attempts with one independent replay.
* For \(J=4096\) grant the [prefix-28 menu](prime_trace_feature.md)
  with four million leading places, all quotients and
  order comparisons on the same anchor. For \(J=192\)
  grant the entire [spaced prefix-29 menu](prime_trace_spaced.md).
  Charge the symbols against the residue budgets. Try
  six-choice ceilings below .00007 and .00054 respectively
  on one draw. Retire each option if its proven ceiling
  falls below half, granting free computation.
* On small cases check integer identities and compare
  direct Jacobi computation with the basis formula and
  with a representative derived only from a common
  remainder. Use every \(N=7\bmod24,\ 7\le N<2048\)
  at \(J=24\), including prime powers, zeros and
  signs. Include the missing mod-three factor at
  \(J=1\) and a deliberately wrong division by a
  zero symbol. Compare the first 128 exact lcm values
  with a distinct construction by divisor recurrence.
  For the physical rows certify totient sums in two
  ways. No fitted rankings or statistical transfer
  from this arithmetic panel.

## Result

For the full \(J=8192\) menu on every slot, even
with arbitrarily many independent redraws selected
on these data, the probability of a true prime among
six attempted labels is **below .000066**. For half
odds a conservative lower bound is **46,043 list positions**.
The proof uses no prime-density or independence
assumption about labels. It assumes fresh uniform
anchors and specifies which information is visible.

Separate single-draw bounds when the predictor also
sees modular states from the actual proof are below.
All ceilings include arbitrary processing, independent
training, and binary proof feedback. The first prime
attempted must belong to the path on which all earlier
proofs failed.

| \(J\) | Bound on common period in bits | Other information | Six-choice ceiling |
| ---: | ---: | --- | ---: |
| 8,192 | 155,040,710 | Residue budget 156,000,000 per draw including symbols | .000066 |
| 4,096 | 38,764,042 | First reduction and 4,000,000 leading places | .000066 |
| 192 | 85,431 | Spaced second reduction | .000538 |

### Getting every signed comparison from four short lists

Write \(\alpha=2+\sqrt3\),
\(\alpha^i=U_i+\sqrt3 V_i\). The two integer sequences
obey the recurrence \(x_{i+2}=4x_{i+1}-x_i\), starting
at \(1,2\) and \(0,1\), respectively. Also put
\[
 A_i=U_{i+1}-U_i,\qquad B_i=(U_{i+1}+U_i)/3 .
\]
The latter is integral by \(U_i=(-1)^i\bmod3\).
For \(i>j\) take \(p=\lfloor(i+j)/2\rfloor\),
\(q=\lfloor(i-j)/2\rfloor\). Multiplying powers of
\(\alpha\) and its conjugate gives
\[
 \begin{array}{c|cc}
  & U_i+U_j&U_i-U_j\\ \hline
 i-j\ {\rm even}& 2U_p U_q&6V_p V_q\\
 i-j\ {\rm odd}&3B_p B_q&A_p A_q .
 \end{array}
\]
For example \(A_p=U_p+3V_p,\ B_p=U_p+V_p\).
Expanding the products with \(i=p+q+1,\ j=p-q\)
gives the odd row. These identities also give
\(A_i B_i=V_{2i+1}\), and \(2U_iV_i=V_{2i}\).

Take the Jacobi symbol modulo the original label
of each factor. On \(N=7\bmod24\) the symbols of
\(-1,2,3\) are \(-1,1,-1\), respectively. The four
lists \(U_1,\ldots,U_J\), \(V_1,\ldots,V_J\),
\(A_0,\ldots,A_{J-1}\) and \(B_0,\ldots,B_{J-1}\)
suffice. Multiplication preserves zeros. Equal indices
and the zero sentinel need only constants and singles.
One may evaluate the unreduced arguments or their
actual Euclidean remainders. Division by a symbol
which may vanish would be invalid.

For \(j=0\) the two columns are constants times squares,
so among units the signs of \(U_i\pm1\) give only the
known parity rule. Pair signs can genuinely vary, e.g.
\(U_8+U_6=8\cdot2521\), whose symbol on this grid
is \((N/2521)\) by reciprocity. For a nonzero argument
in this menu the absolute value is below every
physical label. A zero symbol proves compositeness
because a prime larger than the argument is coprime
to it. Ignore the identically zero comparisons for
that purpose. This test and the whole-label collision
test have different acceptance sets.

### Bounding the common period without generating the array

Set \(M=2J,\ L_M=\operatorname{lcm}_{1\le t\le M}V_t\).
The two product identities show every prime in the
four lists divides \(L_M\). Quadratic reciprocity
therefore determines every symbol from \(N\bmod L_M\)
and the known residue modulo 24. Multiplicities in
the arguments are fixed. This reasoning also handles
zero symbols. For example use any positive representative
of the joint class and evaluate ordinary Jacobi symbols
on it. Since \(N_e=A_e+ma\), the one residue
\(a\bmod L_M\) suffices for **all** slots. The period
may overstate the necessary information.

For \(s>1\) let
\(C_s=\Phi_s(\alpha,\alpha^{-1})\) with the homogeneous
cyclotomic polynomial. Then
\(V_t=\prod_{s\mid t,\ s>1}C_s\) by the difference
of powers. Each \(C_s\) is a positive integer, by
symmetry under conjugation and the product of positive
differences in Möbius inversion. Thus \(L_M\) divides
\(\prod_{s=2}^M C_s\), which suffices for the bound.

In fact there is equality. The addition identity
\(V_{m+n}=V_mV_{n+1}-V_{m-1}V_n\) and coprimality
of consecutive \(V\)'s give
\(\gcd(V_m,V_n)=V_{\gcd(m,n)}\) by Euclid on the
indices. For each prime power dividing some \(V_t\)
its first index divides every occurrence index, and
all multiples are occurrences. The valuation at a
prime is the sum of these indicators over its powers.
Möbius inversion therefore assigns each power to
exactly one \(C_s\), at its first index. This counts
precisely the valuation of the lcm through \(M\).

Put \(q=\alpha^{-2}\). In the Möbius formula
\[
 \log C_s=\varphi(s)\log\alpha+
              \sum_{h\mid s}\mu(s/h)\log(1-q^h)
\]
the absolute correction is at most
\(\sum_{h\ge1}q^h/(1-q^h)\le q/(1-q)^2=1/12\).
With \(\alpha<2^{1.9}\) the bit budget is at most
\[
 \left\lceil1.9\sum_{s=2}^M\varphi(s)
                  +(M-1)/(12\log2)\right\rceil .
\]
The [replay](prime_trace_symbols.py) used a totient
sieve and separately grouped all pairs \(1\le i\le j\le M\)
by their gcd. Both gave sums through \(M\), including
\(\varphi(1)\), of 81,599,338, 20,401,610 and 44,940
for the three rows.

### Redraws and simultaneous observations

In the first row allow any sequence of residue queries
per fresh anchor with combined lcm \(Q\le 2^{156000000}\)
including the common period. Specify the slots and
offsets before that anchor using only earlier permitted
observations and independent randomness. Permit adaptive
interleaving across draws, redrawing, retaining the
most promising outputs, independent random coins and
any processing of the answers. Only this transcript
and binary proof outcomes may reveal the anchors.

Fix the coins and construct the all-failure list,
treating every attempted proof as a failure without
consulting its actual result. Conditional on any
finite transcript of that construction, each queried
anchor is uniform on one progression modulo its own
\(Q\), and the constraints on different anchors form
a Cartesian product. Indeed the transcript fixes
every next query and every stopping decision. This
also applies at any finite list position when there
is no fixed bound on the number of draws. The same
anchor can be used at multiple positions.

Write \(K=2^n,\ n=166096853\). Every progression
has length \(s\ge\lfloor K/Q\rfloor\ge2^{n-156000000}\).
For the selected label the step \(mQ\) is smaller
than the label. The [explicit wheel and interval
bounds](prime_shared_distance.md) give
\[
 \frac{mQ}{\varphi(mQ)}
 \le1.782(25\log2)
   \left(1+\frac{1}{2(25\log2)^2}\right)
         \exp\left(\frac{156000000}{25\cdot2^{25}}\right)<38 .
\]
If a prime divides the step and first term the
progression has no prime labels. Otherwise interval
Brun–Titchmarsh bounds the conditional probability
of primality at each position by
\[
                p_*=\frac{76}{(n-156000000)\log 2}.
\]
For \(k\) positions the probability of any prime
is at most \(k p_*\), by averaging the conditional
bound and summing. With \(0.69314<\log2\), six
positions give below .000065157 and
\(46042p_*<1/2\). A full-list budget for 46,043
primary tests plus one alternate replay, 75 reserve
days and two hours is **4,863.98–6,075.70 single-T4
years** at the [modeled rates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md).
This prices the necessary list length. There is no
evidence this many attempts would suffice. Adaptive
redraws based on unrestricted extra information are
outside this argument.

For the second row use the [prefix-28 progression
decomposition](prime_trace_feature.md). The residue
budget extends to \(r=39000000\) because the same
wheel expression is below 34 at that exponent.
Take \(h=4000000\). The six-position upper bound is
\[
           12\cdot34/((52014624-h-r)\log2)<.000066.
\]
For the final row spend 85,431 of the 100,000
residue bits on the symbols and apply the [spaced
bound](prime_trace_spaced.md) directly. Both arguments
charge the information jointly on one anchor. They
give an average over that draw, without the uniform
redraw guarantee of the first row.

## Control results and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_symbols.py
~~~

The [checks](prime_trace_symbols.py) agreed on all
51,600 comparisons, including 6,679 zero symbols
but only 319 whole-label zeros. Dividing by a zero
sum symbol by pretending it was its own inverse
failed 1,348 times. At \(J=1\), 7 and 23 agree
modulo 8 and \(V_2=4\) but give opposite symbols
for 3. The known mod-three condition matters.
The first 128 lcm values matched the independent
divisor recurrence. The run used .19 M4 CPU seconds,
.21 wall seconds and 25,952,256 bytes peak RSS.

For \(J=8192\) the direct signed pairs across the
grid require 1,126,037,345,796,096 Jacobi evaluations.
The four lists require at most **549,755,813,888**,
a factor of 2,048.25 in evaluation count. This omits
generation of the recurrences, grid and label residues,
and the subsequent products or direct processing of
the lists. Expanding every pair still requires the
quadratic output count. The count ratio is separate
from the probability and hardware prices. The bounds
grant all symbol work for free.
