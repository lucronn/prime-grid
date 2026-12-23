# The primitive fraction at every low signed address

## Protocol · 2026-12-19

Seek a uniform estimate after imposing the entire primitive
condition, including composite squarefree divisors in Möbius
inversion. Let \(K=166490646\), \(r=K-s\), \(1\le s\le128\)
fixed suffix signs in the [tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Set \(Y\) by \(5^Y=z\bmod2^{m+2}\). For every choice of
the suffix and \(y\bmod2^m\), \(2\le m\le K/3-300\), predict
\[
  \left|\Pr(\gcd(t,b)=1\mid Y=y\bmod 2^m)-
     \prod_{p=\pm1\bmod8}
        \left(1-\frac{2}{p(p+(\frac{-10}{p}))}\right)\right|
        < 2^{-64},
\]
where the product is over primes, the signed words are
uniform and \((t,z,b)\) is the [even spin](quadratic_line_radius_strip_singular_grid_cmspinmark.md).
Check that this leaves a uniform lower bound above \(1/8\)
on failure of any nonzero fixed prefix XOR mask to have
constant log response modulo eight, through \(m=10405655\).
Distinguish the primitive condition on the original input
from any condition imposed after changing signs.

Use the [matrix phases](quadratic_line_radius_strip_singular_grid_cmspinpanels.md)
for all frequencies of order at least four, the [signed
and unsigned walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
for the two global terms, and a uniform
[divisor tail](quadratic_line_radius_strip_singular_grid_cmspintail.md)
for the rest. Test both physical endpoints of each bound.
Do not assume separate signs at different primes. Check
composite products by an independent local count and sum the
absolute truncation error. Compute the infinite product with
an explicit remainder using two finite Euler cutoffs and
Hurwitz zeta ball arithmetic. Check it independently by a
direct product through 65,536 with a rational tail bound.
Include the controls that change the character, the number
of poles, and treat divisibilities as disjoint. Test every
small signed slice for free lengths 6 through 9, then 10
through 12, with suffixes of one and two signs. Compare
integer spins and the tree on composite intersections and
all primitive counts. Reject each exact identity on its
first discrepancy. Price the accuracy still needed to
determine the requested parity.

## Result

For a fixed suffix of \(s\) signs and a fixed log residue as
above, the primitive fraction of the raw words satisfies
\[
 \boxed{\displaystyle
 \left|\Pr(c=1\mid Y=y\bmod2^m)-C\right|<2^{-80},\quad
 C=\prod_{\substack{p\ {\rm prime}\\p\equiv\pm1\bmod8}}
           \left(1-\frac{2}{p(p+\epsilon(p))}\right),\qquad
 \epsilon(p)=\left(\frac{-10}{p}\right),}                      \tag{1}
\]
where \(c=\gcd(t,b)\). The constant is
\(0.946687053508148402271621531801285752667\) to the digits
shown up to rounding of the last place. All \(2\le m\le
55496582\) are covered. This is a deterministic counting
estimate, uniform in the target. It is a probability on
representations. Different representations of the same
integer enter with their actual multiplicity.

### A common set of signs modulo a squarefree integer

Keep the notation of the [walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md).
On the normalized shell \(X_p\) in coordinates
\(2^{-K}(z,u,v)\), content divisible by an odd prime \(p\)
means exactly \(u=v=0\). This follows from the [two-flip
identity](quadratic_line_radius_strip_singular_grid_cmspinmark.md),
since the odd palindrome has pure coordinates \(2u+v,2u-v\)
with odd gcd equal to \(c\). Here and below an integer pair
inside a gcd means the positive gcd, regardless of signs.
Only primes congruent to \(\pm1\bmod8\) can occur by
\(z^2=2^{2K+3}\bmod p\). The two poles on \(X_p\) become one
point on its antipodal quotient.

For squarefree \(q>1\) supported on these primes use the product
of the separate antipodal quotients. Each sign acts simultaneously
on the factors. The pullback to \(X_q\) is isometric for the
uniform measures and intertwines both walks, since each fiber
has \(2^{\omega(q)}\) points and coordinate negations commute
with every step. The uniform measure gives the content point mass
\[
               \beta(q)=\prod_{p\mid q}\frac{2}{p(p+\epsilon(p))}.
\]
Set \(\beta(1)=1\). The fixed suffix is a permutation. Thus the
joint content probability is one matrix entry of the conditioned
walk. In the ordinary counting norm each point has unit norm.
The operator bound is unchanged by a common normalization of the
inner product.

Write \(Q=2^m,\ a=2^{(3m-r)/2},\ D_r=(r+1)2^{-r/2}\).
The [high-frequency estimate](quadratic_line_radius_strip_singular_grid_cmspinpanels.md)
gives
\[
 \begin{split}
 |Q\Pr(Y=y\bmod Q)-1|&<a,\\
 |Q\Pr(Y=y\bmod Q,\ q\mid c)-\beta(q)|&<a+2D_r.
 \end{split}
\]
The latter uses the signed and unsigned estimates on the
same product graph. The signed term has no constant component
on the shell. More generally a subset of \(J\) points in place
of the content point costs \(\sqrt J\) on the second right-hand
side, by the norm of its indicator. All bounds hold uniformly
in the squarefree modulus. Dividing by the first probability
gives
\[
      |\Pr(q\mid c\mid Y=y\bmod Q)-\beta(q)|
          \le(2a+2D_r)/(1-a)<4\cdot2^{-386}.                \tag{2}
\]
Here the first vertical bar inside the probability means integer
divisibility. Indeed \(3m-r\le-772\) and \(r\ge166490518\).
For \(q=1\) the error vanishes.

### Absolute error after inversion

Take \(R=2^{288}\). Sum (2) with Möbius signs over \(q\le R\).
Even the sum of absolute errors is below \(2^{-96}\).
On the true words the absolute mean loss from larger \(q\)
is below
\[
              2^{-86}+2^{-114}+2^{-1000000}
\]
by [the four divisor ranges](quadratic_line_radius_strip_singular_grid_cmspintail.md).
The other tail, in the product measure, is below \(8/\sqrt R\)
because
\[
 \sum_{q\ {\rm squarefree}}\sqrt q\,\beta(q)
 \le\exp\!\left(\frac73\sum_{n\ge7}n^{-3/2}\right)
 \le\exp(14/(3\sqrt6))<8
\]
on the stated support. The absolutely convergent signed sum
is exactly \(C\). Combining the three errors proves (1).
This argument accounts even for products of many small
primes in a single content.

For \(m\le10405655\), choose any nonzero fixed mask and test
any prescribed response of the log modulo eight. Let
\(p_0=\Pr(c=1\mid Y=y\bmod Q)\). The [raw-word failure
bound](quadratic_line_radius_strip_singular_grid_cmspinbands.md)
and (1) imply that on primitive inputs the failure rate is
at least
\[
              1-\frac{1-750/4097}{p_0}
                 >0.13705461504414945>1/8 .                  \tag{3}
\]
This applies to the original word. Requiring its changed
word to have primitive content as well would amount to
conditioning on a second event.

## Evaluating the constant cheaply

For primes above five put \(\lambda(p)=(2/p)\).
The local factor at \(\lambda(p)=1\), with
\(x=\epsilon(p)/p\), is
\[
                (1-x)(1+2x)/(1+x).
\]
Its log has no linear term and has coefficient \(a_n/n\)
in degree \(n\ge2\), with
\(a_n=(-1)^{n+1}(2^n-1)-1\). For an integer cutoff \(P\)
include the small primes directly. Write \(L_{>P}\) for
the Dirichlet \(L\)-function with primes through \(P\)
removed. Applying the projector \((1+\lambda(p))/2\)
and inverting the prime powers in the logarithm gives
\[
 \log(C/C_{\le P})=
 \frac12\sum_{n\ge2}\sum_{j\ge1}\frac{a_n\mu(j)}{nj}
 \left(\log L_{>P}(nj,\epsilon^{nj})+
       \log L_{>P}(nj,\epsilon^{nj}\lambda^j)\right).
\]
All characters here are read on the units modulo forty
and extended by zero. The implementation sums the Hurwitz
zeta values on these sixteen classes, then removes the
finite Euler factors. It uses 192-bit Arb balls. For \(t=nj\),
\[
       |\log L_{>P}(t,\chi)|
          \le2\sum_{k>P}k^{-t}\le2P^{1-t}/(t-1).
\]
There are at most \(t\) pairs at each degree and
\(|a_n|\le2^t\). Thus truncation at \(t\le D\) costs at
most \(2P(2/P)^{D+1}/(1-2/P)\) in the logarithm. Both
\((P,D)=(61,28),(127,22)\) gave overlapping intervals
with radii below \(2^{-123}\) for \(C\).

Independently the direct product at 3,263 primes through
65,536 with local signs from modular powers put \(C\)
between .94665773 and .94668826. It rounds down at each
multiplication on a 120-bit fixed-point grid, charging
one unit per factor, with a further \(2/65536\) loss
by summing \(2/(n(n-1))\) in the tail. Keeping one pole,
reversing the character or subtracting all the prime
events as disjoint gave .97314905, .93552383 or .94590537,
each outside that interval.

## Replay and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinmass.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinmass.py)
verified the 64 intersections of six prime events and their
inclusion-exclusion value \(15431625/16248464\).
Among 48,768 short words, 46,166 were primitive, with 57
composite squarefree intersections. All 1,560 occupied
suffix and target slices had the same counts by positive
content tests and the signed divisor sums. These small ranges
overlap in total length. They check the identities and give
no finite-size prime frequency estimate. The first check used
the unreduced residue 8 in the seven-element root table.
Reducing the index modulo each prime corrected it. The
dependency probe, stopped run and final check took **.56 M4
CPU seconds**, .66 summed wall, peak RSS 31,408,128 bytes.
Independent paper review checked the quotient, the tail
bounds and the log series. Separate reviews covered the
quaternary graph proof and the four divisor ranges.

At the longest uniformly covered address and a suffix of
128 signs, the mean scale of the count is \(2^{110993936}\).
A relative tolerance of \(2^{-80}\) on that scale can leave
more than \(2^{110993855}\) integers unresolved. The
[24-answer schedule](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
requires actual parity at much longer addresses. The new
density calculation neither identifies a selected prime
nor supplies a measured speedup.
