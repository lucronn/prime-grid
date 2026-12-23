# One product on two overlapping parity masks

## Protocol · 2026-12-19

On the [independent row selector](prime_norm_half_rounds.md)
test a first query equal to the OR of two overlapping
parities. Keep all remaining row choices pure parity.
For \(m=2^r\ge8\) use first-half groups of sizes
\(m/4,m/8,m/8\). Require a guaranteed odd row after a
positive first reply, credit only singleton rows in
the final address, and charge the same public overflow,
false marks and proof costs. Compare the balanced XOR
root, disjoint OR, two-product OR of three bits and
full odd-row existence on identical populations.
Require strict gain over disjoint OR for interior
densities below one half. Reject any claimed optimum
outside the specified class of roots and continuations.

Check all eight-row parity patterns. Test all two-mask
roots that accept every first-half singleton, including
all 81 assignments of the three nonzero columns.
Compare every possible next parity and test feasibility
of the final parity and decoding in both branches.
Check mixtures at \(q=1/20,1/10,1/5,1/2\) by exact
enumeration. Include a row with three hits and a
zero-address ambiguity. Price on the same TF35–TF38
grid with the widths optimized for balanced XOR, using
the first checked mixed floor above .502. No physical
labels, training or accelerated search.

### Extending the lower endpoint

The initial replay already passed .502 at TF35, the
first point of the scheduled comparison. Extend the same
64-step grid down one bit to TF34 for a bracket. If
the bottom still passes, report the endpoint only. Keep
the balance-optimized width and cost choices fixed.

## One nonlinear decision

The eight-row overlap gives a **.5021313221 conditional
floor** at \(65\cdot2^{28}\), using three decision bits
and a 19-bit rank word. The corresponding disjoint
one-product root gives .4985528235 on the same rows.
The comparison assumes the [rounds model](prime_norm_half_rounds.md)
under Dirichlet GRH, including independent identically
distributed rows and no prior exclusions. Actual
acquisition of the parity expressions remains open.

Write \(m=2^r\ge8\), \(h=m/2\). In the first half
partition the rows into consecutive groups \(A,B,C\)
of sizes \(h/2,h/4,h/4\). Let \(a,b,c\) denote their
parities of actual prime marks. The first reply is
\[
            (a\oplus b)\ \lor\ (a\oplus c).
\]
This uses one Boolean product since \(x\lor y=x+y+xy\)
over the binary field. On zero use ordinary parity
descent in the untouched second half. On one enter
the first half, ask for \(a\), and keep \(A\) if odd.
Otherwise ask for \(b\) and keep \(B\) on odd or
\(C\) on even. Since \(a,b,c\) are not all equal,
this always obtains an odd group. Continue by ordinary
parity splitting, which preserves oddness at every
split of an odd group. The row decision therefore
takes exactly \(r\) bits. Only the first gate changes.

Let \(q\) be the odd-row probability, \(z=1-2q\)
and \(D=(1-q)(1-z^h)/(2qh)\). Failure of ordinary
descent on \(h\) fresh rows means that the left
siblings of the all-right path and the final row
are all even. Multiplication of their probabilities
gives \(D\). The overlap fails to select an odd row
with probability
\[
               D\,\frac{1+2z^{3h/4}+z^{h/2}}4 .
\]
The second factor is the probability of \(a=b=c\),
by expanding the two equality indicators. Two disjoint
parities covering groups of \(h/2\) have failure
\(D(1+z^{h/2})^2/4\). The gain is
\(Dz^{h/2}(1-z^{h/4})^2/4>0\) for \(0<q<1/2\).

### Scope of optimality

Allow any two linear parities of the first half,
combined by OR, with every singleton in the half
required to give one. Require success whenever that
reply is one, using \(r-1\) further individual parity
bits with one row output. Color each first-half row
by its nonzero column in the two masks. There are
three possible colors. Fix the other half empty.
Every first-half singleton needs a distinct leaf.
The next parity therefore includes exactly \(h/2\)
first-half rows. All included rows must share a
color. Otherwise two of differing colors together
would give one at the root and zero on this parity.
Every leaf on that branch is already needed by an
excluded singleton and would return a wrong row.

Thus the largest color class has size at least \(h/2\).
For sizes \(u,v,w\) summing to \(h\), the zero-root
probability is
\[
            (1+z^{h-u}+z^{h-v}+z^{h-w})/4 .
\]
By convexity the least value subject to this restriction
occurs at \(h/2,h/4,h/4\), realized above. This proof
requires the guaranteed positive branch, a first-half
root and the stated parity-only continuation.

## Singleton correction

For the prime count \(Z\) per row let \(s=\Pr(Z=1)\)
and use the single and pair coefficients of the
[TF25 wheel](prime_norm_split.md). With \(L=2^{21}\)
set
\[
 p=.2811038975\,n/L-.0790194197\,n(n-1)/L^2,\qquad
 v=.2811039304\,n/L .
\]
Pointwise \(4[Z=1]-3[Z\ {\rm odd}]\ge Z(2-Z)\).
Hence \(4s-3q\ge p,\ p\le q\le v\). Selection uses
only the binary odd indicators. Conditional on any
such pattern the chosen odd row is a singleton with
probability \(s/q\). A three-prime row can give the
same parity and address word as a singleton, since
\(1\oplus2\oplus3=0\). Give credit only to singletons.

If \(A(q)\) denotes odd-row selection success, the
gross floor is at least \((p+3q)A(q)/(4q)\).
For all compared rules \(1-A\) is a polynomial in
\(z\) of degree at most \(m\) with nonnegative
coefficients summing to one. Thus \(A\) is a
positive combination of \(1-z^k\) for \(1\le k\le m\).
For each term the logarithmic derivative with respect
to \(q\) equals \(k/(1+z^{-1}+\cdots+z^{1-k})\).
For \(m=8,\ q\le .88/m\) this is bounded below by
\(1.76(1-1.76/m)^{m-1}>1/4\), since the ratio
decreases with \(k\) and increases with \(z\).
Consequently \(qA'/A>p/(p+3q)\). The gross floor
is minimized at \(q=p\), giving \(A(p)\).

## Price and controls

All scores use the same balanced-XOR widths from the
[pricing replay](prime_norm_half_rounds.py) with public
survivor capacity 524,288. The eight-row three-bit
OR control asks \(a\lor b\lor c\), using two products.
It succeeds in the first half exactly on the success
event of balanced descent in that half, giving overall
\(1-D^2\). The last column allows arbitrary odd-row
existence tests throughout the descent.

| Last public prime limit | Width per row | Balanced XOR | Disjoint OR | Overlap | Three-bit OR | Existence |
|---:|---:|---:|---:|---:|---:|---:|
| 17,179,869,184 | 710,036 | .48091362 | .49834820 | .50192411 | .50274555 | .51142448 |
| 17,448,304,640 | 710,504 | .48110329 | .49855282 | .50213132 | .50295399 | .51164031 |

These two adjacent points use \(\delta=.00325\) and
moments 6,513 and 6,501. The original TF38 upper mass
and CRT margins apply also at the lower endpoints.
Subtract the [same overflow and false-mark charges](prime_norm_half_rounds.md)
on all rows, .002002 execution allowance and proof
distance loss. At the latter cutoff the projected
public prime cap is 786,944,687. After public work,
input, reserve, one deterministic proof and signed
independent replay there are **15,412,261–17,643,709
seconds** for all remaining work. This includes forming
the root masks, two further parity replies, nonlinear
combination and final rank word. Computing the two
root masks separately uses six row contributions
for eight rows. With internal caching one can obtain
\(a,b,c\) from four full row parities, reuse them in
the positive branch, and need at most three further
full row parities in the negative branch. Only the
root bit is released to the selector. The weighted
rank word needs separate acquisition on the selected
row even after all these parities.

The [independent logic check](prime_norm_half_overlap.py)
tested 256 patterns for each of five rules. With two
odd rows out of eight the respective numbers of
successful patterns are 21, 25, 26, 26 and 28.
With three odd rows the counts are 56, 56, 54, 56
and 56. Thus the overlap gain is distributional.
All four rational mixtures agreed with the formulas.
Of 1,296 root and next-mask combinations, 162 had
a feasible final parity question on both branches.
Of those, 36 used the optimal three nonempty classes.
The pricing and probability inputs are shared with
the main calculation. The comparison measures no
prime enrichment or full-width throughput.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_overlap.py
~~~

The system Python lacked FLINT. Including that import
attempt, the initial grid and its extension, the checks
used .30 M4 CPU seconds, .37 summed wall seconds and
28,868,608 bytes peak RSS. No GPU or cloud work.
