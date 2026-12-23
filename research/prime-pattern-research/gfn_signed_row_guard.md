# A signed dyadic check guarded by the first sample

## Scope and decision · December 21, 2026

The [weighted verifier](gfn_warp_checks.md) pays to construct and
insert two long runs of ones. Test whether moving one run's small
negative term to the opposite side saves work under the original
two-fault coverage. Require unit ancestry, saturation after a damaged
checkpoint and the same terminal prime decision. Try moving both
negative terms as a failure control. Keep the candidate list, alarm
bounds, crossing, pure intervals, tail and independent proof.

The guarded single change saves a modeled **0.755095044 seconds per
full mixed interval** before extra input preparation and restart
costs. Giving away the entire dyadic cache for free would save under
12.46 T4-years on either full campaign at these tariffs. Stop before
device work given the small ceiling and the additional protected
storage and recoding required. The current campaign price receives
zero credit from this calculation.

## Equations

Use the shifted [rectangular layout](gfn_rectangular_stream.md)
with span \(S=2^{20}\), block \(B=1986\), radix 17 and \(n=527\)
interior samples. The first width is \(a=1923\), the greatest
dyadic level is 31 and \(T=n+1\). With \(x=T-i\) take
\[
 u_i=1+2(x\bmod17),\quad v_i=2^{\lceil x/17\rceil},\quad
 B_1=a,\quad B_i=B+[17\mid x]\ (i>1).
\]
The ordinary observed steps have intended output
\(X_i=X_{i-1}^{2^{B_i}}3^{c_i}\) modulo the generalized Fermat
candidate. Write \(C_w=\sum_i w_i c_i\). Keep the direct odd row
\[
 X_T=X_0^{2^a u_1}3^{C_u}
       \prod_{i=1}^{n}X_i^{2^{B_{i+1}}u_{i+1}-u_i}.
\]
For \(J=\prod_{i=1}^{n}X_i^{2^{\lfloor(T-i-1)/17\rfloor}}\)
use the signed comparison
\[
 X_T J^2=J^{2^{B+1}}X_0^{2^{a+31}}3^{C_v}.
\]
This multiplies the old equation by \(J^2\) on both sides.
The equality still holds on honest traces even when J is a
zero divisor. It can also admit spurious traces.

Hold the first validated sample \(X_1\) immutable through the
end of the interval. After both checks pass, compute
\[
                   Y=X_T X_1 3^\epsilon
\]
on three separately mutable copies. Require unanimous agreement
and a nonzero Y before publishing it as the next seed. Each damaged
copy counts as a fault, alongside faulty transitions and damaged
rows. Two faults leave at least one correct copy. Use the existing
trusted dispatch, immutable inputs, comparison and restart rules.
The protected capture of \(X_1\) has a longer lifetime here.

## Getting the original exponent

Let \(E=d^L/(Wg)\) be the weighted verifier's corrected odd power
and write \(\lfloor\log_2 E\rfloor=qS+\ell\) with \(0\le\ell<S\).
Keep the low \(\ell\) bits and the entire plain suffix unchanged.
Expand the high prefix \(\lfloor E/2^\ell\rfloor\) in q digits
of radix \(R=2^S+2^a\) plus a leading digit. The prefix is below
\(2^{qS+1}\le2R^q\), so start from 1 or 3 for leading digit 0 or 1.
For each digit \(0\le r<R\) set
\[
 Q=2^{S-a},\qquad r=j(Q+1)+t,\quad 0\le t\le Q,\qquad
 z=jQ+\min(t,Q-1),\quad \epsilon=[t=Q].
\]
The ordinary S-bit word z has first chunk j. Thus
\(r=z+j+\epsilon\) and a clean committed step sends a seed
\(3^e\) to \(3^{Re+r}\). After q such spans use the original
crossing and remaining verifier. The original counts of primary
mixed and plain squarings still apply. This encoding needs a new
trusted schedule and a way to start the primary engine from Y.

## Two-fault argument

Work separately modulo each prime power \(p^h\) exactly dividing
the candidate, with \(h\le333192839\). Use any valid observed
seed, including one left by an overload. Each first, last and
internal direct exponent is at least h.

* With the positive odd row intact, any nonunit seed or interior
  forces \(X_T=0\) on this component. Otherwise the direct right
  side is a unit. In both cases Y is zero or a unit, and a unit
  implies every input was a unit.
* If the positive row is damaged, at most one transition is
  faulty. With none, exact powers give the conclusion. With one,
  the signed row is intact. From a nonunit seed an exact first step
  gives \(X_1=0\), forcing \(Y=0\) even if a later error revives
  \(X_T\). A bad first step giving a nonunit is followed by exact
  steps forcing zero. A bad first step giving a unit makes every
  interior and the endpoint units, contradicting the signed
  equality with its nonunit seed. From a unit seed, an erroneous
  nonunit interior is followed by an exact saturating step.
  With all interiors units the signed row forces a unit endpoint.

Consequently a globally nonzero normal acceptance has a surviving
unit component. A clean continuation from it stays nonzero, as
required by the [recovery argument](gfn_discovery.md).
On a unit component the signed equation is equivalent to the
old dyadic row. With one erroneous transition an intact weight
annihilates its multiplicative discrepancy. With two, both
checks are intact and their nonzero two-column determinant
annihilates both discrepancies. This bounds the errors on both
\(X_T\) and \(X_1\) by the original common multiple. Products
and further integer powers, including R, preserve that bound.
The original dyadic clearing suffix and
[terminal correction](gfn_rectangular_checks.md#restoring-the-original-prime-decision)
therefore apply. A candidate hit requires the existing independent
exact proof and confirmation.

## Exact controls and failures

The [scalar replay](gfn_signed_row_guard.py) uses block 2, radix 2,
widths \((2,3,2,3)\), odd weights \((3,1,3,1)\) and dyadic weights
\((4,2,2,1)\). Their common weight and determinant multiple is 12.
All 1,028 digits, 15,420 clean traces and five three-span powers
with two trailing bits matched direct powers. For chunks
\((1,6,1,5)\), enumerate every seed and observation at moduli
5, 7, 8 and 11. Of 11,887 traces with at most two incorrect
transitions, 1,703 could pass both comparisons within the fault
budget before the nonzero guard. All 280 nonzero commits had unit
ancestry and agreed with their intended commits to power 12.

Two controls at modulus 77 keep the component modulo 7 exact.

* The trace \((11,33,11,33,62)\) passes the signed row. A damaged
  positive row and a faulty last transition allow the raw endpoint
  to revive the component modulo 11. Multiplying by 33 restores zero
  on that component.
* The trace \((1,3,37,55,61)\) has two erroneous transitions and
  passes both comparisons if the odd row also moves its negative
  powers to the left. The guarded unit endpoint disagrees with its
  intended value even after raising to 12. The direct odd row
  rejects it.

These are small algebraic controls. The replay omits hardware
storage, crash recovery, incident frequencies and physical exponent
packing. The three-copy commit argument assumes isolated mutable
copies and trusted comparisons.

## Cost ceiling

At the [original weighted rates](gfn_warp_checks.md), a 64-bit
cache for the dyadic run takes 63 squares and
\(6+\lfloor1986/64\rfloor+(1986\bmod64)=39\) products. The maximum
correction already starts high enough to inject J at bit 1987.
Keep the existing copy floor. Allow one square and two products
for the signed comparison, one product-priced copy for the held
sample, six products for three guarded commits with optional
tripling, and three extra comparisons. At 6.885231, 11.020750
and .803926 ms respectively, the conditional difference is
\(62s+30p-3c=0.755095044\) seconds. The gross cache cost is
.863578803 seconds.

Using the [serial weighted comparison](gfn_wave_dispatch.md)
at the full paid list, write C for initial jobs, H for the upper
sum of shift minus one and J for retries. The floor of the number
of full mixed spans per job is at least \(316-8s\) for shift s,
since the total length plus one is at least \(316S\).
Apply the saving to \(310C-8H-2C\) initial spans with no credit
on retries. For an optimistic ceiling count \(285C+1.05J\)
spans since shift is at least four and total length plus one
is below \(318S\). Give every one the gross cache cost for free.

| Density | Conditional initial delta, T4-years | Break-even extra s per initial job | Gross ceiling, T4-years |
| --- | ---: | ---: | ---: |
| Nominal | 9.999774 | 201.028473 | 12.332616 |
| .99 | 10.107239 | 201.156002 | 12.457246 |

The gross ceiling concerns this fixed cache replacement alone.
The conditional delta is a full-list sensitivity. An actual
reprice needs shorter lists, the extra seed conversion on each
span, physical checkpoint binding, storage lifetime, trusted
radix expansion, restart cost and sustained rates. Overheads
of .755095044 seconds per changed span erase the entire guarded
margin. Even the gross ceiling is below .011% of the respective
weighted serial projection.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B gfn_signed_row_guard.py
~~~

The single-thread M4 replay used .17 CPU / .19 wall seconds
and 17,760,256 bytes peak RSS. All controls ran locally.
