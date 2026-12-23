# Dyadic extraction from two individual joining states

## Protocol · December 21, 2026

Use the [universal join](gfn_theta_join.md#exact-contraction-at-the-required-cost)
and [Lambert tower](gfn_theta_tower.md#a-recursion-at-every-level).
Let \(A=2^r,\ m=A/2,\ R_i=D L_i,\ W_i=L_i/(1+L_i)\).
Write \(U\sum f_n z^n=\sum f_{2n}z^n\). The first two odd
states are \(H_1=R_r,\ H_3=R_r^3(1+\Delta^{2A})\).

* The first test communicated before running predicted
  \(U(\Delta R_r)=\Delta^m\prod_{i<r}(1+W_i)\) and tested
  vanishing after \(2r-1\) halvings separately on both states.
  Check the Lambert blocks through 65,536 for \(2\le r\le8\).
  Keep earlier nonzero steps as controls. A second test
  through degree 8,192 after halving used \(2\le r\le7\)
  and fitted the span of the odd blocks on every pair
  \(\pm d\bmod 2A\) and their products with \(\Delta\),
  at the first A degrees only. Check later degrees,
  including the even projection separately.
* Before replaying the derived filtration, predict
  \(U^m(\Delta H_1)=\Delta\),
  \(U^{m+2}(\Delta H_3)=(r\bmod2)\Delta\), and zero
  one step later in both cases. Check all available
  coefficients through original degree 524,288 for
  \(2\le r\le5\). Require a nonzero coefficient of
  \(\Delta H_1\) at each exact valuation 1 to m. Test
  the symbolic cubic row and filtration bounds through
  \(r=9\). Check the exact controls and every predicted
  equality, rejecting any on one discrepancy. These are
  series identities, with no fitted candidate rankings.
* After deriving the stronger odd-part projection below,
  count the valuation classes containing both a 2-adic
  square and an ordinary odd square as odd part through
  the same 524,288 bound. The proof gives existence for
  the former with no finite cutoff. Report any misses
  at the fixed cutoff for both.

## Exact last nonzero halving for the first state

All identities below are over \(\mathbb F_2\). At every
\(r\ge2\) the following hold:
\[
 U^m(\Delta H_1)=\Delta,\qquad
 U^{m+1}(\Delta H_1)=0,\qquad
 D U^s(\Delta H_1)\ne0\quad(1\le s\le m).
\]
In particular the coefficient at **every** \(2^m b^2\)
for odd b is one, and every exact valuation from 1 to m
occurs somewhere. The first assertion concerns squares
because m is even. The last assertion alone does not
restrict the odd part of the index.

For an initial product identity, use
\(W_i=R_i(1+W_i)^2\) and \(R_{i+1}=\Delta^{2^i}W_i\).
The rule \(U(f^2 g)=fU(g)\) and \(R_1=\Delta\) give
\[
 U(\Delta R_r)=\Delta^m\prod_{i=1}^{r-1}(1+W_i).
\]
To iterate, work instead with polynomials. Put
\(S_i=\Delta^{2^i}/R_i\), so \(S_1=\Delta\).
The tower and \(R_i=L_i+L_i^2\) give
\[
 R_{i+1}=\Delta^{2^i}+L_i S_i,\qquad
 S_{i+1}=\Delta^{2^i}+(1+L_i)S_i .
\]
Indeed \(W_i=1+L_i/R_i\) and
\(W_i^{-1}=1+(1+L_i)/R_i\).

For \(0\le j<m\) write \(e_j=\prod_{i:\,2^{i-1}\ \text{in }j}L_i\),
where the product runs over set bits. These squarefree
monomials are a basis over \(\mathbb F_2(\Delta)\) by the
[tower degree](gfn_theta_tower.md#the-degree-is-exact).
Give \(\Delta^p e_j\) weight \(p+j\).
For \(h=2^{i-1}\), the polynomials \(R_i,S_i\) use only
indices below h, have weight at most h and are divisible
by \(\Delta\). Their only term of weight h with first power
of \(\Delta\) is \(\Delta e_{h-1}\). These claims follow
immediately by induction. Reducing \(L_i^2=L_i+R_i\)
strictly lowers weight.

### One step on a monomial

For \(p\ge1\) the output of \(U(\Delta^p e_j)\)
has weight at most \(p+j-\lceil p/2\rceil\).
There is a unique term at that weight,
\[
           \Delta^{\lceil p/2\rceil} e_{j-(p\bmod2)},
\]
unless p is odd and j is zero, when the output vanishes.
Every output is divisible by \(\Delta^{\lceil p/2\rceil}\).

For proof induct on j simultaneously for all p. The
case \(j=0\) follows from the odd support of \(\Delta\).
For \(j=h+k\) with h its highest bit, use
\[
 U(\Delta^p e_j)=L_i U(\Delta^p e_k)+
                  U(\Delta^p e_k R_i).
\]
The second branch uses only indices below h after reducing
squares. Its input weight is at most \(p+j\), with powers
of \(\Delta\) at least \(p+1\). For even p this branch
strictly misses the top weight. For odd p it can tie only
with \(R_i\)'s term \(\Delta e_{h-1}\) and no reduction
of repeated bits. This requires \(k=0\). Precisely then
the first branch is zero, and the second branch gives
the asserted term by induction. Otherwise the first
branch gives it, with disjoint bit h. The same argument
proves the divisibility bound.

In \(\Delta R_r\) all terms start at \(p\ge2\). The
first halving leaves a unique top term \(\Delta e_{m-1}\),
from \(\Delta^2 e_{m-1}\). Each further step decreases
the unique top index by one until only \(\Delta\)
remains. The derivative of each intermediate expression
retains that first-power term, since differentiating
an \(L_i\) introduces another factor of \(\Delta\).
This proves all three first-state assertions.

### Odd parts that are squares over the 2-adic integers

For \(1\le s\le m\), let \(G=U^s(\Delta R_r)/\Delta\).
The calculation gives \(G=e_{m-s}\) plus terms of smaller
index with polynomial coefficients in \(\Delta\). The
halving operator sends \(e_j\) to \(e_j\) plus terms of
smaller index. Indeed the same highest-bit induction with
\(p=0\) has the leading term in the first branch, with
the second using only lower variables. For positive p
the index also never increases, by the same recursion.
It follows that \(U^3 G\) is nonzero. Since the whole of
\(\Delta\) is supported on one modulo eight, the part of
\(U^s(\Delta R_r)\) in that class is exactly
\[
                             \Delta (U^3 G)^8 \ne 0 .
\]
Thus every listed valuation retains terms with 2-adic
odd square part. A positive odd integer is a square over
the 2-adic integers precisely when it equals one modulo
eight, by the successive binary lifts of an odd root.
This condition by itself cannot suppress an entire row.

### A sharper bound and the cubic state

Let \(b(n)\) count binary ones, and assign the alternative
weight \(j+b(p-1)\) to \(\Delta^p e_j\).
The top term found above loses exactly one unit. Every
other output loses at least two, since increasing the
power of \(\Delta\) above its minimum by d increases
the bit count by at most d, while decreasing the index
by at least \(d+1\) relative to the top term.
Thus \(U^{j+b(p-1)+1}\) always kills the monomial.
At step \(j+b(p-1)\) the result is \(\Delta\) provided
\[
                   j\ge \operatorname{bitlength}(p-1)-b(p-1).
\]
Indeed the top evolution shifts \(p-1\) right and spends
one index unit for each zero bit consumed. Once all bits
are consumed it spends the remaining index on \(\Delta e_j\).

For \(C=3\) this gives
\[
              U^{m+2}(\Delta H_3)=(r\bmod2)\Delta .
\]
To see which terms can reach that step, let
\(d=\Delta^{2^i},\ S=S_i\) and take \(T=L_i\) or \(1+L_i\).
Since \(T^2=T+R_i\) and \(R_i S=d\),
\[
 (d+TS)^2=d^2+dS+TS^2,\qquad
 (d+TS)^3=d^3+d^2 S+d S^2+T(d^2 S+S^3).
\]
Hence for \(R_i,S_i\) and their squares and cubes the
exponents of \(\Delta\) have at most one, two and three
set bits respectively. In \(R_r^3,S_r^3\) the two largest
indices \(j=m-1,m-2\) have at most two set bits in those
exponents. This follows from the displayed recursion at
\(r=2\) and then by induction, as both indices at
\(r\ge3\) require the last bit and come from the preceding
two largest indices. At \(j=m-1\) the actual exponents are
\(1+2^i,\ 1\le i\le r\). Indeed the cubic recursion takes
the earlier top index and adds the single new exponent
\(1+2^r\) from the linear term.

Multiplication by \(\Delta(1+\Delta^{4m})\) now gives
maximum alternative weight \(m+2\), attained only at
\(j=m-1,\ p-1=4m+1+2^i\) for those r choices of i.
All survive the bit-length test since \(m-1\ge r-1\).
Their sum proves the formula. For odd r this identifies
the last nonzero halving exactly. For even r it gives
an upper bound.

For general positive C every term of \(\Delta H_C\)
has \(p-1\le m(2C^2-C)\), from the
[maximum walk cost](gfn_theta_weights.md#leading-orders)
and the polynomial expansion of \(R_r\). Thus at most
\(m+\operatorname{bitlength}(m(2C^2-C))\) halvings
annihilate the whole state. This estimate alone would
need an exponentially larger dyadic divisor in the
physical strip.

## Cost and checks

At the first odd boundary \(r=2j-2\), the scalar target
has \(s=\nu_2(M)=2(100663296-j)\). From the
[universal-tail threshold](gfn_theta_join.md#when-the-same-auxiliary-series-serve-every-candidate)
at \(j=32966563\) onward, \(s\le135393466\), whereas
\(m\ge2^{65933123}\). In particular the first state
still has nonempty support at **that exact valuation**
with 2-adic square odd part.
The result says nothing about its coefficient for the
particular odd square in a candidate. It provides no
speedup on the matched campaign. A next test would select
actual integer squares within the surviving 2-adic class.

Run the [checker](gfn_theta_scalar.py) with

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_scalar.py
~~~

The initial checks rejected the \(2r-1\) cutoff at
\(r=4,C=1\) in degree 128 and \(r=3,C=3\) in degree 32.
The span missed 685 later coefficients at \(r=3\).
Its even projection first failed at \(r=4\), with 1,986
misses. The independent signed-theta product agreed with
229,383 first-step coefficients. The replay saw all 30
first-state valuation classes through \(r=5\) and every
available last-step coefficient matched for both states,
including the cubic mark at degree 262,144 for \(r=5\).
The symbolic cubic check passed through \(r=9\). The added
projection replay saw all 30 valuation classes with both
2-adic square and ordinary odd square parts at this cutoff.

The two exploratory runs used 2.32 and .04 CPU seconds
and 2.40 and .05 elapsed seconds. The replay used 1.08
CPU and 1.09 elapsed seconds, peak RSS 27,459,584 bytes.
The expanded replay added 1.05 CPU and 1.07 elapsed
seconds, peak RSS 27,590,656 bytes. Total cost was 4.49
CPU and 4.61 elapsed seconds.
All were low-priority local Python runs on the Apple M4.
No accelerator, cloud work or physical labels. Independent
proof review remains open.
