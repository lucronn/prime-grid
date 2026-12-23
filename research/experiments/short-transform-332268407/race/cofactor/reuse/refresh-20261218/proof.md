# Reusing several public endpoint words together

The December 18, 2026 UTC refresh adds **two unfactored parents and one
newly verified full word**. Even granting recovery of every factor of
up to 2,048 bits, the earlier model estimates just **2.018–2.022%** for
a prize-sized prime complement in the 2,093 verified parents. The 50%
threshold falls at about 91,700 bits per factor. The cost of finding
such factors remains open.

A joint version of the projection test explains a limitation of adding
checkpoint words. Suppose one unknown prime factor q occurs once,
\(q>2^{91700}\), and \(d=\gcd(q-1,2^p-2)\le q^{1/40}\).
Then **every tuple of 528 consecutive 64-bit checkpoint words, a phase
word, a normalized result word and a reduction count** passes the
relaxed power constraints below. The same holds for any 16 selected
words among the last 42,000 steps. The argument even fixes every value
on the complement of q. It leaves open using the exact fixed-base power
at q or the original proof payloads.

[Offline replay](replay.py) · [Report changes and proof extracts](delta.json) ·
[Factoring model](../refresh-20261217/proof.md) ·
[Earlier two-word result](../refresh-20261217/cosets.md)

## Public reports

The replay checks the December 17 baseline, applies line edits to the
whole-parent PRP and trial-effort reports and verifies SHA-256 digests of
the resulting five CSV exports. It uses the previous local 75-bit effort
result at exponent 1,000,000,007. The three single-exponent proof queries
supply certificate fields, with URLs, response hashes and retrieval times
in the delta. Retrieval was at 02:45 UTC on December 18.

| Exponent | Trial bits | Type 1 | Type 3 | Public status |
|---:|---:|---|---|---|
| 332208731 | 81 | 0F82BF809AF007__ | 8B98BB85727043__ | Unverified, reliable |
| 332208931 | 81 | 60C31B8CFCF526__ | 66DBF7F4E49E5A__ | Unverified, reliable |
| 346916881 | 82 | F1A59B07C39FF5CD | 7ED27345E09FA43B | Verified twice |

The last row includes a second result and a certified power-10 proof with
matching SHA3 fields. For \(M=2^p-1\), if A is the canonical normalized
result, the type-3 word is \(9A+c\bmod 2^{64}\), where
\(c=\lfloor9A/M\rfloor\in[0,8]\). The complete pair gives c = 6.
Each masked pair allows 256 combinations of low byte and carry, with
the type-1 low byte between 113 and 142 inclusive. All three proof
reports list zero known factors. [First proof](https://www.mersenne.org/report_proof/?exp_lo=332208731&exp_hi=332208731&f=j) · [Second proof](https://www.mersenne.org/report_proof/?exp_lo=332208931&exp_hi=332208931&f=j) · [Certified proof](https://www.mersenne.org/report_proof/?exp_lo=346916881&exp_hi=346916881&f=j)

There are now 3,535 distinct parents. Of 3,479 without a listed divisor,
2,628 have a PRP test and 2,093 have a complete verified type-1 or type-4
base-3 word. Using the same per-factor model as the previous report gives
the following estimates. They rely on its independence, factor-density
and residual-prime assumptions.

| Group | Modeled chance at 2,048 bits | 50% crossing, bits per factor |
|---|---:|---:|
| Verified | 2.018–2.022% | 91,712–91,780 |
| All unfactored | 3.417–3.426% | 48,972–48,997 |

## A coupled family of projections

Let p be an odd prime at least 5, \(M=Fq\), with q prime and
\(\gcd(F,q)=1\). Fix \(1\le r<p\) and \(E=(M-1)/(2p)\).
For an arbitrary unit z equal to 1 modulo F set, modulo M,
\[
 t=z^{M-1},\qquad B=3z^{p2^r},\qquad
 X=B^E=3^E t^{2^{r-1}},\qquad A=X^{2p}=B^{M-1},
\]
\[
 W_j=3^{2^{p-r+j}}t^{p2^j},\qquad 0\le j\le r .
\]
All quantities agree with the actual base-3 values modulo F. Also
\(W_{j+1}=W_j^2,\ W_{r-1}=3X^p,\ W_r=9A\). Thus the half-power,
normalized endpoint and final raw power satisfy the exact mutual
identities. For \(k=(q-1)/(2p)\), raising any displayed B, X, A or
\(W_j\) to k modulo q gives the same result as using \(z=1\).
Indeed \(2p\mid M-1\), so every twist is a \(2p\)-th power.
These checks preserve local signs and rotations. Only \(z=1\) is
required to reproduce the fixed-base construction throughout. The
relaxation lets the starting point of the last r squares vary on q.

## Every choice of short words

Observe m distinct members of \(W_0,\ldots,W_{r-1}\), together with
X and A. Specify w low bits for each and the carry c on A. Once fixed
modulo F, the canonical integers satisfying each observation form
progressions modulo q of unit step \(F2^w\). Their respective lengths
are at least \(L=\lfloor q/2^w\rfloor\) and, for A alone,
\(L_A=\lfloor q/(9\cdot2^w)\rfloor\). The following strict inequality
suffices for at least one simultaneous match:
\[
 \frac{q-1}{d}\frac{L_A}{q}\left(\frac Lq\right)^{m+1}
 > (p2^r+1)\sqrt q\,(2+\ln q)^{m+2}. \tag{1}
\]

Over q the parameter t runs over the subgroup of index d, once each
when counting distinct t. Expand the progression indicators by additive
Fourier inversion. The zero frequency gives at least the left side of
(1). Each progression has normalized Fourier coefficients of absolute
sum at most \(2+\ln q\), by the geometric series bound
\(1/(2|h|_q)\) at each nonzero frequency after multiplying by the
unit step. Here \(|h|_q\) is distance to the nearest multiple of q.

For every other frequency vector the phase polynomial has distinct
monomial degrees among \(2^{r-1},p2^j,p2^r\), with \(j<r\). All
multipliers are nonzero. Substitute \(t=y^d\) and sum over nonzero y,
dividing by d. The polynomial is nonconstant of degree at most
\(dp2^r<q\), the latter following from (1). The polynomial Weil bound
for a nontrivial additive character, removing y = 0 and dividing by d,
bounds each such sum by \((p2^r+1)\sqrt q\). Summing the absolute
errors proves the criterion. CRT supplies z for each admissible t.

At \(w=64,\ b=\log_2 q\ge91700,\ d\le q^{1/40}\), use
\(L/q\ge2^{-65}, L_A/q\ge2^{-68}\) and \(p<2^{31}\).
It suffices that
\[
 \frac{19b}{40}>r+36+(m+2)(65+\log_2(2+b\ln2)).
\]
At 91,700 the last logarithm is below 16, and the left side increases
faster for both listed parameter pairs. Thus \(r=m=528\) or
\(r=42000,\ m=16\) works.

## How restrictive is the index hypothesis?

For this estimate alone assume the [earlier divisibility envelope](../refresh-20261217/bulk.md),
\(\Pr(q\mid M)\le1/k\) at \(q=2pk+1\). Put \(U=M-1\),
\(s=3/34,\ \rho=1/65536,\ \alpha=s+\rho,\ t=\alpha/40-\rho>0\),
and \(K=2^{91700-32}\). An exceptional index requires
\(2^{32}\gcd(U,k)>k^{1/40}\) because \(d\le2p\gcd(U,k)\).
Raise this ratio to \(\alpha\), multiply by \((k/K)^t\) and sum.
Bounding \(\gcd(U,k)^\alpha\) by the sum over its divisors of their
\(\alpha\)-th powers gives the upper bound per parent
\[
 2^{32\alpha} K^{-t}(1+1/\rho)
 \prod_{\ell\mid U,\ \ell\ {\rm prime}}(1-\ell^{s-1})^{-1}.
\]
The earlier Euler product estimate bounds the last factor by
\(\exp(40.405584)\). Across all 3,535 parents the modeled probability
of any index exception above this threshold is below \(2^{-111}\).
This calculation is conditional on the published sample obeying the
envelope. It supplies no probability for the existence of a prime
complement.

## Independent controls

Direct powers from z and iterated squaring agreed with the separate
monomial projections on q and the fixed residues on F. At p = 29,
q = 1,103, r = 2, one bit per word, exhaustive enumeration reached
18 of 144 cells. Inequality (1) fails there. At p = 281,
F = 80,929 and q the other 265-bit prime, r = 3, (1) holds with a
factor above \(2^{64}\). The first 1,429 trial lifts reached all
288 cells including all nine carry choices.

A separate test used the **two complete public word values from
346916881** as synthetic targets at p = 281. For r = 1, enumerate
canonical A in the carry interval, fixed modulo F and matching the
target low word. Test membership of \(A/3^{M-1}\) in the subgroup of
order \((q-1)/d\). In this control \(2p(M-1)\) is invertible modulo
that order, so exponent inversion gives z on q. CRT and direct
recomputation reproduced both target words with every parity pair
\((X,W_0)\) at offsets 547, 4,331, 8,040 and 11,412 from the start
of the progression. The true fixed-base value on this control has a
different word.

The offline replay used 3.32 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B replay.py
~~~
