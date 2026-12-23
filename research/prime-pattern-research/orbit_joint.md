# Joint limits on adaptive signs and gcd observations

## Population and result

Use independent hidden inputs from the [wide minus progression](orbit_transcript.md)
with \(m=166096404\), uniform odd \(m\)-bit \(k\),
\(N=k2^m-1\), screened by TF26. Allow up to \(2^{40}\)
such proposals, selection by the complete observable history,
and 15 full proof attempts with binary feedback. Each proposal
can use one of the four sign budgets from that analysis.
Also grant free gcd tests including equality modulo the
whole candidate. The [protocol](orbit_window.md) fixes the
additional budget \(b\).

On the path giving unit responses at every nontrivial gcd,
the tested integers after modular substitution must all
divide some nonzero \(A\) with \(\log_2|A|\le 2^b\).
This includes denominators and intermediate nonunit tests.
For example, \(k=2^{-m}\bmod N\) permits clearing powers
of two. The integer \(A\) may depend on the sign path,
past observations on other inputs and independent coins.
If a hidden numerical input selects a test, charge the
union of all its possible nonzero integers along that path.
All those choices must have identical observable behavior
on unit answers. Any formal zero and its control flow must
already follow from allowed observations. Otherwise the
choice between constants zero and one could reveal arbitrary
bits of the input. No raw candidate, numerical remainder,
hidden index or timing information is granted.

The table gives upper bounds on the probability of at least
one prime in 15 attempts, **including** the rare possibility
that a prime leaves the generic gcd path. The raw count
calculation uses no prime distribution assumption.

| \(b\) | Million signs, \(m\) log bits | Million signs, \(1.9m\) log bits | Eight midpoint signs | 24 signs through quarter shift |
| ---: | ---: | ---: | ---: | ---: |
| 125 | 0.00856% | 0.11410% | 0.11410% | 0.17149% |
| 4,096 | 0.27393% | 3.65230% | 3.65230% | 5.48935% |
| 8,192 | 0.54765% | 7.30191% | 7.30191% | 10.97465% |
| 32,768 | 2.18999% | 29.19980% | 29.19980% | 43.88681% |

The \(b=125\) row includes **all** powers \(2^j\pm1\)
with \(1\le j\le 2^{62}\) because they divide
\(\prod_{j=1}^{2^{62}}(2^{2j}-1)\), of log size at most
\(2^{62}(2^{62}+1)<2^{125}\). The gain from the gcd
screen within a sign cell is below 4.943× there. This
counts the full union even if an oracle chooses the best
power to expose a proper factor on each individual input.
The 32,768 row also covers all those powers through exponent
\(2^{16383}\). The earlier [short TF28 audit](orbit_window.md)
concerns a different, fixed set of candidates.

## A stronger 24-sign estimate

Use the [character expansion, differencing and sieve](orbit_transcript.md)
with \(K=2^{m-2}\) raw positions. Let \(D\) be the product
of the distinct odd trial and argument primes,
\(V=\varphi(D)/D\), and \(r\) the sign rank. A consistent
nonzero sign path defines a cell \(C\). For every squarefree
\(d\le z^2\) coprime to \(2D\) the count in \(C\) divisible
by \(d\) is
\[
 (K/d)2^{-r}V(1+\theta_d),\qquad |\theta_d|\le2^{-s}.
\]
The four triples \((\log_2z,r_{\max},s)\) are
\((40000000,1000000,194)\), \((3000000,1000000,194)\),
\((3000000,8,150)\) and **\((2000000,23,84)\)**.
Only the last needs a new argument.

In that case the progression length after signed
inclusion-exclusion is at least \(2^{162032401}\). Keep
the 146-million-bit maximum group. A prime above
\(2^{8000000}\) can stay in its original group of at
most 125 million bits, removing at most 15 others.
Use \(T=2^{16000000}\) shifts. The same three error
estimates as before give at least 118 bits of cancellation
after all Cauchy steps. When no prime is that large,
choose **exactly \(T=R\)** shifts for the last period
\(R\). This removes the cost of approximating the uniform
CRT distribution throughout the differencing argument.
If the primes above \(2^{1000}\) supply 8 million bits,
take 8 to 16 million bits from them and remove at most
14 groups as before. Local power \(12/25\) suffices.

Otherwise put the less than 8 million large-prime bits
first in the first group. Collect a final period of
15,990,000 to 15,991,000 log bits from the smaller primes.
For \(\log_2 f\le1750000000\) use primes above \(2^{27}\).
The elementary primorial bound \(2\cdot2^{27}+27\)
leaves enough since \(\log_2 f>300000000\) in this branch.
At most 12 removals suffice. For larger \(f\) use primes
above \(2^{30}\) with at most 13 removals. In either case
every completed greedy group except the last exceeds
145,999,000 log bits. The two local powers in the
[complete correlation bound](orbit_transcript.md)
are \(1/19\) and \(1/16\) respectively. In the tighter
case \(15990000/(16\cdot8192)-\log_2 6>119\) before
charging the final interval error. All cases give at
least 118 bits, leaving \(s=84\) after conditioning
and charging the signed truncation.

For the required primorial estimate let
\(F(x)=\log_2(\lfloor x\rfloor!)\) and take
\[
 T(x)=F(x)-F(x/2)-F(x/3)-F(x/5)+F(x/30).
\]
The corresponding combination of floors has period 30,
takes values zero or one, and equals one on \([1,6)\).
Expand factorials in prime powers. Thus \(T(x)\) counts
at least the log weights of all prime powers in
\((x/6,x]\). For \(1\le x\le2^{30}\), integral comparison
and rounding bound the error replacing each \(F(y)\) by
\(y\log_2 y-y/\log 2\) by 64 bits, including \(0<y<1\).
The \(x\log x\) terms cancel. The linear coefficient
\(c\) satisfies \(2^{30c}=2^{15}3^{10}5^6/30\) and
\(c<399/300\). Sum over at most 12 scales, giving
\[
 \log_2\prod_{p\le 2^{30}}p
 \le(399/300)(6/5)2^{30}+12\cdot5\cdot64
 <1.6\cdot2^{30}.
\]

## A lower bound for each generic path

Normalize all counts by \(K2^{-r}\), before dividing by
the size of any cell. For a generic gcd path with sign
cell \(C\), every member of \(C\) coprime to \(A\)
follows that path. The path may also contain other
members. Drop primes already in \(2D\) and take all
remaining primes of \(A\) through \(2^w\) where
\(w=\lfloor(2\log_2 z)/32\rfloor\). Denote their Euler
product by \(F\).

First bound the **joint** density \(VF\). The log size
of \(D\) is below \(2^{32}\) by the trial primorial and
argument budgets. With \(h=b+1\), the product of odd primes
through \(2^h\) has log size at least
\(2^h-h-2-h2^{\lceil h/2\rceil}>2^b+2^{32}\),
by the central binomial coefficient and the higher-power
allowance in [the probe proof](probe.md). Replacing each
prime by the corresponding smallest odd prime only
decreases survival. Thus
\[
 VF\ge J=\left[
 \frac{1.782h\cdot0.69315}{2}
 \exp\left(\frac{1.41}{h\cdot0.69314}+3\cdot2^{-42}\right)
 \right]^{-1}.
\]
The code uses a rational upper bound on the exponential.
Since \(V<1/16\), the reciprocal mass of the added primes
is at most \(-\log F<7.2\).

Use the degree 31 Bonferroni lower bound. Its difference
from the product main term is at most \(7.2^{32}/32!\).
The counted divisors are all within \(z^2\), so the
accumulated frequency error is at most
\(2^{-s}\sum_{j=0}^{32}7.2^j/j!\), in units of \(V\).
For further primes through \(z^2\) use their individual
cell frequencies, costing at most \(V(1+2^{-s})2^{b-w}\).
For larger primes use the unconditional bound \(K/p+1\),
costing at most \(2^{b+r}(z^{-2}+K^{-1})\).
Together the last two terms are below \(2^{-990}\).
The normalized generic count is therefore at least
\[
 H=J-\frac1{16}\left(
 \frac{7.2^{32}}{32!}+2^{-s}\sum_{j=0}^{32}\frac{7.2^j}{j!}
 \right)-2^{-990}>1/25000 .
\]

## The numerator and adaptive choices

Apply the [Selberg square](cf_sieve.md) to the original
sign cell. Its normalized main term is \(V/G\le2/\log z\).
With \(L=1+\log z\), the sum of reciprocal lcms is at most
\(L^2+(L^3-1)/3\). Extract the gcd \(g\) and use the decreasing
integral bound on \((1+\log(z/g))^2/g\). Thus the prime
fraction on every generic path is at most
\[
 \frac{2/\log z+2^{-s}(L^2+(L^3-1)/3)/16}{H}.
\]
The ratio of the sign cell count to this generic count
is at most \((1+2^{-s})/(16H)\). Both estimates permit
discarding every possible proper hit at zero cost.

A nongeneric answer on an actual prime requires that prime
to divide some tested nonzero integer, hence \(A\). To
bound its probability, freeze the coins and other proposals.
For the proposal in question simulate generic gcd answers
up to its first proof, using the failure branch for proof
feedback before any success. The resulting sign leaves
partition its possible values. A zero sign rules out a
prime. In each other leaf, at most \(2^b\) distinct primes
can divide its \(A\), and at least \(K2^{-r-6}\) inputs
realize the sign path. This conditional bound can be
averaged over leaves, even for an adaptive path-dependent
product. Across \(2^{40}\) proposals the exceptional
probability is below \(2^{-165000000}\).

For ordinary attempts condition on the observed history.
The eligible paths impose separate constraints on each
independent input, because all decisions about observations
are fixed given that history. A previous failed proof on
a distinct proposal preserves the present cell bound.
Charge up to 15 generic attempts by the union bound, then
add the exceptional probability. A pure exceptional
whole-hit branch can exist, so this last step uses the
finite supply limit explicitly.

## Reproduction

~~~sh
/usr/bin/time -l nice -n 15 python3 -B orbit_joint.py
~~~

[The calculator](orbit_joint.py) checks the floor weights,
factorial slack, group limits, local powers, accuracy,
truncation and final probabilities using rational arithmetic.
At full-period shift lengths the literal controls gave
1,328 distinct and 664 collided corner systems and 40
successful Cauchy comparisons. A second proof review
independently checked the packing, progression lengths,
prime bound and hidden-choice condition.

