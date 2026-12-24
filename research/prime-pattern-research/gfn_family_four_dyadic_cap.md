# How often could any dyadic zero sign reject a fourth-power input?

At the proposed 84.375-bit screen, a conditional upper bound on the
chance of **any** such flag on one row is **0.967 parts per million**.
That gives fewer than 1.5 expected flags across 1,548,532 screened
rows, even allowing all powers of two, every available rotation and
free evaluation. The assumption concerns the chance of divisibility
at each unscreened prime. The order restrictions and counting
inequalities below hold unconditionally.

The [reduced early signs](gfn_family_four_early_words.md) gave 232
zero rows, all explained by six primes below the first admissible
target progression. The [temporal signs](gfn_family_four_sign_temporal.md)
reuse the same zero event. Here we count the remaining possibilities
at the target power. This specializes the
[suffix order count](gfn_suffix_units.md#counting-the-possible-orders-of-the-literal-three)
to powers of three whose exponents have no odd part, so we can sum the
orders directly.

## Which events are covered?

Write

$$
N=2^{21},\qquad P=(4z^4)^N+1,\qquad A=8N=2^{24}.
$$

Every prime divisor q of P is odd. Since $(2z^2)^{2N}=-1\bmod q$,
the order of $2z^2$ is $4N$. Thus $q=1\bmod 8$ and two is a square
modulo q. Taking $U=\sqrt{2}\,z$ in that field gives
$U^{4N}=-1$, so U has order A and $q=1+At$.

Let $\eta,\xi$ be any elements of $\mathbb Z/P\mathbb Z$ whose
orders divide powers of two. Consider a zero Jacobi symbol of

$$
                       \eta\,3^{2^u}-\xi,\qquad u\ge0.
$$

This means that some prime divisor q of P makes
$3^{2^u}=\xi/\eta\bmod q$. Raising to a sufficiently large power
of two gives one. Hence $\operatorname{ord}_q(3)=2^k$ for some k.
Three never divides P. This argument permits repeated prime factors,
different rotations at different checkpoints and rotations that
depend on the row. The **union** of all such flags is bounded by the
same set of q. A single qualifying q is charged once, regardless of
how many checks it triggers.

In particular $\omega=(2z^2)^{N/2}$ has $\omega^4=-1\bmod P$.
The four temporal octets use $u=v-4,\ldots,v-1$ with
$v=N(2+4v_2(z))$, $\eta=1$ and $\xi=\omega^j$. The older last
octet takes $\eta=-1$. All these choices qualify. A zero can involve
the entire modulus, so the count overestimates safe rejections.
For a proper common divisor, compositeness follows directly.
The estimate concerns zero symbols only. Nonzero sign correlations
and powers with odd multipliers in the exponent require separate
arguments.

## Assumption about divisibility after selection

Use the [projected cutoff](gfn_family_four_yield.md#precision-at-the-projected-cutoff)
$X=356472542425\cdot2^{46}$, screening through X inclusive.
This is the first whole window of width $2^{46}$ reaching
$2^{84+3/8}$. In particular $X\ge(5/4)2^{84}$. An unscreened
prime $q>X$ has $q-1\ge X$.

In the [prescribed-sign model](gfn_family_square_sign.md#exact-local-comparison),
write $U=g^e$ for a generator g modulo q and put $D=4N$.
Since $q-1=2Dt$, the condition for a strike is

$$
               De=Dt\bmod 2Dt,\qquad e=t\bmod 2t.
$$

Fix the parity of e. A fresh uniform exponent of that parity
has $Dt$ possibilities. The congruence accepts D if parity matches
and zero otherwise. Thus the marginal strike probability is at
most $1/t=A/(q-1)$. Either square root of two gives the same
strike condition since D is even.

Assume this **upper cap** persists conditional on the selection
rule and preceding screen, at each unscreened q with the required
order of the literal three. The order itself is fixed by q. The
model randomizes the remaining coordinates of the row modulo q.
This extension to the exceptional orders, including large divisors,
is an assumption. Arithmetic bias or a selection rule correlated
with these residues could violate it. For a fixed integer z every
divisibility outcome is deterministic. The probability bound
describes the model and supplies no empirical rate for that list.
The union bound allows arbitrary dependence across primes
and across rows.

## Count the possible orders

For $k=0,1,2$ every possible q is at most five. For $k\ge3$ let
$J_k$ count all distinct primes above X in the progression with
order $2^k$ for three. Put $m=2^{k-1}$. Their product divides
$3^m+1$, since $3^m$ then has order two. As $4\mid m$,

$$
2^{84J_k}\le 3^m+1\le 82^{m/4}<2^{8m/5},
\qquad J_k<\frac{2^k}{105}<\frac{2^{k-1}}{52}.
$$

The last exponential comparison uses $82^5<2^{32}$. For all
$k\le44$ together, charge the maximum $A/X$ per prime. This costs
at most

$$
              \frac{A}{X}\frac{2^{44}}{52}
                \le\frac{4}{5}\frac{2^{-16}}{52}.
$$

For $k=45+r$ with $r\ge0$, write $q=1+2^k s$ and
$h=\lceil(5/4)2^{84-k}\rceil$. Then $s\ge h$.
Euler's criterion gives $(3/q)=(-1)^s$ since
$3^{2^{k-1}}=-1\bmod q$. Quadratic reciprocity gives
$(3/q)=(q/3)$ since $q=1\bmod4$. Even s must be zero modulo
six. Odd s must have $2^k s=1\bmod3$, leaving one odd class
modulo six.

Among the possible s, the first two reciprocals cost at most
$2/h$. For $i\ge1$ the $(i+2)$-th s is at least $h+3i$,
since every block of six consecutive integers permits at most
two choices. Integrating the decreasing tail bounds the sum by

$$
          \sum_s 1/s\le 2/h+\tfrac13\ln(1+3J_k/h).
$$

Multiply this by $2^{24-k}$ for the strike cap. The endpoint
terms through $k=84$ cost at most $40\cdot2^{-59}$, using
$h\ge2^{84-k}$. The rest cost at most $2^{-59}$, using
$h\ge1$. For the logarithm,

$$
\frac{3J_k}{h}\le\frac{3\cdot4\cdot32}{5\cdot52}4^r
 <\tfrac32\,4^r,\qquad
\ln(1+3J_k/h)\le\ln(5/2)+r\ln4.
$$

Both $\sum_{r\ge0}2^{-r}$ and $\sum_{r\ge0}r2^{-r}$ equal two.
Adding the low orders and the endpoints gives the full bound

$$
  \Pr(\text{any flag})\ \le\
  \frac{4}{5}\frac{2^{-16}}{52}
       +82\cdot2^{-60}
       +\frac{2^{-21}}{3}\,2\ln10
  <\frac{967}{10^9}.
$$

## Sensitivity and reproduction

If every relevant marginal cap is relaxed to $B/t$, multiply
the bound by B, capped at one. Even a thousandfold relaxation
gives less than 0.0967% expected flagged rows. Reaching 1%
would require a multiplier above 10,341 under that common
envelope. If an uncontrolled group of orders has total flag
probability at most $\delta$, one can instead add $\delta$
to the bound on the controlled group. The calculation gives
no such allowance for free.

The [verifier](gfn_family_four_dyadic_cap.py) uses standard Python
integer and rational arithmetic. It checks the cutoff by eighth
powers and bounds $\ln 10<2.303$, $\ln2<0.7$ by the first 13
positive terms of the exponential series. Its second calculation
keeps the exact window and sums $3\le k<97$ individually. For
$L=\max(A,2^k)$ use $h=\lceil X/L\rceil$ and
$J=\lfloor2^k/105\rfloor$. At $k<24$ the order makes three
a square, so $q=1+Ls$ forces $3\mid s$, again allowing two
classes modulo six. Charge the smaller of $J/h$ and the harmonic
bound, multiplied by $A/L$. For $x\ge1$ the two adjacent
nonnegative integers j bracketing $\log_2 x$ give upper bounds
$\ln x\le0.7j+x/2^j-1$.

For the omitted orders $k\ge K=97$, even all integers starting
at one give a reciprocal sum at most $1+k\ln2$ when $J_k>0$.
The total omitted charge is bounded by
$2^{25-K}(1+0.7(K+1))$. The verifier checks the finite calculation
plus this tail against .889 parts per million. Only the displayed
approximations use floating point.

~~~sh
python3 -B gfn_family_four_dyadic_cap.py
~~~

The closed estimate gave .966854585 parts per million, or
1.497205264 expected flags on the stated quota. Keeping
the individual orders tightened this to .888740416 parts
per million, or 1.376242974 expected flags. These are
rounded upper estimates under the same hypothesis. One
low-priority M4 run used .02 CPU seconds, .04 elapsed
seconds and 18,186,240 bytes peak resident memory.
The reference is a prospective fourth-power workload.
The [priced campaign](gfn_family_intervals.md) uses a
different list and has its own supply and proof costs.
