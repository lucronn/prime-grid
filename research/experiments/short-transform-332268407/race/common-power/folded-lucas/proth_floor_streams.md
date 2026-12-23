# Two floor sums count Proth primes

Take \(B=2^m,\ m\ge1\), a positive odd \(H\), and distinct candidates
\(n=1+Bh\) with \(h\mid H,\ 0<h<B\). Let \(a\) be a positive odd
integer of Jacobi symbol \(-1\) at every candidate. Define
\[
 F=a^{BH/2}+1,\qquad C(x)=\sum_n\lfloor x/n\rfloor .
\]
The exact prime count is \(C(F)-C(F-1)\). Each difference tests
\(n\mid F\). At a prime, Euler's criterion and odd \(H/h\) imply
divisibility. A common prime divisor \(q\mid n,F\) forces the order
of \(a\bmod q\) to divide \(BH\) but not \(BH/2\), hence \(q=1\bmod B\).
Then \(n/q=1\bmod B\), so a proper divisor would give
\(n\ge(B+1)^2\), impossible. Thus every composite has \(\gcd(n,F)=1\).

Reducing the two sums modulo \(2^{28}\) gives the count **modulo**
\(2^{28}\) after modular subtraction. Its least nonnegative residue
is exact for fewer than \(2^{28}\) candidates, including the
[26-factor family](proth_divisor_order.md) with \(a=3\).

## The price of a universal periodic readout

Write \(\mathcal C\) for the composites and
\(L=\operatorname{lcm}_{n\in\mathcal C}n\), taking \(L=1\) for an empty set.
The single bit \(S(t)=C(tF)\bmod2\), for integer \(t\), has least period
**exactly \(L\)**. Prime summands are even because \(F\) is even and
\(n\) odd. Each composite summand has period \(n\). Reflection gives
\[
 S(t)+S(-t)=|\mathcal C|+\sum_{n\in\mathcal C}[n\mid t]\pmod2 .
\]
Over \(\mathbf F_2\) the indicator sum for \(t\ge0\) has generating
function \(\sum_{n\in\mathcal C}1/(1-x^n)\). At a primitive \(n\)-th
root in the algebraic closure only the term indexed by \(n\) has a
pole. Distinct candidates cannot divide one another since a proper
quotient is at least \(B+1\). The pole is simple since \(n\) is odd.
Any period \(d\) of \(S\) gives the indicator sum period \(d\), with
denominator \(1-x^d\). Each pole forces \(n\mid d\), proving the claim.

For integers \(u,v\) and positive integers \(b,r\), the fixed query
\(\lfloor(utF+v)/b\rfloor\bmod r\) has period \(br\). This includes
modular reductions and low quotient bits. If a decoder sees \(t\)
only through finitely many such queries and returns \(S(t)\) for
every \(t\), the lcm of their \(br\)'s must contain \(L\).
For the entire 26-factor family the [verified sieve](proth_divisor_band.md)
already certifies \(K=55,516,329\) composites. The
[overlap bound](proth_divisor_eliminate.md) gives
\(\log_2 L>332192816K-649\cdot3^{26}\), over **2.099 PB** of combined
dense period width. This concerns all multipliers on the full family.
The cost at \(t=1\) alone and the corresponding bound after removing
the known composites remain open.

The reflected stream also needs linear recurrence order at least
\(\sum_{n\in\mathcal C}\varphi(n)\) over \(\mathbf F_2\), one denominator
degree per distinct primitive pole. With \(m=332192816\) each input
has fewer than \(m+3225\) distinct prime factors. For \(s\) such factors,
\(\varphi(n)/n\ge\prod_{i=1}^s i/(i+1)=1/(s+1)\). The known composites
alone give order above \(2^{m-3}\), since \(8K>m+3226\).

[Replay](proth_floor_streams.py) checks both sums and exhaustively
tests seven small periods from 1 through 1,550,285. For \(m=6\)
and \(h=1,7,31\) only 449 is prime. The composites 65 and 1,985 share
a factor of five and give least period 25,805. The replay also checks
the saved sieve mask's digest and population.

~~~sh
rtk proxy nice -n 19 python3 -B proth_floor_streams.py
~~~
