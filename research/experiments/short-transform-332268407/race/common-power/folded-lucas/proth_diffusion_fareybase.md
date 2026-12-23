# A long period survives summation over every baseline denominator

Fix a level \(\ell\), put \(P=2^\ell\), and let the total height
\(h=\ell+k-1\) vary over \(h\ge\ell+2\). Let \(B_\ell(h)\) be the
XOR of the [baseline at infinity](proth_diffusion_fareycap.md),
equation (3), over **all** odd \(D\le P\) and even \(0<y<D\)
with \(y^2\equiv-P^2\bmod D\). At two relevant cuts the least period
is a multiple of \(2\cdot5^{a-1}\) and the least order of a homogeneous
constant-coefficient binary linear recurrence is at least
\[
                8\cdot5^{a-2}>2^{\ell-3}.
\]

| \(\ell\) | \(k\) when \(h=83\,048\,201\) | \(a\) | Lower bound on recurrence order |
|---:|---:|---:|---:|
| 83,048,199 | 3 | 35,766,912 | \(>2^{83\,048\,196}\) |
| 41,524,102 | 41,524,100 | 17,883,457 | \(>2^{41\,524\,099}\) |

The result concerns variation of height at each fixed cut. Direct
evaluation at one height and cancellations with the interval corrections
remain open. [Replay](proth_diffusion_fareybase.py)

## Combining the powers of two

For \(D>1\) each opposite pair \(r,-r\) of roots of \(-1\bmod D\)
gives one even representative of \(\pm Pr\bmod D\) between zero and
\(D\). Since \(y\) and \(P\) are even, the congruence holds modulo
\(2D\) as well. With \(e_D\) the absolute least residue of
\(D^{-1}\bmod32\), its baseline is
\[
 [D\bmod32\in\{9,13,21\}]
   +[32\,\operatorname{dist}(2^{h-3}r,D\mathbb Z)>e_D D].
\]
Indeed \(2^{k-3}P=2^{h-2}\), and dividing the distance from
\(2D\mathbb Z\) by two gives the stated power. Each pair therefore
has period dividing the multiplicative order of two up to sign.

## One unique denominator

Put \(m=5^{a-1}\), \(D_*=5m\). Both cuts satisfy
\(8m<P<12m\). Every prime \(q\mid D\) must be \(1\bmod4\).
The only eligible multiple of \(D_*\) in the range is \(D_*\)
itself. For any other \(D\), a factor \(m\) in the order of
two would require some prime \(q\mid D\) with \(m\mid q-1\).
Indeed the order is the least common multiple of the prime-power
orders, each dividing \(q^{b-1}(q-1)\) for \(q^b\parallel D\).
The power of five in \(D\) is too small to supply this factor.

The only possible competing primes are \(1+4m,1+8m\).
At the first cut they have proper divisors 3 and 13 respectively,
and at the second cut 113 and 3 respectively. Thus the sum of
every other contribution has a period indivisible by \(m\).

## The full period at \(D_*\)

The order of two modulo \(5^a\) is \(4m\), since it is four modulo
five and \(\nu_5(2^{4\cdot5^j}-1)=j+1\) by binomial expansion.
There is exactly one opposite root pair of \(-1\), namely
\(\pm2^m\bmod D_*\). Multiplying a root successively by two visits
all units, with period \(2m\) up to sign. Denote this pair's
baseline sequence by \(f(h)\).

For unit representatives \(0<x<D_*\) let
\[
 I(x)=[\min(x,D_*-x)>e_{D_*}D_*/32],\qquad \xi=2^m\bmod D_*.
\]
Consider \(g(h)=f(h)+f(h+m)\), of period dividing \(m\). It is
\(I(x)+I(\xi x)\) at \(x=2^{h-3}r\bmod D_*\), as the constant mask
cancels. If its period divided \(m/5\), it would also be invariant
under the shift \(4m/5\). The multiplier \(2^{4m/5}\) is one modulo
\(m\) and has order five modulo \(5m\). Its orbits on units are
exactly the five lifts of each unit modulo \(m\).

At the first cut \(e_{D_*}=1\), so the complement of \(I\) is
an arc of length \(D_*/16\) around zero. At the second cut
\(e_{D_*}=13\), so \(I\) itself is an arc of length \(3D_*/16\)
around the midpoint. Both lengths are less than \(m\). On every
five-element fiber this sparse mask has at most one hit, and
multiplication by \(\xi\) sends fibers to fibers. Their XOR cannot
be constantly one on a fiber. Consequently invariance would force
\(I(x)=I(\xi x)\) on every unit.

For a contradiction take the sum \(S\) of \(x^2 I(x)\) over all
units modulo \(D_*\) and reduce modulo 25. Invariance would imply
\(S=\xi^2 S=-S\bmod25\), hence \(S=0\bmod25\). The unrestricted
unit square sum is zero by the same permutation argument.
Multiples of five contribute zero modulo 25. With
\(b=\lfloor e_{D_*}D_*/32\rfloor\), the two excluded prefixes give
\[
 S\equiv-2\sum_{x=1}^{b}x^2
   =-\frac{b(b+1)(2b+1)}3\equiv20\bmod25 ,
\]
since \(b\equiv7\bmod25\) at both cuts. This proves that \(g\)
has least period \(m\).

## Recurrence order

Let \(T\) shift the height by one. The minimal binary annihilator
of \(g\) divides the squarefree polynomial \(X^m-1\) and must contain
a factor of order \(m\). Otherwise \(g\) would have period dividing
\(m/5\). The cyclotomic polynomial \(\Phi_m\) is irreducible over
\(\mathbf F_2\) because the order of two modulo \(m\) is
\(\varphi(m)=4\cdot5^{a-2}\). Since \(g=(T^m+1)f\), the minimal
annihilator of \(f\) must contain \(\Phi_m^2\). In fact applying
\(T^m+1\) removes one copy of each common irreducible factor.
The other denominators have a common period indivisible by \(m\),
so their annihilator is coprime to \(\Phi_m\). Their sum with
\(f\) retains both copies. This forces a period divisible by
\(2m\) and a recurrence order at least \(2\varphi(m)=8m/5>P/8\).

## Checks

The replay brackets the two powers \(m\) with 80-bit mantissas,
rounding both bounds outward after each square and multiplication.
It verifies the bounds on the first 512 powers against full integers.
The two large checks use only these brackets and small modular powers.

For two smaller cuts the replay enumerates the even roots directly.
Choose \(J\) as the least common multiple of \(m/5\) and the totients
of all eligible nonspecial denominators. In both controls
\(m\nmid J\). At the four offsets \(0,m,J,J+m\) every nonspecial
contribution cancels. The complete baseline bits have odd XOR.
Each original even-root test was also checked against the combined
power formula.

| \(\ell\) | \(a\) | Root pairs | Starting \(h\) | Four bits |
|---:|---:|---:|---:|---|
| 10 | 4 | 161 | 12 | 1 1 0 1 |
| 12 | 5 | 652 | 14 | 1 0 0 0 |

The single-thread low-priority replay took 0.1909 internal CPU seconds,
0.23 seconds elapsed and 15,958,016 bytes peak resident memory.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareybase.py
~~~
