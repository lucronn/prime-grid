# Simultaneously counting every common odd scale of a subtree interval

For the [two-orientation calculation](proth_diffusion_fareycap.md)
use the \(D=x+y\) orientation throughout \(D\le P=2^\ell\).
This covers all roots of minus one at those denominators.
The correction contains the same intervals at different scales.
Their exact joint multiplicities depend on the prime valuations
of **one integer determined by the trace**. This includes singular
cases where different root choices cancel.

A [pairing by five](proth_diffusion_fareyfive.md) uses the formula
without factoring the large integer. For a fixed cut through the
whole problem, more than \(2^{83,048,138}\) distinct primitive
intervals have hits even after removing all scale repetitions.
This rules out listing them individually.
[Replay](proth_diffusion_fareyjoin.py)

## Normalizing all the roots and rows at once

Fix \(p\in\{1,3,5,7\},\ K=2^k,\ \ell+k=h+1,\ \ell,k\ge3\).
A node with \(1<D\le P\) is specified by even \(0<y<D\)
with \(y^2\equiv-P^2\bmod D\). The rest is \(x=D-y,\ z=(P^2-xy)/D\).
The correction in the \(D\) orientation counts rows with \(C>0\),
\(A\) odd of either sign,
\[
          AC=s^2-pK^2,\quad B=A+C+2s,\quad
          \rho=Ax+By+Cz<0,\qquad\rho\equiv\pm1\bmod32.
\]
The interval bound gives \(C<\sqrt p K D/P<4^k\). Thus the
valuation of \(C\) is even. Write
\[
 C=4^jgb,\quad D=ga,\quad \gcd(a,b)=1,\quad a,b,g\text{ positive odd},
 \qquad s=2^j t,\quad 0\le j<k,\quad t\text{ odd}.
\]
Define
\[
 \alpha=2^j bP,\quad \beta=aK/2^j,\quad
 w=\frac{|Cy+sD|}{2^jg}=|2^j b y+at|,\qquad
 \rho=\frac{w^2+\alpha^2-p\beta^2}{ab}.                          \tag{1}
\]
The last identity follows from \(CD\rho=(Cy+sD)^2+C^2P^2-pK^2D^2\).
The variable \(w\) is positive odd. The interval
\(w^2<p\beta^2-\alpha^2\), integrality of \(\rho\) and its
residue are all independent of \(g\).

For a fixed admissible \(p,j,a,b,w\) and \(1<ga\le P\), the
integer multiplicity equals the number of pairs of residue classes
\[
 u^2\equiv-1\bmod ga,\quad v^2\equiv p\bmod gb,\qquad
 \alpha u+\beta v\equiv w\bmod gab.                              \tag{2}
\]
Indeed choose the unique sign \(\epsilon\) such that the least
representative \(y=\epsilon P u\bmod ga\) is even. It is nonzero.
Then \(t=(\epsilon w-2^j b y)/a\) is odd and satisfies
\(t\equiv\epsilon (K/2^j)v\bmod gb\), giving the desired row.
Conversely the sign of \(Cy+sD\) fixes \(\epsilon\), hence both
roots. This accounts for signs exactly once. For \(g=1\), the
integral trace in (1) gives the unique pair modulo \(a,b\), even
when one of those moduli is one.

## The local multiplicity rule

Put \(N=\rho^2+4p(PK)^2\). For each odd prime \(q\) with
\(q^r\parallel g,\ r\ge1\), set \(e=\nu_q(N)\) and
\(z=\min(\nu_q(w),\lfloor e/2\rfloor)\).
The multiplicity is the product of these local factors
\[
 m(q^r)=
 \begin{cases}
 0 & q\equiv3\bmod4,\\
 2 & q\equiv1\bmod4,\ 1\le r\le z,\\
 1 & q\equiv1\bmod4,\ z<r\le e-z,\\
 0 & \text{otherwise}.
 \end{cases}                                                     \tag{3}
\]
Consequently the parity for fixed \(p,j,a,b,w\) counts just
the \(g\) in \(1<ga\le P\) constructed from exponents zero
or \(z+1,\ldots,e-z\) at split primes of \(N\).

For the proof, a prime \(3\bmod4\) already excludes the first root
in (2). At a prime \(1\bmod4\) put \(A_0=\nu_q(a)\) and
\(B_0=\nu_q(b)\). Let \(i\) be a \(q\)-adic square root of
minus one. The two choices \(u=\pm i\) give
\[
  F_\pm=(w\mp\alpha i)^2-p\beta^2,\qquad
  F_+F_-=(ab)^2N .
\]
For either sign the last congruence of (2) determines a unique
\(v\bmod q^{B_0+r}\) if \(q^{A_0}\mid w\mp\alpha i\).
Including the square condition on \(v\) is equivalent to
\(\nu_q(F_\pm)\ge2A_0+B_0+r\). This inequality already implies
the divisibility since \(q^{A_0}\mid\beta\).

If \(A_0>0\), \(w\) is a unit and exactly one \(F_\pm\) is a unit.
The other has valuation \(2A_0+e\), giving (3) with \(z=0\).
If \(A_0=0\), both \(F_\pm/q^{B_0}\) are integral by (1).
Their valuations sum to \(e\) and their difference has valuation
\(\nu_q(w)\). The smaller valuation is exactly \(z\), including
when they are equal. This proves (3) without dividing by \(p\).
At primes outside \(g\), the original pair modulo \(a,b\) is
already unique. The Chinese remainder theorem multiplies all
the local counts.

## A lower bound after grouping

Consider any one allowed cut at the target
\(h=83,048,201,\ \lfloor h/2\rfloor+3\le\ell\le h-2\).
We exhibit exponentially many distinct nonempty \((a,b)\)
at \(p=1,\ j=0,\ P/2<a<P\). Each allows **only \(g=1\)**.

Let \(T=2^{\lfloor\ell/2\rfloor}\). Use the following rectangle
of Gaussian integers \(u+iv\), with \(u\equiv1\bmod4\) and
\(v=4m,\ 1\le m\le J\).

| \(\ell\) | \(u\) | \(J\) |
|---|---|---|
| even | \(3T/4\le u<7T/8\) | \(T/32\) |
| odd | \(T\le u<5T/4\) | \(T/16\) |

Each coordinate has \(J\) choices, \(J^2\ge P/2^{10}\),
and \(a=u^2+v^2\) is \(1\bmod8\) in the required interval.
For \(k<17\) take \(B_*=1\), otherwise put \(B_*=K/256\).
Take \(b=8i+1,\ 0\le i<B_*\).
More than half the \(J^2B_*\) triples have
\(\gcd(u,v)=\gcd(a,b)=1\), by the following estimates.

* The loss to common odd divisors of \(u,v\) is at most
  \(1/4+2(1+\log T)/J+T/J^2<0.251\) as a fraction, by summing
  \((J/d+1)^2\) over odd \(3\le d\le T\).
* Now every prime \(q\mid a\) is \(1\bmod4\). If \(B_*=1\)
  then \(b=1\). Otherwise \(B_*\ge512\). For
  \(q\le\min(T,8B_*)\) a common prime of \(a,b\) costs at most
  \(2J(J/q+1)(B_*/q+1)\) triples. For each \(u\) there are at
  most two choices for \(v\bmod q\). The sum of the fractional
  losses is bounded by
  \[
   0.18+\frac{2(1+\log(8B_*))}{B_*}
       +\frac{2(1+\log T)+16}{J}<0.218.
  \]
  Indeed \(\sum_{m\ge1}(4m+1)^{-2}\le1/25+1/20=0.09\).
* For \(q>T\) there are at most two such primes for each \(a\),
  since \(a<2T^2\). Their additional fractional cost is at most
  \(2/T+2/B_*<0.005\) when \(B_*>1\).

For every surviving triple at \(k\ge17\), take \(w\) congruent
to \(bP u/v\bmod a\) and to \(Ka\bmod b\), and impose
\(w^2\equiv ab\bmod32\) by a class modulo 16. The latter is
possible because \(ab\equiv1\bmod8\). The least positive
solution is at most \(16ab<Ka/2\), within the interval since
\(bP<Ka/16\). For \(k<17\) use the
[single dropped endpoint argument](proth_diffusion_fareyradical.md).
The full interval gives \(K/4\ge2\) hits per node at \(b=1\),
and at most one drops. In both cases (1) has a marked solution.

Finally let \(R(a)\) count roots of minus one modulo odd \(a\)
and vanish for even arguments. The multiplicity of Gaussian
pairs at a given \((a,b)\) is at most \(R(a)\), since equal
roots would make \(uv'-u'v\) a multiple of \(a\) with smaller
magnitude. The [Gaussian second moment](proth_diffusion_fareyradical.md)
gives \(\sum_{a\le P}R(a)^2\le P(1+\log P)\). By Cauchy–Schwarz,
the number of distinct pairs exceeds
\[
  \frac{(J^2B_*/2)^2}{B_*P(1+\log P)}
      >\frac{PB_*}{2^{48}}\ge\frac{PK}{2^{64}}=2^{83,048,138}.
\]
Here \(1+\log P<2^{26}\).
This is a bound on listing primitive intervals with any integer
hits. Their final parities can vanish internally or cancel with
other intervals. A successful algorithm would need to exploit
such additional structure or bypass the list.

## Independent checks

The local multiplicity replay tested 50,816 root convolutions.
The multiplicities 0, 1, 2 and 4 occurred 48,013, 2,745, 57
and one times. The 4 is an actual collision across two primes.
A second check enumerated the original signed rows at every
node with \(D\le P\), including all four \(p\)'s. All integer
multiplicities and the total with the baseline agreed.

| \(\ell,k\) | Rows | Rows with \(g>1\) | Repeated keys | Parity including baseline |
|---|---:|---:|---:|---:|
| 5,3 | 65 | 0 | 0 | 0 |
| 6,4 | 264 | 0 | 0 | 1 |
| 7,5 | 1,640 | 31 | 2 | 0 |
| 8,5 | 3,184 | 54 | 3 | 0 |
| 9,4 | 2,817 | 45 | 1 | 0 |
| 10,3 | 2,017 | 20 | 0 | 0 |

The small replay factors \(N\) to verify the identity. No fast
factorization of target-sized \(N\) is assumed. One low-priority
M4 thread used 0.1941 internal CPU seconds, 0.51 elapsed seconds
and 42,598,400 bytes peak resident memory. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyjoin.py
~~~
