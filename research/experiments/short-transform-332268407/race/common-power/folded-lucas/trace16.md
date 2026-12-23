# Two explicit order-16 traces

Write \(f(x)=x^2-2\). In each family below two reverse steps from zero
give \(f(x)=r,\ r^2=2\) by rational operations, or a failed denominator
exposes a square divisor. This bypasses the second
[reverse Lucas step](../../cofactor/reuse/transfer/reverse.md) for these
new moduli. The [small checks](trace16.json) include 15 primes and
181 composites with valid traces, plus 11 composites detected by a
denominator.

For every prime \(q\mid n\) at which the trace exists, let \(z\) solve
\(z^2-xz+1=0\) over \(\mathbf F_{q^2}\). Then
\(z^4+z^{-4}=f(f(x))=0\), so \(z^8=-1\) and \(z\) has order 16.
Frobenius fixes or inverts \(z\), forcing \(q\equiv\pm1\bmod16\).
The exceptional primes below are themselves 1 modulo 16.
A sieve can therefore restrict trial division to these two classes.
The trace supplies only four bits of order in either family. The
deterministic prime checks below still require a large power.

## Construction

Work first with indeterminates \(T,R\), with \(R^2=2\). Choose
\(P,Q\) such that the two successive norms are
\[
 (P+\sqrt{2+R}\,Q)(P-\sqrt{2+R}\,Q)=A+R D,\qquad
 (A+R D)(A-R D)=A^2-2D^2 .
\]
In each case the second norm equals \(n\) or \(-n\) at the chosen
integer \(T=t\). Where \(D(t)\) is a unit modulo \(n\), set
\[
 r=-A(t)/D(t),\qquad x=P(t,r)/Q(t,r)\pmod n .
\]
The two norm identities give the requested \(r^2=2,\ x^2=2+r\) whenever
the second denominator is a unit. The choices of coefficients cancel
the low powers of \(T\) in the second norm, yielding large powers of
two in \(n\mp1\).

### Proth

Take \(u\ge4\), a positive \(v\) coprime to 6 with \(v^2\le2^u\), and
\(t=v2^u\). Use
\[
 \begin{aligned}
 P&=1+(1+2R)T^2, &Q&=T,\\
 A&=1+9T^4, &D&=3T^2+4T^4 .
 \end{aligned}
\]
Thus
\[
 n=A(t)^2-2D(t)^2=49t^8-48t^6+1=k2^m+1,\qquad
 m=6u+4,\quad k=v^6(49v^2\,2^{2u-4}-3).
\]
Here \(k\equiv5\bmod8\) and \(0<k<49\cdot2^{6u-4}<2^m\).
Since \(3\nmid t\), \(n\equiv5\bmod12\). A prime input therefore
has \(3^{(n-1)/2}\equiv-1\bmod n\). Conversely that congruence forces
every prime divisor to be \(1\bmod 2^m\) by the order of 3, proving
primality since \(2^m>\sqrt n\).

The denominator \(Q=t\) is a unit. A prime dividing both \(D(t)\)
and \(n\) divides \(A(t)\) and \(3+4t^2\). Reducing \(16A(t)\)
modulo the latter gives 97. Thus the only obstruction is
\(4t^2\equiv-3\bmod97\), which gives \(97^2\mid n\). At \(v=1\) this
cannot occur since \(4^{24}=1\) and \((-3)^{24}=-1\bmod97\).

### Riesel

Take odd \(u\ge3\) and \(t=2^u\). Use
\[
 \begin{aligned}
 P&=1+(1+R)T^2, &Q&=T-(R-1)T^2,\\
 A&=1+T^4, &D&=T^2+2T^3+3T^4 .
 \end{aligned}
\]
This time
\[
 \begin{aligned}
 n&=2D(t)^2-A(t)^2=17t^8+24t^7+20t^6+8t^5-1=k2^m-1,\\
 m&=5u+3,\qquad k=17\cdot2^{3u-3}+3\cdot2^{2u}+5\cdot2^{u-1}+1 .
 \end{aligned}
\]
Since \(t\ge8\), \(k<3t^3<2^m-1\). Here \(t=-1\bmod3\), so
\(n\equiv7\bmod24\), \(m\) is even and \(k\equiv5\bmod6\).
The [deterministic Lucas test](../folded-square/batch.md) applies.
For \(C_j(z+z^{-1})=z^j+z^{-j}\), primality is equivalent to
\(C_{(n+1)/4}(4)=0\bmod n\). The size bound gives \(2^m-1>\sqrt n\).

The resultant of \(A,D\) is 68, so the only possible common odd
prime is 17. Reducing \(27A\) modulo \(1+2T+3T^2\) gives \(26+4T\).
Hence the obstruction is exactly \(t=2\bmod17\), or \(u=1\bmod8\),
and then \(17^2\mid n\).

If \(Q(t,r)\) vanished at any other prime divisor, the first norm
would force \(P(t,r)=0\) there too. Then \(t=1/(r-1)=r+1\) and
\(0=1+(1+r)^3=8+5r\). Multiplying by \(8-5r\) gives 14, so the prime
would be 7 and \(t=5\bmod7\). Powers of 2 modulo 7 are \(1,2,4\).
This proves that the second denominator is a unit wherever needed.

## Small deterministic checks

The [replay](trace16.py) expands both identities over integer
polynomials and checks the resultants. It compares the Proth and Lucas
tests with FLINT's proven primality test. For every computed trace it
multiplies by \(Z\) directly in \((\mathbf Z/n)[Z]/(Z^2-xZ+1)\),
checking the first return to 1 at step 16 and the value \(-1\) at
step 8. Full factorizations through 96 bits covered 21 inputs with
51 prime divisors counted once per input. Each divisor satisfied
the restriction modulo 16.

| Family | Range | Primes | Composites with trace | Failed denominator |
|---|---|---:|---:|---:|
| Proth | \(4\le u\le36,\ v\in\{1,5,7,11,13,17\},\ v^2\le2^u\) | 14 | 164 | 5 |
| Riesel | Odd \(3\le u\le49\) | 1 | 17 | 6 |

Examples with \(v=1\) give the following residues.

| Family | \(u\) | \(n\) | \(x\) | Prime |
|---|---:|---:|---:|---|
| Proth | 5 | 53824530153473 | 52524137252224 | No |
| Proth | 6 | 13788975323938817 | 10281764449286953 | Yes |
| Riesel | 3 | 341049343 | 40865354 | No |
| Riesel | 13 | 344860390428888341438623656181759 | 23207240023245946152303121750584 | Yes |

## Prize-size controls

For \(u\ge32\), the bounds
\(|n/t^8-49|<2^{-24}\) and \(|n/t^8-17|<2^{-24}\) apply to the
respective families. Arb intervals evaluate the bit and decimal
lengths using \(8u\log2+\log(v^8 n/t^8)\), with \(v=1\) for Riesel.
The replay evaluates each polynomial at \(v2^u\bmod q\) for all
1,229 primes through 10,000. Every hit is independently verified
using the expansion \(k2^m\pm1\) modulo successive prime powers
through the first failure.

| Family | \(u\) | \(v\) | \(m\) | Digits | Factors through 10,000 |
|---|---:|---:|---:|---:|---|
| Proth | 41,524,101 | 1 | 249,144,610 | 100,000,002 | 8081 |
| Proth | 41,524,101 | 7 | 249,144,610 | 100,000,009 | \(97^2,113,463,3121\) |
| Proth | 41,524,101 | 17 | 249,144,610 | 100,000,012 | None |
| Riesel | 41,524,101 | 1 | 207,620,508 | 100,000,001 | 31, 1487 |
| Riesel | 41,524,105 | 1 | 207,620,528 | 100,000,011 | \(17^2\) |
| Riesel | 41,524,109 | 1 | 207,620,548 | 100,000,021 | None |

The two surviving cases have unknown primality. These families have
much larger odd multipliers than the [screened blocks](suffix.md),
so the short-suffix size assumptions there do not apply.

Run offline from this directory.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B trace16.py
