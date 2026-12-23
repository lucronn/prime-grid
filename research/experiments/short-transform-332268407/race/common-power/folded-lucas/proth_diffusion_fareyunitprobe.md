# Exact GCDs of dyadic floors of a quadratic irrational

For the [quadratic pool](proth_diffusion_fareypool.md) the first
902 blocks of dyadic approximations each give GCDs below the
[conditional local model cutoff](proth_diffusion_fareybudget.md)
whenever the GCD is proper. There is a cheap way to calculate each
such GCD. At the full prize exponent, four probes reproduced their
known factors, and four controls gave one. The eight calculations
took 0.02522 CPU seconds. [Replay](proth_diffusion_fareyunitprobe.py)

## The regular continued fraction

Write
\[
 u=166\,096\,403,\quad M=2u+1,\quad s=3073+6i,\quad 0\le i<2^{26},
 \quad S=2^u s,\quad A=29s^2,\quad n=1+A2^M=1+58S^2.
\]
For \(\omega=\sqrt{58n}\), the two successive complete quotients
after \(58S\) are \((\omega+58S)/58\) and \(\omega+58S\).
They repeat, giving \([58S;\overline{2S,116S}]\). Put
\(\epsilon=2n-1+2S\omega\). Encoding a convergent \(P_j/Q_j\)
as \(P_j+Q_j\omega\), the recurrence gives
\[
  (58S+\omega)\epsilon^k\quad(j=2k),\qquad
  \epsilon^{k+1}\quad(j=2k+1).
\]
Modulo \(n\), use the formal relation \(\omega^2=0\). The two
coefficient pairs become \((-1)^k(58S,2k+1)\) and
\((-1)^{k+1}(1,-2(k+1)S)\). The GCDs with either coordinate therefore
reduce to GCDs with small indices because \(58S\) is a unit.

## A varying word from the binary expansion

Take \(F=\lfloor 2^k\omega\rfloor\). For \(0\le k<u\) this is
\(2^k58S\), since \(\omega-58S=58/(\omega+58S)\). For later shifts
use
\[
 k=(2m-1)u+r,\qquad 1\le m\le u,\qquad 0\le r<2u.
\]
Set \(X=58S^2=n-1\), \(D=2^{2m-1}58^{m-1}s^{2m-1}\), and
\(C_j=\binom{2j}{j}/(j+1)\). If \(T_m\) truncates
\(2^k58S\sqrt{1+1/X}\) after the term in \(X^{-m}\), then
\[
 D T_m=2^r P_m(X),\quad
 P_m(X)=2^{2m-1} X^m+\sum_{j=1}^m (-1)^{j-1}4^{m-j}C_{j-1}X^{m-j}.
\]
The recurrence \(P_{m+1}=4X P_m+(-1)^m C_m\) gives
\(R=P_m(-1)=(-1)^m\binom{2m-1}{m-1}\). Thus with \(b=D(T_m-F)\),
\[
            \gcd(n,F)=\gcd(n,R\,2^r-b).
\]
Here \(b\) is integral and \(D\) is a unit modulo \(n\).

Recover \(b\) using only \(w=2^r P_m(X)\bmod D\), computed by
the recurrence modulo \(D\). In \(D\,2^k\omega\) the next term
after \(D T_m\) is \((-1)^m C_m/B\) for \(B=232s^2\,2^{2u-r}\).
The remaining alternating tail has sign \((-1)^{m+1}\) and
magnitude below \(C_m/(BX)<1/B\), since successive magnitudes
have ratio below \(1/X\) and \(C_m<4^m<X\). Compute
\[
 z=\left\lfloor\frac{Bw+(-1)^m C_m}{BD}\right\rfloor,\qquad b=w-Dz.
\]
Decrease \(z\) by one before computing \(b\) when the fraction is
integral and \(m\) is even. No other rounding change is possible.
For \(B>C_m\), \(z=0\) except when \(w=0\) and \(m\) is odd,
in which case \(z=-1\). A bit comparison usually avoids forming
\(B\). In all cases \(|b|<D+C_m/B<2D\).

## Factor-size bound

Let \(H=66m+28<M/2\). Since \(s<2^{29}\) and \(A<2^{63}\),
\(D<2^{66m-36}\) and
\(A\max(|R|,|b|)<2^H\). Use the
[short-row argument](proth_diffusion_fareysparse.md) in the
determinant-\(M\) lattice \((j,e)=(j,hM-jr)\). There is a primitive
row with \(j>0,\ 0\le h\le j,\ Hj+|e|\le\sqrt{2MH}\). For this row,
the GCD divides
\[
       L=R^j 2^{\max(0,-e)}-(-A)^h b^j2^{\max(0,e)}.
\]
This follows by substituting \(b=R2^r,\ -A=2^{-M}\) modulo the GCD.
For nonzero \(L\), reduce both original arguments modulo \(|L|\)
by modular powers to recover the exact GCD.

If \(L=0\), \(b\ne 0\). Comparing valuations at two shows \(j\mid e\)
and hence \(j\mid M\) by primitivity. Comparing valuations at 29
gives \(j\mid 1+2v_{29}(s)\). Since \(s<29^6\) and
\(\gcd(M,3\cdot5\cdot7\cdot11)=1\), we have \(j=1\). For \(h=0\)
or \(1\), respectively, \(R2^r-b=0\) or \(-nb\), so the GCD is \(n\).
Every proper answer therefore satisfies
\[
        \gcd(n,F)<2^K,\qquad K=2+\lfloor\sqrt{2MH}\rfloor.
\]

| Block \(m\) | Upper cutoff \(K\) in bits |
|---:|---:|
| 1 | 249,906 |
| 902 | 6,290,535 |
| 903 | 6,294,019 |
| 2,494 | 10,458,449 |
| 2,495 | 10,460,546 |

This is an unconditional size bound. Its relevance to discovery
probability is conditional on the local model. Free access to all
divisors through \(2^{6\,293\,000}\) would supply every proper
answer for the first 902 blocks, including adaptive probes. Under
the stronger shared-unit comparison at the central yield, the
analogous cutoff \(2^{10\,460\,000}\) covers 2,494 blocks.

## Targeting known factors and replaying the sieve

At \(m=1\), \(D=2s,\ R=-1\), and \(w=2^r\bmod 2s\ne0\)
for all pool labels. Thus for \(r\ge1\)
\[
      \gcd(n,F)=\gcd(n,2^{r-1}+(2^{r-1}\bmod s)).
\]
For a candidate hit at a prime \(p\mid2^t+1\), choose
\(e=\mathrm{lcm}(\mathrm{ord}_s(2),t)\) and \(r=e+1\).
When \(e/t\) is odd and \(r<2u\), the right-hand side contains
\(p\) since the remainder modulo \(s\) is one.

We factored \(2^t+1\) for \(1\le t\le64\), keeping distinct primes
above \(2^{20}\) with a root in the pool. For each prime, the two
roots of \(1+58\cdot4^u s^2=0\bmod p\) give two progressions in
\(i\). We checked **all 142 hits** by positive powers using
\(1+29s^2\,2^M\bmod p\). Comparing with the
[previous mask](proth_diffusion_fareyshift.md) gave **31 new
exclusions**, for **50,438,726 excluded and 16,670,138 unresolved**.

| \(t\) | \(p\) | Starts | Hits | New | Eligible for chosen probe |
|---:|---:|---:|---:|---:|---:|
| 23 | 2,796,203 | 2,087,273 and 2,572,041 | 48 | 12 | 0 |
| 28 | 15,790,321 | 808,867 and 4,453,549 | 9 | 1 | 1 |
| 29 | 3,033,169 | 141,713 and 868,319 | 45 | 10 | 1 |
| 32 | 6,700,417 | 342,117 and 1,890,331 | 20 | 3 | 2 |
| 37 | 25,781,083 | 14,023,286 and 20,350,467 | 5 | 1 | 0 |
| 45 | 18,837,001 | 6,509,118 and 18,605,859 | 7 | 3 | 0 |
| 48 | 22,253,377 | 12,916,800 and 16,753,345 | 6 | 0 | 0 |
| 52 | 308,761,441 | 37,984,931 and 64,934,525 | 2 | 1 | 0 |

The pair SHA-256 uses each new \(i,p\) encoded as two little-endian
32-bit words, in increasing \(t\), progression start, then label.
The full mask uses one byte per increasing label, zero for excluded
and one for unresolved.

~~~text
3525deac41ddf43ecdc195a89c46ac6777a232906108ca6e7ebf9df7f302f696
1b6c0e23431076bb404cea9d343d53cb180788bf61b379383c378006594e50c5
~~~

| Label | \(r\) | Observed exact GCD | Control label at same \(r\) |
|---:|---:|---:|---:|
| 808,867 | 3,326,261 | 15,790,321 | 1 |
| 9,241,220 | 57,412,896 | 3,033,169 | 2 |
| 7,042,534 | 538,721 | 6,700,417 | 7 |
| 20,443,368 | 75,485,089 | 6,700,417 | 16 |

All four controls gave one. Reduced-scale comparisons checked 200
convergents and 840 floors against direct integer arithmetic, including
two proper GCDs. Previous-mask reconstruction took 1.5711 CPU seconds
and progression generation with order selection took 0.00216. The
ordinary factor search supplied all 31 exclusions before any floor
GCD was computed. The four matches test arithmetic on selected labels
and provide no evidence for improved prime selection.
