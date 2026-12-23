# What survives the weight trace at the prize exponent

In the [weight trace](proth_diffusion_weighttrace.md) put \(a=1\),
\(h=29\), \(R=2^L\), \(L=166096401\) and \(H=R^2/2\).
The first ten nonempty levels counted downward from \(L\)
have **702 certified zeros out of 1,948 terms**. At the other
end of the calculation the reciprocal series still has at least
\(2^{166096371}\) distinct arguments after all equal indices
are cancelled. These are counts in a particular formula. The
full sum and its discovery cost remain open.
[Checks and arithmetic replay](proth_diffusion_weighttracecheck.py)

## Reusing the divisor certificates

At \(j=L-b\), \(1\le b\le10\), the argument for a signed odd
frequency \(t\) is
\[
 n=(29\cdot4^b-32t^2)2^{j-1}-t.
\]
The positive arguments correspond exactly to \(32t^2<29\cdot4^b\).
Indeed the gap in the leading coefficient is an integer, equality
is impossible, and the quadratic decreases with increasing \(|t|\)
on each sign outside the interval. For \(j\ge L\) even \(|t|=1\)
is too large. At \(j=L-1\) the two arguments are \(21R-1\)
and \(21R+1\). The first receives a zero certificate and the
second remains open.

Here \(n=-t\bmod32\). The mask \(w(d)\) on positive odd divisors
selects residues of absolute magnitude below eight modulo 32 when
\(j\) is odd and their complement when \(j\) is even. When
\(t=\pm3\bmod32\), complementary divisors have equal marks
and \(n\) is nonsquare modulo eight. This proves zero for those
two residue classes at once.

For the rest let \(K\) contain the full powers in \(n\) of the
[383 saved primes](proth_diffusion_shiftfree.md) and put \(v=n/K\).
All calculations here use the small moduli directly. Since \(K,v\)
are coprime the effective mark on divisors of \(v\) is
\[
             w_K(d)=\bigoplus_{c\mid K}w(cd).
\]
The replay applies one prime power at a time on the 32 residues.
An identically zero mark gives an immediate certificate. Otherwise
test whether \(w_K(d)=w_K(v/d)\) on all odd residues, using the
modular inverse of \(d\) modulo 32. Opposite residues have the
same mark. If the test passes, only a central square divisor can
contribute. It is absent if every square root of \(v\bmod32\)
has mark zero, or if \(nK=K^2 v\) is a nonsquare modulo a saved
prime. All other cases remain open.

| \(b\) | Residue cancellation | Zero mark | Paired | Open |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 0 | 1 |
| 2 | 2 | 0 | 0 | 2 |
| 3 | 2 | 1 | 0 | 5 |
| 4 | 2 | 2 | 2 | 10 |
| 5 | 4 | 2 | 5 | 19 |
| 6 | 6 | 9 | 7 | 38 |
| 7 | 14 | 12 | 15 | 81 |
| 8 | 30 | 28 | 33 | 153 |
| 9 | 62 | 51 | 54 | 321 |
| 10 | 122 | 106 | 130 | 616 |
| **Total** | **244** | **212** | **246** | **1,246** |

The zero count concerns the upper ten levels only. A more compact
form of the entire \(j\ge6\) sum uses a single integer \(u=2^jt\).
Write \(K_u=29H-16u^2-u\). For \(64\mid u,\ u\ne0,\ K_u>0\),
the valuation of \(K_u\) is that of \(u\). This follows since
\(|u|<H\) and \(16u+1\) is odd. The odd divisors of \(K_u\)
are exactly those of \(n\). Reversing every mark at an even
level adds the parity of the number of divisors of \(n\),
equal to the indicator of a square. Thus these levels together give
\[
 \bigoplus_{\substack{64\mid u,\ u\ne0\\ K_u>0}}
 \left([K_u\text{ square}]
       +\sum_{\substack{d\mid K_u,\ d>0\\
                 d\equiv\pm1,\pm3,\pm5,\pm7\bmod32}}1\right).
\]
The square condition absorbs the level parity. This formula removes
the level index but still ranges over exponentially many \(u\).

## The inverse terms remain distinct across all 512 rows

For arbitrary binary combinations of the raw rows with \(1\le h\le64\)
and \(a=1,3,\ldots,15\), require that the coefficient of the
original \((1,29)\) row be one. The following argument grants
all the other rows for free. At level zero consider
\[
 U=R/2^{24},\quad U\le t<2U,\quad t=17,33\bmod64,\quad
 n=29H-16t^2-t .
\]
The \(U/32\) arguments are distinct. Their residues are 31 and
15 respectively, so each uses one copy of \(T^{-1}\).
The empty path uses only a small odd height after sectioning.

For a collision with another frequency we must have
\[
     n=h'H/\delta'-16\delta' u^2-a'u,\qquad
     \delta'\in\{1,2,4,\ldots\},\quad u\text{ signed odd}.
\]
The subtracted quantity is positive. Since \(16t^2+t<65U^2<H/2\),
only \(\delta'=1,2\) and \(h'/\delta'\ge29\) can work.

* At ratio strictly above 29, the quadratic \(16\delta' u^2+a'u\)
  must fall in an interval of length \(65U^2\) above \(R^2/4\).
  On each sign, consecutive values there differ by more than \(R\).
  Indeed the step at value \(q\) is
  \(\sqrt{64\delta' q+(a')^2}+16\delta'\).
  Allowing both signs and all \(2\cdot8\cdot64\) triples loses
  at most \(2048(65U^2/R+1)\) arguments.
* At ratio 29 and \(\delta'=1\), the intervals centered on
  \(16k^2\) with radius \(15k\) are disjoint for integers \(k>0\).
  Thus \(|u|=t\) and equality forces \(u=t,\ a'=1\).
* At ratio 29 and \(\delta'=2\), put \(X=32t+1,\ Y=|64u+a'|\).
  Then \(Y^2-2X^2=(a')^2-2\ne0\). For each fixed \(a'\) distinct
  \(t\)'s therefore give distinct slopes \(Y/X\). All lie within
  \(225/(32U)^2\) of \(\sqrt2\) and have denominators at most
  \(65U\). The spacing is at least \(1/(65U)^2\), permitting
  at most \(1+\lfloor450\cdot65^2/32^2\rfloor=1857\) slopes
  per offset. Allow 2,000.

The combined loss is at most \(65U/8192+18048<U/64\).
This leaves more than \(U/64=2^{166096371}\) unmatched coefficient
requests. Jacobi's cube identity gives
\[
 T^{-1}=q^{-1}\prod_{k\ge1}(1+q^{8k})^{-3}.
\]
Each request is therefore the parity of the number of partitions
of \((n+1)/8\) with three colors. This bound counts distinct
indices before any further identities. It makes no assumption
about how many coefficients equal one.

## Why finer residue tables cannot simply replace the inverse

Take a power of two \(D=2^d\ge64\) and one residue \(r\bmod D\)
above 15, 31 or 39 modulo 64. For **any** polynomial \(P(T)\)
of degree at most \(k\) using only nonnegative exponents,
the coefficients of \(T^{-1}\) and \(P(T)\) differ at a positive
\(q\)-degree in that residue class no later than
\[
                    1+(D/8)(k+D^2).                          \tag{1}
\]
This result applies to the complete coefficient table on the class.
The particular quadratic frequencies of the target are a subset.

To see this, project \(T^{-1}+P(T)\) onto the indicated residue,
keeping its exponents. As in the trace proof, this projection belongs
to \(E_{d-1}\) of degree \(D/8\) over \(k_0(T)\), for algebraically
closed constants \(k_0\) of characteristic two. For the inverse use
\(T^{-D}T^{D-1}\). The conjugates are the projections onto
\(a^2r\bmod D\) as \(a\) ranges over the odd classes up to sign
modulo \(D/2\). These cover every residue \(7\bmod8\) exactly once,
since the odd squares modulo \(D\) are precisely \(1\bmod8\)
with four roots. The projection onto \(-1\bmod D\) has coefficient
one at degree \(-1\). Thus all the projections are nonzero.
The chosen residue differs from \(-1\bmod D\), so its leading
degree is positive.

At infinity each projected \(T^e\) for \(e\ge0\) has pole at most
\(e+D^2\). In fact, keep the original pole cost \(2^b\) for
each set bit \(b\) with \(d-b\le3\). For the other bits use
\(2^b(4^{d-b-2}-1)/3\), the cost of a projected odd square raised
to \(2^b\). The sum of those latter costs is below \(D^2\)
by the geometric series. The extra factor \(T^{-D}\) gives the
same uniform bound for the inverse. At finite places other than
zero all factors are integral. The norm is a nonzero Laurent
polynomial of degree at most \((D/8)(k+D^2)\). At zero its
order is the sum of the conjugate orders, only one of which
is negative, equal to \(-1\). This proves (1).

In particular, even for \(d=110730933,\ k=2^{221461866}\),
the first mismatch occurs before \(2^{332192800}\), within
the range of the prize indices. The result allows different
polynomials for every finer residue. It leaves open a direct
calculation of the combined inverse contribution.

## Replay and costs

The independent series calculation tested 32,896 coefficients
using the three quadratic roots. Literal legal digits matched
36,864 projected coefficients across eight offsets and nine
divisibility conditions. Summing frequencies matched all 1,024
direct square counts at \(a^2+64\cdot256h\), \(1\le h\le128\).
There were 196 ones and one contribution from a negative argument.
The divisor certificates were checked against 2,660 explicit
small zero counts. Exhaustive collision checks in the selected
interval at \(L=36,38,40\) left all 128, 512 and 2,048 indices
respectively unique.

The construction and control replays on one low-priority M4
thread used 0.2439 and 1.2213 internal CPU seconds. The combined
process took 2.24 elapsed seconds and peaked at 66,338,816 bytes.
These are verification costs. GPU and Colab use was zero.
