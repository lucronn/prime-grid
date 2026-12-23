# Combining ordinary and two-group proof records

The [archived pages](../../projections/audit.json) have three
exponents with certified file hashes for both layouts. For the v2
layouts below, combining both proofs still requires **over 83 million
levels** of binary products to synthesize the exact [phase](phase.md)
exponent, subject to one explicit challenge condition. This holds
even granting full residues at the ends of verifier rounds. The
archive supplies metadata and low words. The proof payloads and
their challenges at these three exponents are unavailable here.

[Offline replay](mixed.py) · [Single-proof bound](fold.md)

## What the archive supplies

Across 2,661 exponents, 13 have at least two distinct file hashes
in base-3 reports with zero known factors. Six have two hashes after
requiring PRP and certificate state 1, proof state 3, matching nonempty
SHA3 fields and no partial power. For each file we infer the group
count from the size, allowing 1 through 127 header bytes, and check
the advertised terminal squaring count. These checks establish
consistency with the layouts.

| Exponent | Proof powers, single and double | Endpoint carry | File-only floor | Conditional floor |
|---:|---:|---:|---:|---:|
| 332192897 | 10 and 7 | 1 | 324376 | 83047841 |
| 332195837 | 10 and 7 | 1 | 324378 | 83048576 |
| 332730043 | 8 and 7 | 5 | 1299695 | 83182128 |

Both reports in each pair give the same low words for the normalized
base-3 power and the endpoint. With \(M=2^p-1\), the endpoint is
\(9R-kM\) for \(R=3^{2^p-2}\bmod M\) and \(0\le k\le8\). Its low
word minus nine times the normalized word gives \(k\bmod 2^{64}\).

The other three pairs, at 332826083, 335003243 and 384989999, have
one-group sizes for both files. The first has PRP types 4 and 1.
For canonical v2 records with identical starting power, span and
hash convention, all shorter proofs are prefixes of the longest.
The endpoint and first midpoint fix the first challenge, and induction
fixes each subsequent midpoint and challenge independently of the
chosen stopping depth. Distinct file hashes alone leave these
conditions undecided. At the local control exponent 2203 three
power-7 payloads match byte for byte. The power-6 payload is the
same first seven records, with SHA-256
c7c76a912f2c5ac8a791e4c0d208cc5a72d49edd39b5f33d9383707e4892b23e.
[Local verifier](../../../../../prp-332268407/verify_prp_proof.py)

## Exact exponent model

The target is \(E=(2^p-2)/(2p)\) for odd prime \(p\). Grant the
supplied powers of 3 modulo \(M\), free inversions, parallel binary
products and arbitrary reuse. At depth \(D\) a synthesized exponent
is an integer linear combination of supplied exponents with sum
of absolute coefficients at most \(K=2^D\), by induction. We require
equality to \(E\) as integers. The model leaves open shortcuts using
the group order or arithmetic outside signed products.

A v2 group of length \(S\) starting at exponent \(a\) has
\(s_j=\lceil S/2^j\rceil,\ U_0=a\). The endpoint exponent is
\(a2^S\). Midpoint \(j\) has exponent \(U_{j-1}2^{s_j}\), with
\(U_j=U_{j-1}(2^{s_j}+h_j)\) for a 64-bit challenge \(h_j\).
The single group starts at 1 and has length \(p\). The paired
groups each have length \((p-1)/2\), with the extra leading
squaring before both groups, so they start at exponents 2 and
\(A=2^{(p+1)/2}\). This uses the v2 convention with zero excess
squarings. [Prime95 group lengths](https://github.com/gwoltman/Prime95/blob/17537963b3cbdc5722ee6ae775c929a6238474df/commonb.c#L12458)

Let \(s_*\) be the smallest terminal span across the files. Every
midpoint and endpoint exponent is zero modulo \(2^{s_*}\). Grant
also the starting powers and the full standard PRP exponents
\(2^p-2,2^p,2^{p-1}\). Every supplied exponent then has a signed
residue of size at most 2. Hence \(E=u\bmod2^{s_*}\) with
\(|u|\le2K\). The nonzero integer \(2+2pu\) is divisible by
\(2^{s_*}\). This proves the file-only floor
\(s_*-\operatorname{bitlength}(p)-3\), independent of the challenges.

## A relation on four blocks

Put \(b=\lfloor(p+1)/4\rfloor,\ B=2^b\), and take \(\alpha=2\)
for \(p=1\bmod4\), otherwise 1. Then
\(A=\alpha B^2,\ 2^{\lceil p/4\rceil}=\alpha B\), and
\(2\cdot 2^p=\alpha^2 B^4\). Take \(c,d\) as the first two
single-group challenges, and \(e,f\) as the first challenge in
each of the two shorter groups. After these rounds all remaining
records are multiples of one of the following exponents. Their
coefficient vectors use ascending powers of \(B\).

\[
\begin{aligned}
 X&=(A+c)(\alpha B+d) &&\longleftrightarrow (cd,\alpha c,\alpha d,\alpha^2),\\
 Y&=2(B+e)             &&\longleftrightarrow (2e,2,0,0),\\
 Z&=A(B+f)             &&\longleftrightarrow (0,0,\alpha f,\alpha).
\end{aligned}
\]

Grant every verifier round's left and right powers and every
squaring in the final verification. After the indicated initial
rounds \(j_0\), their exponents have the same forms times
\[
  2^r\prod_{i=j_0+1}^{j}(2^{s_i}+h_i),\qquad 0\le r\le s_j .
\]
The multiplier is at most \(2^{24}B\). Indeed \(s_i\ge64\),
\(2s_i\le s_{i-1}+1\), \(s_{j_0}\le b+1\), and \(j\le12\).
The logarithm is at most \(s_{j_0}+2(j-j_0)\).

Before those rounds the extra exponents are the single-group
midpoints \(A,\alpha B(A+c)\), the single-group sides \(A+c,A(A+c)\)
and the two shorter midpoints \(2B,AB\), in addition to the granted
starts and endpoints. Multiplication by 4 clears denominators,
including \(2^{p-1}=\alpha^2B^4/4\). Each early exponent times 4
is a polynomial in \(B\) of degree at most four with coefficients
smaller than \(2^{68}\) in magnitude.

Consequently
\[
   4E=u_4 B^4+\sum_{i=0}^3 (u_i+R_i)B^i ,
\]
where \(|u_i|\le2^{68}K\), and \(R\) is in the integer span of
the three vectors with \(|R_i|\le2^{154}BK\). This last bound uses
the factor 4, the multiplier bound and vector entries below \(2^{128}\).

Define \(a=\alpha(d-\alpha f),\ g=-c(d-\alpha e)\) and
\[
 \lambda=(a,-ea,g,-fg),\qquad
 H(x)=a(1-ex)+gx^2(1-fx).
\]
Then \(\lambda\) annihilates all three vectors and
\(|\lambda_i|<2^{194}\). The challenge condition is
\[
                        H(B^{-1})\ne0\bmod p .
\]

Since \(2p(4E)=2\alpha^2B^4-8\), the integer carries obey
\[
 T_0=8,\qquad BT_{i+1}=T_i+2p(u_i+R_i),\qquad
 T_4=2\alpha^2-2pu_4 .
\]
Integrality follows by moving the higher powers of \(B\) to the
other side successively. Induction gives \(|T_i|\le2^{157}pK\)
for \(B\ge8\) and \(T_i=8B^{-i}\bmod p\). Take the dot product
of the carry equations with \(\lambda\) to get
\[
 B\sum_{i=0}^3\lambda_iT_{i+1}
   =\sum_{i=0}^3\lambda_i(T_i+2pu_i)
   =8H(B^{-1})\bmod p.
\]
The middle expression is an integer multiple of \(B\), nonzero
under the condition, and smaller than \(2^{354}pK\) in magnitude.
Thus \(D\ge b-\operatorname{bitlength}(p)-354\).
The raw exponents \(1,2B,A,AB\) already give a four-block
construction. Mixed-radix digits for \(E\) are less than \(2B\),
so unrestricted parallel products take at most \(b+3\) levels.

Under an independent uniform 64-bit challenge model, the exception
probability per pair is at most \(3(1/p+2^{-64})\). The condition
polynomial in \(c,d,e,f\) has total degree three and is nonzero,
as witnessed by the term \(\alpha d\). Each residue has mass at most
\(1/p+2^{-64}\), so the bound follows by the polynomial root
bound in successive variables. Summing over the three pairs gives
less than \(2.708\cdot10^{-8}\). This models unknown challenges.
It supplies no certification of the condition on the archived files.

## Replay

The script checks page hashes, layouts and reported words, then
tests 32 signed reconstructions at 65537 and 65539. It uses actual
integer exponents for random verifier trajectories and fills the
remaining target using the four raw powers. Eight controls set
\(e=f=B\bmod p\) to exercise the exceptional branch.

~~~sh
rtk proxy nice -n 19 python3 -B mixed.py
~~~
