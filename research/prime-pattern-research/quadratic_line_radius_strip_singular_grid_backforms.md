# A fixed terminal residue on the local norm cone

## Protocol · 2026-12-19

Read a suffix of \(r\ge2\) choices, including the terminal
sign, as a linear form on the remaining input. For the
[whole block](quadratic_line_radius_strip_singular_grid_wholeblock.md)
the terminal signed residue is prescribed at two and nine.
Test two ways to avoid listing the reverse forms.

* Predict that even after identifying forms differing by
  any odd scalar, there are \(2^{\min(r,p-1)}\) distinct
  suffix directions modulo \(2^p\), \(p\ge2\). Check
  every pair of suffixes through length six, then fresh
  seven. Compare the integer shell with all represented
  triples up to overall sign. Test the tempting extra
  bit of compression at precision \(p=r+1\).
* For a **single** target, give the decoder every local
  input with the prefix norm, the low dyadic constraints
  from the tree and the appropriate mod-three active
  coordinate. Predict a private input for every suffix
  and hence full binary column rank whenever
  \(r\,2^{r+3-p}<1\). Use the least such \(p\) in the
  finite checks. Verify the count of private directions
  by explicit evaluation, including CRT at nine, and
  require actual overlaps. Use no target powers and at
  most one local CPU second. The local inputs need not
  be reached by an integer prefix of the given length.

## Results and domain

The [tree](quadratic_line_radius_strip_singular_grid_tree.md)
starts at \((a,b,c)=(2,3,1)\). Each internal choice \(e=\pm1\)
replaces this triple by \((2b,3c+ea,c-ea)\), and a final
choice \(\delta\) gives \(b+\delta a\). Put \(m+r=k\),
with \(m\) steps already taken and \(r\) signs remaining.
Fix an odd target \(T\bmod 2^p\), \(T=(-1)^{k+1}\bmod4\),
and a unit target modulo nine. For the whole block,
\(p=k-25\) and \(T=(-1)^{k+1}(1+b_0 2^{d-1})\) at
both places for the chosen sparse coefficient \(b_0\).

* Even up to odd scalar equivalence the reverse forms
  have **\(2^{\min(r,p-1)}\) directions**. They have a
  constructive code by the initial suffix signs.
* On the local domain defined below, the incidence matrix
  for the **one prescribed target**, including the test at
  nine, has binary column rank \(2^r\) whenever
  \(r\,2^{r+3-p}<1\). Its rows are prefix residues and
  its columns suffix words. Every column has a private row.
  Consequently taking the XOR of all suffix indicators
  needs every one of these indicators if using this
  particular dictionary of functions on the local domain.

For \(k=166096422,\ p=166096397,\ m=r=83048211\),
the fraction of each column's dyadic directions lost
in the proof below is less than \(2^{-83048156}\).
An explicit reverse list then has \(2^{83048211}\)
entries even after projectivizing. An exact algorithm
can exploit the much stricter set of reachable integer
prefixes, a different basis, or constraints involving
both sides of the cut. The local rank gives no lower
bound for the number of actual representations of a
fixed label or for an unrestricted scalar algorithm.

## Exact dual shell

Write the form as \(x a+y b+3z c\). Starting with
\((x,y,z)=(\delta,1,0)\), prepending the sign \(e\)
gives
\[
           (x',y',z')=(e(y-3z),\,2x,\,y+z).
\]
The norm \(Q=x^2+y^2+3z^2\) is multiplied by four at
each step. At length \(r\ge2\) it is \(2\cdot4^{r-1}\),
with \(x,z\) odd, \(y=2\bmod4\) and \(z=(-1)^r\bmod4\).
These triples exhaust the odd-\(x,z\) integer shell up
to overall sign. At length two the triples are
\((e,2\delta,1)\). At each longer length the unique
\(e\) with \(e x'=z'\bmod4\) gives the inverse
\[
      x=y'/2,\qquad y=(3z'+e x')/4,\qquad z=(z'-e x')/4.
\]
The norm drops by four. The new \(x\) is odd, so
reduction modulo eight forces \(z\) odd and
\(y=2\bmod4\). Induction proves the shell claim.

## A projective code with exact distances

Let \(v=x/z,\ u=y/(2z)\) over the 2-adics. Both
are odd. The two-letter word has \((v,u)=(e,\delta)\),
and prepending another sign gives
\[
             v'=e\left(1-\frac4{1+2u}\right),
             \qquad u'=\frac{v}{1+2u}.
\]
Thus \(v\bmod4\) gives the first choice. For two distinct
words of equal length let \(t\) be their common initial
length, reading from the prefix cut toward the terminal.
If \(t=0\), the difference of the \(v\)'s has valuation
one. If \(t\ge1\), then
\[
                  v_2(\Delta u)=t,\qquad
                  v_2(\Delta v)\ge t+2.                     \tag{1}
\]
For the two-letter base case the latter difference is
zero if the first choices match. At the first common
prepend to differing first signs the \(u'\) difference
is exactly of valuation one, since the old \(v\)'s differ
at that order and the denominators agree modulo four.
The new \(v'\) difference gains three powers on the old
\(u\) difference. At each further common prepend the
denominator change dominates the \(u'\) difference and
adds one power. This proves (1).

The projective coordinates of the actual coefficient
triple modulo \(2^p\) are equivalent to \(v\bmod2^p\)
and \(u\bmod2^{p-1}\), as three and \(z\) are units.
Two words agree in those coordinates precisely when
they share the first \(\min(r,p-1)\) signs. This proves
the direction count. Conversely, given \(v\bmod4\)
and \(u\bmod2^r\), recover the first sign from \(v\).
After \(t\) signs have been found, append one candidate
sign and complete the tail arbitrarily. Agreement of
the resulting \(u\) modulo \(2^{t+1}\) decides that
sign by (1). This gives a direct decoder with \(r\)
binary decisions. It does not require a precomputed
list of suffixes.

## Private witnesses for one fixed terminal residue

### The local prefix conditions

Choose \(X=1\bmod4\) and an odd \(c\). Put
\[
 a=2cX,\qquad b=cS,\qquad
 S^2=4^{m+2}/c^2-3-4X^2,\qquad S=3\bmod8 .
\]
The right side is nine modulo 16, so this selects
exactly one 2-adic square root. Require \(c=(-1)^m\bmod4\).
These include the tree's prefix conditions at two and
its full norm \(a^2+b^2+3c^2=4^{m+2}\). At nine use
the same norm congruence and the condition that the
unit coordinate among \(a,b\) is \(a\) at even \(m\)
and \(b\) at odd \(m\). Work on the reductions of
these local points. The actual prefix is also constrained
by its Archimedean size and must come from the root.

For fixed \(X\), the unique scale making a particular
form hit \(T\) is obtained by solving
\[
       c(2xX+yS(c,X)+3z)=T\bmod2^p .                         \tag{2}
\]
Indeed if \(c\) changes by valuation \(h\), the right
side of the square equation for \(S\) changes by
valuation at least \(h+2m+5\). The two \(S\)'s sum
to two modulo four, so \(S\) changes by valuation at
least \(h+2m+4\). As the expression in parentheses
in (2) is odd, the output changes by exactly \(h\).
It therefore permutes odd scales at each precision.
Its parenthesized factor is \((-1)^{r+1}\bmod4\),
so the solution has the required \(c\bmod4\).

Along (2) lift \(T\) to any single fixed 2-adic odd
integer. For \(v_2(X-X')=h\ge2\), changing \(X\)
at fixed \(c\) changes \(S\) at exactly \(h+2\),
by subtracting the squares. It changes the output
of (2) at exactly \(h+1\), since \(x\) is odd and
\(y\) even. The isometry in the scale then gives
\(v_2(c(X)-c(X'))=h+1\). This further change has
higher order in \(S\). Hence
\[
            v_2(S(c(X),X)-S(c(X'),X'))=h+2.                 \tag{3}
\]

### How often a second suffix can hit

Fix the first suffix and vary \(X\) along (2). A second
form hits the same target precisely when
\[
           E(X)=2\Delta x X+\Delta y S(c(X),X)
                       +3\Delta z=0\bmod2^p .
\]
At \(t=0\) we have \(v_2(\Delta x)=1\) and
\(v_2(\Delta y)\ge2\). For \(t\ge1\) suppose there is
a hit and \(p>t+1\). Write \(F=2vX+2uS+3\) for the
odd rescaled form. By (1) the difference of the two
\(F\)'s has valuation exactly \(t+1\). Equality of
the products \(zF\) modulo \(2^p\) forces
\(v_2(\Delta z)=t+1\). Substituting \(x=zv,\ y=2zu\)
back gives
\[
              v_2(\Delta x)=v_2(\Delta y)=t+1 .
\]
In both cases (3) shows that \(E(X)-E(X')\) has
valuation exactly \(t+2+h\). Thus all common hits
are confined to one class of \(X\bmod 2^{p-t-2}\),
occupying at most \(2^{t+4-p}\) of the directions
\(X=1\bmod4\). There are \(2^{r-t-1}\) rival words
at each \(t\). Summing over \(0\le t<r\) proves
the claimed exceptional fraction \(r\,2^{r+3-p}\).
The strict bound below one implies \(p>t+1\) throughout.

### Completing the signed color

At nine we can always choose a compatible input for the
one desired suffix. At the last state take \(c=0\bmod9\),
\(b+\delta a=T\), and choose \(b-\delta a\) as a square
root of \(2^{2k+3}-T^2\) modulo nine. This is one
modulo three, so both signs of a root exist. Choose
the sign giving the required active coordinate at
\(k-1\) steps. Invert the preceding \(r-1\) internal
steps of the suffix modulo nine. Each has determinant
of magnitude eight, scales the norm by four, and
switches the active coordinate modulo three. This
produces exactly the required prefix congruences.
CRT combines that input with a private dyadic input.
Every other suffix fails already at two. These choices
provide an identity submatrix for this one target,
without varying the query residue.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_backforms.py)
uses \(m=p+2\), where the norm term in the equation
for \(S\) is zero modulo \(2^{p+1}\). It enumerates
\(X=1\bmod4\) modulo \(2^{p-1}\) and obtains the root
by a separate square table. For each private witness,
direct forward application of the original matrices
checks the corresponding row against every suffix.
The terminal target is \((-1)^{k+1}(1+9\cdot2^{p-4})\).

| Suffix length | \(p\) | Directions checked per form | Minimum private | Maximum private |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 7 | 16 | 14 | 16 |
| 3 | 8 | 32 | 26 | 32 |
| 4 | 10 | 128 | 110 | 126 |
| 5 | 11 | 256 | 226 | 252 |
| 6 | 12 | 512 | 452 | 500 |
| 7 | 13 | 1,024 | 892 | 994 |

The shell equality, direction counts and 10,794 pair
comparisons all passed, including length seven.
Overlaps occurred at all six lengths. These are
deterministic checks of the local argument. The
nonzero-norm extension in (2)–(3) is analytic.
The code uses one implementation, with the forward
matrices as a control on the inverse construction.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_backforms.py
~~~

One run used .05 M4 CPU seconds, .07 wall seconds
and 16,154,624 bytes peak RSS. No target powers,
accelerator, sieve, training or model fit. The
[whole-block budget](quadratic_line_radius_strip_singular_grid_wholeblock.md)
of 8.24–8.52 days per answer includes acquisition
and decoding. These direction and rank results
rule out explicit balanced lists or a reduction
by identical local functions at that price. They
give no estimate of prime yield. The decisive
remaining distinction is which of these local
states actually connect to integer prefixes.
