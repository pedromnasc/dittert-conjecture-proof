# Exact closure of the fully face-symmetric `n=6` two-zero slice

This is a rigorously closed subcase of the unresolved `n=6` face. It does not
claim that an arbitrary maximizer on the face has this full symmetry.

## Relation to the fixed-zero-pattern reduction

Lemma 3.4 of Cheon and Wanless, quoting results of Hwang, says that a global
maximizer can be replaced by another global maximizer with the same complete
zero pattern so that rows with the same zero pattern are equal, and likewise
for columns. For the complete zero set $\{(0,0),(1,1)\}$, this reduces a
possible global maximizer to

\[
A=
\begin{pmatrix}
0&a&b&b&b&b\\
c&0&d&d&d&d\\
e&f&g&g&g&g\\
e&f&g&g&g&g\\
e&f&g&g&g&g\\
e&f&g&g&g&g
\end{pmatrix},
\]

where

\[
a+c+4(b+d+e+f)+16g=6.
\]

Direct permanent expansion gives

\[
\operatorname{per}A
=24g^2\left(acg^2+4adeg+4bcfg+12bdef\right).
\]

This seven-parameter reduction applies only when these are all the zeroes;
additional-zero supports need separate treatment. The whole seven-parameter
family has now been closed by a separate exact SOS certificate; see
`SEVEN_PARAMETER_SUBCASE.md`. The result below is the earlier, independent
fully face-symmetric specialization.

Primary source: G.-S. Cheon and I. M. Wanless,
[*Some results towards the Dittert conjecture on permanents*](https://doi.org/10.1016/j.laa.2010.08.041),
Linear Algebra and its Applications 436 (2012), 791--801, Lemma 3.4.

## Two-parameter slice

The matrices fixed by the full stabilizer of the two prescribed zeroes have
the form

\[
A(h,q)=
\begin{pmatrix}
0&s&q&q&q&q\\
s&0&q&q&q&q\\
q&q&g&g&g&g\\
q&q&g&g&g&g\\
q&q&g&g&g&g\\
q&q&g&g&g&g
\end{pmatrix},
\qquad
s=h-4q,\qquad g=\frac{3-h-4q}{8}.
\]

Its feasible set is the triangle

\[
q\geq0,\qquad h-4q\geq0,\qquad 3-h-4q\geq0.
\]

The first two row and column sums are $h$; the other four are
$\ell=(3-h)/2$. Direct permanent expansion gives

\[
P(h,q)=24g^2\bigl(s^2g^2+8sq^2g+12q^4\bigr),
\]

and therefore

\[
\Phi(h,q)=2h^2\left(\frac{3-h}{2}\right)^4-P(h,q).
\]

The accompanying verifier proves, entirely over the rationals, that

\[
\Phi(h,q)<\frac{643}{324}
\]

throughout the triangle.

## Boundary

The three edges are $q=0$, $q=h/4$, and $q=(3-h)/4$. The verifier substitutes
each edge and proves positivity of $643/324-\Phi$ by exact Bernstein
coefficients after rational interval subdivision. The edge formulae simplify
to

\[
\Phi(h,0)=\frac{61}{512}h^2(h-3)^4,
\]

\[
\Phi\left(h,\frac h4\right)
=\frac{h^2(2h^2-39h+72)(14h^2-57h+72)}{512},
\]

and

\[
\Phi\left(h,\frac{3-h}{4}\right)
=\frac18h^2(h-3)^4.
\]

The parameter intervals are respectively $[0,3]$, $[0,3/2]$, and $[3/2,3]$.

## Interior

After removing the boundary factor $h+4q-3$ from
$\partial\Phi/\partial q$, eliminating $q$ against $\partial\Phi/\partial h$
gives, up to a nonzero rational constant,

\[
h(h-3)^6(h-1)^3T_{10}(h),
\]

where

\[
\begin{aligned}
T_{10}(h)={}&1002514678489h^{10}-19035055144536h^9
+153186541337628h^8\\
&-675291993976008h^7+1753374752927190h^6
-2662742430802440h^5\\
&+2162169334038780h^4-700279172502264h^3
-12860556478119h^2\\
&-8894196576h+459165024.
\end{aligned}
\]

Exact Sturm counts show that $T_{10}$ has precisely three roots in $(0,3)$,
one in each interval

\[
\left(\frac1{200},\frac{51}{10000}\right),\qquad
\left(\frac{1007}{1000},\frac{126}{125}\right),\qquad
\left(\frac{1399}{500},\frac{2799}{1000}\right).
\]

For each isolating interval, a linear subresultant expresses $q$ as a rational
function of $h$. Exact interval evaluation proves that this $q$ exceeds the
relevant feasibility cap: $h/4$ for the first two roots and $(3-h)/4$ for the
third. None corresponds to an interior point.

The remaining interior resultant factor is $h=1$. On that line all row and
column sums equal $1$, so $\Phi=2-P$. The verifier proves directly by exact
Bernstein coefficients that

\[
P(1,q)>\frac2{125}>\frac5{324},\qquad 0\leq q\leq\frac14.
\]

Thus the $h=1$ line also lies strictly below the Dittert target.

## Reproduction

From the repository root, run

```bash
python -I n6/verify_symmetric_subcase.py
```

The final line is

```text
SYMMETRIC TWO-ZERO SUBCASE CERTIFIED
```
