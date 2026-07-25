# Exact closure of the seven-parameter two-zero family

This note closes the complete seven-parameter family supplied by Hwang's
fixed-zero-pattern equalization. It is a rigorous subcase of the `n=6`
Dittert conjecture, not a proof for arbitrary additional-zero supports.

## Family and objective

If a global `Phi`-maximizing matrix has complete zero set
`{(0,0),(1,1)}`, Hwang's averaging lemma lets rows and columns with the same
zero pattern be equalized while preserving global maximality. Such a matrix
may therefore be taken in the form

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
\qquad
a+c+4(b+d+e+f)+16g=6.
\]

Direct expansion gives

\[
\operatorname{per}A
=24g^2\left(acg^2+4adeg+4bcfg+12bdef\right).
\]

Introduce barycentric coordinates

\[
(y_0,y_1,y_2,y_3,y_4,y_5,y_6)
=\frac1{6}(a,4b,c,4d,4e,4f,16g).
\]

Then `y >= 0` and `sum(y)=1`. Let

\[
H(y)=\frac{643}{324}\left(\sum_i y_i\right)^6-\Phi(A(y)).
\]

The required assertion for this family is `H(y)>0` on the nonnegative
simplex.

## Exact SOS certificate

The certificate uses the complete degree-six parity-matched orthant SOS
decomposition

\[
H(y)=
\sum_{\substack{p\in\{0,1\}^7\\|p|\in\{0,2,4,6\}}}
y^p m_{(6-|p|)/2}(y)^{\mathsf T}Q_p
m_{(6-|p|)/2}(y)+R(y),
\]

where `m_k` is the vector of all degree-`k` monomials, every `Q_p` is
positive semidefinite, and every coefficient of `R` is strictly positive.
There are 64 Gram blocks:

| parity size | blocks | Gram size |
| ---: | ---: | ---: |
| 0 | 1 | 84 |
| 2 | 21 | 28 |
| 4 | 35 | 7 |
| 6 | 7 | 1 |

The archived Grams are not trusted as floating-point matrices. Each is stored
as an explicit dyadic factor `L/2^16`, so
`Q = L L^T / 2^32` is positive semidefinite by construction. The 64 factors
contain 811 square columns in total. Exact reconstruction checks all 924
degree-six coefficients. The smallest residual after division by the
corresponding multinomial coefficient is

\[
\frac{309898655}{695784701952}>0.
\]

The SHA-256 digest of `seven_parameter_exact_certificate.npz` is

```text
e2a3bdb67a302a91d01a9e59298d66cb1088e50ee54743d8dc60ece4a9ebf72f
```

Thus the SOS terms are nonnegative and the residual is strictly positive at
every nonzero point of the nonnegative orthant. This proves

\[
\Phi(A)<\frac{643}{324}
\]

throughout the seven-parameter family, including its closure.

## Scope

This rules out a global maximizer whose **complete** zero set consists of the
two prescribed independent zeroes. Hwang's equalization is tied to a complete
zero pattern; a maximizer with additional zeroes can have more row and column
types and is not represented by the matrix above. Those supports remain part
of the full `n=6` problem.

## Reproduction

From the repository root, run

```bash
python3 -I n6/verify_seven_parameter.py
python3 -I n6/test_rejects_corrupt_seven_parameter.py
```

The final line is

```text
SEVEN-PARAMETER TWO-ZERO FAMILY CERTIFIED
```

The numerical discovery and rounding pipeline is retained separately:

```bash
python n6/search_seven_parameter_sos_n6.py \
  --output /tmp/n6_seven_parameter_sos.npz
python n6/build_seven_parameter_certificate.py \
  /tmp/n6_seven_parameter_sos.npz \
  n6/seven_parameter_exact_certificate.npz
```
