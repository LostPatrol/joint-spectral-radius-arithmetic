# Arithmetic counterexamples

## Too few spectral moments

The proposed weakening of the finite moment criterion uses only the first three power sums when both the matrix dimension and the candidate count are two. It would infer exact eigenvalues from exponentially accurate approximation to those sums.

Let $\lambda=(3+\sqrt5)/2$, $q=2n+1$, $L=\lambda^q$, and $s=L+L^{-1}$. The trace recurrence for the roots of $X^2-3X+1$ gives $s\in\mathbb Z$. Set

$$
M_n=\begin{pmatrix}0&s\\1&0\end{pmatrix},
\qquad x_\pm=(\pm\sqrt\lambda)^q.
$$

The two odd moments are zero on both sides. The second moment differs by $2L^{-1}$. For each candidate, $\det(x_\pm I-M_n)=-L^{-1}\ne0$. The fourth moment differs by $4+2L^{-2}$, so an exponential match through three moments does not extend to that moment. With the companion matrix of $X^d-s$ and the $d$ candidates $(\zeta_d^j\lambda^{1/d})^q$ for $q\equiv1\bmod d$, the same calculation gives exponential agreement through $2d-1$ and a discrepancy at $2d$.

## Cancellation within the same exponential class

The weakening under test drops the condition excluding cancellation within a class of terms that differ by roots of unity. It would infer exact integer attainment from positive growth of each term, a rational product, and exponential approximation to an integer.

With the same $\lambda$ and odd $q$, use $\lambda^q$, $(2/\sqrt\lambda)^q$, and $(-2/\sqrt\lambda)^q$. Each magnitude grows. Their product is $(-4)^q$, an integer. The last two terms cancel and the sum differs from the integer $s$ by $\lambda^{-q}>0$.

## Positive Fricke parameter and quadratic fields

The classical shear-pair calculation separates the quadratic fields of neighboring Perron roots at the normalization $\kappa=1$. Replacing that hypothesis by $\kappa>0$ alone would be too broad. Use

$$
A=\begin{pmatrix}2&1\\1&1\end{pmatrix},
\qquad B=\begin{pmatrix}6&5\\1&1\end{pmatrix}.
$$

The three traces are $(3,7,19)$ and $\det(AB-BA)=-16$. The Perron roots are $\lambda$ and $\lambda^2$, in the same quadratic field. The length-one secant crossing is $\lambda^{-1}$ and has degree two. [Related classification, Section 1.8](https://arxiv.org/html/2406.16680v2)
