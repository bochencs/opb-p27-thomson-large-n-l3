# Certificate for the normalized Coulomb energies

Each submitted configuration gives an upper bound on the minimum Thomson energy at its size. The certificate evaluates the explicit points, independently of the search and its symmetry constraints.

## Exact normalization bounds

Read each decimal triple as a rational vector $v_i=a_i/b_i$, with $a_i\in\mathbb Z^3$ and $b_i>0$. The verifier checks $s_i=a_i\cdot a_i>0$ and $|s_i-b_i^2|\le 10^{-15}b_i^2$. The point used for the energy is $x_i=a_i/\sqrt{s_i}$.

Set $S=10^{28}$. For coordinate $k$, integer division and an integer square root give

$$
q_{ik}=\operatorname{sgn}(a_{ik})\left\lfloor\sqrt{\left\lfloor S^2a_{ik}^2/s_i\right\rfloor}\right\rfloor.
$$

Truncation toward zero gives $\lVert Sx_i-q_i\rVert_2<\sqrt{3}$. Thus replacing both endpoints of a chord changes its scaled length by less than $2\sqrt{3}<4$.

## Pairwise enclosure

Let $d_{ij}=\lfloor\lVert q_i-q_j\rVert_2\rfloor$. The verifier checks $d_{ij}>4$ for every unordered pair. The triangle inequality and the floor operation imply

$$
d_{ij}-4 < S\lVert x_i-x_j\rVert_2 < d_{ij}+5.
$$

All denominators are positive. Taking reciprocals, rounding outward, and summing gives the rational enclosure

$$
L=\frac{1}{S}\sum_{i<j}\left\lfloor\frac{S^2}{d_{ij}+5}\right\rfloor
\le E \le
\frac{1}{S}\sum_{i<j}\left\lceil\frac{S^2}{d_{ij}-4}\right\rceil=U.
$$

The calculation uses integers throughout. The smallest $d_{ij}$ also bounds the shortest chord by the same two offsets. Both endpoints round to the reported `min_dist` in every instance.

## Comparison with the verdict

For each nonzero component, the two grid endpoints bracketing its normalized magnitude round to the same binary64 value. The verifier checks this equality, restores the signs, and recomputes the checker’s grouped pair sum $\widehat E$ and error bound $B$. It compares the binary64 values as exact rationals and requires

$$
\widehat E-B\le L\le U\le\widehat E+B.
$$

The scored gain is $g=r-(\widehat E+B)$ before display rounding. With $\tau=10^{-4}$, `beat` means $g>\tau$, `match` means $-\tau\le g\le\tau$, and `below` means $g<-\tau$. The verifier independently classifies $r-U$ and $r-L$ and requires all three classifications to agree.

At $N=532$ and $N=2832$ the scored gains are $1.433508\times10^{-2}$ and $1.762174\times10^{-1}$, respectively. Both exceed $\tau$, establishing **L3**. At $N=972$ the gain is $-2.039722\times10^{-9}$, within the match interval. The other seven gains fall below $-\tau$. Averaging the ten instance scores before flooring the mean to four decimal places gives **27.2763**.
