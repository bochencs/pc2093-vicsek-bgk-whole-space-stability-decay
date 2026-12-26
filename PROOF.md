# PC-2093 — Global Vicsek–BGK stability and sharp whole-space decay

Use the normalized spherical measure \(dv\) and the spatial Sobolev space \(X^s=H^s(\mathbb R^d_x;L^2(\mathbb S^{d-1},dv))\). Write \(X^0\) for the corresponding \(L^2\) space. Fix \(d\ge2,\ s>d/2,\ 0<\rho<d\). Set
\[
 \alpha=1-\rho/d,\qquad D=\frac{1}{d-\rho},\qquad
 L(t)=\begin{cases}\log(2+t)&d=2,\\1&d\ge3,\end{cases}
 \qquad r(t)=\sqrt{\frac{L(t)}{1+t}}.
\]

**Theorem.** Suppose \(f_0=\rho+g_0\ge0\) and \(\|g_0\|_{X^s}\le c_{d,s,\rho}\) for a sufficiently small constant. Then there is a unique global mild solution \(f=\rho+g\ge0\) with \(g\in C([0,\infty);X^s)\), and
\[
 \sup_{t\ge0}\|g(t)\|_{X^s}\le C\|g_0\|_{X^s}.
\]
If \(M=\|g_0\|_{X^s}+\||x|g_0\|_{X^0}<\infty\), then
\[
 \|g(t)\|_{X^s}\le CM r(t),\qquad
 \|g(t)-e^{Dt\Delta}a_0\|_{X^s}\le C(M+M^2)r(t)^2,\qquad
 a_0(x)=\int g_0(x,v)\,dv .                                                \tag{1}
\]
There is no smallness condition on the weighted norm and no spatial \(L^1\) hypothesis. The first rate is optimal uniformly on small bounded sets of these data, including its logarithm in two dimensions. Each individual solution is \(o(r(t))\). We also give a second-order diffusion expansion in §5.

## 1. The nonlinearity

For a perturbation write
\[
 a=\int g\,dv,\qquad h=g-a,\qquad J=\int v g\,dv,
 \qquad
 \mathcal Lg=-h+\rho\,v\cdot J .
\]
The equation is
\[
 \partial_t g+v\cdot\nabla g=\mathcal Lg+N(g),\qquad
 N(g)=(\rho+a)(M_J-1)-\rho\,v\cdot J ,
 \qquad M_J(v)=\frac{e^{J\cdot v}}{\int e^{J\cdot w}\,dw}.
\]
Here \(N\) has zero velocity average. Since \(d\int v_i v_j\,dv=\delta_{ij}\), the selfadjoint operator \(\mathcal L\) is zero on constants, equals \(-\alpha\) on the velocity coordinates, and equals \(-1\) on the remaining orthogonal complement. The identity \(J=\int vh\,dv\) gives
\[
 \|N(g)\|_{X^s}\le C\|g\|_{X^s}\|h\|_{X^s},\qquad
 \|N(g)\|_{L^1_x L^2_v}\le C\|g\|_{X^0}\|h\|_{X^0}                            \tag{2}
\]
for small \(\|g\|_{X^s}\). Indeed \(M_J=1+v\cdot J+O(|J|^2)\) uniformly in \(v\). Its analytic series near zero converges in the spatial Sobolev algebra with constants adjoined, uniformly in \(v\), by taking the Sobolev norm of \(J\) sufficiently small. This proves the first estimate and local Lipschitz continuity. The pointwise bound \(C(|a|+|J|)|J|\) and Cauchy–Schwarz give the second. All constants below may depend on \(d,s,\rho\).

The transport group is strongly continuous and isometric on \(X^s\), so the mild integral equation is a contraction on a short time interval in a sufficiently small ball. The time can be uniform for data inside a smaller ball. A bound keeping the solution there yields global existence by continuation. For uniqueness on any finite interval, local uniqueness near the constructed solution suffices by continuity. Smallness also ensures \(\rho+a\ge\rho/2\) by Sobolev embedding. The characteristic formula
\[
 f(t,x,v)=e^{-t} f_0(x-tv,v)
   +\int_0^t e^{u-t}\big[(\rho+a)M_J(v)\big](u,x-(t-u)v)\,du
\]
then gives nonnegativity.

## 2. Fourier energy and continuation

Use the unitary spatial Fourier transform and fix frequency \(\xi\), \(z=|\xi|\). Rotate the first velocity axis to \(\xi/z\) when \(z>0\). For this paragraph let \(g\) denote the Fourier mode, with \(a,h\) as above, and \(n\) a forcing of velocity mean zero. Set \(j=\int v_1g\,dv\), \(\tau=\int v_1^2h\,dv\), \(j_n=\int v_1 n\,dv\). The forced equation \(\dot g=(\mathcal L-izv_1)g+n\) yields
\[
 \dot a=-izj,\qquad \dot j=-\alpha j-iz(a/d+\tau)+j_n.
\]
With \(B=\operatorname{Re}(iz\bar a j)\) it follows that
\[
 \dot B=z^2 |a|^2/d-z^2|j|^2+z^2\operatorname{Re}(\bar a\tau)
                  -\alpha B+\operatorname{Re}(iz\bar a j_n).
\]
Use \(\|\cdot\|_v=\|\cdot\|_{L^2_v}\) and define
\[
 e_\xi(g)=\|g\|_v^2-\eta B/(1+z^2),\qquad
 d_\xi(g)=\|h\|_v^2+\frac{z^2}{1+z^2}|a|^2 .
\]
For fixed sufficiently small \(\eta>0\), \(e_\xi\asymp\|g\|_v^2\) and
\[
                \frac{d}{dt}e_\xi+c\,d_\xi\le C\|n\|_v^2 .                   \tag{3}
\]
Indeed the derivative of the ordinary norm squared is at most
\(-2\alpha\|h\|_v^2+2\|h\|_v\|n\|_v\). Each of the three terms in \(\dot B\) containing \(\tau,j,j_n\) linearly, divided by \(1+z^2\), is bounded by
\(z^2|a|^2/[6d(1+z^2)]+C(\|h\|_v^2+\|n\|_v^2)\) by Young's inequality. The remaining \(j^2\) term costs at most \(\|h\|_v^2\). Taking \(\eta\) small proves (3), also at \(z=0\).

Return to spatial variables and let \(E,\mathcal D\) be the integrals of \(e_\xi,d_\xi\) for \(\widehat g\) with weight \((1+z^2)^s\). With \(n=\widehat{N(g)}\), (2) and (3) give
\[
            E'+c\mathcal D\le C E\mathcal D.
\]
These estimates apply to mild solutions. On bounded frequency sets the Fourier equation has bounded generator. The energy derivative after the transport cancellation is bounded by \(C(\|\widehat g\|_v^2+\|n\|_v^2)\) pointwise. Integrate there, then pass to the full integral using continuity in \(X^s\). This also justifies the integrated version of (3) for almost every frequency. Starting sufficiently small gives
\[
                  E'+c_0\mathcal D\le0,\qquad
                  \int_t^\infty\mathcal D(u)\,du\le C E(t).                \tag{4}
\]
The first bound ensures continuation for all time, after which the second follows by integration. This proves the global and positivity assertions.

## 3. Decay with one spatial \(L^2\) weight

For \(0<q\le1/2\) we have
\[
 \int_{|\xi|\le q}\|\widehat g_0(\xi)\|_v^2d\xi
       \le C M^2 q^2
          \begin{cases}\log(2/q)&d=2,\\1&d\ge3.\end{cases}                 \tag{5}
\]
In fact split \(g_0\) at \(|x|=1/q\). The outer part has squared norm at most \(q^2 M^2\). For the inner part Cauchy–Schwarz bounds the squared Fourier supremum by \(C M^2\int_{|x|\le1/q}(1+|x|^2)^{-1}dx\). Multiply by the frequency ball volume. This proves (5) in all the stated dimensions.

The mean-zero forcing in (3) and (2), (4) imply the uniform pointwise estimate
\[
 \|\widehat g(t,\xi)\|_v^2
 \le C\|\widehat g_0(\xi)\|_v^2+C\int_0^\infty\|N(g(u))\|_{L^1_x L^2_v}^2du
 \le C\|\widehat g_0(\xi)\|_v^2+C E(0)^2 .                                  \tag{6}
\]
Thus (5) also holds for \(g(t)\), with a changed constant, since \(q^d\le q^2\) and the unweighted norm is small. Outside the ball of radius \(q\) the dissipation dominates \(c q^2 e_\xi\). By (4)–(6),
\[
 E'+c_1 q^2 E\le C M^2 q^4
          \begin{cases}\log(2/q)&d=2,\\1&d\ge3.\end{cases}
\]
Take \(q^2=3/[c_1(t+t_0)]\) with fixed sufficiently large \(t_0\). Multiplication by \((t+t_0)^3\) and integration prove the first inequality of (1).

## 4. Linear diffusion and the nonlinear error

Denote the semigroup of \(\mathcal L-v\cdot\nabla\) by \(S(t)\) and the heat semigroup \(e^{Dt\Delta}\) by \(H_t\). At frequency \(\xi\) the slow part of the linearized flow has the following expansion, for \(z=|\xi|\) sufficiently small:
\[
 \begin{aligned}
 \lambda(\xi)&=-D z^2+O(z^4),\\
 \Pi(\xi)u&=a_u-\frac i\alpha\big((v\cdot\xi)a_u+\xi\cdot J_u\big)
                                +O_{L^2_v}(z^2\|u\|_v),\\
 S_\xi(t)&=e^{t\lambda(\xi)}\Pi(\xi)+O_{\rm op}(e^{-ct}).
 \end{aligned}                                                             \tag{7}
\]
Here \(a_u,J_u\) are the two velocity moments of \(u\). For \(z\) away from zero, (3) directly gives \(\|S_\xi(t)\|\le C e^{-ct}\).

To check (7), use the circle of radius \(\alpha/2\) about zero in the resolvent plane. A uniformly convergent Neumann series for the resolvent of \(\mathcal L-izv_1\) on that circle gives the analytic spectral projection, of rank one by continuity at zero. Differentiating the resolvent at zero and taking the residue inserts \(-iv_1\) between the projection onto constants and \((-\mathcal L)^{-1}\) on its complement in both orders. This gives the linear term of \(\Pi\). The scalar eigenvalue is even in \(z\) by reflection and real for real \(z\) by conjugation. Normalize the eigenvector to have mean one. Its expansion begins \(1-izv_1/\alpha\), so the mean equation gives the quadratic coefficient \(-1/(\alpha d)=-D\). For the complementary invariant subspace, \(|a_u|\le C z\|u\|_v\) follows from \(\Pi(\xi)u=0\). The ordinary norm derivative there gives exponential decay uniformly. Rotation makes all constants independent of the frequency direction.

For small \(z\) the error after subtracting the two displayed orders of the projection times \(e^{-Dtz^2}\) from \(S_\xi(t)\) has operator norm at most
\[
                          C\big[z^2 e^{-ctz^2}+e^{-ct}\big].                 \tag{8}
\]
Indeed the eigenvalue error is bounded by \(Ctz^4 e^{-ctz^2}\), absorbed by the first term on decreasing \(c\). For \(t\ge1\) the high-frequency heat multipliers with up to one spatial derivative also decay exponentially.

For \(u=g_0\) or either of its velocity moments, (5) implies
\[
 \left\|(1+z^2)^{s/2} z^j e^{-ctz^2}\widehat u\right\|_2
       \le C_j M t^{-(j+1)/2}\sqrt{L(t)},\qquad t\ge1,\quad j=0,1,2.        \tag{9}
\]
Use the ball of radius \(t^{-1/2}\), then successive doubled annuli up to radius \(1/2\), summing the exponentially decreasing factors. The rest follows from the Sobolev norm. In fact each estimate is little-oh of the displayed rate for fixed data. For smooth compactly supported functions in \(x\) with values in \(L^2_v\) the bound is \(O(t^{-j/2-d/4})\) by boundedness of the Fourier transform, which suffices even at \(d=2\) because of the logarithm. Such functions are dense in the norm defining \(M\). One can first mollify, then cut off on large balls, using convergence of the mollified functions in every higher unweighted Sobolev norm for the cutoff step. Equations (7)–(9) give
\[
 \|S(t)g_0-H_ta_0\|_{X^s}\le CM t^{-1}\sqrt{L(t)} \qquad(t\ge1).           \tag{10}
\]

For a zero-mean input \(n\), meaning zero velocity average at each \(x\), the order-zero projection in (7) vanishes. It follows that
\[
 \|S(t)n\|_{X^s}
  \le C(1+t)^{-(d+2)/4}\|n\|_{L^1_x L^2_v}
                           + C e^{-ct}\|n\|_{X^s}.                          \tag{11}
\]
Indeed at low frequencies integrate the square of \(Cz e^{-ctz^2}\) against the squared Fourier supremum bound. At all frequencies the fast part is exponentially damped.

Split the nonlinear integral in Duhamel's formula at \(t/2\), for \(t\ge2\). On the initial half use (11) and
\[
 \int_0^\infty\|N(g(u))\|_{L^1_xL^2_v}\,du\le CM^2.
\]
For this last estimate, (2), (4) bound the integral on \([T,2T]\), \(T\ge1\), by \(C\sqrt T E(T)\le CM^2 L(T)/\sqrt T\), summable on dyadic \(T\). The initial unit interval follows directly. Also \(\sup_u\|N(g(u))\|_{X^s}\le C M^2\). Thus the initial half contributes at most \(CM^2(1+t)^{-(d+2)/4}\).

For the last half apply (3) to the forced problem starting from zero at \(t/2\). Its squared final norm is bounded by
\[
 C\int_{t/2}^t \|N(g(u))\|_{X^s}^2\,du
             \le C E(t/2)\int_{t/2}^t\mathcal D(u)\,du
             \le C E(t/2)^2.
\]
This is \(O(M^4 r(t)^4)\). Together with (10) and \(d\ge2\) it proves the second bound of (1). Bounded times follow from contraction of \(H_t\) and global stability. The little-oh version of (9) now gives \(\|g(t)\|_{X^s}=o(r(t))\).

## 5. The next term in the expansion

Let \(G_t(x)=(4\pi Dt)^{-d/2}e^{-|x|^2/(4Dt)}\), \(J_0=\int v g_0\,dv\), and
\[
                 B_*=\int_0^\infty\int_{\mathbb R^d}
                                \int v\,N(g(u,x,v))\,dv\,dx\,du .
\]
This vector is absolutely convergent by §4. In \(X^s\), for fixed data,
\[
 g(t)=H_t a_0-\frac1\alpha
       \left[v\cdot\nabla H_t a_0+\nabla\cdot H_t J_0
                        + B_*\cdot\nabla G_t\right]+o(t^{-1}).             \tag{12}
\]
The two differentiated heat terms of the initial data follow from (7)–(9), with an error \(O(M t^{-3/2}\sqrt{L(t)})\). To evaluate Duhamel's term, first note from (1) that \(\|h(t)\|_{X^s}\le C(M+M^2)r(t)^2\), since \(H_t a_0\) is constant in velocity. Hence both norms of \(N(g(t))\) in (2) are \(O_M(r(t)^3)\). The last half of the integral in (11), applied at times \(t-u\), now costs \(O_M(r(t)^3[1+\log(2+t)])=o(t^{-1})\).

For fixed \(u\), let \(n=N(g(u))\), \(B_u=\int J_n(x)\,dx\). By (7)–(8) and continuity at zero of the Fourier transform of \(J_n\),
\[
       \left\| S(t-u)n+\alpha^{-1}B_u\cdot\nabla G_t\right\|_{X^s}
                              =o(t^{-(d+2)/4}).
\]
Indeed use \(\xi=t^{-1/2}\zeta\) in the low-frequency integral. In the order-one term \(\widehat J_n(\xi)\) tends to \((2\pi)^{-d/2}B_u\), and the heat exponential at \(t-u\) tends to \(e^{-D|\zeta|^2}\). The scaled integrands are bounded by a polynomial times a Gaussian for \(t\ge2u\), with the fast part estimated separately in \(X^s\). By (11), after multiplication by \(t^{(d+2)/4}\) the norm on \(0\le u\le t/2\), \(t\ge2\), is bounded by \(C(\|n\|_{L^1_xL^2_v}+\|n\|_{X^s})\), integrable in \(u\). Dominated convergence gives (12), since \(\|\nabla G_t\|_{H^s}=O(t^{-(d+2)/4})\) for \(t\ge1\). The vector term can be of the displayed order \(t^{-1}\) in two dimensions. In higher dimensions that term is smaller.

## 6. Optimality with the given moment

Take \(R\to\infty\), \(t=R^2\), and velocity-independent nonnegative data, with a small fixed amplitude \(\delta>0\). For \(d\ge3\) choose a fixed nonnegative nonzero smooth compactly supported \(\psi\) and put
\[
                  g_{0,R}=\delta R^{-d/2-1}\psi(x/R).
\]
Then \(M\le C\delta\) and the heat term has \(L^2\) norm \(c\delta/R\) by scaling.

For \(d=2\) choose a smooth compactly supported \(0\le\chi\le1\) equal to one on the unit disk. Take
\[
                g_{0,R}=\frac{\delta}{\sqrt{\log R}}\,
                              \frac{\chi(x/R)}{1+|x|^2}.
\]
Again \(M\le C\delta\), since the squared weighted norm before the amplitude factor grows at most logarithmically and all unweighted integer Sobolev norms are bounded before that factor. On \(|x|\le R\), convolution with \(G_{R^2}\) over \(|y|\le R\) gives a lower bound \(c\delta \sqrt{\log R}/R^2\), because the kernel there is at least \(c/R^2\). The resulting \(L^2\) norm is at least \(c'\delta\sqrt{\log R}/R\).

In both cases (1) makes the nonlinear and non-diffusive errors smaller than half those lower bounds for large \(R\). Thus a uniform \(o(r(t))\) estimate on a bounded small ball of the stated data is impossible. No claim of a matching lower bound for a single fixed datum is needed.
