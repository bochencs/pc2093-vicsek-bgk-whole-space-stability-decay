# AI Collaboration and Verification Trajectory (PC-2093)

- **Author**: Bo Chen (University of Hong Kong, GitHub: `bochencs`)
- **AI models and settings**: GPT-6 series
- **Problem**: Physics Commons PC-2093 (`PC-002093`) — Nonlinear stability and decay for whole-space Vicsek–BGK below the alignment threshold
- **Trace file**: `trace/session_trace.jsonl` (16 events, UTC span `2026-12-26T07:19:12.178Z` to `2026-12-26T07:27:11.128Z`)

## Summary of Workflow

1. Formulated the whole-space Vicsek–BGK perturbation equation around isotropic density $\rho \in (0, d)$ in $X^s = H^s(\mathbb{R}^d_x; L^2(\mathbb{S}^{d-1}, dv))$ ($d \ge 2$, $s > d/2$), establishing Sobolev algebra bounds and nonnegativity via the characteristic representation.
2. Constructed the hypocoercive Fourier energy functional $e_\xi(g) = \|g\|_v^2 - \eta\,\mathrm{Re}(iz\bar{a}j)/(1+z^2)$ yielding global existence, uniqueness, and dissipation $\int_t^\infty \mathcal{D}(u)\,du \le C E(t)$ without requiring weighted smallness or $L^1_x$ data.
3. Derived the low-frequency bound $\int_{|\xi|\le q} \|\widehat{g}_0\|_v^2\,d\xi \le C M^2 q^2 L(1/q)$ from a single spatial weight $M = \|g_0\|_{X^s} + \||x|g_0\|_{X^0} < \infty$ and closed the time-splitting energy differential inequality to obtain the sharp decay rate $r(t) = \sqrt{L(t)/(1+t)}$ (including $\sqrt{\log(2+t)/(1+t)}$ at $d=2$).
4. Proved diffusive convergence $\|g(t) - e^{Dt\Delta}a_0\|_{X^s} \le C(M+M^2)r(t)^2$ ($D = 1/(d-\rho)$), the second-order diffusive expansion (12) including the nonlinear flux vector $B_*$, individual $o(r(t))$ decay, and uniform sharpness of $r(t)$ on small bounded balls of weighted data.
5. Independently audited all estimates and checked the linearized diffusion coefficient and first-order spectral projector expansion numerically via `check.py`.
