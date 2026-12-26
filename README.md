# Global Vicsek–BGK Stability and Sharp Whole-Space Decay Below the Alignment Threshold (PC-2093)

Complete solution to OpenPhysics Commons **PC-2093** (`PC-002093`): *Nonlinear stability and decay for whole-space Vicsek–BGK below the alignment threshold*.

## Main Result

Fix $d \ge 2$, $s > d/2$, and $0 < \rho < d$, with $\alpha = 1 - \rho/d$, $D = 1/(d - \rho)$, $L(t) = \log(2+t)$ for $d = 2$ and $L(t) = 1$ for $d \ge 3$, and $r(t) = \sqrt{L(t)/(1+t)}$.

**Theorem.** Whenever $f_0 = \rho + g_0 \ge 0$ and $\|g_0\|_{X^s} \le c_{d,s,\rho}$ is sufficiently small, there is a unique global nonnegative mild solution $f = \rho + g \ge 0$ with $g \in C([0,\infty); X^s)$ obeying $\sup_{t\ge 0}\|g(t)\|_{X^s} \le C\|g_0\|_{X^s}$. If in addition $M = \|g_0\|_{X^s} + \||x|g_0\|_{X^0} < \infty$ (with no smallness on the weighted norm and no spatial $L^1$ hypothesis), then
$$\|g(t)\|_{X^s} \le C M r(t), \qquad \|g(t) - e^{Dt\Delta} a_0\|_{X^s} \le C(M + M^2) r(t)^2, \qquad a_0(x) = \int_{\mathbb{S}^{d-1}} g_0(x, v)\,dv.$$
We also prove the second-order diffusive expansion (12), individual $o(r(t))$ decay for every fixed datum, and uniform optimality of the rate $r(t)$ (including the 2D logarithmic factor) on small bounded sets of weighted data.

## Numerical Verification

`check.py` (Python 3.9+ with `numpy`; output in `check_output.txt`) verifies the linearized diffusion eigenvalue $\lambda(\xi) = -D|\xi|^2 + O(|\xi|^4)$ and both first-order spectral projector terms across 54 cubature test cases in dimensions $d \in \{2, 3, 5\}$.

```bash
python3 check.py
```

## Repository Contents

- `PROOF.md`: Complete self-contained 6-section proof in Markdown.
- `paper.tex`, `paper.pdf`, `paper/main.pdf`: Typeset manuscript.
- `check.py`, `check_output.txt`: Linearized spectral verification script and output.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl`: AI-assisted derivation and verification record.
- `CITATION.cff`, `SHA256SUMS`: Citation metadata and file integrity checksums.

## Attribution

- **Contributors**: Bo Chen | University of Hong Kong | | bochencs | solver
- **AI models and settings**: GPT-6 series
