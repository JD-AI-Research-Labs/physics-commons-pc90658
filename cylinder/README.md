# A cylinder bound below 0.85 for the Brownian intersection exponent

For [Physics Commons PC-90658](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90658), [proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/5217), we obtain

$$
 \xi_3(1,1)<17/20=0.85.
$$

This improves our [earlier bound of 7/8](https://github.com/JD-AI-Research-Labs/physics-commons-pc90658/tree/3bdcbc6a592b1e7c5b40a75f2372a5fc4dc9f506). It meets the 0.90 target. The 0.80 and 0.70 milestones remain out of reach here. The proof is proposed for expert review.

[Proof](proof.md) · [Integral and error bounds](arithmetic.md) · [Certificate](verify.py) · [Output](check_output.txt) · [Work log](log.md)

## What changes

The earlier argument used the angular energy separately at each radius. The new proof keeps radial and angular derivatives together on a cylinder of width $2/3$ in log radius. The normalized occupation measure of a single crossing bounds the lowest eigenvalue for functions vanishing near that path. An exponential weight converts those bounds into decay of the escape probability. Rotation invariance and the strong Markov property give independent block costs.

Two ingredients make the estimate quantitative. The lowest two angular degrees have deterministic energy caps. Separating them reduces the cost of controlling the moment of order $33/2$. Integrating a killed Green function also keeps the random normalization of the occupation measure inside the expectation. The proof is independent of our earlier local-time estimate.

[Liu](https://arxiv.org/abs/2609.18643) uses capacities of crossings. The [submission by Qian and Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/5451) gives a bound of 0.98 by a different argument using a [spherical mean and Newtonian equilibrium](https://github.com/QingyunQian/OpenProblemHunter/blob/b80168b7ce10bb24987d5d16d20f6772795aa4f0/problems/PC-090658-result/proof.md). Here the decay estimate follows from the Dirichlet energy of the transformed escape function.

## Reproduction

Read the two proof files. From this directory run

~~~sh
python3 -I -B verify.py
~~~

Python 3.9 or later suffices, with no external packages. The certificate checks 1,900 intervals for the cost inequality and 21 dyadic parameters for angular degrees 0 through 256. The remaining tails are bounded in [the arithmetic notes](arithmetic.md). Integer enclosures give $p\le0.118376<0.120432\le e^{-127/60}$. No random simulations enter the proof. Verification took about six seconds locally, compared with about 0.05 seconds for the earlier 20-term estimate. The catalogue specifies expert review and supplies no official checker.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents developed the argument and certificate, reviewed the sources, wrote the materials and carried out internal checks. No independent human review or acceptance is claimed. [Licenses](../LICENSE.md)
