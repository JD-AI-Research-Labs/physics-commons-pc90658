# A bound below 17/20 for the three-dimensional Brownian intersection exponent

For [Physics Commons PC-90658](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90658), [proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/5217), we obtain

$$
 \xi_3(1,1)<17/20=0.85 .
$$

Our [new proof](cylinder/README.md) retains radial and angular derivatives together on a cylinder in log radius. This improves the earlier 7/8 estimate and meets the stated task of proving an upper bound of 0.90. The stronger targets 0.80 and 0.70 remain open here. Both arguments are proposed for expert review.

[New proof](cylinder/proof.md) · [Error bounds](cylinder/arithmetic.md) · [Certificate](cylinder/verify.py) · [Output](cylinder/check_output.txt) · [Work log](cylinder/log.md)

To reproduce the new calculation from the repository root, run

~~~sh
python3 -I -B cylinder/verify.py
~~~

## Why it matters

Start two independent Brownian paths at independent uniform points of the unit sphere. The probability that the paths remain disjoint until both reach radius $R$ decays like $R^{-\xi_3(1,1)+o(1)}$. Via the [cut-point dimension formula](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/view/2.html) and the [comparison with loop erasure](https://arxiv.org/pdf/2609.18643#page=2), the result gives a lower bound strictly above **23/20** for both the Hausdorff dimension of three-dimensional Brownian cut points and the growth exponent of three-dimensional loop-erased random walk. The latter exponent is studied by [Shiraishi](https://arxiv.org/abs/1310.1682) and numerically by [Wilson](https://arxiv.org/abs/1008.1147).

## Earlier 7/8 estimate

[Earlier proof](proof.md) · [Local-time lemma](local-time.md) · [Arithmetic certificate](verify.py) · [Output](check_output.txt) · [Work log](log.md)

The angular section of the first path on each sphere forces a cost on the escape probability of the second. A radial local-time measure quantifies this cost through its spherical harmonic coefficients. We compute its mean energy by killing the log-radius motion at a prescribed higher level.

The key is to retain the cost integrated over **all** log radii. Averaging over a common offset converts it into an estimate on independent path pieces without asserting independence of overlapping sections. This controls the 22nd moment of the conditional escape probability. Combining that estimate with the known second-moment exponent one gives the result.

[Liu](https://arxiv.org/abs/2609.18643) and [Shmalo](https://zenodo.org/records/24269416) also compare escape moments, using Newtonian capacities of pieces of the path. The estimate here instead bounds the angular Dirichlet energy of the escape function and integrates a radial differential inequality. The [local-time calculation](local-time.md) includes the normalization by the realized local time, which is random.

### Reproduction of the 7/8 estimate

Read the two proof files, then run the following command using Python 3.9 or later.

~~~sh
python3 -I verify.py
~~~

The script uses standard-library rational arithmetic. It checks bounds on 20 terms of a series, the analytic tail estimate and the logarithmic inequality giving the exponent. The analytic steps are for expert verification. The catalogue lists no official checking program. No random simulations enter the result.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents selected the problem, developed the proof, checked the reasoning and calculations, and prepared the materials. No independent human review or acceptance is implied. [Licenses](LICENSE.md)
