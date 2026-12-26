# Pressure drag on smooth solids with cubic symmetry

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST), equal proposers, 50% each including supervision and computing resources. 26 December 2026.

[Question and 13-page note](proof.pdf) · [Text](proof.md) · [Mode checks](modes.py) · [Point-source experiment](fit.py) · [Centered differences](even.py) · [Selected technical checks](trace.jsonl)

In steady no-slip Stokes translation, must the pressure resistance be at least the shear resistance multiplied by the dimensionless inviscid added mass, with equality only for balls? Only smooth convex solids invariant under all signed coordinate permutations are in scope. The sign in the note refers to the resisting force. The added mass is normalized by the displaced mass.

## Results for review

Sections 1–3 establish the conventions and justify the analytic expansion, including a pressure-force pairing by a solenoidal extension. Sections 4–8 give separate expansions for added mass and pressure minus one third of total drag. Section 9 checks the result via tangential shear. Section 10 proves a uniform local inequality after normalization, using a small H^16 norm of the radial perturbation. Section 11 gives a separate global lower bound for the added mass. None proves the proposed global comparison.

In auditing the calculation, note that (8) is a sum over three translations. The single-axis quadratic coefficient in (1) is **half** the coefficient of (8) minus **all** the coefficient of (5), since the unit-sphere shear is three times the volume. A first symbolic implementation missed a factor of three in that conversion. Both expressions now agree identically, and the earlier coefficient is included among the rejected cases.

## Reproduce

Python 3.12.3, SymPy 1.14.0, NumPy 2.5.5. The PDF uses Pandoc and TeX Live with newtx and Source Sans Pro.

```sh
python modes.py
OPENBLAS_NUM_THREADS=1 python fit.py
OPENBLAS_NUM_THREADS=1 python even.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

The exact check substitutes the velocity and pressure modes in both radial equations, tests the tangential derivative, compares the pressure and shear calculations, rejects three altered expressions and computes 32π/75 for a quartic perturbation. It does not verify the infinite-dimensional estimates.

The floating-point programs use a fundamental patch of the unit sphere proportional to (1,s,st), with s,t in [0,1]. They place singularities inside the body, transform strengths by all 48 signed permutations and fit the exterior boundary values by least squares. The kernels are the unscaled Stokeslet, its pressure and the Newton kernel; the Stokeslet strength must be multiplied by 8π for total force. The Neumann equation is fitted against the normal divided by its radial component. The last two columns are maximum absolute residuals at the fitting nodes for velocity and scaled normal derivative. Earlier columns give order, family, parameter, pressure, shear, added mass coefficient and signed gap.

The power family uses the unit ball in the p norm, with p = 2 or 4. The smoothed body is the unit ball of the norm obtained by taking the p norm (p = 1.4) of the three positive quantities sqrt(x_i² + 0.18² |x|²). The quartic family uses the radial graph of Section 12. The fit at order ten gives gaps near 0.237 and 0.059 on the quartic unit ball and the smoothed body. These are numerical tests, not sign certificates. In particular, changing sources, resolution and quadrature can change the results; a certified counterexample must control boundary and integration errors.

## Background and status

* [Long and Zhang](https://arxiv.org/pdf/2612.39044v1), in particular (2.6)–(2.9), Sections 3–4 and Appendix C, give the force decomposition and ellipsoidal identity. Nonellipsoidal examples there concern different symmetries and flow conditions.
* [Nabil and Nourhani](https://doi.org/10.1017/jfm.2024.610) revisit the shape expansion for total Stokes resistance. The present problem separates pressure from shear and compares their partition with an inviscid quantity.
* Compare [Ni](https://arxiv.org/abs/2610.13400) and [PC-90197](https://github.com/OpenRSI-Foundation/physics-commons/issues/2021) for distinct inclusion and elasticity questions.

We searched arXiv papers, Crossref, DataCite and OpenAlex records and Physics Commons catalogs and issues for added mass, pressure/viscous drag, resistance of deformed spheres, force partition, ellipsoid rigidity and Newtonian potential estimates. No earlier statement or resolution of this inequality was found. This is not an exhaustive search; some queries timed out or were rate limited.

OpenAI Codex (gpt-6.3-astra xhigh) assisted in research, analysis, software, drafting and checking. The trace contains selected public technical excerpts, including the failed normalization check; PDF extraction need not retain equation formatting. Text and data: CC BY 4.0. Code: Apache-2.0.
