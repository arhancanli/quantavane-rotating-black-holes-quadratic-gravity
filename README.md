# Rotating black holes in quadratic gravity: the first order in the rotation, and holes that are not Kerr

**Arhan Canli** (Quantavane). Preprint, version 1.1, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## What was known
- H. Lü, A. Perkins, C. N. Pope and K. S. Stelle ([arXiv:1502.01028](https://arxiv.org/abs/1502.01028)) found a second family of static black holes of quadratic gravity, besides Schwarzschild. K. Goldstein and V. Jejjala ([arXiv:2609.21797](https://arxiv.org/abs/2609.21797)) gave a computer-assisted proof of existence near m r_h = 1.
- S. N. Sajadi and S. H. Hendi ([Nucl. Phys. B 987 (2023) 116070](https://doi.org/10.1016/j.nuclphysb.2022.116070)) constructed an approximate slowly rotating solution of this theory: a series at the horizon and one at infinity, joined by a continued fraction. They studied its thermodynamics, photon sphere and shadow. It is the earliest study of rotation in the second family that we know.
- R. Brito, V. Cardoso and P. Pani ([arXiv:1304.6725](https://arxiv.org/abs/1304.6725)) derived the dipole equation of a massive spin-2 field on Schwarzschild.
- Black holes whose horizon rotates against the angular momentum, or with J = 0, are known in other theories: B. Kleihaus, J. Kunz and F. Navarro-Lérida ([gr-qc/0309082](https://arxiv.org/abs/gr-qc/0309082)), Kunz and Navarro-Lérida ([hep-th/0510250](https://arxiv.org/abs/hep-th/0510250)).
- S. Bhattacharyya ([arXiv:2610.24625](https://arxiv.org/abs/2610.24625)) computed the static l = 2 response of the second black holes.

## Results
Let m be the mass of the spin-2 field, r_h the horizon radius, and p_* = 0.876160… the value of m r_h at which the second family crosses Schwarzschild. Ω_H is the angular velocity of the horizon and J the angular momentum.

**Theorem 1 (first order).** Every second black hole has at least one stationary rotating perturbation. Below p_* there is exactly one for every J, and it drags inertial frames less than Kerr with the same J at the same area radius. Just above p_* it drags them more. Above p_* there is also exactly one, up to a factor, if r_h f'(r_h) ≤ 1.74, and for larger radii with isolated exceptions at most.

**Theorem 2 (the moment of inertia changes its sign).** There is a p_1 between p_* and 1.205 at which J/Ω_H goes from positive to negative values. At p_1 the linearised equations have a stationary solution with J = 0 and a rotating horizon, and none with J ≠ 0. A growing dipole mode is present just above p_1 and absent just below. Numerically there is one such radius, p_1 = 0.977063.

**Theorem 3 (rotating black holes that are not Kerr).** Near the crossing there is a two-parameter analytic family of rotating, asymptotically flat black holes, for every small Ω_H. They have R = 0, and R_ab ≠ 0 except along one curve, where they are Kerr.

**Theorem 4 (other radii).** The same kind of black holes exists near every other second black hole, except possibly for a set of radii that is finite in every compact interval of (0, ∞).

**Proposition 5 (conditional).** If the static second black hole at p_1 has no static polar perturbation with even l ≥ 2, then there are black holes with a rotating horizon and J = 0. The condition is not proved. The paper gives numerical evidence for l = 2, 4, 6, 8 and says what these numbers mean and what they do not.

The proofs are by hand. They use the uniqueness of the static second black hole and two integrals from an [earlier preprint](https://github.com/arhancanli/quantavane-quadratic-gravity-black-holes), which are computer-assisted, and results on the dipole from [another one](https://github.com/arhancanli/quantavane-quadratic-gravity-axial-instability).

## What is not shown
- That a black hole with J = 0 and a rotating horizon exists. Theorem 2 is about the linearised equations.
- That p_1 is unique.
- How fast the rotation may be.
- Uniqueness: rotating black holes far from the static ones, or without the reflection symmetry at the equator, are not excluded.
- Stability of any rotating black hole, and the first law for these families.

## Changes
Version 1.1 (25 December 2026): Version 1.0 contained a wrong bound in Section 5.1; the weaker bound is enough; no theorem changes. A gap of the same kind in the proof of Lemma 4(c), used for part (e) of Theorem 3 in the paper, is closed too.

## Programs
See [`programs/README.md`](programs/README.md); `./run_and_check.sh` runs both. They give the numbers in the paper, with floating-point numbers and without error bounds. No proof uses them.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

Text: CC BY 4.0 (`LICENSE`). Programs: MIT License (`LICENSE-CODE`).
