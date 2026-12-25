# Programs
Both programs use floating-point numbers without error bounds. No proof of the paper uses them. `../run_and_check.sh` compiles and runs both in less than a minute.

| program | what it does | controls |
|---|---|---|
| `rotation.c` | finds the static second hole by bisection; the rotation of first order; K = Ω_H r_h³/(2J) and J/(Ω_H r_h³) at 14 radii; the radius p_1 = 0.977063 where J = 0 and Ω_H ≠ 0, from the Wronskian of the regular and the decaying solution (Section 4) | Schwarzschild must give slow Kerr, K = 1; with the coefficient 1 in place of 4/3 it must not; an equation that is wrong only where the Ricci tensor is not zero must move p_1 |
| `polar.py` (needs numpy and the compiled `rotation`) | looks for a static polar perturbation with l = 2, 4, 6, 8 of the second hole: smallest singular value of the linearised field equations in a space of polynomials (Section 6) | l = 0: the known static perturbation of Schwarzschild at m r_h = 0.87616 must be found there and not at 0.80 and 0.95; l = 2 with growth allowed: the tidal field of general relativity must be found; with one coefficient changed by five per cent it must not |

**What the number of `polar.py` means.** A static perturbation that the polynomials can describe would give a value close to 0. The value is not a lower bound for the operator: with more and more polynomials it must sink to 1/2 or below for every l ≥ 1 and every black hole, because functions that oscillate fast far from the hole are almost changes of coordinates. So these numbers are evidence and not a proof.

Units: m = 1, where m is the mass of the spin-2 field.
