# How small can the resonant volume of a plasmonic cavity be?

**Partial result for [Physics Commons PC-405](https://openrsi.foundation/openrsi-physics/#commons/p/PC-405).** A sharp bound in a lossless quasistatic electron fluid distinguishes two kinds of spatial dispersion. A quadratic pressure term alone permits arbitrarily small normalized volume as the emitter clearance shrinks in this model class. Adding positive energy for charge gradients yields a strictly positive floor. We construct a resonant mode that attains the bound at a prescribed frequency and compare it with a homogeneous metal cavity.

## Result

Place a polarized point emitter at the center of a charge-free vacuum ball of radius $a$. Let $\lambda>0$ be the pressure length and $\eta\ge0$ the charge-gradient length. In uniform bulk the longitudinal dispersion of the model is $\omega^2=\Omega^2(1+\lambda^2 k^2+\eta^4 k^4)$. For any geometry outside the ball satisfying the energy and interface assumptions of the [derivation](derivation.md), the projected volume at peak electric field obeys

$$
V=\frac{2U}{\epsilon_0 |E_z(0)|^2}
\ \ge\ 4\pi\left[a^3+3L(a^2+aL+\eta^2)\right],
\qquad L=\sqrt{\lambda^2+2\eta^2}.
$$

Here $U$ is the full oscillator energy, including electronic compression and charge gradients. The bound also limits the sum of inverse volumes over orthogonal modes. An explicit radial plasma-frequency profile attains equality for $\lambda^2>2\eta^2$, including $\eta=0$. At positive $\eta$ the bound tends to $12\pi\eta^2 L$ as $a$ tends to zero. A homogeneous exterior has a different behavior. Its sub-bulk bright dipole disappears at a finite radius, and its volume diverges as that radius is approached from above.

## An example at a photon energy of 2 eV

All radii are in nm and all volumes in nm³. The lengths $\lambda=0.060$ nm and $\eta=0.030$ nm are illustrative. The pressure column takes $\eta=0$. Both columns on the right use the full gradient model. The exterior plasma frequency is chosen for each resonator to give the same target frequency.

| Radius | Raman proxy $V_4$ | Pressure minimum | Gradient minimum | Homogeneous dipole |
|---:|---:|---:|---:|---:|
| 0.15 | 0.01414 | 0.11366 | 0.13777 | No sub-bulk root |
| 0.20 | 0.03351 | 0.21815 | 0.25455 | 0.48761 |
| 0.25 | 0.06545 | 0.37165 | 0.42288 | 0.59664 |
| 0.30 | 0.11310 | 0.58358 | 0.65219 | 0.82036 |
| 0.40 | 0.26808 | 1.22045 | 1.33142 | 1.52299 |

At radius 0.20 nm the two gradient models have the same uniform field shape inside the ball. A peak-normalized fourth-power localization measurement on uniform probes would therefore give the same $V_4$. Using the field **per excitation** at both Raman vertices gives $V_4/V^2$ after common factors are removed. The homogeneous mode then gives only 27.25% of the overlap of the engineered mode. This comparison assumes a single common spatial profile at pump and Stokes frequencies. It does not extract a mode volume from measured Raman counts.

## How to check the result

Read the [proof and mode constructions](derivation.md). In this directory run

~~~sh
python3 -I verify.py
~~~

[verify.py](verify.py) needs only the Python standard library. It brackets the homogeneous root when it exists, checks the boundary data and integrates the radial fields and charges for 14 modes. Potential and kinetic energy are integrated separately with 40,000 Simpson panels through 48 slow screening lengths. The harmonic tail is integrated analytically. Both energies must agree with the predicted volume to relative error below $10^{-8}$ for unit central slope. See [the recorded output](check_output.txt) for parameters and residuals. This is a local consistency test. The [catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) lists expert review and no official checker.

## What remains open

The sharpness construction uses an infinite exterior and a deliberately chosen oscillator strength that vanishes at the wall. The pressure and gradient coefficients can be selected independently of the oscillator strength. For positive gradient stiffness the model requires zero charge trace across the boundary. Different microscopic boundary terms can change the bound. There is no spill-in of charge into the vacuum sphere, tunneling, atomic lattice, retardation, damping or radiation in this calculation. A minimum for a specified real material, atomistic tip or lossy optical quasinormal mode remains open.

## Literature and relation to prior work

- [Picocavities, a primer](https://www.np.phy.cam.ac.uk/wp-content/uploads/sites/50/2024/06/nanolett22_picocavprimer.pdf) discusses the gap localization estimate and the full optical mode. [Single-atom dynamics in nanogaps](https://www.np.phy.cam.ac.uk/wp-content/uploads/sites/50/2026/02/SciAdv25_fastpicocavs2.pdf) gives the experimental Raman context. The proxy above is defined specifically for this comparison.
- [Roadmap on nonlocality, Section 10, p. 49](https://arxiv.org/pdf/2503.00519v2#page=49) poses the confinement question. [Extreme localized modes](https://arxiv.org/pdf/2009.04321) and the [picopatch calculation](https://arxiv.org/pdf/2605.22780) discuss optical volume for specific structures. Their open-system normalizations and designs differ from the closed oscillator studied here.
- [Toscano et al.](https://www.martijnwubs.nl/publications/Toscano_Nanophotonics_2_161_2013.pdf) investigate nonlocal confinement in waveguides. [Quantum hydrodynamic energy functionals](https://arxiv.org/pdf/2006.03973) motivate distinguishing density from density-gradient energies. The two constant coefficients here are assumptions of a simplified model.
- [Shim et al., Eqs. 4 and 11](https://millergroup.yale.edu/sites/default/files/files/2019_3-Shim.pdf) connect frequency-integrated optical response to electrostatics and enclosing geometries. Here a specific nonlocal charge energy allows an explicit square completion and a separate construction concentrating the available coupling in one resonance.

## Provenance

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) selected this approach, searched the literature, developed the proof, wrote and executed the checks, and prepared the text. No independent human verification is claimed. See the [dated work log](log.md) and [license](LICENSE.md).
