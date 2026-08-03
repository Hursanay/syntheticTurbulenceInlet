# turbulentSyntheticEddyInlet

![Synthetic swirling turbulent inflow at the annulus inlet, velocity magnitude on the full geometry alongside a cross-section coloured by the z-component of velocity](figures/annulus_finer_combined_umag_clipuz_10s.gif)

A self-correcting, divergence-free synthetic-eddy velocity inlet boundary
condition for **OpenFOAM-12 or later** (Foundation release). At every timestep it
supplies a fluctuating velocity field that reproduces a prescribed
Reynolds-stress tensor, mean-velocity profile and integral length scale at a
large-eddy-simulation (LES) inlet, using a divergence-free synthetic eddy
method (DFSEM).

The eddy parameters have been re-derived, pinning them down uniquely
for a given Reynolds-stress tensor. Two optional self-correction methods are implemented.
One scales the inlet profile uniformly so that, after the near-inlet
decay, the requested statistics reappear a short way into the domain rather than
being lost just past the inlet. Because it adjusts only the amplitude, the
wall-normal shape of the profile is preserved, and it pairs naturally with the
inlet-side correction that fixes that shape at the patch. Because the wall layout, the geometry and the
turbulence profiles are read from the mesh and mapped onto whatever inlet shape
is present, a working case needs only a single bulk-velocity or mass-flow number.
However, every internal choice also stays open to an expert who wants it.

There are two companion documents in `documentation/`.
`usage.pdf` is the configuration guide, with every dictionary entry
and worked examples. `overview.pdf` is the method overview, with the eddy
parameter derivation, the uniqueness argument and the comparison against the
original DFSEM and the ESI `turbulentDFSEMInlet`.

![Vorticity field of the synthetic-eddy inflow](figures/vorticity.gif)

## Key features

- **Divergence-free fluctuations.** Each eddy uses the Biot-Savart kernel, so the
  assembled field is solenoidal, avoiding large pressure spikes near the inlet.
- **Uniquely determined eddy parameters.** A from-scratch derivation fixes the
  parameters for a prescribed Reynolds-stress tensor, valid at any scale and on
  any inlet shape.
- **Two optional self-corrections.** A one-off inlet-side correction that fixes
  the profile shape at the patch, and a runtime downstream correction that scales
  the whole profile uniformly to hit the target downstream.
- **Reads the mesh for setup.** Wall detection, friction-velocity estimation and
  DNS profile mapping happen internally, leaving the flow target as the only
  required input.
- **Steady or time-varying targets.** Drive the inlet by mean velocity or mass
  flow, either constant or as an OpenFOAM `Function1`.
- **Cyclic-patch ghost eddies** that keep the fluctuating field periodic across
  cyclic boundaries.
- **Optional swirl** about a configurable axis and centre, set by a swirl number.
- **Reproducible output**, bit for bit, at a fixed seed and processor count.

## Requirements

- OpenFOAM-12 or later (Foundation release).

## Build

From the repository root, with your OpenFOAM environment sourced (version 12 or later):

```bash
wmake
```

This produces `libturbulentSyntheticEddyInlet.so` in `$FOAM_USER_LIBBIN`.

## Usage

Load the library in `system/controlDict`:

```
libs ("libturbulentSyntheticEddyInlet.so");
```

The minimal patch entry in `0/U` is just the type and a flow target. The patch
geometry and bounding walls are detected automatically.

```
inlet
{
    type    turbulentSyntheticEddyInlet;
    Umean   5.0;
}
```

Specify the inlet target with either `Umean`, an area-averaged velocity, or
`massFlow`, a mass flow rate. The mode is detected from which key is present, and
compressibility is detected separately from the flux field, so either target
works for compressible and incompressible runs. Both targets are read as a
`Function1`, so a bare number gives a steady inlet and, for example, a `table` or `sine` gives
a time-varying one. Custom `R`, `L` and mean-velocity fields can be supplied
through `customRName`, `customLName` and `customUmeanName`; a field placed in the
start-time directory is read and registered automatically. The full list of
dictionary entries with defaults, and the worked custom-field example, are in
`documentation/usage.pdf`.

Two optional corrections refine the realised statistics. The
inlet-side correction fixes the profile shape at the patch, and the downstream
correction scales the whole profile so the target is recovered a short distance
into the domain. Either can also be used alone.
After finding the optimal profile for reaching the downstream target, it is written as a `volSymmTensorField` in the start-time folder, such that it can easily be reused later.
Example with both correction mechanisms:
```
inlet
{
    type                turbulentSyntheticEddyInlet;
    Umean               10;
    inletRcorrection    on;     // fix the profile shape at the patch
    correctionDistance  0.05;   // recover the target a short way downstream
}
```

## Method

This is a condensed account. See `documentation/overview.pdf` for a more complete overview.

### Synthetic-eddy field

The patch velocity is split into a mean and a fluctuation,

$$\boldsymbol U(\boldsymbol x,t)=\boldsymbol U_{\mathrm{mean}}(\boldsymbol x,t)+\boldsymbol U'(\boldsymbol x,t),$$

and the fluctuation is a sum over $N$ compact eddies,

$$\boldsymbol U'(\boldsymbol x)=\sum_{k=1}^N q(\boldsymbol r^k)\,\mathsf Q_k\,\bigl[\boldsymbol\sigma^k\odot(\boldsymbol r^k\times\boldsymbol\alpha^k)\bigr].$$

Eddy $k$ is centred at $\boldsymbol x_k$ and carries a rotation $\mathsf Q_k$, an
axis-length vector $\boldsymbol\sigma^k$ and an intensity vector
$\boldsymbol\alpha^k$. The Hadamar product, $\odot$, is the componentwise product and
$\oslash$ the componentwise quotient, the scaled displacement is

$$\boldsymbol r^k=\bigl[\mathsf Q_k^{\mathsf T}(\boldsymbol x-\boldsymbol x_k)\bigr]\oslash\boldsymbol\sigma^k,$$

and the compact shape is $q(\boldsymbol r)=1-r^2$ for $r<1$ and $0$ otherwise. The
eddy centres are placed at random over a volume around the inlet, and each
component of $\boldsymbol\alpha^k$ is given a random $\pm1$ sign.

### Eddy parameters

The parameters follow from requiring the second moments of $\boldsymbol U'$ to
match the prescribed Reynolds-stress tensor,
$\mathsf R_{\beta\gamma}=\overline{U'_\beta U'_\gamma}$. Averaging over the random
signs removes the cross terms between distinct eddies, and treating
$\mathsf Q_k$, $\boldsymbol\sigma^k$ and $\boldsymbol\alpha^k$ as slowly varying
over one eddy collapses the sum to $N$ identical contributions,

$$\mathsf R_{\beta\gamma}=\frac{8\,V_e^k N}{315\,V_0}\,(\mathsf Q_k)_{\beta m}\,(\varepsilon_{mij}\,\alpha_j\,\sigma^k_m)^2\,(\mathsf Q_k^{\mathsf T})_{m\gamma},$$

where $V_e^k$ is the eddy volume, $V_0$ the volume of the spawning region, and the
position average evaluates as $\langle[q\,r_i]^2\rangle_x=8V_e^k/(315V_0)$. Since
$\mathsf R$ is real and symmetric it diagonalises as
$\mathsf R=\mathsf P\mathsf D\mathsf P^{\mathsf T}$, which forces $\mathsf Q_k$ to
be the eigenvector matrix $\mathsf P$ and leaves a unique solution for the
intensities,

$$(\alpha_m^k)^2=\frac{315\,V_0}{16\,V_e^k N}\left(-\frac{\lambda_m}{\sigma_m^2}+\frac{\lambda_{m+1}}{\sigma_{m+1}^2}+\frac{\lambda_{m+2}}{\sigma_{m+2}^2}\right),$$

with the indices taken mod 3 and the prefactor absorbed into a per-eddy amplitude
$C_{1,k}=\sqrt{315\,V_0/(16\,N\,V_e^k)}$. To keep every $(\alpha_m^k)^2$
non-negative the lengths are tied as $\sigma_1^k=\sigma_2^k=\sigma_3^k/\gamma$
with

$$\gamma=\max\left(1,\sqrt{\frac{\lambda_3}{\lambda_1+\lambda_2}}\right),$$

capped at $\sqrt8$ to avoid very large intensities, and $\sigma_3^k$ is set from
the local integral length scale.

### Friction velocity

When the friction velocity is not given it is estimated from the bulk flow. With
the largest wall distance taken as the half-height $h$, so that $D=2h$,

$$U_\tau=U_b\sqrt{f/8},\qquad \mathrm{Re}=\frac{U_b D}{\nu},$$

where $U_b$ is the bulk velocity and $\nu$ the kinematic viscosity. The Darcy
friction factor $f$ is the laminar value $f=64/\mathrm{Re}$ for
$\mathrm{Re}<3000$, and otherwise solves the smooth-pipe relation

$$\frac{1}{\sqrt f}=1.93\,\log_{10}\!\left(\mathrm{Re}\,\sqrt f\right)-0.537$$

by Newton iteration. The coefficients are the Princeton Superpipe fit of McKeon,
Zagarola and Smits, *A new friction factor relationship for fully developed pipe
flow*, J. Fluid Mech. 538 (2005) 429-443
([doi:10.1017/S0022112005005501](https://doi.org/10.1017/S0022112005005501)).

### Swirl

An optional swirl is set through a swirl number,

$$S_n=\frac{\displaystyle\int \rho\,\bar u_x\,\bar u_\theta\,r^2\,\mathrm{d}r}{\displaystyle\bar r\int \rho\,\bar u_x^2\,r\,\mathrm{d}r},$$

which is inverted for the tangential velocity using
$\bar u_\theta=f_\theta\,r\,\bar u_x$ with $f_\theta$ constant.

## Tutorials

Ready-to-run cases under `tutorials/`, each with `Allrun` and `Allclean`
scripts:

| Tutorial | Inlet input | Solver | Demonstrates |
|---|---|---|---|
| `squareDuct/` | `Umean` | incompressible | Minimal setup, automatic wall detection including corners, init-time `inletRcorrection`, reproducible `seed` |
| `Channel/` | `Umean` | incompressible | DNS-profile channel with the downstream runtime R-correction loop (`correctionDistance`) |
| `Annulus/` | `massFlow` and `swirlNumber` | compressible (`fluid`) | Compressible mass-flow inlet with swirl on curved annular walls |
| `pulsatingInlet/` | `Umean` as a `Function1` table | incompressible | Time-varying mean velocity carrying synthetic turbulence |
| `customProfiles/` | `Umean` with `customRName`/`customLName`/`customUmeanName` | incompressible | User-supplied R/L/U fields on a periodic box, `verify_R.py` checks reproduction |
| `freeShear/` | `Umean` with `Rscale`/`Lscale` | incompressible | Wall-free inlet (`wallPatches ()`), turbulence intensity and length set by `Rscale`/`Lscale` |

## Repository layout

```
turbulentSyntheticEddyInletFvPatchVectorField.{H,C}   BC implementation
eddy/                                              Eddy class
dns/                                               Bundled DNS profiles (auto-generated catalog)
Make/                                              Build configuration
tutorials/                                         Example cases
documentation/                                     Method docs (usage.tex, overview.tex, PDFs)
```

## Authors

Hursanay Fyhn and Eirik Holm Fyhn, SINTEF Energy Research
(<eirik.fyhn@sintef.no>). Released under GPL-3.0-or-later.

## Citation

If you use `turbulentSyntheticEddyInlet` in academic work, please cite the
software paper:

E. H. Fyhn and H. Fyhn, "turbulentSyntheticEddyInlet: A self-correcting,
divergence-free synthetic-eddy boundary condition for OpenFOAM," *SoftwareX*
**35** (2026) 102907,
[doi:10.1016/j.softx.2026.102907](https://doi.org/10.1016/j.softx.2026.102907).

```bibtex
@article{Fyhn2026SoftwareX,
  author  = {Fyhn, Eirik Holm and Fyhn, Hursanay},
  title   = {{turbulentSyntheticEddyInlet}: A self-correcting, divergence-free
             synthetic-eddy boundary condition for {OpenFOAM}},
  journal = {SoftwareX},
  volume  = {35},
  pages   = {102907},
  year    = {2026},
  doi     = {10.1016/j.softx.2026.102907},
}
```

Applications of the boundary condition are described in:

1. H. Fyhn, A. Gruber, H. T. Nygård, J. Dawson, and K.-J. Nogenmyr,
   "Numerical and Experimental Investigation of a Non-Premixed Flame of
   Partially Decomposed Ammonia at Atmospheric Pressure," *Journal of
   Engineering for Gas Turbines and Power* (accepted, 2026).

2. H. Fyhn, O. H. H. Meyer, Q. Wang, N. Worth, J. Koomen, T. Dammers, and
   A. Gruber, "Numerical and Experimental Investigation of a Laboratory-Scale
   Hydrogen-Fired *FlameSheet*™ Burner Operated at Atmospheric Pressure With
   Full Optical Access," *Journal of Engineering for Gas Turbines and Power*
   (accepted, 2026).
