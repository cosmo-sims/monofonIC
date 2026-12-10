# References

This file lists the literature that the methods implemented in monofonIC build on, organised by
part of the code. It is background for users who want to know what the code does and for
developers who change it.

If a specific feature listed below is central to your work, please consider citing the
corresponding reference as well. Some modules ask for this explicitly (Panphasia, CLASS).

When you add a method to the code, add its reference here.

The column "Since" gives the release in which the feature first appeared; "initial" is the
first public release, v0.9b (August 2020).

## Lagrangian perturbation theory

Code: `src/ic_generator.cc`, `include/cosmology_calculator.hh`

| Aspect | Since | References |
| ------ | ----- | ---------- |
| Zel'dovich approximation (1LPT) | initial | Zel'dovich (1970), A&A 5, 84 |
| 2LPT | initial | Bouchet, Juszkiewicz, Colombi & Pellat (1992), ApJ 394, L5; Buchert & Ehlers (1993), MNRAS 264, 375 |
| 3LPT | initial | Buchert (1994), MNRAS 267, 811; Catelan (1995), MNRAS 276, 115; Bouchet, Colombi, Hivon & Juszkiewicz (1995), A&A 296, 575 |
| Recursion relations to all orders | initial | Rampf (2012), JCAP 12, 004, [doi](https://doi.org/10.1088/1475-7516/2012/12/004); Zheligovsky & Frisch (2014), J. Fluid Mech. 749, 404, [doi](https://doi.org/10.1017/jfm.2014.221); Matsubara (2015), Phys. Rev. D 92, 023534, [doi](https://doi.org/10.1103/PhysRevD.92.023534) |
| "Slaved" initial conditions, convergence of the LPT series | initial | Brenier et al. (2003), MNRAS 346, 501; Rampf, Villone & Frisch (2015), MNRAS 452, 1421, [doi](https://doi.org/10.1093/mnras/stv1365) |
| Transients from low-order ICs; 2LPT ICs for simulations | initial | Scoccimarro (1998), MNRAS 299, 1097; Crocce, Pueblas & Scoccimarro (2006), MNRAS 373, 369, [doi](https://doi.org/10.1111/j.1365-2966.2006.11040.x) |
| Growth factors of the second and third order terms in ΛCDM (the tests compare with the analytical approximations of Rampf et al.) | v1.0b | Rampf, Schobesberger & Hahn (2022), MNRAS 516, 2840, [doi](https://doi.org/10.1093/mnras/stac2406), [arXiv:2205.11347](https://arxiv.org/abs/2205.11347); for the exact time dependence in Eulerian perturbation theory see also Fasiello, Fujita & Vlah (2022), Phys. Rev. D 106, 123504, [doi](https://doi.org/10.1103/PhysRevD.106.123504), [arXiv:2205.10026](https://arxiv.org/abs/2205.10026) |
| 3LPT as implemented here | initial | Michaux, Hahn, Rampf & Angulo (2020), MNRAS 500, 663, [arXiv:2008.09588](https://arxiv.org/abs/2008.09588) |

## Dealiasing of the non-linear terms

Code: `include/convolution.hh`, tests in `tests/test_convolver.cc`

| Aspect | Since | References |
| ------ | ----- | ---------- |
| 3/2 rule (equivalently 2/3 rule) for products of two fields | initial | Orszag (1971), J. Atmos. Sci. 28, 1074 |
| Dealiasing by phase shifts; used for the outer axis of the triple product (two passes, the second shifted by half a cell) | v1.2b | Patterson & Orszag (1971), Phys. Fluids 14, 2538 |
| Dimension-by-dimension evaluation that never stores the fully padded field; products of three fields. The convolver is an explicitly padded variant of this recursive approach. | v1.2b | Bowman & Roberts (2011), SIAM J. Sci. Comput. 33, 386, [arXiv:1008.1366](https://arxiv.org/abs/1008.1366) |
| Two successive dealiased products of two fields are not a dealiased product of three fields | v1.2b | Roberts (2011), PhD thesis, University of Alberta |

## Particle loads and discreteness

Code: `include/particle_generator.hh`, `include/particle_plt.hh`, `include/glass_loader.hh`

| Aspect | Since | References |
| ------ | ----- | ---------- |
| Particle linear theory (PLT): evolution of perturbations of a particle lattice (`ENABLE_PLT`) | initial | Joyce et al. (2005), Phys. Rev. Lett. 95, 011304, [doi](https://doi.org/10.1103/PhysRevLett.95.011304); Marcos et al. (2006), Phys. Rev. D 73, 103507, [doi](https://doi.org/10.1103/PhysRevD.73.103507); Joyce & Marcos (2007), Phys. Rev. D 75, 063516, [doi](https://doi.org/10.1103/PhysRevD.75.063516); Marcos (2008), Phys. Rev. D 78, 043536 |
| PLT corrections applied to ICs | initial | Garrison et al. (2016), MNRAS 461, 4125; Michaux, Hahn, Rampf & Angulo (2020), MNRAS 500, 663, [arXiv:2008.09588](https://arxiv.org/abs/2008.09588) |
| sc, bcc and fcc lattices and their discreteness errors | initial | Joyce et al. (2005) and Marcos (2008), as above; Michaux et al. (2020), as above |
| Glass pre-initial conditions | initial | White (1996), in Schaeffer et al. (eds), *Cosmology and Large Scale Structure*, p. 349 |

## Baryons and CDM

Code: `src/ic_generator.cc` (`DoBaryons`, `DoBaryonVrel`)

| Aspect | Since | References |
| ------ | ----- | ---------- |
| Two-fluid LPT: growing-mode solution, compositional mode, relative velocity at first order | initial; `DoBaryonVrel` since v0.92b | Rampf, Uhlemann & Hahn (2021), MNRAS 503, 406, [doi](https://doi.org/10.1093/mnras/staa3605), [arXiv:2008.09123](https://arxiv.org/abs/2008.09123); Hahn, Rampf & Uhlemann (2021), MNRAS 503, 426, [arXiv:2008.09124](https://arxiv.org/abs/2008.09124) |
| Sum and difference variables for the two fluids | initial | Schmidt (2016), Phys. Rev. D 94, 063508, [doi](https://doi.org/10.1103/PhysRevD.94.063508) |
| Baryon ICs through perturbed particle masses | initial | Hahn et al. (2021), as above |
| Earlier first-order two-fluid ICs | – | Yoshida, Sugiyama & Hernquist (2003), MNRAS 344, 481, [doi](https://doi.org/10.1046/j.1365-8711.2003.06829.x); Hahn & Abel (2011), MNRAS 415, 2101; Valkenburg & Villaescusa-Navarro (2017), MNRAS 467, 4401, [doi](https://doi.org/10.1093/mnras/stx376); Bird et al. (2020), JCAP 06, 002, [doi](https://doi.org/10.1088/1475-7516/2020/06/002) |

## Propagator perturbation theory (PPT)

Code: `src/ic_generator.cc` (Eulerian output: `generic_out_eulerian`, grafic2 baryon fields)

| Aspect | Since | References |
| ------ | ----- | ---------- |
| PPT / semiclassical propagator for the single fluid | initial | Uhlemann, Rampf, Gosenca & Hahn (2019), Phys. Rev. D 99, 083524, [doi](https://doi.org/10.1103/PhysRevD.99.083524) |
| Extension to two fluids | initial | Rampf, Uhlemann & Hahn (2021), MNRAS 503, 406, [doi](https://doi.org/10.1093/mnras/staa3605), [arXiv:2008.09123](https://arxiv.org/abs/2008.09123) |
| Use for Eulerian baryon ICs | initial | Hahn, Rampf & Uhlemann (2021), MNRAS 503, 426, [arXiv:2008.09124](https://arxiv.org/abs/2008.09124) |

## Transfer functions, normalisation and back-scaling

Code: `src/plugins/transfer_*.cc`, `include/cosmology_calculator.hh`, `src/cosmology_parameters.cc`

| Aspect | Since | References |
| ------ | ----- | ---------- |
| CLASS (`transfer = CLASS`) | initial | Blas, Lesgourgues & Tram (2011), JCAP 07, 034, [doi](https://doi.org/10.1088/1475-7516/2011/07/034) |
| CAMB (`transfer = CAMB_file`) | initial | Lewis, Challinor & Lasenby (2000), ApJ 538, 473, [doi](https://doi.org/10.1086/309179) |
| Fitting formula (`transfer = eisenstein`) | initial | Eisenstein & Hu (1998), ApJ 496, 605, [arXiv:astro-ph/9709112](https://arxiv.org/abs/astro-ph/9709112) |
| Warm dark matter cut-off (`eisenstein_wdm`) | initial | Bode, Ostriker & Turok (2001), ApJ 556, 93; Viel et al. (2005), Phys. Rev. D 71, 063534 |
| Cut-off for a bino-like WIMP (`eisenstein_cdmbino`) | initial | Green, Hofmann & Schwarz (2004), MNRAS 353, L23 |
| Pre-defined parameter sets (`ParameterSet = Planck2018...`) | v0.92b | Planck Collaboration (2020), A&A 641, A6, [doi](https://doi.org/10.1051/0004-6361/201833910) |
| Back-scaling of the linear spectrum from the target redshift, treatment of radiation | initial | Michaux, Hahn, Rampf & Angulo (2020), MNRAS 500, 663, [arXiv:2008.09588](https://arxiv.org/abs/2008.09588) (Sec. 2.2); Fidler et al. (2017), JCAP 12, 022; Zennaro et al. (2017), MNRAS 466, 3244, [doi](https://doi.org/10.1093/mnras/stw3340) |

## Random fields

Code: `src/plugins/random_*.cc`, `src/ic_generator.cc`

| Aspect | Since | References |
| ------ | ----- | ---------- |
| N-GenIC compatible generator (`generator = NGENIC`) | initial | [N-GenIC](https://www.h-its.org/2014/11/05/ngenic-code/) by V. Springel; Springel (2005), MNRAS 364, 1105, [doi](https://doi.org/10.1111/j.1365-2966.2005.09655.x); [2LPTic](https://cosmo.nyu.edu/roman/2LPT/), Crocce, Pueblas & Scoccimarro (2006), as above |
| Panphasia (`generator = PANPHASIA`) | initial | Jenkins (2013), MNRAS 434, 2094, [doi](https://doi.org/10.1093/mnras/stt1154), [arXiv:1306.5968](https://arxiv.org/abs/1306.5968); Jenkins & Booth (2013), [arXiv:1306.5771](https://arxiv.org/abs/1306.5771) |
| High-order Panphasia (`Panph6` descriptors): polynomials completed to sixth order, ThreeFry4x64 random number generator (`external/panphasia_ho`) | v1.0b | Schaye et al. (2023), MNRAS 526, 4978, Appendix B, [doi](https://doi.org/10.1093/mnras/stad2419), [arXiv:2306.04024](https://arxiv.org/abs/2306.04024); Salmon, Moraes, Dror & Shaw (2011), Proc. SC11, [doi](https://doi.org/10.1145/2063384.2063405) |
| MUSIC1 multi-scale generator (`generator = MUSIC1`) | initial | Hahn & Abel (2011), MNRAS 415, 2101, [doi](https://doi.org/10.1111/j.1365-2966.2011.18820.x) |
| Hash of seed and level for the MUSIC1 cube seeds (`seed_hash = yes`): SplitMix64 finaliser | unreleased | Steele, Lea & Flood (2014), Proc. OOPSLA 2014, 453, [doi](https://doi.org/10.1145/2660193.2660195) |
| Fixed mode amplitudes (`DoFixing`) | initial | Angulo & Pontzen (2016), MNRAS 462, L1, [arXiv:1603.05253](https://arxiv.org/abs/1603.05253) |
| Paired simulations with inverted phases (`DoInversion`) | initial | Pontzen et al. (2016), Phys. Rev. D 93, 103519; Angulo & Pontzen (2016), as above |
| Removal of corner modes, \|k\| above the one-dimensional Nyquist wave number (`DoRemoveCornerModes`) | v1.0b | Falck, McCullagh, Neyrinck, Wang & Szalay (2017), ApJ 837, 181, [doi](https://doi.org/10.3847/1538-4357/aa60c7), [arXiv:1610.04862](https://arxiv.org/abs/1610.04862) |

## Special initial conditions

Code: `src/ic_generator.cc`

| Aspect | Since | References |
| ------ | ----- | ---------- |
| Primordial non-Gaussianity of the local type (`fnl`, `gnl`) | v1.0b | Komatsu & Spergel (2001), Phys. Rev. D 63, 063002; cubic term (`gnl`): Okamoto & Hu (2002), Phys. Rev. D 66, 063008, [doi](https://doi.org/10.1103/PhysRevD.66.063008) |
| Anisotropic ICs with a large-scale tidal field (`LSS_aniso_lx`, `_ly`, `_lz`) | initial | Schmidt, White, Schmidt & Stücker (2018), MNRAS 479, 162, [doi](https://doi.org/10.1093/mnras/sty1430), [arXiv:1803.03274](https://arxiv.org/abs/1803.03274); Stücker et al. (2021), MNRAS 503, 1473, [doi](https://doi.org/10.1093/mnras/stab473), [arXiv:2003.06427](https://arxiv.org/abs/2003.06427) |

## Simulation codes and file formats

Code: `src/plugins/output_*.cc`

| Format | Since | References |
| ------ | ----- | ---------- |
| `gadget_hdf5` | initial | Springel (2005), MNRAS 364, 1105, [doi](https://doi.org/10.1111/j.1365-2966.2005.09655.x); Gadget-4: Springel, Pakmor, Zier & Reinecke (2021), MNRAS 506, 2871, [doi](https://doi.org/10.1093/mnras/stab1855), [arXiv:2010.03567](https://arxiv.org/abs/2010.03567) |
| `AREPO` | v1.0b | Springel (2010), MNRAS 401, 791, [doi](https://doi.org/10.1111/j.1365-2966.2009.15715.x); Weinberger, Springel & Pakmor (2020), ApJS 248, 32, [doi](https://doi.org/10.3847/1538-4365/ab908c) |
| `SWIFT` | v0.92b | Schaller et al. (2024), MNRAS 530, 2378, [doi](https://doi.org/10.1093/mnras/stae922), [arXiv:2305.13380](https://arxiv.org/abs/2305.13380) |
| `SWIFT`: single file written with parallel HDF5, particles sorted into top-level cells with `/Cells` metadata for reading subregions, provenance in `ICs_parameters` | v1.2b | Schaller et al. (2024), as above; swiftsimio: Borrow & Borrisov (2020), JOSS 5, 2430, [doi](https://doi.org/10.21105/joss.02430) |
| `grafic2` (RAMSES) | initial | Bertschinger (2001), ApJS 137, 1, [doi](https://doi.org/10.1086/322526); Teyssier (2002), A&A 385, 337, [doi](https://doi.org/10.1051/0004-6361:20011817) |
| `pkdgrav3_hdf5` | v1.1b | Potter, Stadel & Teyssier (2017), Comput. Astrophys. Cosmol. 4, 2 |
| `genericio` (HACC) | initial | Habib et al. (2016), New Astron. 42, 49 |

## Libraries

| Library | Since | References |
| ------- | ----- | ---------- |
| FFTW3 | initial | Frigo & Johnson (2005), Proc. IEEE 93, 216 |
| GSL | initial | Galassi et al., *GNU Scientific Library Reference Manual*, https://www.gnu.org/software/gsl/ |
| HDF5 | initial | The HDF Group, https://www.hdfgroup.org/solutions/hdf5/ |
