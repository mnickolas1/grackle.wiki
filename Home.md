# Changes from upstream GRACKLE

This fork tracks [GRACKLE](https://github.com/grackle-project/grackle) and adds what
[Arepo_SOLAS](https://github.com/mnickolas1/arepo_solas) needs from the chemistry and cooling
solver. Everything else — the networks, the rate tables, the build system, the API — is upstream's.

## New parameter

| Parameter | Default | Effect |
|---|---|---|
| `ExplicitHydrogenFraction` | 0 | 0: the scalar `HydrogenFractionByMass` and `DeuteriumToHydrogenRatio` are used for every cell, as upstream. 1: both are read per cell from the fields below |

It requires `primordial_chemistry > 0`: the tabulated equilibrium mode interpolates tables
generated for one fixed hydrogen mass fraction, so a varying value is meaningless there. The scalar
parameters are still normalised at initialisation, so a code reading them back gets a sensible
fallback. `hydrogen_fraction_err_check()` in `utils.c` fails the call with a message if the flag is
set and the fields are absent.

## New and renamed fields

In `grackle_field_data`, and mirrored in the Fortran interface definition:

| Field | Note |
|---|---|
| `hydrogen_fraction` | per-cell hydrogen mass fraction, read when `ExplicitHydrogenFraction = 1` |
| `deuterium_ratio` | per-cell D/H, required as well when `primordial_chemistry > 2` |
| `RT_HI_heating_rate` | was `RT_heating_rate` |
| `RT_H2_heating_rate`, `RT_HeI_heating_rate`, `RT_HeII_heating_rate` | new, one per ionising species |
| `RT_H2_ionization_rate` | new: H2 + γ → H2+ + e− |

The Fortran definition also gains `H2_custom_shielding_factor`, which exists in the C struct
upstream but was missing from its Fortran mirror — without it the two layouts disagree.

## Energy equation

**Photoheating from the RT fields.** Upstream adds `photogamma * HI` only. This fork adds one term
per species, each divided by the mass per particle:

```
edot += ipiht * [ photogammaHI  * HI
                + photogammaH2I * H2I  / 2     (ispecies > 1)
                + photogammaHeI * HeI  / 4
                + photogammaHeII* HeII / 4 ] / coolunit / dom
```

The three extra terms are skipped when `irt_honly = 1`, so hydrogen-only callers behave as before.

**H2 photodissociation heating.** Each dissociation releases ~0.4 eV to the H atoms, and the
non-dissociative pumping cascade adds ~2 eV per event times `n/(n + n_crit)`, the critical-density
factor from the Omukai (2000) fit that GRACKLE already uses for H2 formation heating:

```
edot += chunit * (0.4 + 11.33 * h2heatfac) * k31shield * H2I
```

The 11.33 is `2 eV * (1 - f_diss) / f_diss` for `f_diss = 0.15`. **That value has to match
`F_DISS` in `arepo_solas/src/stars/star_radiation.h`**, because the RT module multiplies the rate
it passes in by `f_diss` before handing it over.

**He I photoheating.** The UV-background term now carries the factor 0.25 that converts the He I
mass density to a number density; upstream omits it.

## Self-shielding

Self-shielding is restructured so that it applies to the UV background alone. The dissociation rate
delivered through `RT_H2_dissociation_rate` is already shielded by the ray tracer, against the true
H2 column accumulated along each ray, and is added afterwards rather than attenuated a second time.

## Build

`src/example` and its targets are removed from the build. Some Fortran lines were shortened to stay
inside the fixed-form column limit.