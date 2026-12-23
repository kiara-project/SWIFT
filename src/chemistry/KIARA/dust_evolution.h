/* Physical radius transport on arbitrary KIARA dust grids. */
#ifndef SWIFT_KIARA_DUST_EVOLUTION_H
#define SWIFT_KIARA_DUST_EVOLUTION_H

#include "dust_grid.h"

#if KIARA_DUST_N_BINS > 0

/** Remap a' = scale*a + shift, with optional fixed-number mass evolution
 * proportional to a'^3. */
static inline double kiara_dust_radius_remap(
    const double radius[KIARA_DUST_N_BINS],
    const double input[KIARA_DUST_N_BINS], const double shift,
    const double scale, const int evolve_mass,
    double output[KIARA_DUST_N_BINS]) {
  if (!isfinite(shift) || !isfinite(scale) || scale < 0.) return NAN;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) output[i] = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) {
    if (!isfinite(input[i]) || input[i] < 0.) return NAN;
    if (input[i] == 0.) continue;
    const double evolved_radius = fmax(0., scale * radius[i] + shift);
    if (!isfinite(evolved_radius)) return NAN;
    if (evolve_mass && evolved_radius == 0.) continue;
    const double ratio = evolved_radius / radius[i];
    const double mass =
        evolve_mass ? input[i] * ratio * ratio * ratio : input[i];
    if (!isfinite(mass)) return NAN;
    /* Only physical erosion to zero destroys mass; positive unresolved grains
     * stay in endpoint bins. */
    kiara_dust_grid_deposit(radius, fmax(evolved_radius, radius[0]), mass,
                            output);
  }
  double sum = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) sum += output[i];
  return sum;
}

/**
 * @brief Grain surface area per dust mass of a material-by-size distribution,
 * relative to grains of radius a_ref: a_ref * sum(m / a) / sum(m).
 *
 * Every bin is taken to hold grains of its representative radius, whose area
 * per mass is proportional to 1 / a. Returns 1 for an empty distribution.
 *
 * @param radius The bin radii.
 * @param distribution The masses (or mass fractions) in each material and
 * bin.
 * @param a_ref The reference radius (same units as radius).
 */
static inline double kiara_dust_area_factor(
    const double radius[KIARA_DUST_N_BINS],
    const double distribution[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS],
    const double a_ref) {
  double mass = 0., moment = 0.;
  for (int material = 0; material < KIARA_DUST_N_MATERIALS; ++material)
    for (int i = 0; i < KIARA_DUST_N_BINS; ++i) {
      mass += distribution[material][i];
      moment += distribution[material][i] / radius[i];
    }
  return (mass > 0. && moment > 0.) ? a_ref * moment / mass : 1.;
}

/**
 * @brief Shock destruction with the size-dependent efficiency of Hirashita &
 * Aoyama (2019, Eq. 10), eps(a) = 1 - exp(-0.1 * 0.1 micron / a): small grains
 * lose most of their mass, large grains little.
 *
 * As in their model the shocks sputter the grains, so each grain keeps its
 * number and shrinks. The grains of bin i lose the mass fraction
 * min(k eps(a_i), 1), with k chosen (by bisection) so that the whole
 * distribution loses the fraction f_lost of its mass, as the size-independent
 * treatment does; only which grains lose it changes. At k = 1/eps(a_max) every
 * bin is destroyed, so any f_lost in [0, 1] can be met.
 *
 * @param radius The bin radii (micron).
 * @param input The mass in each bin.
 * @param f_lost The fraction of the mass to destroy, in [0, 1].
 * @param output (return) The mass in each bin afterwards.
 * @return The mass left, or NAN for invalid input.
 */
static inline double kiara_dust_shock_destruction_ha19(
    const double radius[KIARA_DUST_N_BINS],
    const double input[KIARA_DUST_N_BINS], const double f_lost,
    double output[KIARA_DUST_N_BINS]) {

  if (!(f_lost >= 0.) || f_lost > 1.) return NAN;
  double eps[KIARA_DUST_N_BINS], total = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) {
    output[i] = 0.;
    if (!isfinite(input[i]) || input[i] < 0.) return NAN;
    eps[i] = -expm1(-0.01 / radius[i]); /* radius in micron */
    total += input[i];
  }
  if (total == 0. || f_lost == 0.) {
    for (int i = 0; i < KIARA_DUST_N_BINS; ++i) output[i] = input[i];
    return total;
  }

  /* k: the loss of the whole distribution increases with k */
  double k_lo = 0., k_hi = 1. / eps[KIARA_DUST_N_BINS - 1];
  for (int iter = 0; iter < 60; ++iter) {
    const double k = 0.5 * (k_lo + k_hi);
    double lost = 0.;
    for (int i = 0; i < KIARA_DUST_N_BINS; ++i)
      lost += fmin(k * eps[i], 1.) * input[i];
    if (lost > f_lost * total)
      k_hi = k;
    else
      k_lo = k;
  }
  const double k = 0.5 * (k_lo + k_hi);

  /* Shrink each bin's grains by its own factor, keeping their number */
  double one[KIARA_DUST_N_BINS], out[KIARA_DUST_N_BINS];
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) {
    if (input[i] == 0.) continue;
    const double scale = cbrt(fmax(1. - k * eps[i], 0.));
    for (int j = 0; j < KIARA_DUST_N_BINS; ++j) one[j] = 0.;
    one[i] = input[i];
    if (!isfinite(kiara_dust_radius_remap(radius, one, 0., scale, 1, out)))
      return NAN;
    for (int j = 0; j < KIARA_DUST_N_BINS; ++j) output[j] += out[j];
  }
  double sum = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) sum += output[i];
  return sum;
}

/**
 * @brief The common radius increase da >= 0 of all grains that adds the mass
 * dm to a size distribution: sum_i m_i ((1 + da / a_i)^3 - 1) = dm.
 *
 * Accretion growth in Li et al. (2021) has da/dt independent of the radius,
 * so all grains grow by the same da over a step. The left-hand side is convex
 * and increasing in da, so Newton's method from the linear estimate
 * converges.
 *
 * @param radius The bin radii.
 * @param mass The mass in each bin.
 * @param dm The mass to add (>= 0).
 * @return da (in the units of radius), 0 if there is nothing to grow.
 */
static inline double kiara_dust_growth_shift(
    const double radius[KIARA_DUST_N_BINS],
    const double mass[KIARA_DUST_N_BINS], const double dm) {
  double moment = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) moment += mass[i] / radius[i];
  if (!(dm > 0.) || !(moment > 0.)) return 0.;
  double da = dm / (3. * moment);
  for (int iter = 0; iter < 100; ++iter) {
    double f = -dm, df = 0.;
    for (int i = 0; i < KIARA_DUST_N_BINS; ++i) {
      const double x = 1. + da / radius[i];
      f += mass[i] * (x * x * x - 1.);
      df += 3. * mass[i] * x * x / radius[i];
    }
    const double step = f / df;
    da -= step;
    if (da < 0.) da = 0.;
    if (fabs(step) <= 1.e-12 * da) break;
  }
  return da;
}

/**
 * @brief The aromatic share of the carbonaceous dust after a step.
 *
 * Carbon dust condensed by AGB stars and carbon accreted in the ISM is
 * aliphatic/amorphous, without the 2175 A bump; UV photons convert it into
 * aromatic carbon, the bump carrier (e.g. Jones et al. 2013; Hirashita &
 * Murga 2020): df/dt = (1 - f) G0 / tau. In the ISM, aromatic carbon can
 * also revert at the rate G* / tau (e.g. hydrogenation and aliphatic mantles
 * in the dense ISM, Jones et al. 2013), so that f relaxes towards
 * G0 / (G0 + G*). Destruction removes aromatic and other carbon alike, so it
 * leaves f unchanged, while new carbon dilutes it.
 *
 * @param f The aromatic share of the carbon dust before the step.
 * @param carbon_kept The old carbon dust that survived the step's destruction.
 * @param carbon_new The carbon dust after the step, including new carbon (same
 * units as carbon_kept).
 * @param uv_exposure G0 dt / tau over the step.
 * @param reversion_exposure G* dt / tau over the step (0 for none).
 * @return The aromatic share after the step, in [0, 1].
 */
static inline double kiara_dust_aromatic_update(
    const double f, const double carbon_kept, const double carbon_new,
    const double uv_exposure, const double reversion_exposure) {
  double share = fmin(fmax(f, 0.), 1.);
  if (!(carbon_new > 0.)) return share;
  /* New (non-aromatic) carbon dilutes the aromatic share */
  if (carbon_kept < carbon_new) share *= fmax(carbon_kept, 0.) / carbon_new;
  /* UV aromatisation, and reversion, relax f towards its equilibrium */
  const double uv = fmax(uv_exposure, 0.);
  const double reversion = fmax(reversion_exposure, 0.);
  const double total = uv + reversion;
  if (total > 0.) {
    const double equilibrium = uv / total;
    share = equilibrium + (share - equilibrium) * exp(-total);
  }
  return fmin(fmax(share, 0.), 1.);
}

#endif /* KIARA_DUST_N_BINS > 0 */

#endif
