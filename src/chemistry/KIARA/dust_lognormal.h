/* Dust processes averaged over the lognormal density distribution of the cold
 * phase of the subgrid ISM, the one the lognormal star formation uses (Wada &
 * Norman 2007). */
#ifndef SWIFT_KIARA_DUST_LOGNORMAL_H
#define SWIFT_KIARA_DUST_LOGNORMAL_H

#include "dust.h"

#include <math.h>

#if KIARA_DUST_N_BINS > 0

/*! Characteristic density of the lognormal, 10^-1.5 Msun/pc^3 (Wada & Norman
 * 2007, Table 1), as in the lognormal star formation (g/cm^3) */
#define KIARA_DUST_LOGNORMAL_RHO0_CGS                                     \
  (0.03162277660168379 * 1.98841e33 /                                    \
   (3.08567758149e18 * 3.08567758149e18 * 3.08567758149e18))

/*! Quadrature nodes of the lognormal between its lowest and critical
 * densities (plus one for the mass at each) */
#define KIARA_DUST_LOGNORMAL_NODES 32


/**
 * @brief Mass-weighted quadrature of the lognormal density distribution.
 *
 * The volume-weighted distribution of ln rho is a Gaussian centred on
 * ln rho0 with sigma^2 = 2 ln(rho_mean / rho0), so that its mean is rho_mean
 * (Wada & Norman 2007; the lognormal star formation of KIARA). Weighted by
 * mass, it is centred on ln rho0 + sigma^2. The mass above the critical
 * density rho_up, which forms stars, is put at rho_up, and the mass below
 * rho_low, which would be hotter than the warm phase in pressure balance, at
 * rho_low.
 *
 * @param mean_over_rho0 Mean (volume-weighted) density over rho0.
 * @param upper_over_rho0 Critical density over rho0, at least mean_over_rho0.
 * @param lower_over_rho0 Lowest density over rho0, at most mean_over_rho0.
 * @param ratio Output: density of each node over the mean density.
 * @param weight Output: mass fraction of each node (summing to 1).
 * @return The number of nodes.
 */
static inline int kiara_dust_lognormal_nodes(
    const double mean_over_rho0, const double upper_over_rho0,
    const double lower_over_rho0, double ratio[KIARA_DUST_LOGNORMAL_NODES + 2],
    double weight[KIARA_DUST_LOGNORMAL_NODES + 2]) {

  if (!(mean_over_rho0 > 1.001)) {
    ratio[0] = 1.;
    weight[0] = 1.;
    return 1;
  }
  const double sigma_squared = 2. * log(mean_over_rho0);
  const double sigma = sqrt(sigma_squared);
  const double x_up =
      (log(fmax(upper_over_rho0, mean_over_rho0)) - sigma_squared) / sigma;
  const double x_cut =
      (log(fmin(fmax(lower_over_rho0, 1.e-300), mean_over_rho0)) -
       sigma_squared) /
      sigma;
  const double x_low = fmin(fmax(x_cut, -6.), x_up);
  int n = 0;
  double total = 0.;
  /* The mass below the lowest density, at the lowest density */
  if (x_cut > -6.) {
    ratio[n] = exp(sigma_squared + sigma * x_low) / mean_over_rho0;
    weight[n] = 0.5 * erfc(-x_low / 1.41421356237309504880);
    total += weight[n];
    n++;
  }
  if (x_up > x_low) {
    const double dx = (x_up - x_low) / KIARA_DUST_LOGNORMAL_NODES;
    double sum = 0.;
    for (int k = 0; k < KIARA_DUST_LOGNORMAL_NODES; k++) {
      const double x = x_low + (k + 0.5) * dx;
      ratio[n] = exp(sigma_squared + sigma * x) / mean_over_rho0;
      weight[n] = exp(-0.5 * x * x);
      sum += weight[n];
      n++;
    }
    /* The mass between x_low and x_up, exactly */
    const double below = 0.5 * (erfc(-x_up / 1.41421356237309504880) - erfc(-x_low / 1.41421356237309504880));
    for (int k = n - KIARA_DUST_LOGNORMAL_NODES; k < n; k++)
      weight[k] *= below / sum;
    total += below;
  }
  /* The mass above the critical density, at the critical density */
  ratio[n] = fmax(upper_over_rho0, mean_over_rho0) / mean_over_rho0;
  weight[n] = 0.5 * erfc(x_up / 1.41421356237309504880);
  total += weight[n];
  n++;
  for (int k = 0; k < n; k++) weight[k] /= total;
  return n;
}

/**
 * @brief Factor on crackle's grain growth rate for the lognormal.
 *
 * crackle's growth rate per unit dust mass goes as rho T_gas^(1/2) (at fixed
 * dust temperature). Each density of the lognormal is in pressure balance
 * with the mean, T = T_mean rho_mean / rho, between T_min and the warm-phase
 * temperature T_warm (the lowest density of the lognormal).
 *
 * @return <rho T^(1/2)> over rho_mean T_mean^(1/2), weighted by mass.
 */
static inline double kiara_dust_lognormal_growth_factor(
    const double mean_over_rho0, const double upper_over_rho0,
    const double T_mean, const double T_min, const double T_warm) {

  if (!(mean_over_rho0 < upper_over_rho0) || !(T_mean > 0.)) return 1.;
  const double lower_over_rho0 =
      mean_over_rho0 * fmin(T_mean / T_warm, 1.);
  double ratio[KIARA_DUST_LOGNORMAL_NODES + 2];
  double weight[KIARA_DUST_LOGNORMAL_NODES + 2];
  const int n = kiara_dust_lognormal_nodes(mean_over_rho0, upper_over_rho0,
                                           lower_over_rho0, ratio, weight);
  double factor = 0.;
  for (int k = 0; k < n; k++) {
    const double T = fmin(fmax(T_mean / ratio[k], T_min), fmax(T_warm, T_mean));
    factor += weight[k] * ratio[k] * sqrt(T / T_mean);
  }
  return factor;
}

/*! Averaged collision operators on the table: kernel (cm^3/s, per unit of the
 * mean dust density) and kernel x product (grams per collision), per material
 * and pair i < j */
struct kiara_dust_lognormal_table {
  double log_mean_max;
  double log_T_min, log_T_max;
  double *kernel;       /* [density][temperature][material][i][j] */
  double *rate_product; /* [density][temperature][material][i][j][k] */
};

#endif /* KIARA_DUST_N_BINS > 0 */

#endif /* SWIFT_KIARA_DUST_LOGNORMAL_H */
