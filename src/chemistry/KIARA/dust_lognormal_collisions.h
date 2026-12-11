/* Grain collisions averaged over the lognormal density distribution of the
 * cold phase of the subgrid ISM (dust_lognormal.h) and over the relative
 * speeds of the grains, tabulated at start-up. */
#ifndef SWIFT_KIARA_DUST_LOGNORMAL_COLLISIONS_H
#define SWIFT_KIARA_DUST_LOGNORMAL_COLLISIONS_H

#include "dust_coagulation.h"
#include "dust_lognormal.h"
#include "dust_shattering.h"

#include <math.h>
#include <stdlib.h>

#if KIARA_DUST_N_BINS > 0

/*! Quadrature nodes of the relative speed of two grains */
#define KIARA_DUST_SPEED_NODES 32

/*! Table of the averaged collision operators: mean densities (ln of rho/rho0,
 * from 0 to the critical density) and temperatures (ln T, from T_min to the
 * warm-phase temperature) of the cold phase */
#define KIARA_DUST_LOGNORMAL_TABLE_DENSITIES 28
#define KIARA_DUST_LOGNORMAL_TABLE_TEMPERATURES 24

static inline size_t kiara_dust_lognormal_cell(const int density,
                                               const int temperature,
                                               const int material) {
  return ((size_t)density * KIARA_DUST_LOGNORMAL_TABLE_TEMPERATURES +
          temperature) *
             KIARA_DUST_N_MATERIALS +
         material;
}

/**
 * @brief Collision operator of one material averaged over the lognormal and
 * over the relative speeds of the grains.
 *
 * At each density the grain velocity dispersions are those of Hirashita &
 * Aoyama (2019, Eq. 18) at the density and pressure-balance temperature. As in
 * the Gaussian bin velocities of the cold phase, the relative speed of grains
 * in bins i and j has a Maxwellian distribution, with per-component variance
 * (sigma_i^2 + sigma_j^2) / 3; like there, grains in the same bin do not
 * collide. Pairs slower than the coagulation threshold stick and pairs faster
 * than 2 km/s shatter. The kernel is per unit of the dust density at the mean
 * density: each density contributes its mass fraction times rho / rho_mean.
 *
 * @param kernel Output: averaged kernel (cm^3/s), [i][j] for i < j.
 * @param rate_product Output: averaged kernel x product (g cm^3/s).
 */
static inline void kiara_dust_lognormal_operator(
    const struct kiara_dust_collision_grid *grid, const double grain_density,
    const enum kiara_dust_material material, const int sticking_threshold,
    const double mean_over_rho0, const double upper_over_rho0,
    const double rho0_cgs, const double T_mean, const double T_min,
    const double T_warm, const double mach,
    double kernel[KIARA_DUST_N_BINS][KIARA_DUST_N_BINS],
    double rate_product[KIARA_DUST_N_BINS][KIARA_DUST_N_BINS]
                       [KIARA_DUST_N_BINS]) {

  const double pi = 3.14159265358979323846;
  /* Hydrogen mass fraction for the number density of the grain velocities
   * (they go as n_H^(-1/4)) */
  const double hydrogen_number_per_gram = 0.752 / 1.6735575e-24;
  for (int i = 0; i < KIARA_DUST_N_BINS; i++)
    for (int j = 0; j < KIARA_DUST_N_BINS; j++) {
      kernel[i][j] = 0.;
      for (int k = 0; k < KIARA_DUST_N_BINS; k++) rate_product[i][j][k] = 0.;
    }

  double ratio[KIARA_DUST_LOGNORMAL_NODES + 2];
  double weight[KIARA_DUST_LOGNORMAL_NODES + 2];
  const int n_density = kiara_dust_lognormal_nodes(
      mean_over_rho0, upper_over_rho0,
      mean_over_rho0 * fmin(T_mean / T_warm, 1.), ratio, weight);

  /* Midpoint nodes of the Maxwellian in u = speed / scale */
  const double u_max = 7.;
  const double du = u_max / KIARA_DUST_SPEED_NODES;
  double u_node[KIARA_DUST_SPEED_NODES], u_weight[KIARA_DUST_SPEED_NODES];
  double u_sum = 0.;
  for (int q = 0; q < KIARA_DUST_SPEED_NODES; q++) {
    u_node[q] = (q + 0.5) * du;
    u_weight[q] = u_node[q] * u_node[q] * exp(-0.5 * u_node[q] * u_node[q]);
    u_sum += u_weight[q];
  }
  for (int q = 0; q < KIARA_DUST_SPEED_NODES; q++) u_weight[q] /= u_sum;

  double fragments[KIARA_DUST_N_BINS];
  for (int d = 0; d < n_density; d++) {
    const double rho = rho0_cgs * mean_over_rho0 * ratio[d];
    const double n_H = hydrogen_number_per_gram * rho;
    const double T =
        fmin(fmax(T_mean / ratio[d], T_min), fmax(T_warm, T_mean));
    double sigma[KIARA_DUST_N_BINS];
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      sigma[i] = kiara_dust_collision_velocity_ha19(grid->radius[i], n_H, T,
                                                    mach, grain_density);
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) {
      for (int j = i + 1; j < KIARA_DUST_N_BINS; j++) {
        const double scale =
            sqrt((sigma[i] * sigma[i] + sigma[j] * sigma[j]) / 3.);
        const double threshold =
            sticking_threshold
                ? kiara_dust_coagulation_threshold(grid->radius[i],
                                                   grid->radius[j],
                                                   grain_density, material)
                : 2.e5;
        const double radius_sum = grid->radius[i] + grid->radius[j];
        const double area = pi * radius_sum * radius_sum;
        double coagulation_rate = 0.;
        for (int q = 0; q < KIARA_DUST_SPEED_NODES; q++) {
          const double speed = scale * u_node[q];
          const double rate =
              weight[d] * ratio[d] * u_weight[q] * area * speed;
          if (speed < threshold) {
            coagulation_rate += rate;
          } else if (speed > 2.e5) {
            for (int k = 0; k < KIARA_DUST_N_BINS; k++) fragments[k] = 0.;
            kiara_dust_shattering_products(grid, i, j, speed, grain_density,
                                           material, fragments);
            for (int k = 0; k < KIARA_DUST_N_BINS; k++)
              rate_product[i][j][k] += rate * fragments[k];
          } else {
            continue; /* bounce */
          }
          kernel[i][j] += rate;
        }
        if (coagulation_rate > 0.) {
          const double product_mass = grid->mass[i] + grid->mass[j];
          kiara_dust_collision_deposit(grid, product_mass,
                                       coagulation_rate * product_mass,
                                       rate_product[i][j]);
        }
      }
    }
  }
}

/**
 * @brief Tabulate the averaged collision operators of both materials over the
 * mean density and temperature of the cold phase. Allocates the table.
 */
static inline void kiara_dust_lognormal_table_build(
    struct kiara_dust_lognormal_table *table,
    const struct kiara_dust_collision_grid *grid, const double grain_density,
    const int sticking_threshold, const double upper_over_rho0,
    const double rho0_cgs, const double T_min, const double T_warm,
    const double mach) {

  const int n_rho = KIARA_DUST_LOGNORMAL_TABLE_DENSITIES;
  const int n_T = KIARA_DUST_LOGNORMAL_TABLE_TEMPERATURES;
  const size_t pairs = KIARA_DUST_N_BINS * KIARA_DUST_N_BINS;
  const size_t cells = (size_t)n_rho * n_T * KIARA_DUST_N_MATERIALS;
  table->log_mean_max = log(upper_over_rho0);
  table->log_T_min = log(fmax(T_min, 1.));
  table->log_T_max = log(fmax(T_warm, 2. * exp(table->log_T_min)));
  table->kernel = (double *)malloc(cells * pairs * sizeof(double));
  table->rate_product =
      (double *)malloc(cells * pairs * KIARA_DUST_N_BINS * sizeof(double));
  kiara_dust_assert(table->kernel != NULL && table->rate_product != NULL);

  for (int d = 0; d < n_rho; d++) {
    const double mean_over_rho0 =
        exp(table->log_mean_max * d / (n_rho - 1));
    for (int t = 0; t < n_T; t++) {
      const double T_mean = exp(table->log_T_min + (table->log_T_max -
                                                     table->log_T_min) *
                                                        t / (n_T - 1));
      for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++) {
        const size_t cell = kiara_dust_lognormal_cell(d, t, m);
        kiara_dust_lognormal_operator(
            grid, grain_density, (enum kiara_dust_material)m,
            sticking_threshold, mean_over_rho0, upper_over_rho0, rho0_cgs,
            T_mean, T_min, T_warm, mach,
            (double(*)[KIARA_DUST_N_BINS])(table->kernel + cell * pairs),
            (double(*)[KIARA_DUST_N_BINS][KIARA_DUST_N_BINS])(
                table->rate_product + cell * pairs * KIARA_DUST_N_BINS));
      }
    }
  }
}

static inline void kiara_dust_lognormal_table_free(
    struct kiara_dust_lognormal_table *table) {
  free(table->kernel);
  free(table->rate_product);
  table->kernel = NULL;
  table->rate_product = NULL;
}

/**
 * @brief The averaged collision operator of one material at a mean density
 * and temperature of the cold phase, interpolated bilinearly in the table
 * (ln rho_mean, ln T_mean; clamped at its edges). The interpolated products
 * keep m_i + m_j per collision.
 */
static inline void kiara_dust_lognormal_table_operator(
    const struct kiara_dust_lognormal_table *table,
    const enum kiara_dust_material material, const double mean_over_rho0,
    const double T_mean, struct kiara_dust_collision_operator *op) {

  const int n_rho = KIARA_DUST_LOGNORMAL_TABLE_DENSITIES;
  const int n_T = KIARA_DUST_LOGNORMAL_TABLE_TEMPERATURES;
  const size_t pairs = KIARA_DUST_N_BINS * KIARA_DUST_N_BINS;
  const double x =
      fmin(fmax(log(fmax(mean_over_rho0, 1.)) / table->log_mean_max, 0.), 1.) *
      (n_rho - 1);
  const double y =
      fmin(fmax((log(fmax(T_mean, 1.e-30)) - table->log_T_min) /
                    (table->log_T_max - table->log_T_min),
                0.),
           1.) *
      (n_T - 1);
  const int d0 = (int)fmin(floor(x), n_rho - 2);
  const int t0 = (int)fmin(floor(y), n_T - 2);
  const double fx = x - d0, fy = y - t0;
  const double corner_weight[4] = {(1. - fx) * (1. - fy), fx * (1. - fy),
                                   (1. - fx) * fy, fx * fy};
  const size_t corner[4] = {kiara_dust_lognormal_cell(d0, t0, material),
                            kiara_dust_lognormal_cell(d0 + 1, t0, material),
                            kiara_dust_lognormal_cell(d0, t0 + 1, material),
                            kiara_dust_lognormal_cell(d0 + 1, t0 + 1, material)};
  for (int i = 0; i < KIARA_DUST_N_BINS; i++)
    for (int j = i; j < KIARA_DUST_N_BINS; j++) {
      double kernel = 0.;
      double product[KIARA_DUST_N_BINS] = {0.};
      if (j > i)
        for (int c = 0; c < 4; c++) {
          const size_t base = corner[c] * pairs + i * KIARA_DUST_N_BINS + j;
          kernel += corner_weight[c] * table->kernel[base];
          for (int k = 0; k < KIARA_DUST_N_BINS; k++)
            product[k] += corner_weight[c] *
                          table->rate_product[base * KIARA_DUST_N_BINS + k];
        }
      op->kernel[i][j] = kernel;
      for (int k = 0; k < KIARA_DUST_N_BINS; k++)
        op->product[i][j][k] = kernel > 0. ? product[k] / kernel : 0.;
    }
}

#endif /* KIARA_DUST_N_BINS > 0 */

#endif /* SWIFT_KIARA_DUST_LOGNORMAL_COLLISIONS_H */
