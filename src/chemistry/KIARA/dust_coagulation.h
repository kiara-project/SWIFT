/*******************************************************************************
 * Li et al. (2021) grain coagulation on KIARA's existing size grid.
 ******************************************************************************/
#ifndef SWIFT_KIARA_DUST_COAGULATION_H
#define SWIFT_KIARA_DUST_COAGULATION_H

#include "dust_collisions.h"

#if KIARA_DUST_N_BINS > 0

/**
 * @brief Build the coagulation operator for one material and fixed velocities.
 *
 * The caller supplies Li's Gaussian-drawn bin velocities, in cm/s. Following
 * Li, grains within one bin share a velocity, so same-bin collisions have zero
 * rate. Grains stick whenever they are slower than the 2 km/s shattering
 * threshold, as Hirashita & Aoyama (2019) assume for coagulation in dense
 * clouds (the Hirashita & Yan 2009 sticking threshold that Li et al. adopt,
 * 0.003-0.03 km/s, is far below the grain velocities of the cold phase, so
 * that almost no grains would coagulate).
 * Representative-radius cross-sections and conservative interpolation of the
 * product mass adapt Li's equations 16, 18 and 21 to the configured mass
 * pivots.
 */
static inline void kiara_dust_coagulation_operator_init(
    struct kiara_dust_collision_operator *op,
    const struct kiara_dust_collision_grid *grid, const double grain_density,
    const enum kiara_dust_material material,
    const double velocity[KIARA_DUST_N_BINS][3]) {

  const double pi = 3.14159265358979323846;
  for (int i = 0; i < KIARA_DUST_N_BINS; ++i) {
    for (int j = i; j < KIARA_DUST_N_BINS; ++j) {
      op->kernel[i][j] = 0.;
      for (int k = 0; k < KIARA_DUST_N_BINS; ++k) op->product[i][j][k] = 0.;
      if (i == j) continue;
      double speed_squared = 0.;
      for (int axis = 0; axis < 3; ++axis) {
        const double dv = velocity[i][axis] - velocity[j][axis];
        speed_squared += dv * dv;
      }
      const double speed = sqrt(speed_squared);
      /* Below the shattering threshold, cm/s */
      if (speed == 0. || speed >= 2.e5) continue;
      const double radius_sum = grid->radius[i] + grid->radius[j];
      op->kernel[i][j] = pi * radius_sum * radius_sum * speed;
      const double product_mass = grid->mass[i] + grid->mass[j];
      /* Li Eq. 21: merge masses, interpolating onto the configured pivots. */
      kiara_dust_collision_deposit(grid, product_mass, product_mass,
                                   op->product[i][j]);
    }
  }
}

#endif /* KIARA_DUST_N_BINS > 0 */

#endif /* SWIFT_KIARA_DUST_COAGULATION_H */
