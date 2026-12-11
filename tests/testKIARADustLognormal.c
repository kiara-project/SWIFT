/* KIARA dust in the star-formation lognormal of the subgrid ISM: the mass
 * quadrature, the growth factor against a fine integral, and the averaged
 * collision operator against Monte Carlo sampling of the densities and of the
 * Gaussian bin velocities with KIARA's own collision operators. */
#include "chemistry/KIARA/dust_grid.h"
#include "chemistry/KIARA/dust_lognormal_collisions.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>

#define N KIARA_DUST_N_BINS

static uint64_t state = 987654321;
static double uniform(void) {
  uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return ((z ^ (z >> 31)) >> 11) * (1.0 / 9007199254740992.0);
}
static double normal(void) {
  return sqrt(-2. * log(1. - uniform())) * cos(2. * M_PI * uniform());
}

/* Cold phase at n_H = 20 cm^-3 and 400 K; critical density 1e3; floor 10 K;
 * warm phase 1e4 K */
static const double T_mean = 400., T_min = 10., T_warm = 1.e4, mach = 1.;
static double rho0, mean, upper;

/* A density of the clamped, mass-weighted lognormal, over the mean */
static double clamp_ratio(const double x) {
  const double s2 = 2. * log(mean);
  double ratio = exp(s2 + sqrt(s2) * x) / mean;
  if (ratio * mean > upper) ratio = upper / mean;
  if (ratio < T_mean / T_warm) ratio = T_mean / T_warm;
  return ratio;
}

static void check_nodes(void) {
  double ratio[KIARA_DUST_LOGNORMAL_NODES + 2], weight[KIARA_DUST_LOGNORMAL_NODES + 2];
  const int n = kiara_dust_lognormal_nodes(mean, upper, mean * T_mean / T_warm,
                                           ratio, weight);
  double total = 0., mass_above = 0.;
  for (int k = 0; k < n; k++) {
    total += weight[k];
    if (ratio[k] * mean >= upper * (1. - 1.e-12)) mass_above += weight[k];
  }
  assert(fabs(total - 1.) < 1.e-12);
  /* The mass above the critical density is the f_c of the star formation */
  const double s2 = 2. * log(mean), s = sqrt(s2);
  const double f_c = 0.5 * erfc((log(upper) - s2) / (sqrt(2.) * s));
  assert(fabs(mass_above - f_c) < 1.e-12);
  printf("nodes: %d, mass at the critical density %.4f\n", n, mass_above);
}

static void check_growth(void) {
  double fine = 0., norm = 0.;
  for (int k = 0; k < 400000; k++) {
    const double x = -10. + 20. * (k + 0.5) / 400000.;
    const double w = exp(-0.5 * x * x), ratio = clamp_ratio(x);
    fine += w * ratio * sqrt(fmin(fmax(T_mean / ratio, T_min), T_warm) / T_mean);
    norm += w;
  }
  fine /= norm;
  const double factor =
      kiara_dust_lognormal_growth_factor(mean, upper, T_mean, T_min, T_warm);
  printf("growth factor %.4f, fine integral %.4f\n", factor, fine);
  assert(fabs(factor / fine - 1.) < 0.01);
}

static void check_collisions(const struct kiara_dust_collision_grid *grid,
                             const enum kiara_dust_material material) {
  const double grain_density = 2.4;
  double kernel[N][N], rate_product[N][N][N];
  kiara_dust_lognormal_operator(grid, grain_density, material, 0, mean, upper,
                                rho0, T_mean, T_min, T_warm, mach, kernel,
                                rate_product);
  double mc_kernel[N][N] = {{0.}}, mc_rate_product[N][N][N] = {{{0.}}};
  const int samples = 50000;
  for (int n = 0; n < samples; n++) {
    const double ratio = clamp_ratio(normal());
    const double rho = rho0 * mean * ratio;
    const double T = fmin(fmax(T_mean / ratio, T_min), T_warm);
    double v[N][3];
    for (int i = 0; i < N; i++) {
      const double sigma = kiara_dust_collision_velocity_ha19(
          grid->radius[i], 0.752 * rho / 1.6735575e-24, T, mach, grain_density);
      for (int a = 0; a < 3; a++) v[i][a] = sigma / sqrt(3.) * normal();
    }
    struct kiara_dust_collision_operator coagulation, shattering;
    kiara_dust_coagulation_operator_init(&coagulation, grid, grain_density,
                                         material, v, 0);
    kiara_dust_shattering_operator_init(&shattering, grid, grain_density,
                                        material, v);
    for (int i = 0; i < N; i++)
      for (int j = i + 1; j < N; j++) {
        mc_kernel[i][j] += ratio *
                           (coagulation.kernel[i][j] + shattering.kernel[i][j]) /
                           samples;
        for (int k = 0; k < N; k++)
          mc_rate_product[i][j][k] +=
              ratio *
              (coagulation.kernel[i][j] * coagulation.product[i][j][k] +
               shattering.kernel[i][j] * shattering.product[i][j][k]) /
              samples;
      }
  }
  double biggest = 0.;
  for (int i = 0; i < N; i++)
    for (int j = i + 1; j < N; j++) biggest = fmax(biggest, kernel[i][j]);
  for (int i = 0; i < N; i++)
    for (int j = i + 1; j < N; j++) {
      if (kernel[i][j] < 1.e-3 * biggest) continue;
      assert(fabs(mc_kernel[i][j] / kernel[i][j] - 1.) < 0.03);
      double products = 0.;
      for (int k = 0; k < N; k++) products += rate_product[i][j][k];
      assert(fabs(products / (kernel[i][j] * (grid->mass[i] + grid->mass[j])) -
                  1.) < 1.e-10);
      for (int k = 0; k < N; k++)
        if (rate_product[i][j][k] >
            0.01 * kernel[i][j] * (grid->mass[i] + grid->mass[j]))
          assert(fabs(mc_rate_product[i][j][k] / rate_product[i][j][k] - 1.) <
                 0.03);
    }
  printf("material %d: averaged collisions agree with Monte Carlo\n", material);
}

int main(void) {
  rho0 = KIARA_DUST_LOGNORMAL_RHO0_CGS;
  mean = 20. * 1.6735575e-24 / 0.752 / rho0;
  upper = 1.e3 * 1.673e-24 / rho0;
  double radius[N];
  kiara_dust_grid_logarithmic(0.001, 1., radius);
  struct kiara_dust_collision_grid grid;
  assert(kiara_dust_collision_grid_init(&grid, radius, 2.4));
  check_nodes();
  check_growth();
  check_collisions(&grid, kiara_dust_carbonaceous);
  check_collisions(&grid, kiara_dust_silicate);
  return 0;
}
