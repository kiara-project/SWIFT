/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2016 Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/
#ifndef SWIFT_COOLING_KIARA_H
#define SWIFT_COOLING_KIARA_H

/**
 * @file src/cooling/KIARA/cooling.h
 * @brief Cooling using the GRACKLE 3.1.1 library.
 */

/* Some standard headers. */
#include <fenv.h>
#include <float.h>
#include <math.h>

/* The grackle library itself */
#include "crackle/grackle.h"
#include "crackle/crackle.h"

/* Local includes. */
#include "chemistry.h"
#include "cooling_properties.h"
#include "entropy_floor.h"
#include "error.h"
#include "fof.h"
#include "gravity.h"
#include "hydro.h"
#include "parser.h"
#include "part.h"
#include "physical_constants.h"
#include "units.h"

/* need to rework (and check) code if changed */
#define GRACKLE_NPART 1
#define GRACKLE_RANK 3
#if COOLING_GRACKLE_MODE >= 2
#define N_SPECIES 49 /* This further includes properties for dust model and
                        the cosmic-ray ionization and heating rates */
#else
#define N_SPECIES                                 \
  21 /* This includes extra values at end to hold \
        rho,u,dudt,vx,vy,vz,u_floor,mZ,dummyvar */
#endif

/* define heating and cooling limits on thermal energy, per timestep */
#define GRACKLE_HEATLIM 1000.f
#define GRACKLE_COOLLIM 0.01f
#define MAX_COLD_ISM_FRACTION 0.9f
/* Minimum particle column length for self-shielding, as a fraction of the
 * mean interparticle spacing (h / eta_neighbours, independent of the number
 * of neighbours); cooling->min_shield_h_frac converts it to a fraction of h.
 * Should be <= 1.
 *
 * Basically a limiter on rho / |grad rho| for a depth
 * for shielding, and how bad you think |grad rho|
 * really is at estimating the depth.
 *
 * 0.516 is the floor of 0.332 h used with 114 neighbours. */
#define MIN_SHIELD_SPACING_FRAC 0.516

void cooling_update(const struct phys_const *phys_const,
                    const struct cosmology *cosmo,
                    const struct pressure_floor_props *pressure_floor,
                    struct cooling_function_data *cooling, struct space *s,
                    const double time);

void cooling_print_fractions(const struct xpart *restrict xp);
void cooling_first_init_part(const struct phys_const *restrict phys_const,
                             const struct unit_system *restrict us,
                             const struct hydro_props *hydro_properties,
                             const struct cosmology *restrict cosmo,
                             const struct cooling_function_data *cooling,
                             struct part *restrict p,
                             struct xpart *restrict xp);
void cooling_post_init_part(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct hydro_props *hydro_props,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    const struct part *restrict p, struct xpart *restrict xp);

void cooling_print_backend(const struct cooling_function_data *cooling);

void cooling_copy_to_grackle1(grackle_field_data *data, const struct part *p,
                              const struct xpart *xp, gr_float rho,
                              gr_float species_densities[N_SPECIES]);
void cooling_copy_to_grackle2(
    grackle_field_data *data, const struct part *p, const struct xpart *xp,
    const struct cooling_function_data *restrict cooling,
    const double SNe_count, gr_float rho,
    gr_float species_densities[N_SPECIES]);
void cooling_copy_to_grackle3(grackle_field_data *data, const struct part *p,
                              const struct xpart *xp, gr_float rho,
                              gr_float species_densities[N_SPECIES]);
void cooling_copy_from_grackle1(grackle_field_data *data, const struct part *p,
                                struct xpart *xp, gr_float rho);
void cooling_copy_from_grackle2(
    grackle_field_data *data, struct part *p, struct xpart *xp,
    const struct cooling_function_data *restrict cooling, gr_float rho);
void cooling_copy_from_grackle3(grackle_field_data *data, const struct part *p,
                                struct xpart *xp, gr_float rho);
void cooling_copy_to_grackle(
    grackle_field_data *data, const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling, const struct part *p,
    const struct xpart *xp, const double SNe_count, const double T_floor,
    gr_float species_densities[N_SPECIES], gr_float *iact_rates, int mode);
void cooling_copy_from_grackle(
    grackle_field_data *data, struct part *p, struct xpart *xp,
    const struct cooling_function_data *restrict cooling, gr_float rho);
void cooling_grackle_free_data(grackle_field_data *data);
void cooling_prepare_crackle_step(struct cooling_function_data *cooling);
void cooling_copy_to_crackle(
    grackle_part_data *gp, const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling, const struct part *p,
    const struct xpart *xp, const double SNe_count, const double T_warm,
    gr_float *iact_rates, int mode);
void cooling_copy_from_crackle(const grackle_part_data *gp, struct part *p,
                               struct xpart *xp,
                               const struct cooling_function_data *restrict
                                   cooling);
#ifdef CRACKLE_VALIDATE_DIRECT
void cooling_crackle_override_inputs(int on);
void cooling_crackle_compare_inputs(long long id);
void cooling_crackle_validate_direct(
    const struct part *p, const struct part *p_ref, const struct xpart *xp,
    const struct xpart *xp_ref, const gr_float *iact, const gr_float *iact_ref,
    const gr_float result, const gr_float result_ref, const int mode);
#endif
gr_float cooling_grackle_driver(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *hydro_properties,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, gr_float *iact_rates,
    double dt, double T_floor, int mode);
void cooling_do_grackle_cooling(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *hydro_props,
    const struct entropy_floor_properties *floor_props,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, gr_float *iact_rates,
    const double dt, const double dt_therm, const int set_u_directly);
gr_float cooling_time(const struct phys_const *restrict phys_const,
                      const struct unit_system *restrict us,
                      const struct hydro_props *hydro_properties,
                      const struct cosmology *restrict cosmo,
                      const struct cooling_function_data *restrict cooling,
                      const struct part *restrict p, struct xpart *restrict xp,
                      const float rhocool, const float ucool);

float cooling_get_temperature(
    const struct phys_const *restrict phys_const,
    const struct hydro_props *hydro_properties,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    const struct part *restrict p, const struct xpart *restrict xp);

void cooling_update_species_fixed_energy(
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, const double dt);

void firehose_cooling_and_dust(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *restrict hydro_props,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, const double dt);

void cooling_cool_part(const struct phys_const *restrict phys_const,
                       const struct unit_system *restrict us,
                       const struct cosmology *restrict cosmo,
                       const struct hydro_props *hydro_properties,
                       const struct entropy_floor_properties *floor_props,
                       const struct pressure_floor_props *pressure_floor_props,
                       const struct cooling_function_data *restrict cooling,
                       struct part *restrict p, struct xpart *restrict xp,
                       const double dt, const double dt_therm,
                       const double time);

void cooling_set_particle_subgrid_properties(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct entropy_floor_properties *floor_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp);

float cooling_get_subgrid_temperature(const struct part *p,
                                      const struct xpart *xp);

float cooling_get_subgrid_density(const struct part *p, const struct xpart *xp);

float cooling_get_radiated_energy(const struct xpart *restrict xp);

double cooling_get_ycompton(const struct phys_const *phys_const,
                            const struct hydro_props *hydro_props,
                            const struct unit_system *us,
                            const struct cosmology *cosmo,
                            const struct cooling_function_data *cooling,
                            const struct part *p, const struct xpart *xp);

float cooling_timestep(const struct cooling_function_data *restrict cooling,
                       const struct phys_const *restrict phys_const,
                       const struct cosmology *restrict cosmo,
                       const struct unit_system *restrict us,
                       const struct hydro_props *hydro_properties,
                       const struct part *restrict p,
                       const struct xpart *restrict xp);

void cooling_split_part(struct part *p, struct xpart *xp, double n);

void cooling_init_units(const struct unit_system *us,
                        const struct phys_const *phys_const,
                        struct cooling_function_data *cooling);
void cooling_init_grackle(struct cooling_function_data *cooling);
void cooling_set_crackle_dust_parameters(
    const struct cooling_function_data *cooling, chemistry_data *chemistry);

void cooling_init_backend(struct swift_params *parameter_file,
                          const struct unit_system *us,
                          const struct phys_const *phys_const,
                          const struct hydro_props *hydro_props,
                          struct cooling_function_data *cooling);

void cooling_clean(struct cooling_function_data *cooling);
void cooling_struct_dump(const struct cooling_function_data *cooling,
                         FILE *stream);
void cooling_struct_restore(struct cooling_function_data *cooling, FILE *stream,
                            const struct cosmology *cosmo);
void cooling_sputter_dust(const struct unit_system *restrict us,
                          const struct cosmology *restrict cosmo,
                          const struct cooling_function_data *restrict cooling,
                          struct part *restrict p, struct xpart *restrict xp,
                          const double dt);

/**
 * @brief Compute the electron pressure of a #part based on the cooling
 * function.
 *
 * Does not exist in this model. We return 0.
 *
 * @param phys_const #phys_const data structure.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 * @return The electron pressure (always 0 here).
 */
INLINE static double cooling_get_electron_pressure(
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {
  return 0;
}

/**
 * @brief Return 1/mu, the number of particles per proton mass, from the
 * grackle species mass fractions (electrons stored as n_e * m_H / rho).
 *
 * @param xp #xpart data.
 * @return The inverse mean molecular weight 1/mu.
 */
INLINE static float cooling_get_inverse_mu(const struct xpart *xp) {

  float mu_inv = xp->cooling_data.HI_frac + xp->cooling_data.HII_frac;
  mu_inv += 0.25f * (xp->cooling_data.HeI_frac + xp->cooling_data.HeII_frac +
                     xp->cooling_data.HeIII_frac);
#if COOLING_GRACKLE_MODE >= 2
  mu_inv += xp->cooling_data.HM_frac;
  mu_inv += 0.5f * (xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac);
#endif
  mu_inv += xp->cooling_data.e_frac;
  return mu_inv;
}

/**
 * @brief Return the specific thermal energy (physical) for a given
 * temperature.
 *
 * @param temperature Particle temperature in K
 * @param ne Electron number density relative to H atom density (unused;
 * the electron fraction is taken from xp)
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp #xpart data.
 * @return The physical specific internal energy (internal units).
 */
INLINE static double cooling_convert_temp_to_u(
    const double temperature, const double ne,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {

  return temperature * cooling->temp_to_u_factor * cooling_get_inverse_mu(xp);
}

/**
 * @brief Return the temperature for a given physical specific energy
 *
 * @param u Physical specific energy
 * @param ne Electron number density relative to H atom density (unused;
 * the electron fraction is taken from xp)
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp #xpart data.
 * @return The temperature (internal units).
 */
INLINE static double cooling_convert_u_to_temp(
    const double u, const double ne,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {

  return u / (cooling->temp_to_u_factor * cooling_get_inverse_mu(xp));
}

/**
 * @brief Return 1/mu for the warm phase of the subgrid ISM.
 *
 * The stored species describe only the cold phase (that is what grackle
 * evolves), so the warm phase on the EoS is assumed to be neutral atomic
 * gas of the particle's composition: 1/mu = X_H + Y/4 (metals neglected).
 *
 * @param p #part data.
 * @return The inverse mean molecular weight 1/mu of the warm phase.
 */
INLINE static float cooling_get_warm_ISM_inverse_mu(const struct part *p) {

  const float *const Z = chemistry_get_metal_mass_fraction_for_cooling(p);
  return Z[chemistry_element_H] + 0.25f * Z[chemistry_element_He];
}

/**
 * @brief Return the specific thermal energy (physical) of the warm subgrid
 * ISM phase for a given temperature (neutral atomic gas).
 *
 * @param temperature Warm-phase temperature in K
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @return The physical specific internal energy of the warm phase (internal
 * units).
 */
INLINE static double cooling_convert_warm_ISM_temp_to_u(
    const double temperature, const struct cooling_function_data *cooling,
    const struct part *p) {

  return temperature * cooling->temp_to_u_factor *
         cooling_get_warm_ISM_inverse_mu(p);
}

/**
 * @brief Return the temperature of the overall particle for a given physical
 * specific energy.
 *
 * Outside the subgrid ISM this uses the particle's own species. In subgrid
 * mode u = f_cold u_cold + (1 - f_cold) u_warm is dominated by the warm phase
 * (T_cold << T_warm), so the warm-phase mu is used rather than the cold-phase
 * species.
 *
 * @param u Physical specific energy
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp #xpart data.
 * @return The particle temperature (internal units).
 */
INLINE static double cooling_convert_u_to_particle_temp(
    const double u, const struct cooling_function_data *cooling,
    const struct part *p, const struct xpart *xp) {

  const float mu_inv = (p->cooling_data.subgrid_temp > 0.f)
                           ? cooling_get_warm_ISM_inverse_mu(p)
                           : cooling_get_inverse_mu(xp);
  return u / (cooling->temp_to_u_factor * mu_inv);
}

/**
 * @brief Compute the cold ISM fraction at a given factor above subgrid
 * threshold density
 *
 * Compute the cold ISM fraction at a given factor above subgrid threshold
 * density. This uses a fit to the density vs. cold gas fraction relation from
 * Springel+Hernquist 2003.
 *
 * Below KIARACooling:cold_ISM_threshold_n_H_cgs the cold fraction is
 * cold_ISM_frac; above it, it rises towards 1 as
 * 1 - exp(-log10(n_H/n_thresh)), capped at MAX_COLD_ISM_FRACTION. This pivot
 * is separate from the warm-ISM (subgrid) threshold, so lowering that
 * threshold does not raise the cold fraction.
 *
 * @param n_H Hydrogen number density (internal units).
 * @param cooling #cooling_function_data struct.
 * @return The cold ISM mass fraction.
 */
INLINE static double cooling_compute_cold_ISM_fraction(
    const double n_H, const struct cooling_function_data *cooling) {

  float fc = cooling->cold_ISM_frac;
  float dens_fac = n_H * cooling->cold_ISM_threshold_n_H_inv;
  if (dens_fac > 1.) {
    fc = cooling->cold_ISM_frac +
         (1. - cooling->cold_ISM_frac) * (1. - exp(-log10(dens_fac)));
    fc = fmin(fc, MAX_COLD_ISM_FRACTION);
  }
  return fc;
}

/**
 * @brief Compute the subgrid density based on pressure equilibrium in a 2-phase
 * ISM model
 *
 * This is the density of the cold clouds. Both phases are ideal gases with
 * the same gamma, so P = (gamma-1) rho u and pressure equilibrium is
 * rho_c u_c = rho_w u_w (which accounts for the different mean molecular
 * weights of the two phases). The particle's u is the mass-weighted mix,
 * u = f u_c + (1 - f) u_w, and the phases fill its volume,
 * 1/rho = f/rho_c + (1 - f)/rho_w. Together these give exactly
 *   rho_c = rho u / u_c,
 * independently of the cold mass fraction f.
 *
 * @param rho SPH (non-subgrid) physical particle density.
 * @param u SPH (non-subgrid) physical particle specific internal energy (the
 * two-phase mix).
 * @param u_subgrid Specific internal energy of the cold phase at the subgrid
 * temperature (from the cold-phase species).
 * @param cooling #cooling_function_data struct.
 * @return The physical subgrid (cold-cloud) density, floored at
 * min_subgrid_density and capped at max_subgrid_density.
 */
INLINE static double cooling_compute_subgrid_density(
    const double rho, const double u, const double u_subgrid,
    const struct cooling_function_data *cooling) {

  double subgrid_dens = rho * u / u_subgrid;

  /* Floor at a typical cold-cloud density: clouds are bound and so denser
   * than pressure equilibrium with a low-pressure ISM would make them */
  subgrid_dens = fmax(subgrid_dens, cooling->min_subgrid_density);

  /* Cap at max value which should be something vaguely like GMC densities */
  subgrid_dens = fmin(subgrid_dens, cooling->max_subgrid_density);
  return subgrid_dens;
}

/**
 * @brief Return warm ISM temperature if above SF threshold density, otherwise
 * 0.
 *
 * Gas above 100 times the mean baryon density and above the subgrid
 * threshold n_H lies on the warm-ISM equation of state
 * T = T_thresh (n_H/n_thresh)^subgrid_warm_ism_EOS.
 *
 * @param p Pointer to the particle data.
 * @param cooling The properties of the cooling function.
 * @param phys_const The physical constant in internal units.
 * @param cosmo The current cosmological model.
 * @return The warm-ISM EoS temperature (internal units), or 0 outside the
 * subgrid ISM regime.
 */
__attribute__((always_inline)) INLINE static float warm_ISM_temperature(
    const struct part *restrict p, const struct cooling_function_data *cooling,
    const struct phys_const *phys_const, const struct cosmology *cosmo) {

  float temperature = 0.f;

  /* Mean baryon density in co-moving internal units for over-density condition
   * (Recall cosmo->critical_density_0 is 0 in a non-cosmological run,
   * making the over-density condition a no-op) */
  const float rho_crit_0 = cosmo->critical_density_0;
  const float rho_crit_baryon = cosmo->Omega_b * rho_crit_0;
  const double rho_com = hydro_get_comoving_density(p);
  const double rho_phys = hydro_get_physical_density(p, cosmo);

  if (rho_com >= rho_crit_baryon * 100.f) {
    const double n_H = rho_phys * 0.75 / phys_const->const_proton_mass;
    if (n_H * cooling->subgrid_threshold_n_H_inv > 1.f) {
      const float EOS_slope = cooling->subgrid_warm_ism_EOS;
      temperature = cooling->subgrid_threshold_T *
                    pow(n_H * cooling->subgrid_threshold_n_H_inv, EOS_slope);
    }
  }
  return temperature;
}

/**
 * @brief Compute the H2 fraction of a subgrid ISM particle from the
 * Krumholz, McKee & Tumlinson (2009) / Krumholz & Gnedin (2011) model.
 *
 * The gas surface density is estimated as rho_subgrid * rho / |grad rho|
 * (converted to Msun/pc^2), with a clumping factor of 30 and the
 * metallicity in solar units floored at 0.01.
 *
 * @param p Pointer to the particle data.
 * @param cosmo The current cosmological model.
 * @param cooling The properties of the cooling function.
 * @return The H2 fraction (0 outside the subgrid ISM).
 */
__attribute__((always_inline)) INLINE static float cooling_KMT_H2_fraction(
    const struct part *restrict p, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling) {

  /* No H2 outside of ISM */
  if (p->cooling_data.subgrid_temp == 0.) return 0.f;

  float H2_fraction = 1.f;
  double gas_sigma = 0.f;
  float gas_Z = 0.f;
  float chi = 0.f;
  float s = 0.f;
  float clumping_factor = 30.f;
  float gas_gradrho_mag = 0.f;

  gas_Z = p->chemistry_data.metal_mass_fraction_total;
  gas_Z /= 0.0134;
  if (gas_Z < 0.01f) {
    gas_Z = 0.01f;
  }

  gas_gradrho_mag = sqrtf(p->rho_gradient[0] * p->rho_gradient[0] +
                          p->rho_gradient[1] * p->rho_gradient[1] +
                          p->rho_gradient[2] * p->rho_gradient[2]);

  if (gas_gradrho_mag > 0) {
    const float subgrid_dens_comoving =
        p->cooling_data.subgrid_dens * cosmo->a * cosmo->a * cosmo->a;
    gas_sigma = (subgrid_dens_comoving * p->rho) / gas_gradrho_mag;

    /* surface density must be in Msun/pc^2 */
    gas_sigma *= cooling->surface_rho_to_Msun_per_parsec2 * cosmo->a2_inv;

    /* chi ~ 1/R ~ 1/clump from KG11 eq. 3 */
    chi =
        0.756f * (1.f + 3.1f * powf(gas_Z, 0.365f)) * (30.f / clumping_factor);
    s = logf(1.f + 0.6f * chi + 0.01f * chi * chi) /
        (0.0396f * powf(clumping_factor, 2.f / 3.f) * gas_Z * gas_sigma);
  }
  if (s > 0.f) {
    H2_fraction = 1.f - 0.75f * (s / (1.f + 0.25f * s));
  }

  return H2_fraction;
}

/**
 * @brief Computes H and H2 self-shielding for G0 calculation.
 * Based on Schauer et al. 2015 eqs 8,9.
 *
 * The H column is the physical density times an effective length
 * rho/|grad rho| limited to [min_shield_h_frac h, kernel_gamma h]. H2
 * self-shielding is left to crackle.
 *
 * @param p The particle to act upon.
 * @param cooling The properties of the cooling function.
 * @return The shielding factor (1 = unshielded) applied to G0.
 */
__attribute__((always_inline)) INLINE static float
cooling_compute_self_shielding(const struct part *restrict p,
                               const struct cooling_function_data *cooling) {

  float fH2_shield = 1.f;
#if COOLING_GRACKLE_MODE >= 2
  float T_ism = p->cooling_data.subgrid_temp;
  if (T_ism > 0.f) {
    /* Compute self-shielding from H */
    const float a = cooling->units.a_value;
    const float a3_inv = 1.f / (a * a * a);
    const double rho_grad_norm2 = p->rho_gradient[0] * p->rho_gradient[0] +
                                  p->rho_gradient[1] * p->rho_gradient[1] +
                                  p->rho_gradient[2] * p->rho_gradient[2];
    const double rho_grad_norm_inv =
        (rho_grad_norm2 > 0.) ? 1. / sqrt(rho_grad_norm2) : 0.;
    const double rho_com = hydro_get_comoving_density(p);
    double L_eff_com = rho_com * rho_grad_norm_inv;
    const double L_eff_com_max = kernel_gamma * p->h;
    const double L_eff_com_min = cooling->min_shield_h_frac * p->h;
    L_eff_com = fmin(L_eff_com, L_eff_com_max);
    L_eff_com = fmax(L_eff_com, L_eff_com_min);
    const double L_eff_in_cm = L_eff_com * a * cooling->units.length_units;
    const double rho_to_n_cgs =
        cooling->units.density_units * 5.97729e23 * 0.75;
    const double rho_cgs_phys = rho_com * a3_inv * rho_to_n_cgs;
    const double NH_cgs = rho_cgs_phys * L_eff_in_cm;
    const double xH = NH_cgs * 3.50877e-24;
    const double fH_shield = pow(1.f + xH, -1.62) * exp(-0.149 * xH);

    fH2_shield *= fH_shield;
    /* Extra self-shielding from H2 if present - DON'T DO THIS HERE SINCE IT IS
    IN CRACKLE const float fH2 = p->sf_data.H2_fraction; if (fH2 > 0.f) { const
    double NH2_cgs = fH2 * NH_cgs; const double DH2_cgs = 1.e-5 *
    sqrt(2.*1.38e-16 * T_ism * 2.98864e23); const double xH2 = NH2_cgs
    * 1.18133e-14; fH2_shield *= 0.9379 * pow(1.f + xH2 / DH2_cgs, -1.879) +
          0.03465 * pow(1.f + xH2, -0.473) * exp(-2.293e-4 * sqrt(1.f + xH2));
    } */
  }
#endif

  return fH2_shield;
}

/**
 * @brief Returns the value of G0 for given particle p
 * based on symbolic regression from FIRE simulations (from Diane Salim)
 *
 * The fit uses the cold-cloud free-fall time, the warm-ISM temperature, the
 * metallicity and the electron fraction, with a low-z (z < 4) and a high-z
 * (z > 5) form interpolated linearly in between.
 *
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param rho Physical density in system units.
 * @param T_warm The warm-ISM EoS temperature of the particle (K).
 * @param cooling The properties of the cooling function.
 * @return G0 in Habing units (0 outside the subgrid ISM).
 */
__attribute__((always_inline)) INLINE static float cooling_G0_from_FIRE(
    const struct part *restrict p, const struct xpart *restrict xp,
    const float rho, const float T_warm,
    const struct cooling_function_data *cooling) {

  /* No ISRF when not in subgrid ISM mode. Also guard the logs/sqrt below
   * (built with -ffast-math, so infs/NaNs are not handled reliably) */
  if (p->cooling_data.subgrid_temp <= 0.f) return 0.f;
  if (p->cooling_data.subgrid_dens <= 0.f || T_warm <= 10.f) return 0.f;

  float t_ff = cooling->ff_const / sqrt(p->cooling_data.subgrid_dens);
  float t_ff_Myr = t_ff * cooling->time_to_Myr;  // * 1.e-3;

  const float Z =
      max(chemistry_get_total_metal_mass_fraction_for_cooling(p), 1.e-6) *
      74.627;  // to solar
  // const float logT = log10(p->cooling_data.subgrid_temp);
  const float logT = log10(T_warm);

  const float ne = xp->cooling_data.e_frac;

  /* Try an ad hoc redshift dependence */
  const float a = cooling->units.a_value;
  const float redshift = 1.f / a - 1.f;

  // From Diane Salim 28 July 2026 (with t_ff in Myr instead of Gyr
  // const float z_fact = fmin(redshift + 1.f, 4.f);
  // float log_G0 = log10(t_ff_Myr) + log10(pow(logT + Z, 3.18)) - 3.76 + 3.37 *
  // exp(-0.173 * log10(pot_kms2)) * z_fact; float log_G0 = log10(t_ff_Myr) +
  // log10(pow(logT + Z, 3.3)) - 2.24;
  //
  /* From Diane Salim 28 July 2026 (with t_ff being computed with *comoving*
  density) float log_G0; const float t_ff_com = t_ff_Gyr * pow(redshift
  + 1.f, 1.5); // in Gyr, corrected for comoving density const float log_sfr40 =
  log10(p->sf_data.SFR * cooling->mass_to_solar_mass / cooling->time_to_Myr
  * 1.e-6 * 64); if (redshift < 4.f) { log_G0 = log10(t_ff_com) + 3.61 *
  exp(log_sfr40) + log10(pow(logT + pow(Z,1.41) - 0.604, 2.4)) - 1.69;
  }
  else if (redshift < 5.f) {
    const float log_G0_lowz = log10(t_ff_com) + 3.61 * exp(log_sfr40) +
  log10(pow(logT + pow(Z,1.41) - 0.604, 2.4)) - 1.69; const float log_G0_hiz =
  ne + log10(pow(log10(t_ff_com) + pow(Z, 0.208) + 2.f, 3.3)) - 3.76; log_G0 =
  (redshift-4.f) * log_G0_hiz + (5.f-redshift) * log_G0_lowz;
  }
  else {
    log_G0 = ne + log10(pow(log10(t_ff_com) + pow(Z, 0.208) + 2.f, 3.3)) - 3.76;
  }
  */

  /* From Diane Salim 5 August 2026, not using sfr40 */
  float log_G0;
  const float logZ = log10(Z);
  if (redshift < 4.f) {
    log_G0 = log10(t_ff_Myr) + log10(logT - 0.793) - 0.553;
  } else if (redshift < 5.f) {
    const float log_G0_lowz = log10(t_ff_Myr) + log10(logT - 0.793) - 0.553;
    const float log_G0_hiz = 1.67 * exp(log10(t_ff_Myr)) + exp(logZ) +
                             log10(pow(logT + ne - 0.855, 2.03)) - 4.26;
    log_G0 = (redshift - 4.f) * log_G0_hiz + (5.f - redshift) * log_G0_lowz;
  } else {
    log_G0 = 1.67 * exp(log10(t_ff_Myr)) + exp(logZ) +
             log10(pow(logT + ne - 0.855, 2.03)) - 4.26;
  }

  const float G0 = powf(10.f, log_G0);

#ifdef KIARA_G0_DEBUG
  const float t_ff_Gyr = t_ff_Myr * 1.e-3;
  const float pot =
      fabs(gravity_get_comoving_potential(p->gpart) / cooling->units.a_value);
  const float pot_kms2 = max(pot * cooling->potential_to_kms2, 100.f);
  if (p->id % 100000 == 0) {
    message(
        "G0: id=%lld z=%g M*=%g SFR=%g tff=%g vpot=%g T=%g nH=%g Td=%g "
        "terms=%g %g %g G0=%g",
        p->id, 1.f / cooling->units.a_value - 1.f,
        p->galaxy_data.stellar_mass * 1.e10,
        p->galaxy_data.specific_sfr * p->galaxy_data.stellar_mass * 1.e10 /
            (1.e6 * cooling->time_to_Myr),
        t_ff_Myr, sqrt(pot_kms2), p->cooling_data.subgrid_temp,
        p->cooling_data.subgrid_dens * cooling->units.density_units *
            5.97729e23 * 0.75,
        p->cooling_data.dust_temperature, log10(t_ff_Gyr), log10(logT - 0.793),
        log10(pow(logT + ne - 0.855, 2.03)), G0);
  }
#endif

  return G0;
}

/**
 * @brief Length of the gas time-step over which a particle uses the SNe
 * deposited on it, given the length dt of one thermochemistry call.
 *
 * Without RT this is dt. In KIARA-RT the thermochemistry is done in the RT
 * sub-cycles, 2^(hydro bin - RT bin) of them per hydro step, and
 * rt_do_thermochemistry() may redo a sub-cycle as 2^depth shorter calls.
 *
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param dt The length of the thermochemistry call.
 * @param depth The recursion depth of an RT retry (0 otherwise).
 */
INLINE static double cooling_get_SNe_step(
    const struct cooling_function_data *cooling, const struct part *p,
    const double dt, const int depth) {
  if (!cooling->do_cooling_in_rt) return dt;
  return ldexp(dt, depth + p->time_bin - p->rt_time_data.time_bin);
}

/**
 * @brief SN rate a gas particle uses over its current time-step.
 *
 * Stellar feedback deposits a number of SNe on the gas
 * (feedback_data.SNe_ThisTimeStep). Over a gas step dt_step a particle uses
 * a fraction f of them, f = 1 - exp(-dt_step / tau) for an SN smoothing time
 * tau and f = 1 without one, at a constant rate over the step, so that
 * sub-steps (RT sub-cycles and retries) add up to the same number.
 * cooling_decay_SNe_rate() removes that fraction at the end of the step.
 *
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param dt_step The gas time-step (see cooling_get_SNe_step()).
 * @return The SN rate (internal units).
 */
INLINE static double cooling_get_SNe_rate(
    const struct cooling_function_data *cooling, const struct part *p,
    const double dt_step) {
#if COOLING_GRACKLE_MODE >= 2
  if (dt_step <= 0. || p->feedback_data.SNe_ThisTimeStep <= 0.f) return 0.;
  const double f = cooling->SNe_smoothing_time > 0.
                       ? -expm1(-dt_step / cooling->SNe_smoothing_time)
                       : 1.;
  return p->feedback_data.SNe_ThisTimeStep * f / dt_step;
#else
  return 0.;
#endif
}

/**
 * @brief The ISRF passed to crackle as isrf_habing.
 *
 * crackle takes the sign of isrf_habing as its ISM flag: G0 >= 0 in the
 * subgrid ISM, and -1 - G0 outside it. Outside the ISM G0 is non-zero only
 * when it comes from the RT (G0_computation_method 8); with the other
 * methods it is -1, as before.
 *
 * @param p The #part, with cooling_data.G0 set.
 * @param cooling The #cooling_function_data.
 */
__attribute__((always_inline)) INLINE static float cooling_crackle_isrf(
    const struct part *restrict p,
    const struct cooling_function_data *cooling) {

  if (p->cooling_data.subgrid_temp == 0.f) {
    const float G0 = (cooling->G0_computation_method == 8)
                         ? fmaxf(p->cooling_data.G0, 0.f)
                         : 0.f;
    return -1.f - G0;
  }
  return p->cooling_data.G0;
}

/**
 * @brief Returns the value of G0 for given particle p
 *
 * The method is set by G0_computation_method: 0 none; 1 local SFR density
 * (with H self-shielding); 2 host galaxy sSFR; 3 sSFR if non-zero else local;
 * -3 local if non-zero else sSFR; 4 SN rate; 5 max(galaxy, particle sSFR) plus
 * SN rate; 6 FIRE-based fit; 7 local SFR density plus galaxy-scale field;
 * 8 the FUV photon group of KIARA-RT (also outside the subgrid ISM, above a
 * density threshold). The result is scaled by G0_multiplier.
 *
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param rho Physical density in system units.
 * @param T_warm The warm-ISM EoS temperature of the particle (K).
 * @param cooling The properties of the cooling function.
 * @param mstar The stellar mass of the host galaxy (internal units).
 * @param ssfr The specific SFR of the host galaxy (internal units).
 * @param SNe_rate The SN rate the particle uses (cooling_get_SNe_rate()).
 * @return G0 in Habing units (0 outside the subgrid ISM).
 */
__attribute__((always_inline)) INLINE static float cooling_compute_G0(
    const struct part *restrict p, const struct xpart *restrict xp,
    const float rho, const float T_warm,
    const struct cooling_function_data *cooling, const float mstar,
    const float ssfr, const double SNe_rate) {

#ifdef RT_KIARA
  /* G0 from the FUV photon group of the RT, in and outside the subgrid ISM
   * (set by the RT thermochemistry before the cooling) */
  if (cooling->G0_computation_method == 8) {
    if (p->rt_data.G0 < 0.f)
      error(
          "G0_computation_method 8 takes G0 from the RT, which needs a FUV "
          "photon group below 13.6 eV (e.g. --with-rt=KIARA_4)");
    return p->rt_data.G0 * cooling->G0_multiplier;
  }
#endif

  /* No ISRF outside subgrid ISM */
  if (p->cooling_data.subgrid_temp <= 0.f) return 0.f;

  float G0 = 0.f;
  float fH2_shield = 1.f;
  /* Determine ISRF in Habing units based on chosen method */
  if (cooling->G0_computation_method == 0) {
    G0 = 0.f;
  } else if (cooling->G0_computation_method == 1) {
    fH2_shield = cooling_compute_self_shielding(p, cooling);
    G0 = fH2_shield * p->chemistry_data.local_sfr_density * cooling->G0_factor1;
  } else if (cooling->G0_computation_method == 2) {
    G0 = ssfr * cooling->G0_factor2;
  } else if (cooling->G0_computation_method == 3) {
    if (ssfr > 0.) {
      G0 = ssfr * cooling->G0_factor2;
    } else {
      fH2_shield = cooling_compute_self_shielding(p, cooling);
      G0 = fH2_shield * p->chemistry_data.local_sfr_density *
           cooling->G0_factor1;
    }
  } else if (cooling->G0_computation_method == -3) {
    if (p->chemistry_data.local_sfr_density > 0.) {
      fH2_shield = cooling_compute_self_shielding(p, cooling);
      G0 = fH2_shield * p->chemistry_data.local_sfr_density *
           cooling->G0_factor1;
    } else {
      G0 = ssfr * cooling->G0_factor2;
    }
  }
#if COOLING_GRACKLE_MODE >= 2
  else if (cooling->G0_computation_method == 4) {
    G0 = SNe_rate * cooling->G0_factorSNe;
  } else if (cooling->G0_computation_method == 5) {
    float pssfr = max(p->sf_data.SFR, 0.f);
    pssfr /= max(mstar, 8. * p->mass);
    G0 = max(ssfr, pssfr) * cooling->G0_factor2 +
         SNe_rate * cooling->G0_factorSNe;
  } else if (cooling->G0_computation_method == 6) {
    G0 = cooling_G0_from_FIRE(p, xp, rho, T_warm, cooling);
  }
#endif
#ifdef WITH_FOF_GALAXIES
  else if (cooling->G0_computation_method == 7) {
    /* Mix of the local SFR density (as method 1) and a galaxy-scale field:
     * the galaxy's SFR as a source at its centre of mass, softened over its
     * SFR radius, falling as 1 / (r^2 + r_sfr^2) (physical) */
    fH2_shield = cooling_compute_self_shielding(p, cooling);
    const double G0_local =
        fH2_shield * p->chemistry_data.local_sfr_density * cooling->G0_factor1;
    double G0_galaxy = 0.;
    const double sfr_galaxy = ssfr * mstar;
    if (sfr_galaxy > 0.) {
      const double a = cooling->units.a_value;
      const double r = p->galaxy_data.centre_distance * a;
      const double r_sfr =
          fmax(p->galaxy_data.sfr_radius * a, cooling->G0_softening_min);
      G0_galaxy =
          cooling->G0_factor_galaxy * sfr_galaxy / (r * r + r_sfr * r_sfr);
    }
    G0 = cooling->G0_local_fraction * G0_local +
         (1. - cooling->G0_local_fraction) * G0_galaxy;
  }
#endif
  else {
    error("G0_computation_method %d not recognized\n",
          cooling->G0_computation_method);
  }

  /* Scale G0 by user-input value */
  G0 *= cooling->G0_multiplier;

  /*if (mstar * 1.e10 > 1.e9 && p->id % 100000 == 0 &&
  p->cooling_data.subgrid_temp > 0) { message("G0: id=%lld z=%g M*=%g SFR=%g
  rho_sfr=%g T=%g nH=%g Td=%g fshield=%g G0=%g", p->id, 1.f /
  cooling->units.a_value - 1.f, mstar * 1.e10, mstar * 1.e10 * ssfr / (1.e6 *
  cooling->time_to_Myr), p->chemistry_data.local_sfr_density * 0.002 / 1.6,
            p->cooling_data.subgrid_temp,
            p->cooling_data.subgrid_dens * cooling->units.density_units
  * 5.97729e23 * 0.75, p->cooling_data.dust_temperature, fH2_shield, G0);
  }*/

  return G0;
}

/**
 * @brief Copy all grackle fields into a new set.  THIS IS ONLY USED FOR
 * DEBUGGING.
 *
 * @param my_fields The target (new) set of grackle particle properties.
 * @param old_fields The original (old) set of grackle particle properties.
 * @param field_size Number of particles to copy.
 */
INLINE static void cooling_copy_grackle_fields(grackle_field_data *my_fields,
                                               grackle_field_data *old_fields,
                                               int field_size) {
  int i;

  for (i = 0; i < field_size; i++) {

    printf("loop copy_grackle_fields %g %p\n", old_fields->density[0],
           my_fields->density);

    my_fields->density[i] = old_fields->density[i];
    my_fields->HI_density[i] = old_fields->HI_density[i];
    my_fields->HII_density[i] = old_fields->HII_density[i];
    my_fields->HM_density[i] = old_fields->HM_density[i];
    my_fields->HeI_density[i] = old_fields->HeI_density[i];
    my_fields->HeII_density[i] = old_fields->HeII_density[i];
    my_fields->HeIII_density[i] = old_fields->HeIII_density[i];
    my_fields->H2I_density[i] = old_fields->H2I_density[i];
    my_fields->H2II_density[i] = old_fields->H2II_density[i];
    my_fields->DI_density[i] = old_fields->DI_density[i];
    my_fields->DII_density[i] = old_fields->DII_density[i];
    my_fields->HDI_density[i] = old_fields->HDI_density[i];
    my_fields->e_density[i] = old_fields->e_density[i];
    // solar metallicity
    my_fields->metal_density[i] = old_fields->metal_density[i];

    my_fields->x_velocity[i] = 0.0;
    my_fields->y_velocity[i] = 0.0;
    my_fields->z_velocity[i] = 0.0;

    // initilize internal energy (here 1000 K for no reason)
    my_fields->internal_energy[i] = old_fields->internal_energy[i];

    my_fields->volumetric_heating_rate[i] =
        old_fields->volumetric_heating_rate[i];
    my_fields->specific_heating_rate[i] = old_fields->specific_heating_rate[i];
    my_fields->temperature_floor[i] = old_fields->temperature_floor[i];

    my_fields->isrf_habing[i] = old_fields->isrf_habing[i];
    my_fields->RT_HI_ionization_rate[i] = old_fields->RT_HI_ionization_rate[i];
    my_fields->RT_HeI_ionization_rate[i] =
        old_fields->RT_HeI_ionization_rate[i];
    my_fields->RT_HeII_ionization_rate[i] =
        old_fields->RT_HeII_ionization_rate[i];
    my_fields->RT_H2_dissociation_rate[i] =
        old_fields->RT_H2_dissociation_rate[i];
    my_fields->RT_heating_rate[i] = old_fields->RT_heating_rate[i];

    if (grackle_data->use_dust_evol) {
      my_fields->dust_density[i] = old_fields->dust_density[i];
      my_fields->He_gas_metalDensity[i] = old_fields->He_gas_metalDensity[i];
      my_fields->C_gas_metalDensity[i] = old_fields->C_gas_metalDensity[i];
      my_fields->N_gas_metalDensity[i] = old_fields->N_gas_metalDensity[i];
      my_fields->O_gas_metalDensity[i] = old_fields->O_gas_metalDensity[i];
      my_fields->Ne_gas_metalDensity[i] = old_fields->Ne_gas_metalDensity[i];
      my_fields->Mg_gas_metalDensity[i] = old_fields->Mg_gas_metalDensity[i];
      my_fields->Si_gas_metalDensity[i] = old_fields->Si_gas_metalDensity[i];
      my_fields->S_gas_metalDensity[i] = old_fields->S_gas_metalDensity[i];
      my_fields->Ca_gas_metalDensity[i] = old_fields->Ca_gas_metalDensity[i];
      my_fields->Fe_gas_metalDensity[i] = old_fields->Fe_gas_metalDensity[i];
      my_fields->He_dust_metalDensity[i] = old_fields->He_dust_metalDensity[i];
      my_fields->C_dust_metalDensity[i] = old_fields->C_dust_metalDensity[i];
      my_fields->N_dust_metalDensity[i] = old_fields->N_dust_metalDensity[i];
      my_fields->O_dust_metalDensity[i] = old_fields->O_dust_metalDensity[i];
      my_fields->Ne_dust_metalDensity[i] = old_fields->Ne_dust_metalDensity[i];
      my_fields->Mg_dust_metalDensity[i] = old_fields->Mg_dust_metalDensity[i];
      my_fields->Si_dust_metalDensity[i] = old_fields->Si_dust_metalDensity[i];
      my_fields->S_dust_metalDensity[i] = old_fields->S_dust_metalDensity[i];
      my_fields->Ca_dust_metalDensity[i] = old_fields->Ca_dust_metalDensity[i];
      my_fields->Fe_dust_metalDensity[i] = old_fields->Fe_dust_metalDensity[i];
      my_fields->SNe_ThisTimeStep[i] = old_fields->SNe_ThisTimeStep[i];
    }
  }
  printf("done copy_grackle_fields\n");

  return;
}

/**
 * @brief Allocate a new set of grackle fields in memory. THIS IS ONLY USED FOR
 * DEBUGGING.
 *
 * @param my_fields The target (new) set of grackle particle properties.
 * @param field_size Number of particles to copy.
 * @param dust_flag Are we using grackle's dust model (Jones, Smith, Dave 2024)?
 */
INLINE static void cooling_grackle_malloc_fields(grackle_field_data *my_fields,
                                                 int field_size,
                                                 int dust_flag) {
  my_fields->density = malloc(field_size * sizeof(gr_float));
  my_fields->internal_energy = malloc(field_size * sizeof(gr_float));
  my_fields->x_velocity = malloc(field_size * sizeof(gr_float));
  my_fields->y_velocity = malloc(field_size * sizeof(gr_float));
  my_fields->z_velocity = malloc(field_size * sizeof(gr_float));
  // for primordial_chemistry >= 1
  my_fields->HI_density = malloc(field_size * sizeof(gr_float));
  my_fields->HII_density = malloc(field_size * sizeof(gr_float));
  my_fields->HeI_density = malloc(field_size * sizeof(gr_float));
  my_fields->HeII_density = malloc(field_size * sizeof(gr_float));
  my_fields->HeIII_density = malloc(field_size * sizeof(gr_float));
  my_fields->e_density = malloc(field_size * sizeof(gr_float));
  // for primordial_chemistry >= 2
  my_fields->HM_density = malloc(field_size * sizeof(gr_float));
  my_fields->H2I_density = malloc(field_size * sizeof(gr_float));
  my_fields->H2II_density = malloc(field_size * sizeof(gr_float));
  // for primordial_chemistry >= 3
  my_fields->DI_density = malloc(field_size * sizeof(gr_float));
  my_fields->DII_density = malloc(field_size * sizeof(gr_float));
  my_fields->HDI_density = malloc(field_size * sizeof(gr_float));
  // for metal_cooling = 1
  my_fields->metal_density = malloc(field_size * sizeof(gr_float));

  // volumetric heating rate (provide in units [erg s^-1 cm^-3])
  my_fields->volumetric_heating_rate = malloc(field_size * sizeof(gr_float));
  // specific heating rate (provide in units [egs s^-1 g^-1]
  my_fields->specific_heating_rate = malloc(field_size * sizeof(gr_float));
  my_fields->temperature_floor = malloc(field_size * sizeof(gr_float));

  // radiative transfer ionization / dissociation rate fields (provide in units
  // [1/s])
  my_fields->RT_HI_ionization_rate = malloc(field_size * sizeof(gr_float));
  my_fields->RT_HeI_ionization_rate = malloc(field_size * sizeof(gr_float));
  my_fields->RT_HeII_ionization_rate = malloc(field_size * sizeof(gr_float));
  my_fields->RT_H2_dissociation_rate = malloc(field_size * sizeof(gr_float));
  // radiative transfer heating rate field (provide in units [erg s^-1 cm^-3])
  my_fields->RT_heating_rate = malloc(field_size * sizeof(gr_float));

  // H2 model
  my_fields->H2_self_shielding_length = malloc(field_size * sizeof(gr_float));
  my_fields->H2_custom_shielding_factor = malloc(field_size * sizeof(gr_float));
  my_fields->isrf_habing = malloc(field_size * sizeof(gr_float));

  if (dust_flag) {
    my_fields->dust_density = malloc(field_size * sizeof(gr_float));
    my_fields->He_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->C_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->N_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->O_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Ne_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Mg_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Si_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->S_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Ca_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Fe_gas_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->He_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->C_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->N_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->O_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Ne_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Mg_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Si_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->S_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Ca_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->Fe_dust_metalDensity = malloc(field_size * sizeof(gr_float));
    my_fields->SNe_ThisTimeStep = malloc(field_size * sizeof(gr_float));
  }
  return;
}

/**
 * @brief Free a set of grackle fields from memory. THIS IS ONLY USED FOR
 * DEBUGGING.
 *
 * @param my_fields The target (new) set of grackle particle properties.
 * @param dust_flag Are we using grackle's dust model (Jones, Smith, Dave 2024)?
 */
INLINE static void cooling_grackle_free_fields(grackle_field_data *my_fields,
                                               int dust_flag) {
  free(my_fields->grid_dimension);
  free(my_fields->grid_start);
  free(my_fields->grid_end);

  free(my_fields->density);
  free(my_fields->internal_energy);
  free(my_fields->x_velocity);
  free(my_fields->y_velocity);
  free(my_fields->z_velocity);
  // for primordial_chemistry >= 1
  free(my_fields->HI_density);
  free(my_fields->HII_density);
  free(my_fields->HeI_density);
  free(my_fields->HeII_density);
  free(my_fields->HeIII_density);
  free(my_fields->e_density);
  // for primordial_chemistry >= 2
  free(my_fields->HM_density);
  free(my_fields->H2I_density);
  free(my_fields->H2II_density);
  // for primordial_chemistry >= 3
  free(my_fields->DI_density);
  free(my_fields->DII_density);
  free(my_fields->HDI_density);
  // for metal_cooling = 1
  free(my_fields->metal_density);

  // volumetric heating rate (provide in units [erg s^-1 cm^-3])
  free(my_fields->volumetric_heating_rate);
  // specific heating rate (provide in units [egs s^-1 g^-1]
  free(my_fields->specific_heating_rate);
  free(my_fields->temperature_floor);

  // radiative transfer ionization / dissociation rate fields (provide in units
  // [1/s])
  free(my_fields->RT_HI_ionization_rate);
  free(my_fields->RT_HeI_ionization_rate);
  free(my_fields->RT_HeII_ionization_rate);
  free(my_fields->RT_H2_dissociation_rate);
  // radiative transfer heating rate field (provide in units [erg s^-1 cm^-3])
  free(my_fields->RT_heating_rate);

  // H2 model
  free(my_fields->H2_self_shielding_length);
  free(my_fields->H2_custom_shielding_factor);
  free(my_fields->isrf_habing);

  if (dust_flag) {
    free(my_fields->dust_density);
    free(my_fields->He_gas_metalDensity);
    free(my_fields->C_gas_metalDensity);
    free(my_fields->N_gas_metalDensity);
    free(my_fields->O_gas_metalDensity);
    free(my_fields->Ne_gas_metalDensity);
    free(my_fields->Mg_gas_metalDensity);
    free(my_fields->Si_gas_metalDensity);
    free(my_fields->S_gas_metalDensity);
    free(my_fields->Ca_gas_metalDensity);
    free(my_fields->Fe_gas_metalDensity);
    free(my_fields->He_dust_metalDensity);
    free(my_fields->C_dust_metalDensity);
    free(my_fields->N_dust_metalDensity);
    free(my_fields->O_dust_metalDensity);
    free(my_fields->Ne_dust_metalDensity);
    free(my_fields->Mg_dust_metalDensity);
    free(my_fields->Si_dust_metalDensity);
    free(my_fields->S_dust_metalDensity);
    free(my_fields->Ca_dust_metalDensity);
    free(my_fields->Fe_dust_metalDensity);
    free(my_fields->SNe_ThisTimeStep);
  }
  return;
}
#endif /* SWIFT_COOLING_KIARA_H */
