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
/**
 * @file src/cooling/KIARA/cooling.c
 * @brief Cooling using the GRACKLE 3.x library.
 */

#include <config.h>

/* Some standard headers. */
#include <float.h>
#include <hdf5.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

/* Include header */
#include "cooling.h"

/* Some standard headers. */
#include <assert.h>
#include <fenv.h>
#include <float.h>
#include <math.h>

/* The grackle library itself */
#include "crackle/grackle.h"
#include "crackle_validate.h"
extern chemistry_data *grackle_data;

/* Local includes. */
#include "chemistry.h"
#include "chemistry/KIARA/dust_coagulation.h"
#include "chemistry/KIARA/dust_evolution.h"
#include "chemistry/KIARA/dust_lognormal_collisions.h"
#include "chemistry/KIARA/dust_shattering.h"
#include "clocks.h"
#include "cooling_io.h"
#include "entropy_floor.h"
#include "error.h"
#include "fof.h"
#include "hydro.h"
#include "parser.h"
#include "part.h"
#include "physical_constants.h"
#include "random.h"
#include "star_formation.h"
#include "units.h"

/* crackle's (Grackle's) element arrays (gas_metalDensity, dust_metalDensity,
 * SolarAbundances) hold He, C, N, O, Ne, Mg, Si, S, Ca, Fe: the slot of each
 * of chem5's elements in them, -1 if crackle does not know it */
#define CRACKLE_SLOT_H -1
#define CRACKLE_SLOT_He 0
#define CRACKLE_SLOT_Li -1
#define CRACKLE_SLOT_Be -1
#define CRACKLE_SLOT_B -1
#define CRACKLE_SLOT_C 1
#define CRACKLE_SLOT_N 2
#define CRACKLE_SLOT_O 3
#define CRACKLE_SLOT_F -1
#define CRACKLE_SLOT_Ne 4
#define CRACKLE_SLOT_Na -1
#define CRACKLE_SLOT_Mg 5
#define CRACKLE_SLOT_Al -1
#define CRACKLE_SLOT_Si 6
#define CRACKLE_SLOT_P -1
#define CRACKLE_SLOT_S 7
#define CRACKLE_SLOT_Cl -1
#define CRACKLE_SLOT_Ar -1
#define CRACKLE_SLOT_K -1
#define CRACKLE_SLOT_Ca 8
#define CRACKLE_SLOT_Sc -1
#define CRACKLE_SLOT_Ti -1
#define CRACKLE_SLOT_V -1
#define CRACKLE_SLOT_Cr -1
#define CRACKLE_SLOT_Mn -1
#define CRACKLE_SLOT_Fe 9
#define CRACKLE_SLOT_Co -1
#define CRACKLE_SLOT_Ni -1
#define CRACKLE_SLOT_Cu -1
#define CRACKLE_SLOT_Zn -1
#define CRACKLE_SLOT_Ga -1
#define CRACKLE_SLOT_Ge -1

/* crackle's dust model only knows its own elements */
#define CRACKLE_CHECK_DUST_SLOT(e)                    \
  _Static_assert(CRACKLE_SLOT_##e >= 0, "dust element " #e \
                                        " is not one of crackle's elements");
KIARA_DUST_ELEMENTS(CRACKLE_CHECK_DUST_SLOT)
#undef CRACKLE_CHECK_DUST_SLOT

/**
 * @brief The slot of a tracked element in crackle's element arrays, or -1 if
 * crackle does not know it (it is then left unchanged by crackle).
 *
 * @param elem The #chemistry_element.
 */
__attribute__((always_inline)) INLINE static int cooling_crackle_slot(
    const int elem) {
  static const int slot[chemistry_element_count] = {
#define CRACKLE_SLOT_OF(e) CRACKLE_SLOT_##e,
      KIARA_ELEMENTS(CRACKLE_SLOT_OF)
#undef CRACKLE_SLOT_OF
  };
  return slot[elem];
}

/**
 * @brief Common operations performed on the cooling function at a
 * given time-step or redshift. Predominantly used to read cooling tables
 * above and below the current redshift, if not already read in.
 *
 * Also calls the additional H reionisation energy injection if need be.
 *
 * @param phys_const The physical constants in internal units.
 * @param cosmo The current cosmological model.
 * @param pressure_floor Properties of the pressure floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param s The space data, including a pointer to array of particles
 * @param time The current system time
 */
void cooling_update(const struct phys_const *phys_const,
                    const struct cosmology *cosmo,
                    const struct pressure_floor_props *pressure_floor,
                    struct cooling_function_data *cooling, struct space *s,
                    const double time) {

  /* set current time */
  if (cooling->redshift == -1) {
    cooling->units.a_value = cosmo->a;
  } else {
    cooling->units.a_value = 1. / (1. + cooling->redshift);
  }

  /* Everything crackle needs that depends only on the redshift */
  cooling_prepare_crackle_step(cooling);
}

/**
 * @brief Print the chemical network
 *
 * @param xp The #xpart to print
 */
void cooling_print_fractions(const struct xpart *restrict xp) {

  const struct cooling_xpart_data tmp = xp->cooling_data;
#if COOLING_GRACKLE_MODE > 0
  message("HI %g, HII %g, HeI %g, HeII %g, HeIII %g, e %g", tmp.HI_frac,
          tmp.HII_frac, tmp.HeI_frac, tmp.HeII_frac, tmp.HeIII_frac,
          tmp.e_frac);
#endif

#if COOLING_GRACKLE_MODE > 1
  message("HM %g, H2I %g, H2II %g", tmp.HM_frac, tmp.H2I_frac, tmp.H2II_frac);
#endif

#if COOLING_GRACKLE_MODE > 2
  message("DI %g, DII %g, HDI %g", tmp.DI_frac, tmp.DII_frac, tmp.HDI_frac);
#endif
}

/**
 * @brief Initializes grackle particle quantities
 * assuming purely neutral gas
 *
 * H and He start fully neutral with the particle's element mass fractions,
 * all other species at zero (deuterium at the primordial D/H ratio).
 *
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
__attribute__((always_inline)) INLINE void cooling_grackle_init_part(
    const struct cooling_function_data *cooling, struct part *restrict p,
    struct xpart *restrict xp) {

#if COOLING_GRACKLE_MODE >= 1
  gr_float zero = 1.e-20;
  zero = 0.f;

  /* primordial chemistry >= 1: Start with everything neutral (as in dark ages)
   */
  xp->cooling_data.HI_frac =
      p->chemistry_data.metal_mass_fraction[chemistry_element_H];
  xp->cooling_data.HII_frac = zero;
  xp->cooling_data.HeI_frac =
      p->chemistry_data.metal_mass_fraction[chemistry_element_He];
  xp->cooling_data.HeII_frac = zero;
  xp->cooling_data.HeIII_frac = zero;
  xp->cooling_data.e_frac = xp->cooling_data.HII_frac +
                            0.25 * xp->cooling_data.HeII_frac +
                            0.5 * xp->cooling_data.HeIII_frac;
#endif  // MODE >= 1

#if COOLING_GRACKLE_MODE >= 2
  /* primordial chemistry >= 2 */
  xp->cooling_data.HM_frac = zero;
  xp->cooling_data.H2I_frac = zero;
  xp->cooling_data.H2II_frac = zero;
#endif  // MODE >= 2

#if COOLING_GRACKLE_MODE >= 3
  /* primordial chemistry >= 3 */
  xp->cooling_data.DI_frac = grackle_data->DeuteriumToHydrogenRatio *
                             grackle_data->HydrogenFractionByMass;
  xp->cooling_data.DII_frac = zero;
  xp->cooling_data.HDI_frac = zero;
#endif  // MODE >= 3
}

/**
 * @brief Sets the cooling properties of the (x-)particles to a valid start
 * state.
 *
 * @param phys_const The #phys_const.
 * @param us The #unit_system.
 * @param hydro_props The #hydro_props.
 * @param cosmo The #cosmology.
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
void cooling_first_init_part(const struct phys_const *restrict phys_const,
                             const struct unit_system *restrict us,
                             const struct hydro_props *hydro_props,
                             const struct cosmology *restrict cosmo,
                             const struct cooling_function_data *cooling,
                             struct part *restrict p,
                             struct xpart *restrict xp) {

  xp->cooling_data.radiated_energy = 0.f;

  /* Initialize grackle ionization fractions */
  cooling_grackle_init_part(cooling, p, xp);

  p->cooling_data.subgrid_temp = 0.f;
  p->cooling_data.subgrid_dens = 0.f;
  p->cooling_data.subgrid_fcold = 0.f;
  p->cooling_data.G0 = 0.f;
  p->cooling_data.mixing_layer_cool_time = 0.f;

  /* Initialize dust properties */
#if COOLING_GRACKLE_MODE >= 2
  p->cooling_data.dust_mass = 0.f;
  for (int d = 0; d < dust_element_count; d++) {
    p->cooling_data.dust_mass_fraction[d] = 0.f;
  }
#if KIARA_DUST_N_BINS > 0
  kiara_dust_distribution_zero(p->cooling_data.dust_size_distribution);
  p->cooling_data.dust_aromatic_fraction =
      cooling->dust_aromatisation_time_Myr > 0. ? 0.f : 1.f;
#endif

  p->cooling_data.dust_temperature = 0.f;
#endif
}

/**
 * @brief Perform additional init on the cooling properties of the
 * (x-)particles that requires the density to be known.
 *
 * Nothing to do here.
 *
 * @param phys_const The physical constant in internal units.
 * @param us The unit system.
 * @param hydro_props The properties of the hydro scheme.
 * @param cosmo The current cosmological model.
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
__attribute__((always_inline)) INLINE void cooling_post_init_part(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct hydro_props *hydro_props,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *cooling, const struct part *restrict p,
    struct xpart *restrict xp) {}

/**
 * @brief Returns the total radiated energy by this particle.
 *
 * @param xp The extended particle data
 * @return The total radiated energy (internal units).
 */
float cooling_get_radiated_energy(const struct xpart *restrict xp) {

  return xp->cooling_data.radiated_energy;
}

/**
 * @brief Prints the properties of the cooling model to stdout.
 *
 * @param cooling The properties of the cooling function.
 */
void cooling_print_backend(const struct cooling_function_data *cooling) {

  if (cooling->chemistry.use_grackle == 1) {
    message("Cooling function is 'Grackle', mode = %i",
            cooling->chemistry.primordial_chemistry);
  } else if (cooling->chemistry.use_grackle == 2) {
    message("Cooling function is 'Crackle', mode = %i",
            cooling->chemistry.primordial_chemistry);
  }

  message("CloudyTable = %s", cooling->cloudy_table);
  message("Redshift = %g", cooling->redshift);
  message("UV background flag = %d", cooling->with_uv_background);
  message("Metal cooling flag = %i", cooling->chemistry.metal_cooling);
  message("Metal-line cooling factor = %g", cooling->chemistry.metal_cooling_factor);
  message("Self Shielding flag = %i", cooling->self_shielding_method);
  if (cooling->HeII_reionization_redshift >= 0.)
    message("HeII reionization: UVB HeII photoionization/heating scaled by "
            "0.5 [1 - tanh((z - %g) / %g)]",
            cooling->HeII_reionization_redshift,
            cooling->HeII_reionization_width);
  message("Max subgrid density (internal units) = %g",
          cooling->max_subgrid_density);
  message("Min subgrid density (internal units) = %g",
          cooling->min_subgrid_density);
  message("Min self-shielding length = %g h", cooling->min_shield_h_frac);
  if (cooling->cosmic_ray_ionization_rate_MW > 0.)
    message("Cosmic rays in the subgrid ISM: zeta = %g s^-1 x (sSFR / %g "
            "Gyr^-1), cap %g x MW (0 = none), %g eV heat per ionization",
            cooling->cosmic_ray_ionization_rate_MW, cooling->cosmic_ray_ssfr_MW,
            cooling->cosmic_ray_max_factor,
            cooling->cosmic_ray_heat_per_ionization / 1.60218e-12);
  message("H2 ISRF photodissociation = %d (rate %g s^-1 per G0, dust sigma %g "
          "cm^2); shielding column at mean density = %d",
          cooling->H2_isrf_dissociation, cooling->H2_isrf_dissociation_rate,
          cooling->H2_dust_shielding_cross_section,
          cooling->H2_shield_mean_density);
  message("H2 Sternberg+14 molecular-fraction limit = %d",
          cooling->H2_sternberg_limit);
#if KIARA_DUST_N_BINS > 0
  message(
      "Dust size bins: %d per material (carbonaceous, silicate), radii "
      "%g to %g micron, dust without a size history from %s",
      KIARA_DUST_N_BINS, cooling->dust_grain_sizes[0],
      cooling->dust_grain_sizes[KIARA_DUST_N_BINS - 1],
      cooling->dust_initial_source ? "AGB" : "SNII");
  message(
      "Dust grain collisions in the ISM: coagulation %d, shattering %d "
      "(grain density %g g/cm^3, grain velocities capped at %g x the gas "
      "velocity dispersion)",
      cooling->dust_coagulation, cooling->dust_shattering,
      cooling->dust_grain_density, cooling->dust_collision_velocity_cap);
  if (cooling->dust_coagulation && cooling->dust_coagulation_boost != 1.)
    message("Dust coagulation rate multiplied by %g%s",
            cooling->dust_coagulation_boost,
            cooling->dust_coagulation_boost_molecular
                ? " in the molecular clouds only"
                : "");
  message("Dust grain collisions in %s, grain velocities from %s",
          cooling->dust_collision_phases == 4
              ? "the warm phase, the molecular fraction of the cold phase in "
                "clouds at the star-formation critical density and, averaged "
                "over the star-formation lognormal, the rest of the cold phase"
          : cooling->dust_collision_phases == 3
              ? "the warm phase and, averaged over the star-formation "
                "lognormal, the cold phase of the subgrid ISM"
          : cooling->dust_collision_phases == 1
              ? "the cold and warm phases of the subgrid ISM"
              : "the cold phase of the subgrid ISM",
          cooling->dust_grain_velocity_model == 1 ? "Hirashita & Aoyama (2019)"
                                                  : "Li et al. (2021)");
  if (cooling->dust_grain_velocity_model == 1)
    message("Grain velocity Mach numbers: %g (cold phase), %g (warm ISM)",
            cooling->dust_grain_velocity_mach_cold,
            cooling->dust_grain_velocity_mach_warm);
  message("Dust SN shock destruction: %s",
          cooling->dust_shock_destruction_model == 1
              ? "size-dependent, Hirashita & Aoyama (2019, Eq. 10)"
              : "the same mass fraction of every grain");
  if (cooling->dust_destruction_eff_carbon != cooling->dust_destruction_eff)
    message("Dust SN shock destruction efficiency: %g (carbon), %g (silicate)",
            cooling->dust_destruction_eff_carbon,
            cooling->dust_destruction_eff);
  if (cooling->dust_aromatisation_time_Myr > 0.)
    message(
        "Carbon dust aromatisation by UV: %g Myr at G0 = 1; ISM reversion at "
        "G* = %g (equilibrium share G0 / (G0 + G*))",
        cooling->dust_aromatisation_time_Myr,
        cooling->dust_aromatic_balance_G0);
  if (cooling->dust_aromatisation_time_Myr > 0. &&
      cooling->dust_aromatic_Z_threshold > 0.)
    message(
        "Aromatic share suppressed below Z_c = %g Zsun: equilibrium share "
        "S(Z) G0 / (G0 + G*), S = 1 / (1 + (Z_c / Z)^4)",
        cooling->dust_aromatic_Z_threshold);
  if (!(cooling->dust_aromatisation_time_Myr > 0.))
    message("Carbon dust aromatisation: not tracked (all carbon aromatic)");
  if (cooling->dust_carbon_growth_Z_threshold > 0. &&
      cooling->dust_carbon_growth_Z_width > 0.)
    message(
        "Carbon dust growth suppressed below Z_c = %g Zsun: accretion rate "
        "times S = 1 / (1 + exp((Z_c - Z) / dZ)), dZ = %g Zsun",
        cooling->dust_carbon_growth_Z_threshold,
        cooling->dust_carbon_growth_Z_width);
  else if (cooling->dust_carbon_growth_Z_threshold > 0.)
    message(
        "Carbon dust growth suppressed below Z_c = %g Zsun: accretion rate "
        "times S = 1 / (1 + (Z_c / Z)^4)",
        cooling->dust_carbon_growth_Z_threshold);
  if (cooling->dust_carbon_growth_tau_threshold > 0.)
    message(
        "Carbon dust growth suppressed below tau_c = %g (LW dust optical depth "
        "of the H2 shielding column): accretion rate times "
        "S = 1 / (1 + (tau_c / tau_d)^2)",
        cooling->dust_carbon_growth_tau_threshold);
  if (cooling->dust_carbon_growth_boost != 1.)
    message("Carbon dust growth by accretion multiplied by %g",
            cooling->dust_carbon_growth_boost);
#endif
  message(
      "Dust growth by accretion in the subgrid ISM: in its cold phase "
      "(fraction f_c of each step), when colder than the star-formation "
      "threshold temperature");
  message("Thermal time = %g", cooling->thermal_time);
  message("Specific Heating Rates flag = %i",
          cooling->provide_specific_heating_rates);
  message("Volumetric Heating Rates flag = %i",
          cooling->provide_volumetric_heating_rates);
  message("Units:");
  message("\tComoving = %i", cooling->units.comoving_coordinates);
  message("\tLength = %g", cooling->units.length_units);
  message("\tNumber Density = %g", cooling->units.density_units);
  message("\tTime = %g", cooling->units.time_units);
  message("\tScale Factor = %g (units: %g)", cooling->units.a_value,
          cooling->units.a_units);
}

#if COOLING_GRACKLE_MODE >= 1
/**
 * @brief Copy the primordial (H, He, e) species of a #xpart to the grackle
 * data.
 *
 * The species densities are the stored mass fractions times the density, and
 * are kept in species_densities, which the grackle data point to.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 * @param species_densities Buffer holding the densities passed to grackle.
 */
void cooling_copy_to_grackle1(grackle_field_data *data, const struct part *p,
                              const struct xpart *xp, gr_float rho,
                              gr_float species_densities[N_SPECIES]) {
  /* HI */
  species_densities[0] = xp->cooling_data.HI_frac * rho;
  data->HI_density = &species_densities[0];

  /* HII */
  species_densities[1] = xp->cooling_data.HII_frac * rho;
  data->HII_density = &species_densities[1];

  /* HeI */
  species_densities[2] = xp->cooling_data.HeI_frac * rho;
  data->HeI_density = &species_densities[2];

  /* HeII */
  species_densities[3] = xp->cooling_data.HeII_frac * rho;
  data->HeII_density = &species_densities[3];

  /* HeIII */
  species_densities[4] = xp->cooling_data.HeIII_frac * rho;
  data->HeIII_density = &species_densities[4];

  /* electrons */
  species_densities[5] = xp->cooling_data.e_frac * rho;
  data->e_density = &species_densities[5];
}
#else
/**
 * @brief Copy the primordial species to the grackle data (none in mode 0).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 * @param species_densities Buffer holding the densities passed to grackle.
 */
void cooling_copy_to_grackle1(grackle_field_data *data, const struct part *p,
                              const struct xpart *xp, gr_float rho,
                              gr_float species_densities[N_SPECIES]) {
  data->HI_density = NULL;
  data->HII_density = NULL;
  data->HeI_density = NULL;
  data->HeII_density = NULL;
  data->HeIII_density = NULL;
  data->e_density = NULL;
}
#endif

#if COOLING_GRACKLE_MODE >= 2
/**
 * @brief The H2 self-shielding length passed to crackle (physical internal
 * units).
 *
 * The length is rho/|grad rho|, limited to [min_shield_h_frac h, kernel_gamma
 * h]. crackle multiplies it by the density it evolves, which for subgrid ISM
 * particles is the cold-cloud density. With H2_shield_mean_density the length
 * is scaled by rho_mean / rho_subgrid, so the column is the particle's mean
 * density times the length (the gas column across the particle), not a
 * cloud-density column over kpc scales.
 *
 * @param p The #part.
 * @param cooling The #cooling_function_data used in the run.
 */
static double cooling_H2_shielding_length(
    const struct part *p, const struct cooling_function_data *cooling) {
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
  double L = L_eff_com * cooling->units.a_value;

  /* crackle evolves subgrid particles at the cold-cloud density (see
   * cooling_copy_to_grackle) */
  const int subgrid = p->cooling_data.subgrid_temp > 0. &&
                      p->cooling_data.subgrid_fcold > 1.e-6 &&
                      p->cooling_data.subgrid_dens > 0.f;
  if (cooling->H2_shield_mean_density && subgrid) {
    const double a = cooling->units.a_value;
    const double rho_phys = rho_com / (a * a * a);
    L *= rho_phys / p->cooling_data.subgrid_dens;
  }
  return L;
}

/**
 * @brief Copy the H2 species and the dust-model inputs of a particle to the
 * grackle data.
 *
 * With the dust model on, this also passes the dust density, the number of
 * SNe in this step, the interstellar radiation field G0 (-1 outside the
 * subgrid ISM), the H2 self-shielding length (rho/|grad rho|, limited to
 * [min_shield_h_frac h, kernel_gamma h]) and the gas and dust element
 * densities, and sets the slot in which crackle returns its dust temperature.
 * Requires the metal density (species_densities[12]) to be set.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param cooling The #cooling_function_data used in the run.
 * @param SNe_count The number of SNe the particle uses in this call.
 * @param rho The particle density (grackle units).
 * @param species_densities Buffer holding the densities passed to grackle.
 */
void cooling_copy_to_grackle2(
    grackle_field_data *data, const struct part *p, const struct xpart *xp,
    const struct cooling_function_data *restrict cooling,
    const double SNe_count, gr_float rho,
    gr_float species_densities[N_SPECIES]) {
  /* HM */
  species_densities[6] = xp->cooling_data.HM_frac * rho;
  data->HM_density = &species_densities[6];

  /* H2I */
  species_densities[7] = xp->cooling_data.H2I_frac * rho;
  data->H2I_density = &species_densities[7];

  /* H2II */
  species_densities[8] = xp->cooling_data.H2II_frac * rho;
  data->H2II_density = &species_densities[8];

  /* Dust model */
  if (cooling->use_grackle_dust_evol == 1) {
    /* Load dust and metal info */
    species_densities[20] =
        p->cooling_data.dust_mass / p->mass * species_densities[12];
    data->dust_density = &species_densities[20];
    /* The number of SNe the particle uses in this call, per volume */
    species_densities[21] = SNe_count / p->mass * species_densities[12];

    // if (species_densities[21] > 1.e15) message("SNe_density: %g %g %g
    // %g\n",p->mass, species_densities[12], p->feedback_data.SNe_ThisTimeStep,
    // species_densities[21]);
    data->SNe_ThisTimeStep = &species_densities[21];
    // if( chemistry_get_total_metal_mass_fraction_for_cooling(p)>0.f)
    // message("Zsm= %g Zp= %g Z= %g Zd=
    // %g",chemistry_get_total_metal_mass_fraction_for_cooling(p),
    // p->chemistry_data.metal_mass_fraction_total, species_densities[19],
    // species_densities[20]);

    /* ISRF in Habing units; -1 - G0 == non-ISM (see cooling_crackle_isrf) */
    species_densities[22] = cooling_crackle_isrf(p, cooling);

    data->isrf_habing = &species_densities[22];

    species_densities[23] = cooling_H2_shielding_length(p, cooling);
    data->H2_self_shielding_length = &species_densities[23];

    /* Load gas metallicities */
    /* (by crackle slot: gas He..Fe in 25..34, dust in 36..45) */
    for (int k = 24; k < 46; k++) species_densities[k] = 0.;
    for (int i = 0; i < chemistry_element_count; i++) {
      const int slot = cooling_crackle_slot(i);
      if (slot < 0) continue;
      species_densities[25 + slot] = max(
          p->chemistry_data.metal_mass_fraction[i] * species_densities[12], 0.);
    }
    for (int d = 0; d < dust_element_count; d++) {
      const int slot = cooling_crackle_slot(chemistry_element_of_dust(d));
      species_densities[36 + slot] =
          max(p->cooling_data.dust_mass_fraction[d] * species_densities[20], 0);
      // if (i>0) printf("dust densities: %d %g %g
      // %g\n",i,species_densities[23+chemistry_element_count+i],species_densities[23+chemistry_element_count+i]/data->dust_density[0],p->cooling_data.dust_mass_fraction[i]*p->mass
      // / p->cooling_data.dust_mass);
    }

    data->He_gas_metalDensity = &species_densities[25];
    data->C_gas_metalDensity = &species_densities[26];
    data->N_gas_metalDensity = &species_densities[27];
    data->O_gas_metalDensity = &species_densities[28];
    data->Ne_gas_metalDensity = &species_densities[29];
    data->Mg_gas_metalDensity = &species_densities[30];
    data->Si_gas_metalDensity = &species_densities[31];
    data->S_gas_metalDensity = &species_densities[32];
    data->Ca_gas_metalDensity = &species_densities[33];
    data->Fe_gas_metalDensity = &species_densities[34];
    /* Load dust metallicities */
    data->He_dust_metalDensity = &species_densities[36];
    data->C_dust_metalDensity = &species_densities[37];
    data->N_dust_metalDensity = &species_densities[38];
    data->O_dust_metalDensity = &species_densities[39];
    data->Ne_dust_metalDensity = &species_densities[40];
    data->Mg_dust_metalDensity = &species_densities[41];
    data->Si_dust_metalDensity = &species_densities[42];
    data->S_dust_metalDensity = &species_densities[43];
    data->Ca_dust_metalDensity = &species_densities[44];
    data->Fe_dust_metalDensity = &species_densities[45];

    /* Dust temperature returned by crackle (unchanged if not computed) */
    species_densities[46] = p->cooling_data.dust_temperature;
    data->dust_temperature = &species_densities[46];
  } else {
    data->dust_density = NULL;
    data->SNe_ThisTimeStep = NULL;
    data->isrf_habing = NULL;
    data->He_gas_metalDensity = NULL;
    data->C_gas_metalDensity = NULL;
    data->N_gas_metalDensity = NULL;
    data->O_gas_metalDensity = NULL;
    data->Ne_gas_metalDensity = NULL;
    data->Mg_gas_metalDensity = NULL;
    data->Si_gas_metalDensity = NULL;
    data->S_gas_metalDensity = NULL;
    data->Ca_gas_metalDensity = NULL;
    data->Fe_gas_metalDensity = NULL;
    data->He_dust_metalDensity = NULL;
    data->C_dust_metalDensity = NULL;
    data->N_dust_metalDensity = NULL;
    data->O_dust_metalDensity = NULL;
    data->Ne_dust_metalDensity = NULL;
    data->Mg_dust_metalDensity = NULL;
    data->Si_dust_metalDensity = NULL;
    data->S_dust_metalDensity = NULL;
    data->Ca_dust_metalDensity = NULL;
    data->Fe_dust_metalDensity = NULL;
  }
}
#else
/**
 * @brief Copy the H2 species to the grackle data (none below mode 2).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param cooling The #cooling_function_data used in the run.
 * @param SNe_count The number of SNe the particle uses in this call.
 * @param rho The particle density (grackle units).
 * @param species_densities Buffer holding the densities passed to grackle.
 */
void cooling_copy_to_grackle2(
    grackle_field_data *data, const struct part *p, const struct xpart *xp,
    const struct cooling_function_data *restrict cooling,
    const double SNe_count, gr_float rho,
    gr_float species_densities[N_SPECIES]) {
  data->HM_density = NULL;
  data->H2I_density = NULL;
  data->H2II_density = NULL;
}
#endif

#if COOLING_GRACKLE_MODE >= 3
/**
 * @brief Copy the deuterium species of a #xpart to the grackle data.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 * @param species_densities Buffer holding the densities passed to grackle.
 */
void cooling_copy_to_grackle3(grackle_field_data *data, const struct part *p,
                              const struct xpart *xp, gr_float rho,
                              gr_float species_densities[N_SPECIES]) {
  /* DI */
  species_densities[9] = xp->cooling_data.DI_frac * rho;
  data->DI_density = &species_densities[9];

  /* DII */
  species_densities[10] = xp->cooling_data.DII_frac * rho;
  data->DII_density = &species_densities[10];

  /* HDI */
  species_densities[11] = xp->cooling_data.HDI_frac * rho;
  data->HDI_density = &species_densities[11];
}
#else
/**
 * @brief Copy the deuterium species to the grackle data (none below mode 3).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 * @param species_densities Buffer holding the densities passed to grackle.
 */
void cooling_copy_to_grackle3(grackle_field_data *data, const struct part *p,
                              const struct xpart *xp, gr_float rho,
                              gr_float species_densities[N_SPECIES]) {
  data->DI_density = NULL;
  data->DII_density = NULL;
  data->HDI_density = NULL;
}
#endif

#if COOLING_GRACKLE_MODE >= 1
/**
 * @brief Copy the primordial (H, He, e) species from the grackle data back
 * to the mass fractions of a #xpart.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 */
void cooling_copy_from_grackle1(grackle_field_data *data, const struct part *p,
                                struct xpart *xp, gr_float rho) {

  const double rhoinv = 1.f / rho;
  /* HI */
  xp->cooling_data.HI_frac = *data->HI_density * rhoinv;

  /* HII */
  xp->cooling_data.HII_frac = *data->HII_density * rhoinv;

  /* HeI */
  xp->cooling_data.HeI_frac = *data->HeI_density * rhoinv;

  /* HeII */
  xp->cooling_data.HeII_frac = *data->HeII_density * rhoinv;

  /* HeIII */
  xp->cooling_data.HeIII_frac = *data->HeIII_density * rhoinv;

  /* e */
  xp->cooling_data.e_frac = *data->e_density * rhoinv;
}
#else
/**
 * @brief Copy the primordial species from the grackle data (none in mode 0).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 */
void cooling_copy_from_grackle1(grackle_field_data *data, const struct part *p,
                                struct xpart *xp, gr_float rho) {}
#endif

#if COOLING_GRACKLE_MODE >= 2
/**
 * @brief Copy the H2 species and, with the dust model on, the evolved gas
 * metal and dust masses from the grackle data back to the particle.
 *
 * The gas element mass fractions and total metallicity are overwritten with
 * grackle's values (which include dust growth and destruction), and the dust
 * mass and per-element dust mass fractions are updated (index 0 holds the
 * total).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param cooling The #cooling_function_data used in the run.
 * @param rho The particle density (grackle units).
 */
void cooling_copy_from_grackle2(
    grackle_field_data *data, struct part *p, struct xpart *xp,
    const struct cooling_function_data *restrict cooling, gr_float rho) {
  double rhoinv = 1.f / rho;

  /* HM */
  xp->cooling_data.HM_frac = *data->HM_density * rhoinv;
  /* H2I */
  xp->cooling_data.H2I_frac = *data->H2I_density * rhoinv;
  /* H2II */
  xp->cooling_data.H2II_frac = *data->H2II_density * rhoinv;

  /* Dust model */
  if (cooling->use_grackle_dust_evol == 1) {
    /* Load gas metallicities */
    p->chemistry_data.metal_mass_fraction_total = *data->metal_density * rhoinv;
    const gr_float *rhogas[NUM_METAL_SPECIES_GRACKLE] = {
        data->He_gas_metalDensity, data->C_gas_metalDensity,
        data->N_gas_metalDensity,  data->O_gas_metalDensity,
        data->Ne_gas_metalDensity, data->Mg_gas_metalDensity,
        data->Si_gas_metalDensity, data->S_gas_metalDensity,
        data->Ca_gas_metalDensity, data->Fe_gas_metalDensity};
    for (int i = 0; i < chemistry_element_count; i++) {
      const int slot = cooling_crackle_slot(i);
      if (slot >= 0)
        p->chemistry_data.metal_mass_fraction[i] = *rhogas[slot] * rhoinv;
    }

    /* Dust temperature used by crackle */
    p->cooling_data.dust_temperature = *data->dust_temperature;

    /* Load dust metallicities */
    p->cooling_data.dust_mass = *data->dust_density * p->mass * rhoinv;

    if (p->cooling_data.dust_mass > 0.5 * p->mass) {
      warning("DUST > METALS Mg=%g Zg=%g mdust=%g mmet=%g\n", p->mass,
              chemistry_get_total_metal_mass_fraction_for_cooling(p),
              p->cooling_data.dust_mass,
              p->mass * chemistry_get_total_metal_mass_fraction_for_cooling(p));
    }

    if (*data->dust_density > 0.f) {
      rhoinv = 1. / *data->dust_density;

      const double rhodust[chemistry_element_count - 1] = {
          *data->He_dust_metalDensity, *data->C_dust_metalDensity,
          *data->N_dust_metalDensity,  *data->O_dust_metalDensity,
          *data->Ne_dust_metalDensity, *data->Mg_dust_metalDensity,
          *data->Si_dust_metalDensity, *data->S_dust_metalDensity,
          *data->Ca_dust_metalDensity, *data->Fe_dust_metalDensity};

      /* no Helium metal density */
      assert(rhodust[0] == 0.);

      for (int d = 0; d < dust_element_count; d++) {
        p->cooling_data.dust_mass_fraction[d] =
            rhodust[cooling_crackle_slot(chemistry_element_of_dust(d))] *
            rhoinv;
      }
    } else {
      for (int d = 0; d < dust_element_count; d++) {
        p->cooling_data.dust_mass_fraction[d] = 0.f;
      }
    }
  }
}
#else
/**
 * @brief Copy the H2 species from the grackle data (none below mode 2).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param cooling The #cooling_function_data used in the run.
 * @param rho The particle density (grackle units).
 */
void cooling_copy_from_grackle2(
    grackle_field_data *data, struct part *p, struct xpart *xp,
    const struct cooling_function_data *restrict cooling, gr_float rho) {}
#endif

#if COOLING_GRACKLE_MODE > 2
/**
 * @brief Copy the deuterium species from the grackle data back to a #xpart.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 */
void cooling_copy_from_grackle3(grackle_field_data *data, const struct part *p,
                                struct xpart *xp, gr_float rho) {

  const double rhoinv = 1.f / rho;
  /* DI */
  xp->cooling_data.DI_frac = *data->DI_density * rhoinv;

  /* DII */
  xp->cooling_data.DII_frac = *data->DII_density * rhoinv;

  /* HDI */
  xp->cooling_data.HDI_frac = *data->HDI_density * rhoinv;
}
#else
/**
 * @brief Copy the deuterium species from the grackle data (none below mode
 * 3).
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param rho The particle density (grackle units).
 */
void cooling_copy_from_grackle3(grackle_field_data *data, const struct part *p,
                                struct xpart *xp, gr_float rho) {}
#endif

/**
 * @brief Check that a value is finite (not NaN or inf) from its bits.
 *
 * fpclassify()/isfinite() are folded to "always finite" under -ffast-math
 * (-ffinite-math-only), so test the exponent bits directly instead.
 *
 * @param x The value to check.
 * @return 1 if x is finite, 0 if it is NaN or infinite.
 */
static INLINE int cooling_value_is_finite(const gr_float x) {
#ifdef GRACKLE_FLOAT_4
  uint32_t bits;
  memcpy(&bits, &x, sizeof(bits));
  return ((bits >> 23) & 0xff) != 0xff;
#else
  uint64_t bits;
  memcpy(&bits, &x, sizeof(bits));
  return ((bits >> 52) & 0x7ff) != 0x7ff;
#endif
}

/**
 * @brief Cosmic-ray ionization and heating rates of a particle's cold phase.
 *
 * The rate per H atom is cosmic_ray_ionization_rate_MW scaled linearly with
 * the host galaxy sSFR relative to the Milky Way's (capped at
 * cosmic_ray_max_factor times the MW rate if that is > 0). Cosmic rays act
 * only in the subgrid ISM (as the ISRF); elsewhere both rates are 0.
 *
 * @param p The particle.
 * @param cooling The cooling properties.
 * @param mode The cooling_copy_to_grackle() mode (1 = cooling time: none).
 * @param zeta_code (return) Ionization rate per H atom (1 / internal time).
 * @param heat_cgs (return) Heating rate per neutral H atom (erg/s).
 */
static void cooling_cosmic_ray_rates(
    const struct part *p, const struct cooling_function_data *cooling,
    const int mode, gr_float *zeta_code, gr_float *heat_cgs) {
  *zeta_code = 0.;
  *heat_cgs = 0.;
  if (cooling->cosmic_ray_ionization_rate_MW <= 0. || mode == 1) return;
  if (p->cooling_data.subgrid_temp <= 0.f ||
      p->cooling_data.subgrid_fcold <= 1.e-6)
    return;
  /* Host galaxy sSFR in Gyr^-1 */
  const double ssfr_Gyr =
      fmax(p->galaxy_data.specific_sfr, 0.f) * 1.e3 / cooling->time_to_Myr;
  double factor = ssfr_Gyr / cooling->cosmic_ray_ssfr_MW;
  if (cooling->cosmic_ray_max_factor > 0.)
    factor = fmin(factor, cooling->cosmic_ray_max_factor);
  const double zeta_cgs = cooling->cosmic_ray_ionization_rate_MW * factor;
  *zeta_code = zeta_cgs * cooling->units.time_units;
  *heat_cgs = zeta_cgs * cooling->cosmic_ray_heat_per_ionization;
}

#ifdef CRACKLE_VALIDATE_DIRECT
/*! The crackle input state of the last field-path and direct-path calls of
 * this thread */
static __thread grackle_part_data crackle_dbg_gp_fields, crackle_dbg_gp_direct;

/*! If set, the field path runs on these inputs instead of its own */
static __thread int crackle_dbg_override = 0;

/*! Number of crackle inputs that differed at round-off level */
static long long crackle_dbg_n_roundoff = 0;

/**
 * @brief Give the field path the inputs of the direct path.
 *
 * Under -ffast-math the two copies of the input preparation may round
 * differently (e.g. the float sum in cooling_get_inverse_mu()), so the
 * inputs are compared to round-off separately and everything after them
 * bit for bit.
 */
static void cooling_crackle_override_fields(const grackle_part_data *gp,
                                            gr_float *sd, gr_float *iact) {
  for (int i = 0; i < 9; i++) {
    const gr_float v[9] = {gp->HI_density,   gp->HII_density,
                           gp->HeI_density,  gp->HeII_density,
                           gp->HeIII_density, gp->e_density,
                           gp->HM_density,   gp->H2I_density,
                           gp->H2II_density};
    sd[i] = v[i];
  }
  sd[12] = gp->density;
  sd[13] = gp->internal_energy;
  sd[14] = gp->temperature_floor;
  sd[15] = gp->specific_heating_rate;
  sd[16] = gp->x_velocity;
  sd[17] = gp->y_velocity;
  sd[18] = gp->z_velocity;
  sd[19] = gp->metal_density;
  sd[20] = gp->dust_density;
  sd[21] = gp->SNe_density;
  sd[22] = gp->isrf_habing;
  sd[23] = gp->H2_self_shielding_length;
  sd[47] = gp->cr_ionization_rate;
  sd[48] = gp->cr_heating_rate;
  for (int i = 0; i < NUM_METAL_SPECIES_GRACKLE; i++) {
    sd[25 + i] = gp->gas_metalDensity[i];
    sd[36 + i] = gp->dust_metalDensity[i];
  }
  if (iact != NULL) {
    iact[0] = gp->RT_heating_rate;
    iact[1] = gp->RT_HI_ionization_rate;
    iact[2] = gp->RT_HeI_ionization_rate;
    iact[3] = gp->RT_HeII_ionization_rate;
    iact[4] = gp->RT_H2_dissociation_rate;
  }
}

/**
 * @brief Make the following cooling_copy_to_grackle() calls of this thread
 * use the inputs of its last cooling_copy_to_crackle() call (1) or not (0).
 */
void cooling_crackle_override_inputs(int on) { crackle_dbg_override = on; }

/**
 * @brief Compare the crackle inputs of the field and direct paths: stop if
 * any differs by more than round-off, count those that differ by round-off.
 */
void cooling_crackle_compare_inputs(long long id) {
  const grackle_part_data *g1 = &crackle_dbg_gp_fields;
  const grackle_part_data *g2 = &crackle_dbg_gp_direct;
  if (g1->grid_rank != g2->grid_rank || g1->grid_end != g2->grid_end ||
      g1->id != g2->id)
    error("crackle direct validation: id=%lld grid/id inputs differ", id);
  const double *d1 = &g1->density;
  const double *d2 = &g2->density;
  const size_t n =
      (sizeof(grackle_part_data) - offsetof(grackle_part_data, density)) /
      sizeof(double);
  const size_t k_shield = (offsetof(grackle_part_data, f_shield) -
                           offsetof(grackle_part_data, density)) /
                          sizeof(double);
  /* The RT rates are compared after the call (cooling_copy_to_grackle()
   * builds them for the instance with use_radiative_transfer) */
  const size_t k_rt0 = (offsetof(grackle_part_data, RT_heating_rate) -
                        offsetof(grackle_part_data, density)) /
                       sizeof(double);
  const size_t k_rt1 = (offsetof(grackle_part_data, RT_H2_dissociation_rate) -
                        offsetof(grackle_part_data, density)) /
                       sizeof(double);
  int nroundoff = 0;
  for (size_t k = 0; k < n; k++) {
    if (k == k_shield) continue; /* set by crackle */
    if (k >= k_rt0 && k <= k_rt1) continue;
    if (memcmp(&d1[k], &d2[k], sizeof(double)) == 0) continue;
    const double a = d1[k], b = d2[k];
    if (fabs(a - b) <= 1.e-6 * fmax(fabs(a), fabs(b))) {
      nroundoff++;
      continue;
    }
    error("crackle direct validation: id=%lld input at gp offset %zu "
          "(density %zu, internal_energy %zu, gas_metalDensity %zu) "
          "fields %.17g direct %.17g",
          id, offsetof(grackle_part_data, density) + k * sizeof(double),
          offsetof(grackle_part_data, density),
          offsetof(grackle_part_data, internal_energy),
          offsetof(grackle_part_data, gas_metalDensity), a, b);
  }
  if (nroundoff > 0) {
    const long long n_tot =
        atomic_add(&crackle_dbg_n_roundoff, (long long)nroundoff) + nroundoff;
    /* Report the 1st, 2nd, 4th, 8th... */
    if ((n_tot & (n_tot - 1)) == 0 || nroundoff > 1)
      message("crackle direct validation: inputs differing at round-off "
              "level so far: %lld (id=%lld, %d in this call)",
              n_tot, id, nroundoff);
  }
}
#endif

/**
 * @brief Fill the grackle data for a single particle.
 *
 * The grackle data point into species_densities and iact_rates, so these
 * must stay alive (in the caller's scope) until the grackle call is done.
 *
 * The density, internal energy and temperature floor depend on the case:
 * - mode 1 (cooling time): the particle's own density and energy, CMB
 *   floor, no heating and no UV background;
 * - gas outside the subgrid ISM (or with a negligible cold fraction): the
 *   particle's density and energy, the warm-ISM EoS temperature as the floor
 *   and the hydro du/dt as specific heating rate;
 * - subgrid ISM gas: the cold-cloud density and subgrid temperature, the CMB
 *   floor, and the hydro du/dt only if ism_adiabatic_heating_method == 1.
 * Errors if any value passed to grackle is not finite.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param cooling The #cooling_function_data used in the run.
 * @param p The #part.
 * @param xp The #xpart.
 * @param SNe_count The number of SNe the particle uses in this call.
 * @param T_warm The warm-ISM EoS temperature of the particle (K).
 * @param species_densities Buffer holding the values passed to grackle.
 * @param iact_rates The RT heating and ionisation rates passed to grackle.
 * @param mode The grackle driver mode (1 = cooling time).
 */
void cooling_copy_to_grackle(
    grackle_field_data *data, const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling, const struct part *p,
    const struct xpart *xp, const double SNe_count, const double T_warm,
    gr_float species_densities[N_SPECIES], gr_float *iact_rates, int mode) {

  /* Grid description for a single particle. Grackle only reads these, so
   * they are shared read-only (no per-call allocation). grid_end[0] = -1
   * signals crackle to turn off the UVB (used for cooling times). */
  static int grid_dimension[GRACKLE_RANK] = {GRACKLE_NPART, 1, 1};
  static int grid_start[GRACKLE_RANK] = {0, 0, 0};
  static int grid_end[GRACKLE_RANK] = {GRACKLE_NPART - 1, 0, 0};
  static int grid_end_no_uvb[GRACKLE_RANK] = {-1, 0, 0};

  /* Start from a clean struct so any field not set below is NULL rather
   * than garbage (callers' stack structs are uninitialized) */
  memset(data, 0, sizeof(*data));

  int i;
  /* set values */
  /* grid */
  data->grid_dx = 0.f;
  data->grid_rank = GRACKLE_RANK;
  data->grid_dimension = grid_dimension;
  data->grid_start = grid_start;
  data->grid_end = grid_end;

  /* get particle density, internal energy in
     physical coordinates (still code units) */
  double T_subgrid = cooling_get_subgrid_temperature(p, xp);
  /* mode 1 is cooling time, here we want non-subgrid values in all cases */
  if (mode == 1) {
    species_densities[12] = hydro_get_physical_density(p, cosmo);
    species_densities[13] = hydro_get_physical_internal_energy(p, xp, cosmo);
    species_densities[14] = cooling->T_CMB_0 * (1.f + cosmo->z);
    species_densities[15] = 0.f;
    data->grid_end = grid_end_no_uvb;  // signals crackle to turn off UVB
  }
  /* non-subgrid case, here we set the floor temperature
   * by the EoS (if applicable).  Note the cold fraction has a small
   * limit otherwise one can get underflows in crackle. */
  else if (p->cooling_data.subgrid_temp == 0. ||
           p->cooling_data.subgrid_fcold <= 1.e-6) {
    species_densities[12] = hydro_get_physical_density(p, cosmo);
    species_densities[13] = hydro_get_physical_internal_energy(p, xp, cosmo);
    species_densities[14] = T_warm;
    /* specific_heating_rate has to be in cgs units;
       no unit conversion done within grackle */
    species_densities[15] =
        hydro_get_physical_internal_energy_dt(p, cosmo) * cooling->dudt_units;
  }
  /* subgrid ISM case, use subgrid ISM values and set floor by T_CMB */
  else {
    /* Physical sub-grid (cold-cloud) density */
    species_densities[12] = cooling_get_subgrid_density(p, xp);
    /* Physical internal energy */
    species_densities[13] = cooling_convert_temp_to_u(
        T_subgrid, xp->cooling_data.e_frac, cooling, p, xp);
    /* CMB temp is floor*/
    species_densities[14] = cooling->T_CMB_0 * (1.f + cosmo->z);
    /* If tracking H2, turn off specific heating rate in ISM. */
    species_densities[15] = 0.f;
    if (cooling->ism_adiabatic_heating_method == 1) {
      species_densities[15] +=
          hydro_get_physical_internal_energy_dt(p, cosmo) * cooling->dudt_units;
    }
  }
  /* load into grackle structure */
  data->density = &species_densities[12];
  data->internal_energy = &species_densities[13];
  data->temperature_floor = &species_densities[14];
  data->specific_heating_rate = &species_densities[15];

  /* velocity (maybe not needed?) */
  species_densities[16] = xp->v_full[0] * cosmo->a_inv;
  species_densities[16] = (int)p->id;
  species_densities[17] = xp->v_full[1] * cosmo->a_inv;
  species_densities[18] = xp->v_full[2] * cosmo->a_inv;
  data->x_velocity = &species_densities[16];
  data->y_velocity = &species_densities[17];
  data->z_velocity = &species_densities[18];

  cooling_copy_to_grackle1(data, p, xp, species_densities[12],
                           species_densities);
  cooling_copy_to_grackle2(data, p, xp, cooling, SNe_count,
                           species_densities[12], species_densities);
  cooling_copy_to_grackle3(data, p, xp, species_densities[12],
                           species_densities);

  /* In the subgrid ISM, RT photons are absorbed by the cold clouds only
   * (see rt_do_thermochemistry_with_subgrid), and the warm medium is taken
   * to be ionized: no RT heating and ionisation in the subgrid ISM */
  if (p->cooling_data.subgrid_temp > 0.f) {
    for (i = 0; i < 5; i++) iact_rates[i] = 0.f;
  }

  /*const double Ephot_cgs = p->rt_data.radiation[0].energy_density *
  p->geometry.volume * cooling->energy_units; if (Ephot_cgs > 1.e60) {
    message("IACT: z=%g id=%lld nH=%g T=%g tdec=%g %d SFR=%g RTheat=%g fluxE=%g
  Eph=%g Edens=%g V=%g h=%g Eunit=%g", cosmo->z, p->id, nH,
  cooling_convert_u_to_temp(species_densities[13], xp->cooling_data.e_frac,
  cooling, p), p->feedback_data.decoupling_delay_time, p->decoupled,
  p->sf_data.SFR, iact_rates[0], p->rt_data.flux[0].energy, Ephot_cgs,
  p->rt_data.radiation[0].energy_density, p->geometry.volume, p->h,
  cooling->energy_units);
  }*/

  /* RT heating and ionisation rates */
  data->RT_heating_rate = &iact_rates[0];
  data->RT_HI_ionization_rate = &iact_rates[1];
  data->RT_HeI_ionization_rate = &iact_rates[2];
  data->RT_HeII_ionization_rate = &iact_rates[3];
  data->RT_H2_dissociation_rate = &iact_rates[4];

  species_densities[19] =
      chemistry_get_total_metal_mass_fraction_for_cooling(p) *
      species_densities[12];
  data->metal_density = &species_densities[19];

#if COOLING_GRACKLE_MODE >= 2
  /* Cosmic-ray ionization and heating (subgrid ISM only) */
  cooling_cosmic_ray_rates(p, cooling, mode, &species_densities[47],
                           &species_densities[48]);
  data->cr_ionization_rate = &species_densities[47];
  data->cr_heating_rate = &species_densities[48];
#endif

  for (i = 0; i < N_SPECIES; i++) {
    if (!cooling_value_is_finite(species_densities[i])) {
      error(
          "Passing a non-finite value to grackle! "
          "i=%d / %d, species_densities[i]=%g\n",
          i, N_SPECIES, species_densities[i]);
    }
  }
#ifdef CRACKLE_VALIDATE_DIRECT
  /* The inputs crackle builds from these fields (with this run's cooling
   * chemistry flags, as cooling_copy_to_crackle() uses) */
  memset(&crackle_dbg_gp_fields, 0, sizeof(grackle_part_data));
  crackle_fields_to_part(data, &crackle_dbg_gp_fields,
                         (chemistry_data *)&cooling->chemistry);
  if (crackle_dbg_override)
    cooling_crackle_override_fields(&crackle_dbg_gp_direct, species_densities,
                                    iact_rates);
#endif
}

/**
 * @brief Copy the evolved species (and dust/metals) from the grackle data
 * back to the particle.
 *
 * @param data The grackle_field_data structure from grackle.
 * @param p The #part.
 * @param xp The #xpart.
 * @param cooling The #cooling_function_data used in the run.
 * @param rho The particle density passed to grackle (grackle units).
 */
void cooling_copy_from_grackle(
    grackle_field_data *data, struct part *p, struct xpart *xp,
    const struct cooling_function_data *restrict cooling, gr_float rho) {

  cooling_copy_from_grackle1(data, p, xp, rho);
  cooling_copy_from_grackle2(data, p, xp, cooling, rho);
  cooling_copy_from_grackle3(data, p, xp, rho);
}

/**
 * @brief free memory associated with grackle driver
 *
 * Nothing to do: the grid arrays set in cooling_copy_to_grackle are static.
 * Kept so that callers (e.g. KIARA RT) need not change.
 *
 * @param data The grackle_field_data structure from grackle.
 */
void cooling_grackle_free_data(grackle_field_data *data) {}


/*! What crackle needs at the current redshift (UV background rates and
 * crackle units), set by cooling_prepare_crackle_step() in cooling_update()
 * and read-only during the step. Kept out of #cooling_function_data so that
 * the restart files are unchanged; it is recomputed after a restart. */
static struct {
  photo_rate_storage uvb_rates;
  crackle_units cunits;
} cooling_crackle_step;

/**
 * @brief Everything crackle needs that depends only on the parameters, units
 * and redshift (temperature units, UV background rates, crackle units).
 *
 * Called in cooling_update (every step) and after initialising crackle.
 *
 * @param cooling The #cooling_function_data used in the run.
 */
void cooling_prepare_crackle_step(struct cooling_function_data *cooling) {
  if (crackle_prepare_step(&cooling->chemistry, &grackle_rates, &cooling->units,
                           &cooling_crackle_step.uvb_rates,
                           &cooling_crackle_step.cunits) == 0)
    error("Error in crackle_prepare_step.");
}

#if KIARA_DUST_N_BINS > 0
/**
 * @brief Give crackle the grain-size distribution of a particle's dust.
 *
 * The bins are fractions of the dust mass. Each material's row is rescaled to
 * the material's share of the dust (carbon in carbonaceous grains, the other
 * dust elements in silicates and oxides), so that the bins always agree with
 * the element composition however the dust arrived; a material with dust but
 * no size history gets the spectrum of KIARACooling:dust_initial_source.
 *
 * @param gp The crackle particle data.
 * @param cooling The #cooling_function_data used in the run.
 * @param p The #part.
 */
static void cooling_dust_bins_to_crackle(
    grackle_part_data *gp, const struct cooling_function_data *cooling,
    const struct part *p) {

  float rows[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS];
  if (p->cooling_data.dust_mass > 0.f) {
    const float f_C =
        fminf(fmaxf(p->cooling_data.dust_mass_fraction[dust_element_C], 0.f),
              1.f);
    for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++)
      for (int i = 0; i < KIARA_DUST_N_BINS; i++)
        rows[m][i] = p->cooling_data.dust_size_distribution[m][i];
    kiara_dust_distribution_rescale_material(rows[kiara_dust_carbonaceous],
                                             f_C,
                                             cooling->dust_initial_distribution);
    kiara_dust_distribution_rescale_material(rows[kiara_dust_silicate],
                                             1.f - f_C,
                                             cooling->dust_initial_distribution);
  } else {
    kiara_dust_distribution_zero(rows);
  }
  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++)
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      gp->dust_bins[m][i] = rows[m][i];
  gp->dust_aromatic_fraction = p->cooling_data.dust_aromatic_fraction;
  gp->dust_grain_sizes = cooling->dust_grain_sizes;
  gp->dust_area_factor = kiara_dust_area_factor(
      cooling->dust_grain_sizes,
      (const double(*)[KIARA_DUST_N_BINS])gp->dust_bins, 0.1);
}
#endif

/**
 * @brief Fill the crackle state of a particle directly from the particle.
 *
 * This gives crackle exactly the inputs that cooling_copy_to_grackle() and
 * crackle's copy from the grackle_field_data give it, without the
 * intermediate arrays.
 *
 * @param gp The crackle particle state to fill.
 * @param cosmo The current cosmological model.
 * @param cooling The #cooling_function_data used in the run.
 * @param p The #part.
 * @param xp The #xpart.
 * @param SNe_count The number of SNe the particle uses in this call.
 * @param T_warm The warm-ISM EoS temperature (used outside the subgrid ISM).
 * @param iact_rates The RT interaction rates (zeroed in the subgrid ISM).
 * @param mode 0 solve, 1 cooling time, 2 temperature.
 */
/**
 * @brief The fraction of a step the dust of a subgrid-ISM particle can grow by
 * accretion: the cold mass fraction f_c, if the cold phase is colder than the
 * star-formation threshold temperature (KIARAStarFormation:
 * threshold_temperature_K), otherwise 0 (warm gas that has just entered the
 * subgrid ISM or cannot cool, where accretion is slow and, without
 * coagulation, only steepens the extinction curves). Outside the subgrid ISM
 * crackle does not grow dust.
 */
static double cooling_dust_growth_weight(
    const struct part *p, const struct cooling_function_data *cooling) {

  if (p->cooling_data.subgrid_temp == 0.f) return 1.;
  const double f_cold = fmin(fmax(p->cooling_data.subgrid_fcold, 0.f), 1.f);
  return p->cooling_data.subgrid_temp < cooling->dust_growth_cold_T ? f_cold
                                                                     : 0.;
}

void cooling_copy_to_crackle(
    grackle_part_data *gp, const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling, const struct part *p,
    const struct xpart *xp, const double SNe_count, const double T_warm,
    gr_float *iact_rates, int mode) {

  const chemistry_data *chemistry = &cooling->chemistry;

  crackle_init_part(gp);

  /* A single particle; grid_end < 0 turns the UVB off (cooling times) */
  gp->grid_rank = GRACKLE_RANK;
  gp->grid_dimension = GRACKLE_NPART;
  gp->grid_start = 0;
  gp->grid_end = (mode == 1) ? -1 : GRACKLE_NPART - 1;

  /* Density, internal energy (physical), floor temperature and heating rate,
   * as in cooling_copy_to_grackle() */
  double T_subgrid = cooling_get_subgrid_temperature(p, xp);
  gr_float rho, u, T_floor, heating;
  if (mode == 1) {
    rho = hydro_get_physical_density(p, cosmo);
    u = hydro_get_physical_internal_energy(p, xp, cosmo);
    T_floor = cooling->T_CMB_0 * (1.f + cosmo->z);
    heating = 0.f;
  } else if (p->cooling_data.subgrid_temp == 0. ||
             p->cooling_data.subgrid_fcold <= 1.e-6) {
    rho = hydro_get_physical_density(p, cosmo);
    u = hydro_get_physical_internal_energy(p, xp, cosmo);
    T_floor = T_warm;
    heating =
        hydro_get_physical_internal_energy_dt(p, cosmo) * cooling->dudt_units;
  } else {
    rho = cooling_get_subgrid_density(p, xp);
    u = cooling_convert_temp_to_u(T_subgrid, xp->cooling_data.e_frac, cooling,
                                  p, xp);
    T_floor = cooling->T_CMB_0 * (1.f + cosmo->z);
    heating = 0.f;
    if (cooling->ism_adiabatic_heating_method == 1) {
      heating +=
          hydro_get_physical_internal_energy_dt(p, cosmo) * cooling->dudt_units;
    }
  }
  gp->density = rho;
  gp->internal_energy = u;
  gp->temperature_floor = T_floor;
  if (chemistry->use_specific_heating_rate)
    gp->specific_heating_rate = heating;
  else
    gp->specific_heating_rate = 0.;
  if (chemistry->use_volumetric_heating_rate)
    error("crackle: a volumetric heating rate is not supported");
  gp->volumetric_heating_rate = 0.;

  /* The x velocity slot holds the particle ID (for crackle's debugging) */
  const gr_float x_velocity = (int)p->id;
  gp->x_velocity = x_velocity;
  gp->y_velocity = xp->v_full[1] * cosmo->a_inv;
  gp->z_velocity = xp->v_full[2] * cosmo->a_inv;
  gp->id = (int)x_velocity;

  /* Primordial species */
  gp->HI_density = xp->cooling_data.HI_frac * rho;
  gp->HII_density = xp->cooling_data.HII_frac * rho;
  gp->HeI_density = xp->cooling_data.HeI_frac * rho;
  gp->HeII_density = xp->cooling_data.HeII_frac * rho;
  gp->HeIII_density = xp->cooling_data.HeIII_frac * rho;
  gp->e_density = xp->cooling_data.e_frac * rho;
  gp->HM_density = xp->cooling_data.HM_frac * rho;
  if (chemistry->primordial_chemistry >= 2) {
    gp->H2I_density = xp->cooling_data.H2I_frac * rho;
    gp->H2II_density = xp->cooling_data.H2II_frac * rho;
  } else {
    gp->H2I_density = 0.;
    gp->H2II_density = 0.;
  }
  if (chemistry->primordial_chemistry >= 3)
    error("crackle does not work with primordial_chemistry >= 3");
  gp->DI_density = 0.;
  gp->DII_density = 0.;
  gp->HDI_density = 0.;

  /* In the subgrid ISM, RT photons are absorbed by the cold clouds only
   * (see rt_do_thermochemistry_with_subgrid), and the warm medium is taken
   * to be ionized: no RT heating and ionisation in the subgrid ISM */
  if (p->cooling_data.subgrid_temp > 0.f) {
    for (int i = 0; i < 5; i++) iact_rates[i] = 0.f;
  }
  /* Passed whatever this instance's use_radiative_transfer, as in the field
   * path: the KIARA-RT chemistry instance uses them, and the cooling one may
   * have them off */
  gp->RT_heating_rate = iact_rates[0];
  gp->RT_HI_ionization_rate = iact_rates[1];
  gp->RT_HeI_ionization_rate = iact_rates[2];
  gp->RT_HeII_ionization_rate = iact_rates[3];
  gp->RT_H2_dissociation_rate = iact_rates[4];

  /* Cosmic-ray ionization and heating (subgrid ISM only) */
  cooling_cosmic_ray_rates(p, cooling, mode, &gp->cr_ionization_rate,
                           &gp->cr_heating_rate);

  gp->metal_density =
      chemistry_get_total_metal_mass_fraction_for_cooling(p) * rho;

  /* Dust model, ISRF and H2 shielding length (as cooling_copy_to_grackle2) */
  gr_float isrf = 0., L_shield = 0., dust_density = 0., SNe_density = 0.;
  /* By crackle slot */
  gr_float gas_metals[NUM_METAL_SPECIES_GRACKLE] = {0.};
  gr_float dust_metals[NUM_METAL_SPECIES_GRACKLE] = {0.};
  if (cooling->use_grackle_dust_evol == 1) {
    dust_density = p->cooling_data.dust_mass / p->mass * rho;
    SNe_density = SNe_count / p->mass * rho;
    isrf = cooling_crackle_isrf(p, cooling);
    L_shield = cooling_H2_shielding_length(p, cooling);
    for (int i = 0; i < chemistry_element_count; i++) {
      const int slot = cooling_crackle_slot(i);
      if (slot >= 0)
        gas_metals[slot] =
            max(p->chemistry_data.metal_mass_fraction[i] * rho, 0.);
    }
    for (int d = 0; d < dust_element_count; d++) {
      dust_metals[cooling_crackle_slot(chemistry_element_of_dust(d))] =
          max(p->cooling_data.dust_mass_fraction[d] * dust_density, 0);
    }
  }
  if (chemistry->H2_custom_shielding == 2) {
    if (cooling->use_grackle_dust_evol != 1)
      error("crackle: H2_custom_shielding = 2 needs the dust model");
    gp->H2_self_shielding_length = L_shield;
    gp->H2_custom_shielding_factor = 0.; /* unused */
  } else if (chemistry->H2_custom_shielding == 1) {
    error("crackle: H2_custom_shielding = 1 is not supported");
  } else {
    gp->H2_self_shielding_length = 0.;
    gp->H2_custom_shielding_factor = 0.;
  }
  if (chemistry->use_isrf_field)
    gp->isrf_habing = isrf;
  else
    gp->isrf_habing = 0.;
  gp->dust_growth_weight = cooling_dust_growth_weight(p, cooling);
  if (chemistry->use_dust_evol) {
    gp->dust_density = dust_density;
    for (int i = 0; i < NUM_METAL_SPECIES_GRACKLE; i++) {
      gp->gas_metalDensity[i] = gas_metals[i];
      gp->dust_metalDensity[i] = dust_metals[i];
    }
    gp->SNe_density = SNe_density;
#if KIARA_DUST_N_BINS > 0
    cooling_dust_bins_to_crackle(gp, cooling, p);
#endif
  } else {
    gp->dust_density = 0.;
    gp->SNe_density = 0.;
    for (int i = 0; i < NUM_METAL_SPECIES_GRACKLE; i++) {
      gp->gas_metalDensity[i] = 0.;
      gp->dust_metalDensity[i] = 0.;
    }
#if KIARA_DUST_N_BINS > 0
    for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++)
      for (int i = 0; i < KIARA_DUST_N_BINS; i++) gp->dust_bins[m][i] = 0.;
    gp->dust_aromatic_fraction = p->cooling_data.dust_aromatic_fraction;
    gp->dust_grain_sizes = cooling->dust_grain_sizes;
    gp->dust_area_factor = 1.;
#endif
  }

  /* Never pass a non-finite value to crackle */
  const gr_float check[] = {rho,
                            u,
                            T_floor,
                            heating,
                            gp->y_velocity,
                            gp->z_velocity,
                            gp->HI_density,
                            gp->HII_density,
                            gp->HeI_density,
                            gp->HeII_density,
                            gp->HeIII_density,
                            gp->e_density,
                            gp->HM_density,
                            gp->H2I_density,
                            gp->H2II_density,
                            gp->metal_density,
                            dust_density,
                            SNe_density,
                            isrf,
                            L_shield};
  for (size_t i = 0; i < sizeof(check) / sizeof(check[0]); i++) {
    if (!cooling_value_is_finite(check[i]))
      error("Passing a non-finite value to crackle! id=%lld i=%zu value=%g",
            p->id, i, check[i]);
  }
  for (int i = 0; i < NUM_METAL_SPECIES_GRACKLE; i++) {
    if (!cooling_value_is_finite(gas_metals[i]) ||
        !cooling_value_is_finite(dust_metals[i]))
      error("Passing a non-finite metal density to crackle! id=%lld i=%d",
            p->id, i);
  }
#ifdef CRACKLE_VALIDATE_DIRECT
  memcpy(&crackle_dbg_gp_direct, gp, sizeof(grackle_part_data));
#endif
}

/**
 * @brief Copy the evolved species (and dust/metals) from the crackle state
 * back to the particle.
 *
 * Gives the particle exactly what crackle's copy to the grackle_field_data
 * and cooling_copy_from_grackle() give it.
 *
 * @param gp The crackle particle state after the solve.
 * @param p The #part.
 * @param xp The #xpart.
 * @param cooling The #cooling_function_data used in the run.
 */
void cooling_copy_from_crackle(const grackle_part_data *gp, struct part *p,
                               struct xpart *xp,
                               const struct cooling_function_data *restrict
                                   cooling) {

  const gr_float rho = gp->density;
  double rhoinv = 1.f / rho;

  /* Primordial species */
  xp->cooling_data.HI_frac = gp->HI_density * rhoinv;
  xp->cooling_data.HII_frac = gp->HII_density * rhoinv;
  xp->cooling_data.HeI_frac = gp->HeI_density * rhoinv;
  xp->cooling_data.HeII_frac = gp->HeII_density * rhoinv;
  xp->cooling_data.HeIII_frac = gp->HeIII_density * rhoinv;
  xp->cooling_data.e_frac = gp->e_density * rhoinv;
  xp->cooling_data.HM_frac = gp->HM_density * rhoinv;
  xp->cooling_data.H2I_frac = gp->H2I_density * rhoinv;
  xp->cooling_data.H2II_frac = gp->H2II_density * rhoinv;

  /* Dust model */
  if (cooling->use_grackle_dust_evol == 1) {
    p->chemistry_data.metal_mass_fraction_total = gp->metal_density * rhoinv;
    for (int i = 0; i < chemistry_element_count; i++) {
      const int slot = cooling_crackle_slot(i);
      if (slot >= 0)
        p->chemistry_data.metal_mass_fraction[i] =
            gp->gas_metalDensity[slot] * rhoinv;
    }

    /* Dust temperature used by crackle (unchanged if not computed) */
    if (gp->tdust > 0.) p->cooling_data.dust_temperature = gp->tdust;

    p->cooling_data.dust_mass = gp->dust_density * p->mass * rhoinv;
    if (p->cooling_data.dust_mass > 0.5 * p->mass) {
      warning("DUST > METALS Mg=%g Zg=%g mdust=%g mmet=%g\n", p->mass,
              chemistry_get_total_metal_mass_fraction_for_cooling(p),
              p->cooling_data.dust_mass,
              p->mass * chemistry_get_total_metal_mass_fraction_for_cooling(p));
    }
    if (gp->dust_density > 0.f) {
      rhoinv = 1. / gp->dust_density;
      /* no Helium metal density */
      assert(gp->dust_metalDensity[0] == 0.);
      for (int d = 0; d < dust_element_count; d++) {
        p->cooling_data.dust_mass_fraction[d] =
            gp->dust_metalDensity[cooling_crackle_slot(
                chemistry_element_of_dust(d))] *
            rhoinv;
      }
#if KIARA_DUST_N_BINS > 0
      for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++)
        for (int i = 0; i < KIARA_DUST_N_BINS; i++)
          p->cooling_data.dust_size_distribution[m][i] = gp->dust_bins[m][i];
      p->cooling_data.dust_aromatic_fraction = gp->dust_aromatic_fraction;
#endif
    } else {
      for (int d = 0; d < dust_element_count; d++) {
        p->cooling_data.dust_mass_fraction[d] = 0.f;
      }
#if KIARA_DUST_N_BINS > 0
      kiara_dust_distribution_zero(p->cooling_data.dust_size_distribution);
#endif
    }
  }
}

/**
 * @brief Renomalize individual H and He species to account for
 * changes made to total H,He in other parts of code
 * (assuming all species are scaled equally).
 *
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 *
 */
__attribute__((always_inline)) INLINE void cooling_normalize_primordial_species(
    struct part *restrict p, struct xpart *restrict xp) {

  /* Normalize hydrogen species */
  float X_H = xp->cooling_data.HI_frac + xp->cooling_data.HII_frac;
#if COOLING_GRACKLE_MODE >= 2
  X_H += xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac +
         xp->cooling_data.HM_frac;
#endif
  const float new_H_frac =
      p->chemistry_data.metal_mass_fraction[chemistry_element_H];
  const float H_ratio = (X_H > 0.f) ? new_H_frac / X_H : 1.f;

  xp->cooling_data.HI_frac *= H_ratio;
  xp->cooling_data.HII_frac *= H_ratio;
#if COOLING_GRACKLE_MODE >= 2
  xp->cooling_data.H2I_frac *= H_ratio;
  xp->cooling_data.H2II_frac *= H_ratio;
  xp->cooling_data.HM_frac *= H_ratio;
#endif

  /* Normalize helium species */
  float X_He = xp->cooling_data.HeI_frac + xp->cooling_data.HeII_frac +
               xp->cooling_data.HeIII_frac;
  const float new_He_frac =
      p->chemistry_data.metal_mass_fraction[chemistry_element_He];
  const float He_ratio = (X_He > 0.f) ? new_He_frac / X_He : 1.f;

  xp->cooling_data.HeI_frac *= He_ratio;
  xp->cooling_data.HeII_frac *= He_ratio;
  xp->cooling_data.HeIII_frac *= He_ratio;

  /* Recompute electron density (grackle convention: n_e * m_H / rho) */
  xp->cooling_data.e_frac = xp->cooling_data.HII_frac +
                            0.25f * xp->cooling_data.HeII_frac +
                            0.5f * xp->cooling_data.HeIII_frac;
#if COOLING_GRACKLE_MODE >= 2
  xp->cooling_data.e_frac +=
      0.5f * xp->cooling_data.H2II_frac - xp->cooling_data.HM_frac;
#endif
#if COOLING_GRACKLE_MODE >= 3
  xp->cooling_data.e_frac += 0.5f * xp->cooling_data.DII_frac;
#endif
}

/**
 * @brief Compute the energy of a particle after dt and update the particle
 * chemistry data
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param iact_rates The RT heating and ionisation rates passed to grackle.
 * @param dt The time-step of this particle.
 * @param T_warm The warm-ISM EoS temperature of the particle (K).
 * @param mode 0=energy, 1=cooling time, 2=temperature, 3=pressure, 4=gamma
 *
 * @return desired quantity based on mode
 */
static gr_float cooling_grackle_driver_fields(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *hydro_props,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, gr_float *iact_rates,
    double dt, double T_warm, int mode) {

  /* set current units for conversion to physical quantities */
  code_units units = cooling->units;

  /* initialize data to send to grackle */
  gr_float species_densities[N_SPECIES] = {0};
  grackle_field_data data;
  // cooling_grackle_malloc_fields(&data, 1, cooling->chemistry.use_dust_evol);

  /* Make an initial guess of H2 fractions, to help grackle converge
  const float H2_frac = xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac;
  if (p->cooling_data.subgrid_temp > 0.f && H2_frac > 0.f && H2_frac < 1.f &&
  p->chemistry_data.metal_mass_fraction_total > 1.e-6) {
    //float H2_frac_KMT = cooling_KMT_H2_fraction(p, cosmo, cooling);
    //if (H2_frac_KMT < 0.f) H2_frac_KMT = 0.f;
    //if (H2_frac_KMT > 1.f) H2_frac_KMT = 1.f;
    const float H_frac = H2_frac + xp->cooling_data.HI_frac +
  xp->cooling_data.HII_frac + xp->cooling_data.HM_frac; float P_over_k_cgs =
  hydro_get_physical_pressure(p, cosmo) * units_cgs_conversion_factor(us,
  UNIT_CONV_PRESSURE) / 1.38e-16; float Rmol =
  pow(p->chemistry_data.metal_mass_fraction_total * P_over_k_cgs / (0.0134
  * 4.3e4), 0.92); float H2_frac_BR = Rmol / (1.f + Rmol) * H_frac; if (p->id %
  10 == 0) message("z=%g T=%g nH=%g P/k=%g Rmol=%g H2old=%g H2BR=%g H=%g",
  cosmo->z, p->cooling_data.subgrid_temp, p->cooling_data.subgrid_dens *
  cooling->units.density_units * 0.75 / 1.673e-24, P_over_k_cgs, Rmol, H2_frac,
  H2_frac_BR, H_frac); const float H2_guess = H2_frac_BR; const float H2_factor
  = H2_guess / H2_frac; assert(H2_factor > 0.f); assert(non_H2_factor > 0.f);
    xp->cooling_data.H2I_frac *= H2_factor;
    xp->cooling_data.H2II_frac *= H2_factor;
    xp->cooling_data.HI_frac *= non_H2_factor;
    xp->cooling_data.HII_frac *= non_H2_factor;
    xp->cooling_data.HM_frac *= non_H2_factor;
  }*/

  /* load particle information from particle to grackle data */
  const double SNe_count =
      cooling_get_SNe_rate(cooling, p,
                           cooling_get_SNe_step(cooling, p, dt, 0)) *
      dt;
  cooling_copy_to_grackle(&data, us, cosmo, cooling, p, xp, SNe_count, T_warm,
                          species_densities, iact_rates, mode);

  /* Run Grackle in desired mode */
  gr_float return_value = 0.f;

#ifdef CRACKLE_VALIDATE
  /* Save the inputs, to run the external library on them after each call */
  struct crackle_validate_state crv;
  crackle_validate_save(&crv, &units, &data, species_densities, N_SPECIES,
                        iact_rates, 5);
#endif

  switch (mode) {
    case 0:
      /* solve chemistry, advance thermal energy by dt */
      if (solve_chemistry(&units, &data, dt) == 0) {
        error("Error in Grackle solve_chemistry.");
      }
#ifdef CRACKLE_VALIDATE
      crackle_validate_check(&crv, crackle_validate_global, 0, dt,
                             species_densities, iact_rates, 0., p->id);
#endif
      // if (solve_chemistry(&units, &data, -dt) == 0) {
      //   error("Error in Crackle solve_chemistry.");
      // }
      /* copy from grackle data to particle */
      cooling_copy_from_grackle(&data, p, xp, cooling, species_densities[12]);
      return_value = data.internal_energy[0];
      /* The dust temperature is returned by crackle itself (with the dust
       * model on); grackle's calculate_dust_temperature() uses a different
       * dust opacity normalisation, so is not used. */
      break;

    case 1:
      /* compute cooling time */
      if (calculate_cooling_time(&units, &data, &return_value) == 0) {
        error("Error in Grackle calculate_cooling_time.");
      }
#ifdef CRACKLE_VALIDATE
      crackle_validate_check(&crv, crackle_validate_global, 1, dt,
                             species_densities, iact_rates, return_value,
                             p->id);
#endif
      break;

    case 2:
      /* compute temperature */
      if (calculate_temperature(&units, &data, &return_value) == 0) {
        error("Error in Grackle calculate_temperature.");
      }
#ifdef CRACKLE_VALIDATE
      crackle_validate_check(&crv, crackle_validate_global, 2, dt,
                             species_densities, iact_rates, return_value,
                             p->id);
#endif
      break;

    case 3:
      /* compute pressure */
      if (calculate_pressure(&units, &data, &return_value) == 0) {
        error("Error in Grackle calculate_pressure.");
      }
#ifdef CRACKLE_VALIDATE
      crackle_validate_check(&crv, crackle_validate_global, 3, dt,
                             species_densities, iact_rates, return_value,
                             p->id);
#endif
      break;
    case 4:
      /* compute gamma */
      if (calculate_gamma(&units, &data, &return_value) == 0) {
        error("Error in Grackle calculate_gamma.");
      }
#ifdef CRACKLE_VALIDATE
      crackle_validate_check(&crv, crackle_validate_global, 4, dt,
                             species_densities, iact_rates, return_value,
                             p->id);
#endif
      break;
  }

  cooling_grackle_free_data(&data);

  return return_value;
}

/**
 * @brief Run crackle directly on the particle (modes 0-2), without the
 * grackle_field_data arrays.
 *
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param iact_rates The RT heating and ionisation rates passed to crackle.
 * @param dt The time-step of this particle.
 * @param T_warm The warm-ISM EoS temperature of the particle (K).
 * @param mode 0=energy, 1=cooling time, 2=temperature
 *
 * @return desired quantity based on mode
 */
static gr_float cooling_crackle_driver(
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, gr_float *iact_rates,
    double dt, double T_warm, int mode) {

  /* The units with the temperature units of the current step */
  code_units units = cooling->units;
  chemistry_data *chemistry = (chemistry_data *)&cooling->chemistry;

  grackle_part_data gp;
  const double SNe_count =
      cooling_get_SNe_rate(cooling, p,
                           cooling_get_SNe_step(cooling, p, dt, 0)) *
      dt;
  cooling_copy_to_crackle(&gp, cosmo, cooling, p, xp, SNe_count, T_warm,
                          iact_rates, mode);

  gr_float return_value = 0.f;
  switch (mode) {
    case 0:
      /* solve chemistry, advance thermal energy by dt */
      if (crackle_solve_part(&gp, chemistry, &grackle_rates,
                             &cooling_crackle_step.uvb_rates, &units,
                             &cooling_crackle_step.cunits, fabs(dt)) == 0) {
        error("Error in crackle_solve_part.");
      }
      cooling_copy_from_crackle(&gp, p, xp, cooling);
      return_value = gp.internal_energy;
      break;

    case 1:
      /* compute cooling time */
      crackle_cooling_time_part(&gp, chemistry, &grackle_rates,
                                &cooling_crackle_step.uvb_rates, &units,
                                &cooling_crackle_step.cunits, &return_value);
      break;

    case 2:
      /* compute temperature */
      crackle_temperature_part(&gp, chemistry, &units, &return_value);
      break;

    default:
      error("crackle driver: unknown mode %d", mode);
  }

  return return_value;
}

#ifdef CRACKLE_VALIDATE_DIRECT
/**
 * @brief Stop if the direct crackle path did not reproduce the field-array
 * path bit for bit.
 */
void cooling_crackle_validate_direct(
    const struct part *p, const struct part *p_ref, const struct xpart *xp,
    const struct xpart *xp_ref, const gr_float *iact, const gr_float *iact_ref,
    const gr_float result, const gr_float result_ref, const int mode) {

  const int diff_p = memcmp(p, p_ref, sizeof(struct part));
  const int diff_xp = memcmp(xp, xp_ref, sizeof(struct xpart));
  const int diff_iact =
      (iact != NULL) ? memcmp(iact, iact_ref, 5 * sizeof(gr_float)) : 0;
  const int diff_r = memcmp(&result, &result_ref, sizeof(gr_float));
  if (!diff_p && !diff_xp && !diff_iact && !diff_r) return;

  const unsigned char *a = (const unsigned char *)p;
  const unsigned char *b = (const unsigned char *)p_ref;
  for (size_t k = 0; k < sizeof(struct part); k++)
    if (a[k] != b[k]) {
      message("crackle direct validation: part byte %zu differs "
              "(cooling_data at %zu, chemistry_data at %zu)",
              k, offsetof(struct part, cooling_data),
              offsetof(struct part, chemistry_data));
      break;
    }
  a = (const unsigned char *)xp;
  b = (const unsigned char *)xp_ref;
  for (size_t k = 0; k < sizeof(struct xpart); k++)
    if (a[k] != b[k]) {
      message("crackle direct validation: xpart byte %zu differs "
              "(cooling_data at %zu)",
              k, offsetof(struct xpart, cooling_data));
      break;
    }
  message("crackle direct validation: id=%lld mode=%d result %.17g ref %.17g; "
          "HI %.17g/%.17g e %.17g/%.17g H2I %.17g/%.17g u_dt %.17g/%.17g "
          "Tdust %.17g/%.17g mdust %.17g/%.17g",
          p->id, mode, result, result_ref, xp->cooling_data.HI_frac,
          xp_ref->cooling_data.HI_frac, xp->cooling_data.e_frac,
          xp_ref->cooling_data.e_frac, xp->cooling_data.H2I_frac,
          xp_ref->cooling_data.H2I_frac, p->u_dt, p_ref->u_dt,
          p->cooling_data.dust_temperature,
          p_ref->cooling_data.dust_temperature, p->cooling_data.dust_mass,
          p_ref->cooling_data.dust_mass);
  error("crackle direct validation: the direct path differs from the field "
        "path (part %d, xpart %d, iact %d, result %d)",
        diff_p != 0, diff_xp != 0, diff_iact != 0, diff_r != 0);
}
#endif

/**
 * @brief Evolve the primordial species of a particle that skips the cooling
 * solve (decoupled, or with its cooling shut off), at fixed internal energy.
 *
 * Without this its ionization and molecular state stays frozen at the values
 * it had in the ISM while wind or AGN heating takes it to 1e5-1e6 K. That gas
 * then counts as HI, and on recoupling crackle starts from a neutral state at
 * high temperature, so ionizing it and the HI line cooling drain its thermal
 * energy. Here the species follow the particle's temperature and density
 * (including the UVB and its self-shielding), while u, du/dt and the dust are
 * left untouched (dust is sputtered in firehose_cooling_and_dust()).
 *
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data.
 * @param dt The time-step of this particle.
 */
void cooling_update_species_fixed_energy(
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, const double dt) {

  if (dt <= 0.) return;

  cooling_normalize_primordial_species(p, xp);

  code_units units = cooling->units;
  chemistry_data *chemistry = (chemistry_data *)&cooling->chemistry;
  gr_float iact_rates[5] = {0., 0., 0., 0., 0.};

  grackle_part_data gp;
  cooling_copy_to_crackle(&gp, cosmo, cooling, p, xp, /*SNe_count=*/0.,
                          /*T_warm=*/0., iact_rates, /*mode=*/0);
  gp.fixed_energy = 1;
  if (crackle_solve_part(&gp, chemistry, &grackle_rates,
                         &cooling_crackle_step.uvb_rates, &units,
                         &cooling_crackle_step.cunits, fabs(dt)) == 0)
    error("Error in crackle_solve_part (fixed energy).");
  cooling_copy_from_crackle(&gp, p, xp, cooling);
}

/**
 * @brief Compute the energy of a particle after dt and update the particle
 * chemistry data, or another quantity depending on the mode.
 *
 * Modes 0-2 run crackle directly on the particle; modes 3 and 4 (pressure,
 * gamma; output only) go through Grackle's field arrays. With
 * CRACKLE_VALIDATE (comparison with an external library) everything goes
 * through the field arrays; with CRACKLE_VALIDATE_DIRECT both paths are run
 * and must agree bit for bit.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param iact_rates The RT heating and ionisation rates passed to grackle.
 * @param dt The time-step of this particle.
 * @param T_warm The warm-ISM EoS temperature of the particle (K).
 * @param mode 0=energy, 1=cooling time, 2=temperature, 3=pressure, 4=gamma
 *
 * @return desired quantity based on mode
 */
gr_float cooling_grackle_driver(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *hydro_props,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, gr_float *iact_rates,
    double dt, double T_warm, int mode) {

  /* Renomalize H,He species to account for any changes due to chemistry,
   * stellar evol, etc */
  cooling_normalize_primordial_species(p, xp);

#if defined(CRACKLE_VALIDATE)
  return cooling_grackle_driver_fields(phys_const, us, cosmo, hydro_props,
                                       cooling, p, xp, iact_rates, dt, T_warm,
                                       mode);
#else
  if (mode > 2)
    return cooling_grackle_driver_fields(phys_const, us, cosmo, hydro_props,
                                         cooling, p, xp, iact_rates, dt,
                                         T_warm, mode);
#ifdef CRACKLE_VALIDATE_DIRECT
  /* Both paths start from a snapshot of the particle, as other tasks may
   * write parts of it (e.g. black_holes_data) while this one runs; the real
   * update is then done by the direct path on the particle itself */
  const struct part p_in = *p;
  const struct xpart xp_in = *xp;
  gr_float iact_in[5] = {0., 0., 0., 0., 0.};
  if (iact_rates != NULL) memcpy(iact_in, iact_rates, sizeof(iact_in));

  struct part p_dir = p_in;
  struct xpart xp_dir = xp_in;
  gr_float iact_dir[5];
  memcpy(iact_dir, iact_in, sizeof(iact_dir));
  const gr_float result_dir = cooling_crackle_driver(
      cosmo, cooling, &p_dir, &xp_dir, (iact_rates != NULL) ? iact_dir : NULL,
      dt, T_warm, mode);

  /* The field path, on the inputs of the direct path */
  struct part p_ref = p_in;
  struct xpart xp_ref = xp_in;
  gr_float iact_ref[5];
  memcpy(iact_ref, iact_in, sizeof(iact_ref));
  cooling_crackle_override_inputs(1);
  const gr_float result_ref = cooling_grackle_driver_fields(
      phys_const, us, cosmo, hydro_props, cooling, &p_ref, &xp_ref,
      (iact_rates != NULL) ? iact_ref : NULL, dt, T_warm, mode);
  cooling_crackle_override_inputs(0);

  cooling_crackle_compare_inputs(p->id);
  cooling_crackle_validate_direct(&p_dir, &p_ref, &xp_dir, &xp_ref,
                                  (iact_rates != NULL) ? iact_dir : NULL,
                                  iact_ref, result_dir, result_ref, mode);

  const gr_float result = cooling_crackle_driver(cosmo, cooling, p, xp,
                                                 iact_rates, dt, T_warm, mode);
  return result;
#else
  return cooling_crackle_driver(cosmo, cooling, p, xp, iact_rates, dt, T_warm,
                                mode);
#endif
#endif
}

/**
 * @brief Compute the cooling time. Optionally uses input values
 * for rho and u, but leaves all other properties of p the same.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param hydro_properties The #hydro_props.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data.
 * @param rhocool Comoving density used in the tcool calculation (if > 0).
 * @param ucool Comoving internal energy used in the tcool calculation (if >
 * 0).
 *
 * @return The cooling time (internal units; positive if heating, negative if
 * cooling).
 */
gr_float cooling_time(const struct phys_const *restrict phys_const,
                      const struct unit_system *restrict us,
                      const struct hydro_props *hydro_properties,
                      const struct cosmology *restrict cosmo,
                      const struct cooling_function_data *restrict cooling,
                      const struct part *restrict p, struct xpart *restrict xp,
                      const float rhocool, const float ucool) {

  /* Removes const in declaration*/
  struct part p_temp = *p;

  if (rhocool > 0.f) p_temp.rho = rhocool;
  if (ucool > 0.f) p_temp.u = ucool;

  gr_float iact_rates[5] = {0., 0., 0., 0., 0.};

  gr_float cooling_time =
      cooling_grackle_driver(phys_const, us, cosmo, hydro_properties, cooling,
                             &p_temp, xp, iact_rates, 0., 0., 1);

  return cooling_time;
}

/**
 * @brief Compute the temperature of a #part based on the cooling function.
 *
 * @param phys_const #phys_const data structure.
 * @param hydro_properties The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 * @return The temperature of the gas (internal units).
 */
float cooling_get_temperature(
    const struct phys_const *restrict phys_const,
    const struct hydro_props *restrict hydro_properties,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    const struct part *restrict p, const struct xpart *restrict xp) {

  /* Remove const in declaration*/
  struct part p_temp = *p;
  struct xpart xp_temp = *xp;

  gr_float iact_rates[5] = {0., 0., 0., 0., 0.};

  const float temperature =
      cooling_grackle_driver(phys_const, us, cosmo, hydro_properties, cooling,
                             &p_temp, &xp_temp, iact_rates, 0., 0., 2);

  return temperature;
}

#if KIARA_DUST_N_BINS > 0
/**
 * @brief Thermal sputtering of size-resolved dust (Tsai & Mathews 1995).
 *
 * Every grain is eroded by the same da = 0.1 micron dt / t_sput(0.1 micron)
 * (Li et al. 2021), so grains smaller than da are destroyed. The dust lost by
 * each material (carbonaceous, silicate) is returned to the gas from its
 * elements in proportion to their dust masses. As without size bins, at most
 * half of the dust is destroyed in one call.
 *
 * @param us The internal system of units.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param dt The time-step of this particle.
 * @param T_K The gas temperature (K).
 * @param rho_cgs The physical gas density (g/cm^3).
 */
static void cooling_sputter_dust_bins(
    const struct unit_system *restrict us,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, const double dt, const double T_K,
    const double rho_cgs) {

  const double a_ref = 0.1; /* micron */
  const double *radius = cooling->dust_grain_sizes;
  const double mass_p = hydro_get_mass(p);
  const double dust_old = p->cooling_data.dust_mass;

  /* Sputtering time-scale of a_ref grains and the erosion over dt */
  const double tsp_ref = 1.7e8 * 3.15569251e7 /
                         units_cgs_conversion_factor(us, UNIT_CONV_TIME) *
                         (1.e-27 / rho_cgs) * (pow(2.e6 / T_K, 2.5) + 1.0);
  const double da = a_ref * dt / tsp_ref;

  /* Dust in each material and bin (rows consistent with the composition) */
  const double f_C =
      fmin(fmax(p->cooling_data.dust_mass_fraction[dust_element_C], 0.), 1.);
  const double m_mat[KIARA_DUST_N_MATERIALS] = {f_C * dust_old,
                                                (1. - f_C) * dust_old};
  double after[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS];
  double dm[KIARA_DUST_N_MATERIALS], dm_tot = 0.;
  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++) {
    float row[KIARA_DUST_N_BINS];
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      row[i] = p->cooling_data.dust_size_distribution[m][i];
    kiara_dust_distribution_rescale_material(
        row, (m == kiara_dust_carbonaceous) ? f_C : 1. - f_C,
        cooling->dust_initial_distribution);
    double in[KIARA_DUST_N_BINS];
    double sum = 0.;
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) sum += row[i];
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      in[i] = (sum > 0.) ? row[i] / sum * m_mat[m] : 0.;
    const double left =
        kiara_dust_radius_remap(radius, in, -da, 1., 1, after[m]);
    dm[m] = fmax(m_mat[m] - left, 0.);
    dm_tot += dm[m];
  }

  /* Limit the destruction to half of the dust */
  if (dm_tot > 0.5 * dust_old) {
    const double f = 0.5 * dust_old / dm_tot;
    for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++) dm[m] *= f;
    dm_tot = 0.5 * dust_old;
  }
  if (dm_tot <= 0.) return;
  const double dust_new = dust_old - dm_tot;

  /* Return the lost dust to the gas, by element */
  p->chemistry_data.metal_mass_fraction_total += dm_tot / mass_p;
  for (int d = 0; d < dust_element_count; d++) {
    const int m = (d == dust_element_C) ? kiara_dust_carbonaceous
                                        : kiara_dust_silicate;
    const double dust_d = p->cooling_data.dust_mass_fraction[d] * dust_old;
    const double lost_d = (m_mat[m] > 0.) ? dust_d / m_mat[m] * dm[m] : 0.;
    const int elem = chemistry_element_of_dust(d);
    p->chemistry_data.metal_mass_fraction[elem] += lost_d / mass_p;
    p->cooling_data.dust_mass_fraction[d] =
        (dust_new > 0.) ? (dust_d - lost_d) / dust_new : 0.;
  }
  p->cooling_data.dust_mass = dust_new;

  /* The eroded shapes, rescaled to each material's remaining dust */
  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++) {
    double left = 0.;
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) left += after[m][i];
    const double m_left = m_mat[m] - dm[m];
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      p->cooling_data.dust_size_distribution[m][i] =
          (left > 0. && dust_new > 0.) ? after[m][i] / left * m_left / dust_new
                                       : 0.f;
  }

  /* Make sure that X + Y + Z + D = 1 (Z is gas-phase only) */
  const float Y_He = p->chemistry_data.metal_mass_fraction[chemistry_element_He];
  p->chemistry_data.metal_mass_fraction[chemistry_element_H] =
      1.f - Y_He - p->chemistry_data.metal_mass_fraction_total -
      p->cooling_data.dust_mass / mass_p;
  if (p->chemistry_data.metal_mass_fraction[chemistry_element_H] > 1.f ||
      p->chemistry_data.metal_mass_fraction[chemistry_element_H] < 0.f)
    error(
        "Hydrogen fraction exeeds unity or is negative for particle id=%lld "
        "due to dust sputtering",
        p->id);
}

/**
 * @brief Next number in [0, 1) from a splitmix64 stream (Steele et al. 2014),
 * for the many grain velocities drawn per particle and step.
 */
static inline double cooling_splitmix64_unit(uint64_t *state) {
  uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z ^= z >> 31;
  return (double)(z >> 11) * (1. / 9007199254740992.);
}

/**
 * @brief Grain-grain collisions in one phase of the gas: draws the velocities
 * of the bins and evolves both materials' bins over the time spent there.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param grid The grain-size grid.
 * @param rows The bins (fractions of the particle's dust mass), updated.
 * @param rho_cgs Density of the phase (g/cm^3).
 * @param c_s Sound speed of the phase (cm/s).
 * @param n_H Hydrogen number density of the phase (cm^-3).
 * @param temperature Temperature of the phase (K).
 * @param mach Mach number of the Hirashita & Aoyama velocities in the phase.
 * @param dust_to_gas Dust-to-gas mass ratio, the same in every phase.
 * @param sigma_max Cap on the grain velocity dispersion (cm/s).
 * @param dt_s Time spent in the phase (s).
 * @param rng_state The particle's random stream for this step.
 * @param p The particle, for the error message.
 */
#if KIARA_DUST_N_BINS > 0
/**
 * @brief Grain collisions in the cold phase, averaged over the lognormal
 * density distribution of the lognormal star formation (Wada & Norman 2007)
 * and over the relative speeds of the grains, from the table built at
 * start-up (KIARACooling:dust_collision_phases 3). Each density is in
 * pressure balance with the cold phase; the mass above the critical density
 * is at the critical density. No random numbers and no velocity cap.
 *
 * @param rho_cgs Mean (volume-weighted) density of the cold phase (g/cm^3).
 * @param temperature Temperature of the cold phase (K).
 * @param dust_to_gas Dust-to-gas mass ratio.
 * @param dt_s Time spent in the cold phase (s).
 */
static void cooling_dust_collisions_lognormal(
    const struct cooling_function_data *restrict cooling,
    const struct kiara_dust_collision_grid *grid,
    float rows[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS], const double rho_cgs,
    const double temperature, const double dust_to_gas, const double dt_s,
    const struct part *restrict p) {

  const double rho0_cgs = KIARA_DUST_LOGNORMAL_RHO0_CGS;
  struct kiara_dust_collision_operator op;
  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++) {
    double row[KIARA_DUST_N_BINS], sum = 0.;
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) {
      row[i] = rows[m][i];
      sum += row[i];
    }
    if (!(sum > 0.)) continue;
    kiara_dust_lognormal_table_operator(&cooling->dust_lognormal_table,
                                        (enum kiara_dust_material)m,
                                        rho_cgs / rho0_cgs, temperature, &op);
    if (!kiara_dust_collision_evolve(grid, &op, dust_to_gas * rho_cgs, dt_s,
                                     row))
      error(
          "Dust collisions (lognormal) failed for particle %lld (rho=%g "
          "g/cm^3, T=%g K, dust/gas=%g, dt=%g s)",
          p->id, rho_cgs, temperature, dust_to_gas, dt_s);
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) rows[m][i] = row[i];
  }
}

/**
 * @brief Tabulate the lognormal-averaged collision operators
 * (KIARACooling:dust_collision_phases 3 and 4), at start-up and after a
 * restart.
 */
static void cooling_init_dust_lognormal(
    struct cooling_function_data *cooling) {

  if (cooling->dust_collision_phases < 3) return;
  /* The densities of the lognormal go down to the one where pressure balance
   * gives the warm-ISM temperature, a single one on an isothermal EoS */
  if (cooling->subgrid_warm_ism_EOS != 0.)
    error(
        "KIARACooling:dust_collision_phases 3 and 4 need an isothermal warm "
        "ISM "
        "(KIARACooling:subgrid_warm_ism_EOS 0)");
  struct kiara_dust_collision_grid grid;
  if (!kiara_dust_collision_grid_init(&grid, cooling->dust_grain_sizes,
                                      cooling->dust_grain_density))
    error("Invalid dust grain-size grid or grain density");
  const ticks tic = getticks();
  kiara_dust_lognormal_table_build(
      &cooling->dust_lognormal_table, &grid, cooling->dust_grain_density,
      cooling->dust_dense_cloud_density / cooling->dust_lognormal_rho0,
      KIARA_DUST_LOGNORMAL_RHO0_CGS, cooling->dust_dense_cloud_T_min,
      cooling->subgrid_threshold_T, cooling->dust_grain_velocity_mach_cold,
      cooling->dust_coagulation_boost_molecular
          ? 1.
          : cooling->dust_coagulation_boost);
  if (engine_rank == 0)
    message("Tabulated the lognormal-averaged dust collisions in %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
}
#endif

static void cooling_dust_collisions_in_phase(
    const struct cooling_function_data *restrict cooling,
    const struct kiara_dust_collision_grid *grid,
    float rows[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS], const double rho_cgs,
    const double c_s, const double n_H, const double temperature,
    const double mach, const double dust_to_gas, const double sigma_max,
    const double coagulation_boost, const double dt_s, uint64_t *rng_state,
    const struct part *restrict p) {

  /* Velocity dispersion of the grains in each bin (cm/s), at most the cap
   * times the velocity dispersion of the gas across the kernel: the grains
   * are dragged by the gas turbulence, so they do not move faster than it */
  double sigma[KIARA_DUST_N_BINS];
  for (int i = 0; i < KIARA_DUST_N_BINS; i++) {
    const double sigma_gr =
        cooling->dust_grain_velocity_model == 1
            ? kiara_dust_collision_velocity_ha19(grid->radius[i], n_H,
                                                 temperature, mach,
                                                 cooling->dust_grain_density)
            : kiara_dust_collision_velocity_dispersion(
                  grid->radius[i], rho_cgs, c_s, cooling->dust_grain_density);
    sigma[i] = fmin(sigma_gr, sigma_max) / sqrt(3.);
  }
  const double rho_dust_cgs = dust_to_gas * rho_cgs;

  struct kiara_dust_collision_operator op, shattering;
  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++) {
    double row[KIARA_DUST_N_BINS], sum = 0.;
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) {
      row[i] = rows[m][i];
      sum += row[i];
    }
    if (!(sum > 0.)) continue;

    /* Gaussian velocity components (Box-Muller, both outputs of each pair) */
    double velocity[KIARA_DUST_N_BINS][3];
    double *v_flat = &velocity[0][0];
    for (int n = 0; n < 3 * KIARA_DUST_N_BINS; n += 2) {
      const double u1 = 1. - cooling_splitmix64_unit(rng_state); /* (0,1] */
      const double u2 = cooling_splitmix64_unit(rng_state);
      const double rad = sqrt(-2. * log(u1));
      const double ang = 2. * M_PI * u2;
      v_flat[n] = sigma[n / 3] * rad * cos(ang);
      if (n + 1 < 3 * KIARA_DUST_N_BINS)
        v_flat[n + 1] = sigma[(n + 1) / 3] * rad * sin(ang);
    }

    /* Collision kernels and products; where both apply to a pair (never,
     * with the default thresholds) the products are rate-weighted */
    const enum kiara_dust_material material = (enum kiara_dust_material)m;
    if (cooling->dust_coagulation) {
      kiara_dust_coagulation_operator_init(
          &op, grid, cooling->dust_grain_density, material, velocity);
      for (int i = 0; i < KIARA_DUST_N_BINS; i++)
        for (int j = i; j < KIARA_DUST_N_BINS; j++)
          op.kernel[i][j] *= coagulation_boost;
    } else
      memset(&op, 0, sizeof(op));
    if (cooling->dust_shattering) {
      kiara_dust_shattering_operator_init(
          &shattering, grid, cooling->dust_grain_density, material, velocity);
      for (int i = 0; i < KIARA_DUST_N_BINS; i++)
        for (int j = i; j < KIARA_DUST_N_BINS; j++) {
          const double rate = op.kernel[i][j] + shattering.kernel[i][j];
          if (rate == 0.) continue;
          const double w = shattering.kernel[i][j] / rate;
          for (int k = 0; k < KIARA_DUST_N_BINS; k++)
            op.product[i][j][k] = (1. - w) * op.product[i][j][k] +
                                  w * shattering.product[i][j][k];
          op.kernel[i][j] = rate;
        }
    }

    if (!kiara_dust_collision_evolve(grid, &op, rho_dust_cgs, dt_s, row))
      error(
          "Dust collisions failed for particle %lld (rho=%g g/cm^3, c_s=%g "
          "cm/s, dust/gas=%g, dt=%g s)",
          p->id, rho_cgs, c_s, dust_to_gas, dt_s);
    for (int i = 0; i < KIARA_DUST_N_BINS; i++) rows[m][i] = row[i];
  }
}

/**
 * @brief Grain-grain collisions, coagulation and shattering, between the
 * size bins (Li et al. 2021, section 2.5.3).
 *
 * Grains are coupled to the turbulence of the gas. Their velocity dispersion
 * is either Li et al.'s (Eq. 15: Larson's law up to the Jeans length;
 * KIARACooling:dust_grain_velocity_model 0) or Hirashita & Aoyama's (2019,
 * Eq. 18: a Kolmogorov cascade with largest eddies at Mach number M; model
 * 1). Each bin gets a random velocity per step, with Gaussian components of
 * dispersion sigma_gr/sqrt(3); pairs below 2 km/s stick, faster pairs
 * shatter (Hirashita & Yan 2009, section 2.3; Hirashita & Aoyama 2019). Grains only collide with grains of their own
 * material. The collisions conserve each material's dust mass, so they only
 * change the bins.
 *
 * The collisions only happen in the ISM, above the density threshold of the
 * subgrid ISM, and the grain velocities are capped at
 * KIARACooling:dust_collision_velocity_cap times the velocity dispersion of
 * the gas across the kernel. In the subgrid ISM, with
 * KIARACooling:dust_collision_phases 0 they happen in the cold phase, at the
 * density and temperature crackle uses. With 1 the dust spends the cold mass
 * fraction f_c of the step in the cold phase and the rest in the warm phase,
 * on the warm-ISM equation of state in pressure balance with the clouds
 * (rho_w u_w = rho u), as grains cycling between the phases would; the
 * dust-to-gas ratio is the same in both. With 3, as 1, with the collisions of
 * the cold phase averaged over the Wada & Norman (2007) lognormal
 * (cooling_dust_collisions_lognormal). With 4, as 3, with the molecular
 * fraction of the cold phase (the particle's H2 mass over its hydrogen mass)
 * spent in molecular clouds at the star-formation critical density, in
 * pressure balance with the cold phase (at least SPH:minimal_temperature and
 * the CMB), with the cold-phase Mach number: coagulation
 * happens mostly in dense molecular clouds (Hirashita & Aoyama 2019), and the
 * molecular fraction and the dust-to-gas ratio both rise with metallicity.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle' extended data.
 * @param dt The time-step of this particle.
 * @param time The current time, for the random numbers.
 */
static void cooling_dust_collisions(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, const double dt,
    const double time) {

  if (!cooling->dust_coagulation && !cooling->dust_shattering) return;
  const double dust = p->cooling_data.dust_mass;
  const double mass_p = hydro_get_mass(p);
  if (!(dust > 0.) || !(dt > 0.) || !(mass_p > 0.)) return;

  /* Only in the ISM: gas above the density threshold of the subgrid ISM
   * (Li et al.'s turbulent cascade up to the Jeans length does not hold for
   * the kpc Jeans lengths of diffuse gas) */
  const float T_warm_ISM = warm_ISM_temperature(p, cooling, phys_const, cosmo);
  if (!(T_warm_ISM > 0.f)) return;

  /* The phases the grains are in: their density, specific energy and
   * temperature (internal units), and the fraction of the step spent there */
  int n_phases = 0;
  double phase_rho[3], phase_u[3], phase_T[3], phase_mach[3], phase_time[3];
  /* dust_collision_phases 3 and 4: the cold phase (phase 0) is averaged over
   * the lognormal */
  int cold_lognormal = 0;
  /* dust_collision_phases 4: the index of the molecular-cloud phase */
  int molecular_phase = -1;
  if (p->cooling_data.subgrid_temp > 0.f &&
      p->cooling_data.subgrid_fcold > 1.e-6f) {
    /* The cold clouds of star-forming gas */
    const double f_cold =
        cooling->dust_collision_phases >= 1
            ? fmin(fmax((double)p->cooling_data.subgrid_fcold, 0.), 1.)
            : 1.;
    phase_rho[0] = cooling_get_subgrid_density(p, xp);
    phase_u[0] = cooling_convert_temp_to_u(
        p->cooling_data.subgrid_temp, xp->cooling_data.e_frac, cooling, p, xp);
    phase_T[0] = p->cooling_data.subgrid_temp;
    phase_mach[0] = cooling->dust_grain_velocity_mach_cold;
    phase_time[0] = f_cold;
    n_phases = 1;
    if (f_cold < 1.) {
      /* The warm phase around them, on the warm-ISM equation of state */
      const double u_warm =
          cooling_convert_warm_ISM_temp_to_u(T_warm_ISM, cooling, p);
      phase_rho[1] = hydro_get_physical_density(p, cosmo) *
                     hydro_get_physical_internal_energy(p, xp, cosmo) / u_warm;
      phase_u[1] = u_warm;
      phase_T[1] = T_warm_ISM;
      phase_mach[1] = cooling->dust_grain_velocity_mach_warm;
      phase_time[1] = 1. - f_cold;
      n_phases = 2;
    }
    /* Not when the cold phase is already as dense as the star-formation
     * critical density, or at the bottom of the lognormal */
    const double rho_cold = phase_rho[0];
    if (cooling->dust_collision_phases >= 3 &&
        rho_cold < cooling->dust_dense_cloud_density &&
        rho_cold > 1.001 * cooling->dust_lognormal_rho0)
      cold_lognormal = 1;
#if COOLING_GRACKLE_MODE >= 2
    /* dust_collision_phases 4: the molecular fraction of the cold phase in
     * clouds at the critical density (not when the cold phase is already that
     * dense). H2I_frac + H2II_frac is the H2 mass fraction of the cold phase,
     * so the H2 mass over the particle's hydrogen mass is that times f_cold /
     * X_H, at most f_cold. */
    const double X_H =
        chemistry_get_metal_mass_fraction_for_cooling(p)[chemistry_element_H];
    if (cooling->dust_collision_phases == 4 &&
        rho_cold < cooling->dust_dense_cloud_density && X_H > 0.) {
      const double H2_cold = fmax(
          (double)(xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac), 0.);
      const double f_mol = fmin(H2_cold * f_cold / X_H, f_cold);
      if (f_mol > 0.) {
        const double rho_dense = cooling->dust_dense_cloud_density;
        const double T_dense =
            fmax(fmax(phase_T[0] * rho_cold / rho_dense,
                      cooling->dust_dense_cloud_T_min),
                 cooling->T_CMB_0 * (1. + cosmo->z));
        phase_rho[n_phases] = rho_dense;
        phase_u[n_phases] = cooling_convert_temp_to_u(
            T_dense, xp->cooling_data.e_frac, cooling, p, xp);
        phase_T[n_phases] = T_dense;
        phase_mach[n_phases] = cooling->dust_grain_velocity_mach_cold;
        phase_time[n_phases] = f_mol;
        phase_time[0] = f_cold - f_mol;
        molecular_phase = n_phases;
        n_phases++;
      }
    }
#endif
  } else {
    /* ISM gas without a cold phase */
    phase_rho[0] = hydro_get_physical_density(p, cosmo);
    phase_u[0] = hydro_get_physical_internal_energy(p, xp, cosmo);
    phase_T[0] = cooling_convert_u_to_particle_temp(phase_u[0], cooling, p, xp);
    phase_mach[0] = cooling->dust_grain_velocity_mach_warm;
    phase_time[0] = 1.;
    n_phases = 1;
  }

  /* The phases in cgs, keeping those where the grain velocities can be
   * computed */
  const double hydrogen_fraction =
      chemistry_get_metal_mass_fraction_for_cooling(p)[chemistry_element_H];
  const double proton_mass_cgs =
      phys_const->const_proton_mass *
      units_cgs_conversion_factor(us, UNIT_CONV_MASS);
  double rho_cgs[3], c_s[3], n_H[3], T_cgs[3];
  int any_phase = 0;
  for (int k = 0; k < n_phases; k++) {
    rho_cgs[k] =
        phase_rho[k] * units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
    c_s[k] =
        sqrt(hydro_gamma * hydro_gamma_minus_one * phase_u[k] *
             units_cgs_conversion_factor(us, UNIT_CONV_ENERGY_PER_UNIT_MASS));
    n_H[k] = hydrogen_fraction * rho_cgs[k] / proton_mass_cgs;
    T_cgs[k] =
        phase_T[k] * units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);
    int valid = rho_cgs[k] > 0. && c_s[k] > 0. && isfinite(rho_cgs[k]) &&
                isfinite(c_s[k]) && phase_time[k] > 0.;
    if (cooling->dust_grain_velocity_model == 1)
      valid = valid && n_H[k] > 0. && T_cgs[k] > 0. && isfinite(n_H[k]) &&
              isfinite(T_cgs[k]);
    if (!valid) phase_time[k] = 0.;
    any_phase = any_phase || valid;
  }
  if (!any_phase) return;
  const double dt_s = dt * units_cgs_conversion_factor(us, UNIT_CONV_TIME);

  struct kiara_dust_collision_grid grid;
  if (!kiara_dust_collision_grid_init(&grid, cooling->dust_grain_sizes,
                                      cooling->dust_grain_density))
    error("Invalid dust grain-size grid or grain density");

  /* The bins (fractions of the dust mass), matched to the composition */
  const float f_C = fminf(
      fmaxf(p->cooling_data.dust_mass_fraction[dust_element_C], 0.f), 1.f);
  float rows[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS];
  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++)
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      rows[m][i] = p->cooling_data.dust_size_distribution[m][i];
  kiara_dust_distribution_rescale_material(rows[kiara_dust_carbonaceous], f_C,
                                           cooling->dust_initial_distribution);
  kiara_dust_distribution_rescale_material(rows[kiara_dust_silicate], 1.f - f_C,
                                           cooling->dust_initial_distribution);

  /* The cap on the grain velocities: the velocity dispersion of the gas
   * across the kernel */
  const double sigma_gas = p->chemistry_data.velocity_dispersion *
                           units_cgs_conversion_factor(us, UNIT_CONV_VELOCITY);
  const double sigma_max =
      (cooling->dust_collision_velocity_cap > 0. &&
       p->chemistry_data.velocity_dispersion >= 0.f)
          ? cooling->dust_collision_velocity_cap * sigma_gas
          : INFINITY;
  if (!(sigma_max > 0.)) return;

  /* Reproducible random numbers from the particle ID and the time: two
   * SWIFT draws seed a local splitmix64 stream for all the grain velocities
   * of this particle and step (~120 normals per phase; one SWIFT draw costs
   * as much as the rest of this function) */
  integertime_t seed_time;
  memcpy(&seed_time, &time, sizeof(seed_time));
  const double seed_a = random_unit_interval_part_ID_and_index(
      p->id, 0, seed_time, random_number_dust_collisions);
  const double seed_b = random_unit_interval_part_ID_and_index(
      p->id, 1, seed_time, random_number_dust_collisions);
  uint64_t rng_state = ((uint64_t)(seed_a * 9007199254740992.)) ^
                       (((uint64_t)(seed_b * 9007199254740992.)) << 11);

  /* The cold phase first, then the warm one and the dense clouds */
  for (int k = 0; k < n_phases; k++) {
    if (!(phase_time[k] > 0.)) continue;
#if KIARA_DUST_N_BINS > 0
    if (k == 0 && cold_lognormal) {
      cooling_dust_collisions_lognormal(
          cooling, &grid, rows, rho_cgs[0], T_cgs[0], dust / mass_p,
          dt_s * phase_time[0], p);
      continue;
    }
#endif
    /* With KIARACooling:dust_coagulation_boost_molecular, the boost only in
     * the molecular clouds */
    const double coagulation_boost =
        (!cooling->dust_coagulation_boost_molecular || k == molecular_phase)
            ? cooling->dust_coagulation_boost
            : 1.;
    cooling_dust_collisions_in_phase(
        cooling, &grid, rows, rho_cgs[k], c_s[k], n_H[k], T_cgs[k],
        phase_mach[k], dust / mass_p, sigma_max, coagulation_boost,
        dt_s * phase_time[k], &rng_state, p);
  }

  for (int m = 0; m < KIARA_DUST_N_MATERIALS; m++)
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      p->cooling_data.dust_size_distribution[m][i] = rows[m][i];
}
#endif

/**
 * @brief Do dust sputtering and return metals back to gas phase
 *
 * Above 1e4 K, dust is destroyed on the thermal sputtering time-scale of
 * Tsai & Mathews (1995) and its element masses are returned to the gas.
 *
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the #xpart data.
 * @param dt The time-step of this particle.
 */
__attribute__((always_inline)) INLINE void cooling_sputter_dust(
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, const double dt) {

  /* Do dust destruction in stream particle */
  if (cooling->use_grackle_dust_evol && p->cooling_data.dust_mass > 0.f) {
    const float u_phys = hydro_get_physical_internal_energy(p, xp, cosmo);
    const float Tstream = cooling_convert_u_to_temp(
        u_phys, xp->cooling_data.e_frac, cooling, p, xp);
    const double Tstream_K =
        Tstream * units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

    /* Sputtering negligible at low-T */
    if (Tstream_K > 1.e4) {
      const double rho_cgs = hydro_get_physical_density(p, cosmo) *
                             units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);

#if KIARA_DUST_N_BINS > 0
      cooling_sputter_dust_bins(us, cooling, p, dt, Tstream_K, rho_cgs);
#else
      /* sputtering timescale, Tsai & Mathews (1995) */
      const double tsp = 1.7e8 * 3.15569251e7 /
                         units_cgs_conversion_factor(us, UNIT_CONV_TIME) *
                         (cooling->dust_grainsize / 0.1) * (1.e-27 / rho_cgs) *
                         (pow(2.e6 / Tstream_K, 2.5) + 1.0);

      const float dust_mass_old = p->cooling_data.dust_mass;

      /* Update dust mass but limit the destruction */
      p->cooling_data.dust_mass -=
          dust_mass_old * (1.f - exp(-3.f * min(dt / tsp, 5.f)));
      if (p->cooling_data.dust_mass < 0.5f * dust_mass_old) {
        p->cooling_data.dust_mass = 0.5f * dust_mass_old;
      }

#ifdef FIREHOSE_DEBUG_CHECKS
      message(
          "FIREHOSE_SPUT: id=%lld mdust=%g mdustnew=%g T=%g rho=%g "
          "tsp_dt_ratio=%g",
          p->id, dust_mass_old, p->cooling_data.dust_mass, Tstream,
          rho_cgs / 1.673e-24, /* units of mp */
          tsp / dt);
#endif
      /* Dust mass returned to the gas phase */
      const float dust_mass_lost = dust_mass_old - p->cooling_data.dust_mass;

      /* All of the dust is metals */
      p->chemistry_data.metal_mass_fraction_total +=
          dust_mass_lost / hydro_get_mass(p);

      for (int elem = 0; elem < chemistry_element_count; ++elem) {
        if (elem == chemistry_element_H || elem == chemistry_element_He)
          continue;

        /* dust_mass_fraction is the fraction of the dust mass in each
         * element; sputtering does not change the grain composition, so
         * it is left unchanged and each element loses the same fraction. */
        const float Z_elem_old = p->chemistry_data.metal_mass_fraction[elem];
        const float elem_mass_old = Z_elem_old * hydro_get_mass(p);

        /* This is the positive amount of metal mass to add since we
         * are losing dust mass when sputtering. */
        const int d = dust_element_of_chemistry(elem);
        const float delta_metal_mass_elem =
            (d >= 0) ? p->cooling_data.dust_mass_fraction[d] * dust_mass_lost
                     : 0.f;
        const float elem_mass_new = elem_mass_old + delta_metal_mass_elem;
        const float Z_elem_new = elem_mass_new / hydro_get_mass(p);

        p->chemistry_data.metal_mass_fraction[elem] = Z_elem_new;
      }

      /* Make sure that X + Y + Z + D = 1 (Z is gas-phase only) */
      const float Y_He =
          p->chemistry_data.metal_mass_fraction[chemistry_element_He];
      p->chemistry_data.metal_mass_fraction[chemistry_element_H] =
          1.f - Y_He - p->chemistry_data.metal_mass_fraction_total -
          p->cooling_data.dust_mass / hydro_get_mass(p);

      /* Make sure H fraction does not go out of bounds */
      if (p->chemistry_data.metal_mass_fraction[chemistry_element_H] > 1.f ||
          p->chemistry_data.metal_mass_fraction[chemistry_element_H] < 0.f) {
        for (int i = chemistry_element_H; i < chemistry_element_count; i++) {
          warning("\telem[%d] is %g", i,
                  p->chemistry_data.metal_mass_fraction[i]);
        }

        error(
            "Hydrogen fraction exeeds unity or is negative for"
            " particle id=%lld due to dust sputtering",
            p->id);
      }
#endif
    }
  }
}

/**
 * @brief Compute particle quantities for the firehose model
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the #xpart data.
 * @param dt The time-step of this particle.
 */
__attribute__((always_inline)) INLINE void firehose_cooling_and_dust(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *restrict hydro_props,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, const double dt) {

  /* Initialize cooling time */
  p->cooling_data.mixing_layer_cool_time = 0.f;

  /* Only firehose stream particles need a cooling time during the run (the
   * mixing-layer time, used in chemistry_iact.h). For all other particles it
   * is only an output quantity, computed at snapshot time (cooling_io.h), so
   * skip the extra grackle call here. */
  if (p->chemistry_data.radius_stream <= 0.f ||
      p->chemistry_data.rho_ambient <= 0.f) {
    /* Gas that skips the cooling solve this step (decoupled, or with its
     * cooling shut off, which in KIARA-RT still goes through the solve) has
     * its dust sputtered here, as the solve would have done */
    if (dt > 0. && p->cooling_data.subgrid_temp == 0.f &&
        (p->decoupled || (!cooling->do_cooling_in_rt &&
                          p->feedback_data.cooling_shutoff_delay_time > 0.f)))
      cooling_sputter_dust(us, cosmo, cooling, p, xp, dt);
    return;
  }

  const float u = hydro_get_comoving_internal_energy(p, xp);

  /* It's a firehose particles, so compute the cooling rate
   * in the mixing layer. The ambient density is already capped at the
   * firehose maximum; cap the stream's own (SPH) density too, which inside
   * the ISM reflects the dense gas around it, otherwise the cap has no
   * effect there and streams could never escape the ISM. Comoving. */
  const float rho_max =
      cooling->firehose_rho_max * cosmo->a * cosmo->a * cosmo->a;
  const float rhocool = 0.5f * (min(p->chemistry_data.rho_ambient, rho_max) +
                                min(p->rho, rho_max));
  const float ucool = 0.5f * (p->chemistry_data.u_ambient + u);

  /* +ive if heating -ive if cooling*/
  p->cooling_data.mixing_layer_cool_time = cooling_time(
      phys_const, us, hydro_props, cosmo, cooling, p, xp, rhocool, ucool);
#ifdef FIREHOSE_DEBUG_CHECKS
  message("FIREHOSE_COOLING: id=%lld nH=%g T=%g rhoamb=%g Tamb=%g tcool=%g",
          p->id,
          hydro_get_physical_density(p, cosmo) * cooling->units.density_units *
              0.75 / 1.673e-24,
          u * cosmo->a_factor_internal_energy / cooling->temp_to_u_factor,
          p->chemistry_data.rho_ambient,
          p->chemistry_data.u_ambient * cosmo->a_factor_internal_energy /
              cooling->temp_to_u_factor,
          p->cooling_data.mixing_layer_cool_time);
#endif

  cooling_sputter_dust(us, cosmo, cooling, p, xp, dt);
}

/**
 * @brief Set subgrid ISM properties and initialise chemistry
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 */
void cooling_init_chemistry(
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p) {

  /* If it's eligible for SF and metal-free, crudely self-enrich to
     very small level; needed to kick-start Grackle dust. Arbitrary
     amount to kick-start the model */
  const float init_dust_to_gas = 0.2f;
  const float total_Z = chemistry_get_total_metal_mass_fraction_for_cooling(p);
  const float self_Z =
      (1.f - init_dust_to_gas) * cooling->self_enrichment_metallicity;
  /* Small margin so round-off in the enriched total doesn't re-trigger this
   * every step (which would reset any dust grown since) */
  if (p->cooling_data.subgrid_temp > 0.f && total_Z < 0.99f * self_Z) {
    /* Solar metal mass fraction, total and in the dust elements, from
     * crackle's SolarAbundances (elements crackle does not know are not
     * self-enriched) */
    float Z_sun = 0.f, Z_sun_dust = 0.f;
    for (int i = chemistry_element_C; i < chemistry_element_count; i++) {
      const int slot = cooling_crackle_slot(i);
      if (slot < 0) continue;
      Z_sun += cooling->chemistry.SolarAbundances[slot];
      if (dust_element_of_chemistry(i) >= 0)
        Z_sun_dust += cooling->chemistry.SolarAbundances[slot];
    }

    /* Distribute the self-enrichment metallicity among elements
       assuming solar abundance ratios; init_dust_to_gas of the dust
       elements is in dust */
    p->chemistry_data.metal_mass_fraction_total = 0.f;
    for (int i = chemistry_element_C; i < chemistry_element_count; i++) {
      const int slot = cooling_crackle_slot(i);

      /* Elements crackle does not know keep what they have */
      if (slot < 0) {
        p->chemistry_data.metal_mass_fraction_total +=
            p->chemistry_data.metal_mass_fraction[i];
        continue;
      }
      const int d = dust_element_of_chemistry(i);

      /* fraction of gas mass in each element (gas phase) */
      const float f_gas = (d >= 0) ? 1.f - init_dust_to_gas : 1.f;
      p->chemistry_data.metal_mass_fraction[i] =
          f_gas * cooling->chemistry.SolarAbundances[slot] *
          cooling->self_enrichment_metallicity;
      p->chemistry_data.metal_mass_fraction[i] /= Z_sun;

      /* Update to the new metal mass fraction */
      p->chemistry_data.metal_mass_fraction_total +=
          p->chemistry_data.metal_mass_fraction[i];

      /* fraction of dust mass in each element (sums to 1) */
      if (d >= 0)
        p->cooling_data.dust_mass_fraction[d] =
            cooling->chemistry.SolarAbundances[slot] / Z_sun_dust;
    }

    /* Dust holds the remaining init_dust_to_gas of the dust elements */
    p->cooling_data.dust_mass = init_dust_to_gas *
                                cooling->self_enrichment_metallicity *
                                (Z_sun_dust / Z_sun) * p->mass;
#if KIARA_DUST_N_BINS > 0
    /* This dust has the spectrum of dust without a size history */
    kiara_dust_distribution_seed(
        cooling->dust_initial_distribution,
        p->cooling_data.dust_mass_fraction[dust_element_C],
        p->cooling_data.dust_size_distribution);
#endif

    p->chemistry_data.metal_mass_fraction[chemistry_element_He] =
        cooling->chemistry.SolarAbundances[0];
    /* Since He is fixed at SolarAbundances[0], make sure the hydrogen
       fraction makes sense, i.e. X_H + Y_He + Z + D = 1. */
    p->chemistry_data.metal_mass_fraction[chemistry_element_H] =
        1.f - p->chemistry_data.metal_mass_fraction[chemistry_element_He] -
        p->chemistry_data.metal_mass_fraction_total -
        p->cooling_data.dust_mass / p->mass;

    if (p->chemistry_data.metal_mass_fraction[chemistry_element_H] > 1.f ||
        p->chemistry_data.metal_mass_fraction[chemistry_element_H] < 0.f) {
      for (int i = chemistry_element_H; i < chemistry_element_count; i++) {
        warning("\telem[%d] is %g", i,
                p->chemistry_data.metal_mass_fraction[i]);
      }

      error(
          "Hydrogen fraction exeeds unity or is negative for"
          " particle id=%lld",
          p->id);
    }
  }
}

/**
 * @brief Apply the cooling function to a particle.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param hydro_props The #hydro_props.
 * @param floor_props Properties of the entropy floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle' extended data.
 * @param iact_rates Interaction rates for radiative transfer (if used)
 * @param dt The time-step of this particle.
 * @param dt_therm The time-step operator used for thermal quantities.
 * @param set_u_directly If 1 (RT), set the new internal energy directly and
 * zero du/dt; if 0, set du/dt to the Grackle energy change over dt_therm.
 */
void cooling_do_grackle_cooling(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct hydro_props *hydro_props,
    const struct entropy_floor_properties *floor_props,
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, struct xpart *restrict xp, gr_float *iact_rates,
    const double dt, const double dt_therm, const int set_u_directly) {

  /* Self-enrich gas if very low metallicity */
  cooling_init_chemistry(cooling, p);

  /* Collect information about galaxy that the particle belongs to */
  const float galaxy_mstar = p->galaxy_data.stellar_mass;
  const float galaxy_ssfr = p->galaxy_data.specific_sfr;

  /* Compute the entropy floor */
  // const double T_warm = entropy_floor_temperature(p, cosmo, floor_props);
  const double T_warm = warm_ISM_temperature(p, cooling, phys_const, cosmo);
  const double u_warm = cooling_convert_warm_ISM_temp_to_u(T_warm, cooling, p);

  /* Compute the ISRF */
  p->cooling_data.G0 =
      fmax(cooling_compute_G0(
               p, xp, p->cooling_data.subgrid_dens, T_warm, cooling,
               galaxy_mstar, galaxy_ssfr,
               cooling_get_SNe_rate(cooling, p,
                                    cooling_get_SNe_step(cooling, p, dt, 0))),
           0.);

  /* Do grackle cooling */
  const float u_old = hydro_get_physical_internal_energy(p, xp, cosmo);
  // const float T_old = cooling_get_temperature( phys_const, hydro_props, us,
  // cosmo, cooling, p, xp); // for debugging only
  gr_float u_new = u_old;
  u_new = cooling_grackle_driver(phys_const, us, cosmo, hydro_props, cooling, p,
                                 xp, iact_rates, dt, T_warm, 0);

  /* Apply simulation-wide minimum temperature */
  u_new = max(u_new, hydro_props->minimal_internal_energy);

  /* Assign new thermal energy to particle */
  /* Calculate the cooling rate */
  float cool_du_dt = (u_new - u_old) / dt_therm;

  if (p->cooling_data.subgrid_temp == 0.) {
    /* Normal cooling; check that we are not going to go
     * below any of the limits */
    if (u_new > GRACKLE_HEATLIM * u_old) u_new = GRACKLE_HEATLIM * u_old;
    if (u_new < GRACKLE_COOLLIM * u_old) u_new = GRACKLE_COOLLIM * u_old;
    // u_new = max(u_new, u_warm);
    /* Get physical internal energy du_dt*/
    // const float hydro_du_dt = hydro_get_physical_internal_energy_dt(p,
    // cosmo);

    /* Rennehan: Recompute the actual thermal evolution after setting min/max */
    cool_du_dt = (u_new - u_old) / dt_therm;

    if (set_u_directly) {
      /* RT: directly set the new internal energy of the particle, and set
       * du/dt = 0 */
      hydro_set_physical_internal_energy(p, xp, cosmo, u_new);
      hydro_set_physical_internal_energy_dt(p, cosmo, 0.);
    } else {
      /* Update the internal energy time derivative,
       * which will be evolved later */
      hydro_set_physical_internal_energy_dt(p, cosmo, cool_du_dt);
    }

    /* Dust outside the ISM has already been sputtered by crackle in the
     * solve above (cooling_sputter_dust is only for gas that skips it) */
  } else {
    /* Particle is in subgrid mode; result is stored in subgrid_temp */
    p->cooling_data.subgrid_temp = cooling_convert_u_to_temp(
        u_new, xp->cooling_data.e_frac, cooling, p, xp);

    /* Set the subgrid cold ISM fraction for particle */
    /* Get H number density */
    const double rho = hydro_get_physical_density(p, cosmo);
    const float X_H =
        chemistry_get_metal_mass_fraction_for_cooling(p)[chemistry_element_H];
    const double n_H = rho * X_H / phys_const->const_proton_mass;

    const double fcold_max = cooling_compute_cold_ISM_fraction(n_H, cooling);

    /* Compute cooling time in warm ISM component */
    float rhocool = p->rho * (1.f - p->cooling_data.subgrid_fcold);
    rhocool = fmax(rhocool, 0.001f * p->rho);
    const float u = hydro_get_comoving_internal_energy(p, xp);
    float tcool = cooling_time(phys_const, us, hydro_props, cosmo, cooling, p,
                               xp, rhocool, u);

    /* Evolve fcold upwards by cooling from warm ISM on
     * relevant cooling timescale */
    if (tcool < 0.f) {
      p->cooling_data.subgrid_fcold +=
          (fcold_max - p->cooling_data.subgrid_fcold) * (1.f - exp(dt / tcool));
    }

    /* Compare the adiabatic heating to the heating required to heat the
     * gas back up to the equation of state line, and assume this is the
     * fraction of cold cloud mass destroyed. */
    if (cooling->ism_adiabatic_heating_method == 2) {
      /* Use adiabatic du/dt to evaporate cold gas clouds, into warm phase */
      const double f_evap =
          hydro_get_physical_internal_energy_dt(p, cosmo) * dt_therm /
          (hydro_get_physical_internal_energy(p, xp, cosmo) - u_new);

      /* If it's in the ISM of a galaxy, suppress cold fraction */
      if (f_evap > 0.f && galaxy_mstar > 0.f) {
        p->cooling_data.subgrid_fcold *= max(1. - f_evap, 0.f);
      }
    }

    /* Set internal energy time derivative to 0 for overall particle */
    hydro_set_physical_internal_energy_dt(p, cosmo, 0.f);

    /* No cooling in warm phase since it is fixed on the EoS */
    cool_du_dt = 0.f;

    /* Force the overall particle to lie on the equation of state
    hydro_set_physical_internal_energy(p, xp, cosmo, u_warm);*/

    /* set subgrid properties for use in SF routine */
    cooling_set_particle_subgrid_properties(phys_const, us, cosmo, hydro_props,
                                            floor_props, cooling, p, xp);

    /* Overall particle u is combination of EOS u and subgrid u */
    const float u_part = p->cooling_data.subgrid_fcold * u_new +
                         (1. - p->cooling_data.subgrid_fcold) * u_warm;
    hydro_set_physical_internal_energy(p, xp, cosmo, u_part);
  } /* subgrid mode */

  /* Store the radiated energy */
  xp->cooling_data.radiated_energy -= hydro_get_mass(p) * cool_du_dt * dt_therm;
}

/**
 * @brief Remove the SNe a gas particle has used over its step of length dt
 * from the number deposited on it by stellar feedback: a fraction
 * 1 - exp(-dt / tau) of them for an SN smoothing time tau, all of them
 * without one (see cooling_get_SNe_rate()). Particles that did not cool this
 * step (decoupled or with cooling shut off) lose them in the same way.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param dt The time-step of this particle.
 */
static INLINE void cooling_decay_SNe(
    const struct cooling_function_data *restrict cooling,
    struct part *restrict p, const double dt) {
#if COOLING_GRACKLE_MODE >= 2
  if (cooling->SNe_smoothing_time > 0.) {
    p->feedback_data.SNe_ThisTimeStep *= exp(-dt / cooling->SNe_smoothing_time);
  } else {
    p->feedback_data.SNe_ThisTimeStep = 0.f;
  }
#endif
}

/**
 * @brief Apply the cooling function to a particle.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param hydro_props The #hydro_props.
 * @param floor_props Properties of the entropy floor.
 * @param pressure_floor_props Properties of the pressure floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle' extended data.
 * @param dt The time-step of this particle.
 * @param dt_therm The time-step operator used for thermal quantities.
 * @param time The current time (since the Big Bang or start of the run) in
 * internal units.
 */
void cooling_cool_part(const struct phys_const *restrict phys_const,
                       const struct unit_system *restrict us,
                       const struct cosmology *restrict cosmo,
                       const struct hydro_props *hydro_props,
                       const struct entropy_floor_properties *floor_props,
                       const struct pressure_floor_props *pressure_floor_props,
                       const struct cooling_function_data *restrict cooling,
                       struct part *restrict p, struct xpart *restrict xp,
                       const double dt, const double dt_therm,
                       const double time) {

  /* Compute cooling time and other quantities needed for firehose */
  firehose_cooling_and_dust(phys_const, us, cosmo, hydro_props, cooling, p, xp,
                            dt);

  /* Update the subgrid properties */
  cooling_set_particle_subgrid_properties(phys_const, us, cosmo, hydro_props,
                                          floor_props, cooling, p, xp);

  /* No cooling happens over zero time */
  if (dt == 0.f || dt_therm == 0.f) return;

#if COOLING_GRACKLE_MODE >= 2 && KIARA_DUST_N_BINS > 0
  /* Grain-grain collisions change the sizes of the dust, not its mass */
  if (cooling->use_grackle_dust_evol)
    cooling_dust_collisions(phys_const, us, cosmo, cooling, p, xp, dt, time);
#endif

  /* In KIARA_RT we do cooling in rt_thermochemistry, so we don't do it here.
   * This task runs before stellar feedback and RT in each step, so the SNe
   * deposited last step have already been used by RT: remove them here. */
  if (cooling->do_cooling_in_rt) {
    cooling_decay_SNe(cooling, p, dt);
    return;
  }

  /* Cool unless the particle is decoupled or its cooling is shut off */
  if (!p->decoupled && !(p->feedback_data.cooling_shutoff_delay_time > 0.f)) {

    /* Interaction rates for RT; not used here */
    gr_float iact_rates[5] = {0., 0., 0., 0., 0.};

    /* Do the cooling and chemistry */
    cooling_do_grackle_cooling(phys_const, us, cosmo, hydro_props, floor_props,
                               cooling, p, xp, iact_rates, dt, dt_therm,
                               /*set_u_directly=*/0);

    /* Update cooling times this step. */
    p->cooling_data.ncool_this_step += 1;
  } else {
    /* No cooling, but the ionization state follows the gas */
    cooling_update_species_fixed_energy(cosmo, cooling, p, xp, dt);
  }

  /* The SNe deposited by stellar feedback have now been used (for the dust
   * and G0) over this step */
  cooling_decay_SNe(cooling, p, dt);
}

/**
 * @brief Set the subgrid properties (rho, T) of the gas particle for use
 *        in SF routine
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param hydro_props the hydro_props struct
 * @param floor_props Properties of the entropy floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
void cooling_set_particle_subgrid_properties(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct entropy_floor_properties *floor_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp) {

  /* No subgrid ISM if particle is decoupled */
  if (p->decoupled || p->feedback_data.cooling_shutoff_delay_time > 0.f) {
    /* Make sure these are always set for the wind particles */
    cooling_subgrid_exit(&p->cooling_data, &xp->cooling_data,
                         hydro_get_physical_density(p, cosmo));

    return;
  }

  /* Get temperature of overall particle */
  const double u = hydro_get_physical_internal_energy(p, xp, cosmo);
  const float temperature =
      cooling_convert_u_to_particle_temp(u, cooling, p, xp);

  /* Get density */
  const double rho = hydro_get_physical_density(p, cosmo);

  /* Subgrid model is on if particle is in the Jeans EOS regime */
  const double T_warm = warm_ISM_temperature(p, cooling, phys_const, cosmo);
  // entropy_floor_gas_temperature( rho, rho_com, cosmo, floor_props);
  const double u_warm = cooling_convert_warm_ISM_temp_to_u(T_warm, cooling, p);

  /* Check if it is in subgrid mode: Must be in Jeans EoS regime
   * and have nonzero cold gas */
  if (T_warm > 0 && u < u_warm * cooling->entropy_floor_margin) {
    /* YES: If first time in subgrid, set temperature to particle T,
       otherwise limit to particle T */
    if (p->cooling_data.subgrid_temp == 0.) {
      p->cooling_data.subgrid_temp = temperature;
#if COOLING_GRACKLE_MODE >= 2
      /* H2 the particle still carries (crackle evolves it outside the ISM) */
      const float H2_frac_part =
          xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac;
#endif
      /* Reset grackle subgrid quantities assuming neutral gas */
      cooling_grackle_init_part(cooling, p, xp);
      /* Initialize ISM cold fraction */
      p->cooling_data.subgrid_fcold = cooling->cold_ISM_frac;
#if COOLING_GRACKLE_MODE >= 2
      /* Assign the H2 to the cold phase (species are cold-phase values in
       * the subgrid ISM), limited to all of its hydrogen being molecular.
       * Like the other species it is reset to neutral, so H2+ becomes H2. */
      if (H2_frac_part > 0.f && p->cooling_data.subgrid_fcold > 0.f) {
        const float H2_frac_cold =
            min(H2_frac_part / p->cooling_data.subgrid_fcold,
                xp->cooling_data.HI_frac);
        xp->cooling_data.H2I_frac = H2_frac_cold;
        xp->cooling_data.HI_frac -= H2_frac_cold;
      }
#endif
    } else {
      /* Subgrid temperature should be no higher
       * than overall particle temperature */
      p->cooling_data.subgrid_temp =
          min(p->cooling_data.subgrid_temp, temperature);
    }

    /* Compute the cold-cloud density assuming pressure equilibrium. The
     * cold-phase energy uses the cold-phase species (reset to neutral above
     * on entry), so the pressure balance accounts for both phases' mu. */
    const double u_subgrid = cooling_convert_temp_to_u(
        p->cooling_data.subgrid_temp, xp->cooling_data.e_frac, cooling, p, xp);
    p->cooling_data.subgrid_dens =
        cooling_compute_subgrid_density(rho, u, u_subgrid, cooling);
  } else {
    /* NO: not in subgrid mode (subgrid temperature 0, density the actual
     * particle's physical density, no cold gas or ISRF) */
    cooling_subgrid_exit(&p->cooling_data, &xp->cooling_data, rho);
  }
}

/**
 * @brief Returns the subgrid temperature of a particle.
 *
 * @param p The particle.
 * @param xp The extended particle data.
 * @return The subgrid temperature in internal units.
 */
float cooling_get_subgrid_temperature(const struct part *p,
                                      const struct xpart *xp) {
  return p->cooling_data.subgrid_temp;
}

/**
 * @brief Returns the subgrid density of a particle.
 *
 * @param p The particle.
 * @param xp The extended particle data.
 * @return The subgrid density in physical internal units.
 */
float cooling_get_subgrid_density(const struct part *p,
                                  const struct xpart *xp) {
  return p->cooling_data.subgrid_dens;
}

/**
 * @brief Compute the y-Compton contribution of a #part based on the cooling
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
 * @return The y-Compton contribution (always 0 here).
 */
double cooling_get_ycompton(const struct phys_const *phys_const,
                            const struct hydro_props *hydro_props,
                            const struct unit_system *us,
                            const struct cosmology *cosmo,
                            const struct cooling_function_data *cooling,
                            const struct part *p, const struct xpart *xp) {

  return 0.;
}

/**
 * @brief Computes the cooling time-step.
 *
 * We return FLT_MAX so as to impose no limit on the time-step,
 * since Grackle sub-cycles the cooling as needed.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param phys_const The physical constants in internal units.
 * @param cosmo The #cosmology.
 * @param us The internal system of units.
 * @param hydro_props The #hydro_props.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @return The cooling time-step limit (FLT_MAX: no limit).
 */
float cooling_timestep(const struct cooling_function_data *restrict cooling,
                       const struct phys_const *restrict phys_const,
                       const struct cosmology *restrict cosmo,
                       const struct unit_system *restrict us,
                       const struct hydro_props *hydro_props,
                       const struct part *restrict p,
                       const struct xpart *restrict xp) {

  return FLT_MAX;
}

/**
 * @brief Split the coolong content of a particle into n pieces
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param n The number of pieces to split into.
 */
void cooling_split_part(struct part *p, struct xpart *xp, double n) {

  xp->cooling_data.radiated_energy /= n;
#if COOLING_GRACKLE_MODE >= 2
  p->cooling_data.dust_mass /= n;
  /* The SNe deposited on the particle are shared between its n parts */
  p->feedback_data.SNe_ThisTimeStep /= n;
#endif
}

/**
 * @brief Initialises the cooling unit system.
 *
 * @param us The current internal system of units.
 * @param phys_const The #phys_const.
 * @param cooling The cooling properties to initialize
 */
void cooling_init_units(const struct unit_system *us,
                        const struct phys_const *phys_const,
                        struct cooling_function_data *cooling) {

  /* These are conversions from code units to cgs. */

  /* first cosmo:
     units for the expansion factor,
     use cosmological redshift!
     a_value is updated in cooling_update() */
  cooling->units.a_units = 1.0;
  if (cooling->redshift == -1) {
    cooling->units.a_value = 0.01;
  } else {
    cooling->units.a_value = 1.0;
  }

  /* We assume here all quantities to be in physical coordinate */
  cooling->units.comoving_coordinates = 0;

  /* CMB temperature */
  cooling->T_CMB_0 = phys_const->const_T_CMB_0 *
                     units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  /* then units */
  /* converts physical density to cgs number density for H */
  cooling->units.density_units =
      units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
  cooling->units.length_units =
      units_cgs_conversion_factor(us, UNIT_CONV_LENGTH);
  cooling->units.time_units = units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  cooling->units.velocity_units =
      units_cgs_conversion_factor(us, UNIT_CONV_VELOCITY);

  cooling->temp_to_u_factor =
      phys_const->const_boltzmann_k /
      (hydro_gamma_minus_one * phys_const->const_proton_mass *
       units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE));
  cooling->dudt_units =
      units_cgs_conversion_factor(us, UNIT_CONV_ENERGY_PER_UNIT_MASS) /
      units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  cooling->energy_units = units_cgs_conversion_factor(us, UNIT_CONV_ENERGY);

  /* converts galaxy sSFR into G0 by scaling to MW values */
  const double time_to_yr = units_cgs_conversion_factor(us, UNIT_CONV_TIME) /
                            (365.25f * 24.f * 60.f * 60.f);
  const double mass_to_solar_mass = 1.f / phys_const->const_solar_mass;
  const double length_to_pc =
      units_cgs_conversion_factor(us, UNIT_CONV_LENGTH) / 3.08567758e18f;

  cooling->time_to_Myr = time_to_yr * 1.e-6;
  cooling->mass_to_solar_mass = mass_to_solar_mass;

  const double vel_to_km_s =
      units_cgs_conversion_factor(us, UNIT_CONV_VELOCITY) * 1.e-5;
  cooling->potential_to_kms2 = vel_to_km_s * vel_to_km_s;
  cooling->ff_const = sqrt(3. * M_PI / (32. * phys_const->const_newton_G));

  /* Get the surface density unit Msun / pc^2 in internal units */
  const double Msun_per_pc2 =
      phys_const->const_solar_mass /
      (phys_const->const_parsec * phys_const->const_parsec);

  cooling->surface_rho_to_Msun_per_parsec2 = 1. / Msun_per_pc2;

  /* G0 for MW=1.6 (Parravano etal 2003).  */
  /* Scaled to SFR density in solar neighborhood =0.002 Mo/Gyr/pc^3
     (J. Isern 2019) */
  // const float sfr_density_solar = 0.002f;
  /* SFR within solar circle is 1.5 Mo/yr */
  const float sfr_density_solar = 0.066f;
  cooling->G0_factor1 = 1.6f * mass_to_solar_mass /
                        (sfr_density_solar * time_to_yr * 1.e-9) /
                        (length_to_pc * length_to_pc * length_to_pc);

  /* Calibrated to sSFR for MW=2.71e-11 (Licquia etal 2015) */
  cooling->G0_factor2 = 1.6f / (2.71e-11f * time_to_yr);

  /* Calibrated to an SN rate of 0.015 per year for MW (BC Reed 2005);
   * multiplies the SN rate in internal units */
  cooling->G0_factorSNe = 1.6f / (0.015f * time_to_yr);

  /* Method 7 galaxy term, G0 = G0_factor_galaxy SFR / (r^2 + r_sfr^2): the
   * galaxy's young stars as a source softened over its SFR radius, normalised
   * to G0 = 1.6 at the MW solar circle (SFR 1.65 Msun/yr, Licquia & Newman
   * 2015; R0 = 8.2 kpc; SFR-weighted rms radius ~6.4 kpc, i.e. sqrt(6) times
   * a 2.6 kpc exponential disc), so implicitly with the MW's attenuation. The
   * softening is at least 0.5 kpc (galaxies with too few SF particles have no
   * SFR radius). */
  const double length_to_kpc = length_to_pc * 1.e-3;
  const double sfr_mw = 1.65, r0_mw = 8.2, rsfr_mw = 6.4;
  cooling->G0_factor_galaxy = 1.6 * (r0_mw * r0_mw + rsfr_mw * rsfr_mw) /
                              sfr_mw * mass_to_solar_mass / time_to_yr /
                              (length_to_kpc * length_to_kpc);
  cooling->G0_softening_min = 0.5 / length_to_kpc;
}

/**
 * @brief Initialises Grackle.
 *
 * @param cooling The cooling properties to initialize
 */
void cooling_init_grackle(struct cooling_function_data *cooling) {

#ifdef SWIFT_DEBUG_CHECKS
  /* enable verbose for grackle */
  grackle_verbose = 1;
#endif

  chemistry_data *chemistry = &cooling->chemistry;

  /* Create a chemistry object for parameters and rate data. */
  if (set_default_chemistry_parameters(chemistry) == 0) {
    error("Error in set_default_chemistry_parameters.");
  }

  // Set parameter values for chemistry & cooling

  // Flag to activate the grackle machinery:
  chemistry->use_grackle = 2;  // 1=original grackle, 2=crackle
  /* Flag to include radiative cooling and actually update the thermal energy
   * during the chemistry solver. If off, the chemistry species will still be
   * updated. The most common reason to set this to off is to iterate the
   * chemistry network to an equilibrium state. */
  chemistry->with_radiative_cooling = 1;

  /* Flag to control which primordial chemistry network is used (set by Config
   * file) */
  chemistry->primordial_chemistry = COOLING_GRACKLE_MODE;

  /** Flag to enable H2 formation on dust grains, dust cooling, and dust-gas
   * heat transfer follow Omukai (2000). This assumes that the dust to gas ratio
   * scales with the metallicity. Default: 0. */
  chemistry->h2_on_dust = 0;

  /* Flag to enable metal cooling using the Cloudy tables. If enabled, the
   * cooling table to be used must be specified with the grackle_data_file
   * parameter. Default: 0. */
  chemistry->metal_cooling = cooling->with_metal_cooling;
  chemistry->metal_cooling_factor = cooling->metal_line_cooling_factor;

  /* Flag to enable an effective CMB temperature floor. This is implemented by
   * subtracting the value of the cooling rate at TCMB from the total cooling
   * rate. Default: 1. */
  chemistry->cmb_temperature_floor = 1;

  /* Flag to enable a UV background. If enabled, the cooling table to be used
   * must be specified with the grackle_data_file parameter. Default: 0. */
  chemistry->UVbackground = cooling->with_uv_background;

  /* Path to the data file containing the metal cooling and UV background
   * tables: */
  chemistry->grackle_data_file = cooling->cloudy_table;

  /* The ratio of specific heats for an ideal gas. A direct calculation for the
   * molecular component is used if primordial_chemistry > 1. Default: 5/3. */
  chemistry->Gamma = hydro_gamma;

  /* Flag to control which three-body H2 formation rate is used. */
  chemistry->three_body_rate = 0;

  /* Flag to enable H2 collision-induced emission cooling from Ripamonti & Abel
   * (2004). Default: 0. */
  chemistry->cie_cooling = 0;

  /* Flag to enable H2 cooling attenuation from Ripamonti & Abel (2004).
   * Default: 0 */
  chemistry->h2_optical_depth_approximation = 0;
  /* Photo-electric heating from dust. Crackle applies it whenever
   * use_isrf_field is set, as Wolfire et al. (1995) eq. 1:
   * gammah * 0.05 * G0, which needs gammah = 1e-24 erg/s, i.e. mode 2.
   * (Mode 0/1 would make gammah = photoelectric_heating_rate, which already
   * includes epsilon = 0.05 and G0 = 1.7, giving heating ~12x too low.) */
  chemistry->photoelectric_heating = 2;
  chemistry->photoelectric_heating_rate = 8.5e-26; /* unused in mode 2 */

  /* Flag to enable Compton heating from an X-ray background following Madau &
   * Efstathiou (1999). Default: 0. */
  chemistry->Compton_xray_heating = 0;

  /* Intensity of a constant Lyman-Werner H2 photo-dissociating radiation field,
   * in units of 10-21 erg s-1 cm-2 Hz-1 sr-1. Default: 0. */
  chemistry->LWbackground_intensity = 0;

  /* Flag to enable suppression of Lyman-Werner flux due to Lyman-series
   * absorption
   *    (giving a sawtooth pattern), taken from Haiman & Abel, & Rees (2000).
   *    Default: 0. */
  chemistry->LWbackground_sawtooth_suppression = 0;

  /* volumetric heating rates is being provided in the volumetric_heating_rate
   * field of grackle_field_data */
  chemistry->use_volumetric_heating_rate =
      cooling->provide_volumetric_heating_rates;

  /* specific heating rates is being provided in the specific_heating_rate field
   * of grackle_field_data */
  chemistry->use_specific_heating_rate =
      cooling->provide_specific_heating_rates;

  /* Set parameters of temperature floor: 0=none, 1=provide scalar,
   * 2=provide array */
  chemistry->use_temperature_floor = 2;

  /* arrays of ionization and heating rates from radiative transfer solutions
   * are being provided */
  chemistry->use_radiative_transfer = cooling->with_radiative_transfer;

  /* must be enabled to couple the passed radiative transfer fields to the
   * chemistry solver */
  chemistry->radiative_transfer_coupled_rate_solver = 0;

  /* enable intermediate stepping in applying radiative transfer fields to
   * chemistry solver. */
  chemistry->radiative_transfer_intermediate_step = 0;

  /* only use hydrogen ionization and heating rates from the radiative transfer
   * solutions. */
  chemistry->radiative_transfer_hydrogen_only = 0;

  /* Use self-shielding; 0=none, 1=HI only, 2=HI+HeI, 3=HI+HeI but
   * set HeII rates to 0 */
  chemistry->self_shielding_method = cooling->self_shielding_method;
  chemistry->HeII_reionization_redshift = cooling->HeII_reionization_redshift;
  chemistry->HeII_reionization_width = cooling->HeII_reionization_width;

  /* control behaviour of Grackle sub-step integrator */
  chemistry->max_iterations = cooling->max_step;
  chemistry->exit_after_iterations_exceeded = 0;
  chemistry->accuracy = cooling->timestep_accuracy;

  /* control behaviour of Grackle sub-step integration damping */
  if (cooling->grackle_damping_interval > 0) {
    chemistry->use_subcycle_timestep_damping = 1;
    chemistry->subcycle_timestep_damping_interval =
        cooling->grackle_damping_interval;
  } else {
    chemistry->use_subcycle_timestep_damping = 0;
    chemistry->subcycle_timestep_damping_interval = 0;
  }
  /* run on a single thread since Swift sends each particle to a single thread
   *chemistry->omp_nthreads = 1; */

  /* Dust, H2 and ISRF parameters (shared with the KIARA-RT instance) */
  cooling_set_crackle_dust_parameters(cooling, chemistry);

  cooling->use_grackle_h2_form =
      cooling->use_grackle_dust_evol && COOLING_GRACKLE_MODE >= 2;

#ifdef CRACKLE_VALIDATE
  /* Initialise the external library with the same parameters */
  crackle_validate_init(crackle_validate_global, chemistry, &cooling->units,
                        sizeof(chemistry_data), sizeof(code_units),
                        sizeof(grackle_field_data));
#endif

  /* Initialize the chemistry object. */
  if (initialize_chemistry_data(&cooling->units) == 0) {
    error("Error in initialize_chemistry_data.");
  }

  /* What crackle needs at the current redshift (updated every step) */
  cooling_prepare_crackle_step(cooling);
}

/**
 * @brief Set the dust, H2 and ISRF parameters of a crackle chemistry
 * instance from the cooling properties.
 *
 * Used for the cooling instance and for the KIARA-RT one, so that both
 * follow the same KIARACooling parameters. Call before initialising the
 * chemistry data.
 *
 * @param cooling The cooling properties.
 * @param chemistry The crackle chemistry parameters to set.
 */
void cooling_set_crackle_dust_parameters(
    const struct cooling_function_data *cooling, chemistry_data *chemistry) {

  /* Turn on Li+ 2019 dust evolution model */
  chemistry->use_dust_evol = cooling->use_grackle_dust_evol;
  chemistry->use_dust_density_field = cooling->use_grackle_dust_evol;

  /* Load dust evolution parameters */
  if (cooling->use_grackle_dust_evol == 1) {
    chemistry->dust_destruction_eff = cooling->dust_destruction_eff;
#if KIARA_DUST_N_BINS > 0
    chemistry->dust_shock_destruction_model =
        cooling->dust_shock_destruction_model;
    chemistry->dust_aromatisation_time_Myr =
        cooling->dust_aromatisation_time_Myr;
    chemistry->dust_aromatic_balance_G0 = cooling->dust_aromatic_balance_G0;
    chemistry->dust_aromatic_Z_threshold = cooling->dust_aromatic_Z_threshold;
    chemistry->dust_carbon_growth_Z_threshold =
        cooling->dust_carbon_growth_Z_threshold;
    chemistry->dust_carbon_growth_Z_width = cooling->dust_carbon_growth_Z_width;
    chemistry->dust_carbon_growth_boost = cooling->dust_carbon_growth_boost;
    chemistry->dust_carbon_growth_tau_threshold =
        cooling->dust_carbon_growth_tau_threshold;
    chemistry->dust_destruction_eff_carbon =
        cooling->dust_destruction_eff_carbon;
#else
    chemistry->dust_shock_destruction_model = 0;
    chemistry->dust_aromatisation_time_Myr = 0.;
    chemistry->dust_aromatic_balance_G0 = 0.;
    chemistry->dust_aromatic_Z_threshold = 0.;
    chemistry->dust_carbon_growth_Z_threshold = 0.;
    chemistry->dust_carbon_growth_Z_width = 0.;
    chemistry->dust_carbon_growth_boost = 1.;
    chemistry->dust_carbon_growth_tau_threshold = 0.;
    chemistry->dust_destruction_eff_carbon = cooling->dust_destruction_eff;
#endif
    chemistry->sne_coeff = cooling->dust_sne_coeff;
    chemistry->sne_shockspeed = cooling->dust_sne_shockspeed;
    chemistry->dust_grainsize = cooling->dust_grainsize;
    chemistry->dust_growth_densref = cooling->dust_growth_densref;
    chemistry->dust_growth_tauref = cooling->dust_growth_tauref;
    chemistry->dust_oxygen_stoichiometric_cap =
        cooling->dust_oxygen_stoichiometric_cap;
    chemistry->H2_isrf_dissociation = cooling->H2_isrf_dissociation;
    chemistry->H2_isrf_dissociation_rate = cooling->H2_isrf_dissociation_rate;
    chemistry->H2_dust_shielding_cross_section =
        cooling->H2_dust_shielding_cross_section;
    chemistry->H2_sternberg_limit = cooling->H2_sternberg_limit;
    /* Enable dust temperature calculation using ISRF */
    chemistry->metal_cooling = 1;
    chemistry->dust_chemistry = 1;
    chemistry->h2_on_dust = 1;
    chemistry->use_isrf_field = 1;
    chemistry->H2_self_shielding = 3;
    /* 2 means we specify the H2 shielding
       length ourselves (the gas smoothing length) */
    chemistry->H2_custom_shielding = 2;
    /* Solar abundances to pass to Grackle:
       He  (10.93 in units where log[H]=12, so photospheric mass fraction
          -> Y=0.2485 [Hydrogen X=0.7381]; Anders+Grevesse Y=0.2485, X=0.7314)
       C   (8.43 -> 2.38e-3, AG=3.18e-3)
       N   (7.83 -> 0.70e-3, AG=1.15e-3)
       O   (8.69 -> 5.79e-3, AG=9.97e-3)
       Ne  (7.93 -> 1.26e-3, AG=1.72e-3)
       Mg  (7.60 -> 7.14e-4, AG=6.75e-4)
       Si  (7.51 -> 6.71e-4, AG=7.30e-4)
       S   (7.12 -> 3.12e-4, AG=3.80e-4)
       Ca  (6.34 -> 0.65e-4, AG=0.67e-4)
       Fe (7.50 -> 1.31e-3, AG=1.92e-3)
       */
    chemistry->SolarAbundances[0] = 0.2485;
    chemistry->SolarAbundances[1] = 2.38e-3;
    chemistry->SolarAbundances[2] = 0.70e-3;
    chemistry->SolarAbundances[3] = 5.79e-3;
    chemistry->SolarAbundances[4] = 1.26e-3;
    chemistry->SolarAbundances[5] = 7.14e-4;
    chemistry->SolarAbundances[6] = 6.71e-4;
    chemistry->SolarAbundances[7] = 3.12e-4;
    chemistry->SolarAbundances[8] = 0.65e-4;
    chemistry->SolarAbundances[9] = 1.31e-3;
  } else {
    chemistry->use_dust_evol = 0;
  }
}

/**
 * @brief Initialises the cooling properties.
 *
 * @param parameter_file The parsed parameter file.
 * @param us The current internal system of units.
 * @param phys_const The physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cooling The cooling properties to initialize
 */
void cooling_init_backend(struct swift_params *parameter_file,
                          const struct unit_system *us,
                          const struct phys_const *phys_const,
                          const struct hydro_props *hydro_props,
                          struct cooling_function_data *cooling) {

  if (GRACKLE_NPART != 1)
    error("Grackle with multiple particles not implemented");

  /* read parameters */
  cooling_read_parameters(parameter_file, cooling, phys_const, us);

  /* Maximal density of the firehose mixing layer: the same cap as the
   * ambient density in the chemistry
   * (KIARAChemistry:firehose_nh_ambient_max_cgs, a physical H number density),
   * converted to a physical mass density */
  cooling->firehose_rho_max =
      parser_get_opt_param_double(
          parameter_file, "KIARAChemistry:firehose_nh_ambient_max_cgs", 0.1) *
      phys_const->const_proton_mass /
      (hydro_props->hydrogen_mass_fraction *
       units_cgs_conversion_factor(us, UNIT_CONV_NUMBER_DENSITY));

  /* Floor on the self-shielding length: the mean interparticle spacing is
   * h / eta_neighbours */
  cooling->min_shield_h_frac =
      MIN_SHIELD_SPACING_FRAC / hydro_props->eta_neighbours;

  /* Set up the units system. */
  cooling_init_units(us, phys_const, cooling);

  /* Set up grackle */
  cooling_init_grackle(cooling);

#if KIARA_DUST_N_BINS > 0
  cooling_init_dust_lognormal(cooling);
#endif
}

/**
 * @brief Clean-up the memory allocated for the cooling routines
 *
 * @param cooling the cooling data structure.
 */
void cooling_clean(struct cooling_function_data *cooling) {
  //_free_chemistry_data(&cooling->chemistry, &grackle_rates);
#if KIARA_DUST_N_BINS > 0
  if (cooling->dust_collision_phases >= 3)
    kiara_dust_lognormal_table_free(&cooling->dust_lognormal_table);
#endif
}

/**
 * @brief Write a cooling struct to the given FILE as a stream of bytes.
 *
 * Nothing to do beyond writing the structure from the stream.
 *
 * @param cooling the struct
 * @param stream the file stream
 */
void cooling_struct_dump(const struct cooling_function_data *cooling,
                         FILE *stream) {
  restart_write_blocks((void *)cooling, sizeof(struct cooling_function_data), 1,
                       stream, "cooling", "cooling function");
}

/**
 * @brief Restore a hydro_props struct from the given FILE as a stream of
 * bytes.
 *
 * Nothing to do beyond reading the structure from the stream.
 *
 * @param cooling the struct
 * @param stream the file stream
 * @param cosmo #cosmology structure
 */
void cooling_struct_restore(struct cooling_function_data *cooling, FILE *stream,
                            const struct cosmology *cosmo) {
  restart_read_blocks((void *)cooling, sizeof(struct cooling_function_data), 1,
                      stream, NULL, "cooling function");

  /* Set up grackle */
  cooling_init_grackle(cooling);

#if KIARA_DUST_N_BINS > 0
  /* The table's pointers in the restart file are stale: tabulate again */
  cooling_init_dust_lognormal(cooling);
#endif
}
