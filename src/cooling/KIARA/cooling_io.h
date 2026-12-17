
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
#ifndef SWIFT_COOLING_KIARA_IO_H
#define SWIFT_COOLING_KIARA_IO_H

/* Local includes */
#include "chemistry/KIARA/dust_parameters.h"
#include "cooling.h"
#include "cooling_properties.h"
#include "engine.h"
#include "io_properties.h"

#ifdef HAVE_HDF5

/**
 * @brief Writes the current model of cooling  to the file
 *
 * @param h_grp The HDF5 group in which to write
 * @param h_grp_columns The HDF5 group containing named columns
 * @param cooling The #cooling_function_data
 */
__attribute__((always_inline)) INLINE static void cooling_write_flavour(
    hid_t h_grp, hid_t h_grp_columns,
    const struct cooling_function_data *cooling) {

#if COOLING_GRACKLE_MODE == 0
  io_write_attribute_s(h_grp, "Cooling Model", "Grackle0");
#elif COOLING_GRACKLE_MODE == 1
  io_write_attribute_s(h_grp, "Cooling Model", "Grackle1");
#elif COOLING_GRACKLE_MODE == 2
  io_write_attribute_s(h_grp, "Cooling Model", "Grackle2");
#elif COOLING_GRACKLE_MODE == 3
  io_write_attribute_s(h_grp, "Cooling Model", "Grackle3");
#else
  error("This function should be called only with one of the Grackle cooling.");
#endif

#if KIARA_DUST_N_BINS > 0
  io_write_attribute_i(h_grp, "KIARA dust materials", KIARA_DUST_N_MATERIALS);
  io_write_attribute_s(h_grp, "KIARA dust material order",
                       "carbonaceous silicate");
  io_write_attribute_i(h_grp, "KIARA dust size bins per material",
                       KIARA_DUST_N_BINS);
  io_write_attribute(h_grp, "KIARA dust grain-size bin radii [micron]", DOUBLE,
                     cooling->dust_grain_sizes, KIARA_DUST_N_BINS);
  io_write_attribute_s(
      h_grp, "KIARA dust grain-size bin representation",
      "Each bin holds grains of a single radius (the bin radius, a pivot), "
      "not a range; grains of other radii are split between the two "
      "neighbouring pivots conserving mass and number");
  io_write_attribute_s(h_grp, "KIARA dust initial source",
                       cooling->dust_initial_source ? "AGB" : "SNII");
  io_write_attribute_i(h_grp, "KIARA dust coagulation",
                       cooling->dust_coagulation);
  io_write_attribute_d(h_grp, "KIARA dust coagulation boost",
                       cooling->dust_coagulation_boost);
  io_write_attribute_i(h_grp, "KIARA dust coagulation boost molecular only",
                       cooling->dust_coagulation_boost_molecular);
  io_write_attribute_i(h_grp, "KIARA dust shattering",
                       cooling->dust_shattering);
  io_write_attribute_d(h_grp, "KIARA dust grain density [g/cm^3]",
                       cooling->dust_grain_density);
  io_write_attribute_d(h_grp, "KIARA dust collision velocity cap",
                       cooling->dust_collision_velocity_cap);
  io_write_attribute_i(h_grp, "KIARA dust collision phases",
                       cooling->dust_collision_phases);
  io_write_attribute_i(h_grp, "KIARA dust grain velocity model",
                       cooling->dust_grain_velocity_model);
  io_write_attribute_d(h_grp, "KIARA dust grain velocity Mach number cold",
                       cooling->dust_grain_velocity_mach_cold);
  io_write_attribute_d(h_grp, "KIARA dust grain velocity Mach number warm",
                       cooling->dust_grain_velocity_mach_warm);
  io_write_attribute_i(h_grp, "KIARA dust shock destruction model",
                       cooling->dust_shock_destruction_model);
  io_write_attribute_d(h_grp, "KIARA dust carbon destruction efficiency",
                       cooling->dust_destruction_eff_carbon);
  io_write_attribute_d(h_grp, "KIARA dust aromatisation time at G0=1 [Myr]",
                       cooling->dust_aromatisation_time_Myr);
  io_write_attribute_d(h_grp, "KIARA dust aromatic balance G0",
                       cooling->dust_aromatic_balance_G0);
  io_write_attribute_d(h_grp, "KIARA dust aromatic metallicity threshold [Zsun]",
                       cooling->dust_aromatic_Z_threshold);
  io_write_attribute_d(h_grp,
                       "KIARA dust carbon growth metallicity threshold [Zsun]",
                       cooling->dust_carbon_growth_Z_threshold);
  io_write_attribute_d(h_grp,
                       "KIARA dust carbon growth metallicity width [Zsun]",
                       cooling->dust_carbon_growth_Z_width);
  io_write_attribute_d(h_grp, "KIARA dust carbon growth boost",
                       cooling->dust_carbon_growth_boost);
  io_write_attribute_d(h_grp, "KIARA dust carbon growth tau threshold",
                       cooling->dust_carbon_growth_tau_threshold);
#endif
}
#endif

#if KIARA_DUST_N_BINS > 0
/**
 * @brief Snapshot converter: carbonaceous dust mass in each grain-size bin.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The masses.
 */
INLINE static void convert_part_carbonaceous_dust_bin_masses(
    const struct engine *e, const struct part *p, const struct xpart *xp,
    float *ret) {
  for (int bin = 0; bin < KIARA_DUST_N_BINS; ++bin)
    ret[bin] =
        p->cooling_data.dust_mass *
        p->cooling_data.dust_size_distribution[kiara_dust_carbonaceous][bin];
}

/**
 * @brief Snapshot converter: silicate dust mass in each grain-size bin.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The masses.
 */
INLINE static void convert_part_silicate_dust_bin_masses(const struct engine *e,
                                                         const struct part *p,
                                                         const struct xpart *xp,
                                                         float *ret) {
  for (int bin = 0; bin < KIARA_DUST_N_BINS; ++bin)
    ret[bin] = p->cooling_data.dust_mass *
               p->cooling_data.dust_size_distribution[kiara_dust_silicate][bin];
}
#endif

/**
 * @brief Snapshot converter: atomic hydrogen (HI) mass of a gas particle.
 *
 * With H2 chemistry (mode >= 2), in the subgrid ISM the species fractions
 * are those of the cold phase, so (as for H2) this is the HI fraction times
 * the cold fraction; outside the ISM the particle is single-phase.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The HI mass.
 */
INLINE static void convert_part_HI_mass(const struct engine *e,
                                        const struct part *p,
                                        const struct xpart *xp, float *ret) {

  *ret = hydro_get_mass(p) * xp->cooling_data.HI_frac;
#if COOLING_GRACKLE_MODE >= 2
  if (p->cooling_data.subgrid_temp > 0.f) *ret *= p->cooling_data.subgrid_fcold;
#endif
}

/**
 * @brief Snapshot converter: molecular hydrogen mass of a gas particle.
 *
 * With H2 chemistry (mode >= 2) this is the H2I + H2II fraction, times the
 * cold fraction in the subgrid ISM (where the fractions are cold-phase
 * values); outside the ISM the particle is single-phase. Otherwise all
 * non-HI hydrogen of star-forming gas is counted as H2.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The H2 mass.
 */
INLINE static void convert_part_H2_mass(const struct engine *e,
                                        const struct part *p,
                                        const struct xpart *xp, float *ret) {

  float H2_frac = 0.;
  // const float X_H =
  // chemistry_get_metal_mass_fraction_for_cooling(p)[chemistry_element_H];
#if COOLING_GRACKLE_MODE >= 2
  H2_frac = xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac;
  *ret = hydro_get_mass(p) * H2_frac;
  if (p->cooling_data.subgrid_temp > 0.f) *ret *= p->cooling_data.subgrid_fcold;
#else
  if (p->sf_data.SFR > 0) H2_frac = 1. - xp->cooling_data.HI_frac;
  *ret = hydro_get_mass(p) * H2_frac;
#endif
}

/**
 * @brief Snapshot converter: ionised hydrogen (HII) mass of a gas particle.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The HII mass.
 */
INLINE static void convert_part_HII_mass(const struct engine *e,
                                         const struct part *p,
                                         const struct xpart *xp, float *ret) {

  *ret = hydro_get_mass(p) * xp->cooling_data.HII_frac;
}

/**
 * @brief Snapshot converter: HeI mass of a gas particle.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The HeI mass.
 */
INLINE static void convert_part_HeI_mass(const struct engine *e,
                                         const struct part *p,
                                         const struct xpart *xp, float *ret) {

  *ret = hydro_get_mass(p) * xp->cooling_data.HeI_frac;
}

/**
 * @brief Snapshot converter: HeII mass of a gas particle.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The HeII mass.
 */
INLINE static void convert_part_HeII_mass(const struct engine *e,
                                          const struct part *p,
                                          const struct xpart *xp, float *ret) {

  *ret = hydro_get_mass(p) * xp->cooling_data.HeII_frac;
}

/**
 * @brief Snapshot converter: HeIII mass of a gas particle.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The HeIII mass.
 */
INLINE static void convert_part_HeIII_mass(const struct engine *e,
                                           const struct part *p,
                                           const struct xpart *xp, float *ret) {

  *ret = hydro_get_mass(p) * xp->cooling_data.HeIII_frac;
}

/**
 * @brief Snapshot converter: electron abundance of a gas particle.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The electron fraction (grackle convention n_e m_H / rho).
 */
INLINE static void convert_part_e_density(const struct engine *e,
                                          const struct part *p,
                                          const struct xpart *xp, float *ret) {

  *ret = (float)xp->cooling_data.e_frac;
}

/**
 * @brief Snapshot converter: co-moving density of the subgrid ISM cold phase
 * (stored physical in the particle), for the usual a^-3 convention.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The co-moving subgrid density (internal units).
 */
INLINE static void convert_part_subgrid_density(const struct engine *e,
                                                const struct part *p,
                                                const struct xpart *xp,
                                                float *ret) {

  const double a = e->cosmology->a;
  *ret = (float)(p->cooling_data.subgrid_dens * a * a * a);
}

/**
 * @brief Snapshot converter: temperature of a gas particle.
 *
 * In the subgrid ISM this uses the warm-phase mean molecular weight.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The temperature (internal units).
 */
INLINE static void convert_part_T(const struct engine *e, const struct part *p,
                                  const struct xpart *xp, float *ret) {

  const float u = hydro_get_physical_internal_energy(p, xp, e->cosmology);
  *ret = cooling_convert_u_to_particle_temp(u, e->cooling_func, p, xp);
}

/**
 * @brief Snapshot converter: cooling time of a gas particle.
 *
 * Firehose stream particles report the mixing-layer cooling time from the
 * last cooling step; all others have their own cooling time computed here.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The cooling time (internal units).
 */
INLINE static void convert_part_cooling_time(const struct engine *e,
                                             const struct part *p,
                                             const struct xpart *xp,
                                             float *ret) {

  /* Firehose stream particles: the mixing-layer cooling time computed
   * during the last cooling step */
  if (p->chemistry_data.radius_stream > 0.f &&
      p->chemistry_data.rho_ambient > 0.f) {
    *ret = p->cooling_data.mixing_layer_cool_time;
    return;
  }

  /* Everyone else: the particle's own cooling time, computed only here
   * (cooling_time() renormalizes the species in xp, so use a copy) */
  struct xpart xp_temp = *xp;
  *ret =
      cooling_time(e->physical_constants, e->internal_units,
                   e->hydro_properties, e->cosmology, e->cooling_func, p,
                   &xp_temp, p->rho, hydro_get_comoving_internal_energy(p, xp));
}

/**
 * @brief Specifies which particle fields to write to a dataset
 *
 * @param parts The particle array.
 * @param xparts The extra particle array.
 * @param list The list of i/o properties to write.
 *
 * @return Returns the number of fields to write.
 */
__attribute__((always_inline)) INLINE static int cooling_write_particles(
    const struct part *parts, const struct xpart *xparts,
    struct io_props *list) {

  int num = 0;

#if COOLING_GRACKLE_MODE >= 1
  /* List what we want to write */
  list[num] = io_make_output_field_convert_part(
      "AtomicHydrogenMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts, xparts,
      convert_part_HI_mass, "Atomic hydrogen (HI) masses.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "IonizedHydrogenMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts, xparts,
      convert_part_HII_mass, "Ionized hydrogen (HII) masses.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "MolecularHydrogenMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts, xparts,
      convert_part_H2_mass, "Molecular hydrogen (H2) masses.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "HeIMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts, xparts,
      convert_part_HeI_mass, "HeI masses.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "HeIIMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts, xparts,
      convert_part_HeII_mass, "HeII masses.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "HeIIIMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts, xparts,
      convert_part_HeIII_mass, "HeIII masses.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "ElectronNumberDensities", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      xparts, convert_part_e_density,
      "Electron number densities "
      "times the proton mass, in units of the gas mass density.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "Temperatures", FLOAT, 1, UNIT_CONV_TEMPERATURE, 0.f, parts, xparts,
      convert_part_T, "Temperatures of the overall gas particles.");
  num++;

#if COOLING_GRACKLE_MODE >= 2
  list[num] = io_make_output_field("SubgridTemperatures", FLOAT, 1,
                                   UNIT_CONV_TEMPERATURE, 0.f, parts,
                                   cooling_data.subgrid_temp,
                                   "Temperatures of the cold phase "
                                   "of the subgrid ISM gas particles.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "SubgridDensities", FLOAT, 1, UNIT_CONV_DENSITY, -3.f, parts, xparts,
      convert_part_subgrid_density,
      "Co-moving mass densities of the cold phase of the subgrid ISM gas "
      "particles.");
  num++;

  list[num] = io_make_output_field(
      "SubgridColdFraction", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      cooling_data.subgrid_fcold,
      "Fraction of gas particle masses in cold component of subgrid ISM.");
  num++;

  list[num] =
      io_make_output_field("DustMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts,
                           cooling_data.dust_mass, "Total masses in dust.");
  num++;

  list[num] = io_make_output_field(
      "DustMassFractions", FLOAT, dust_element_count, UNIT_CONV_NO_UNITS, 0.f,
      parts, cooling_data.dust_mass_fraction,
      "Fractions of the particles' dust masses in each dust element, in the "
      "order:" KIARA_DUST_ELEMENT_NAMES);
  num++;

#if KIARA_DUST_N_BINS > 0
  list[num] = io_make_output_field_convert_part(
      "DustCarbonaceousBinMasses", FLOAT, KIARA_DUST_N_BINS, UNIT_CONV_MASS,
      0.f, parts, xparts, convert_part_carbonaceous_dust_bin_masses,
      "Carbonaceous dust mass in each grain-size bin; the bin radii are in "
      "the SubgridScheme metadata.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "DustSilicateBinMasses", FLOAT, KIARA_DUST_N_BINS, UNIT_CONV_MASS, 0.f,
      parts, xparts, convert_part_silicate_dust_bin_masses,
      "Silicate dust mass in each grain-size bin; the bin radii are in the "
      "SubgridScheme metadata.");
  num++;

  list[num] = io_make_output_field(
      "DustAromaticFractions", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      cooling_data.dust_aromatic_fraction,
      "Aromatic share of the carbonaceous dust mass (the 2175 A bump "
      "carrier); 1 without KIARACooling:dust_aromatisation_time_Myr.");
  num++;
#endif

  list[num] =
      io_make_output_field("DustTemperatures", FLOAT, 1, UNIT_CONV_TEMPERATURE,
                           0.f, parts, cooling_data.dust_temperature,
                           "Dust temperatures in subgrid ISM dust model.");
  num++;

  list[num] = io_make_output_field_convert_part(
      "CoolingTimes", FLOAT, 1, UNIT_CONV_TIME, 0.f, parts, xparts,
      convert_part_cooling_time,
      "Cooling times of the gas particles (negative if cooling). For firehose "
      "stream particles (non-zero stream radius), this is instead the mixing "
      "layer cooling time.");
  num++;

  list[num] = io_make_output_field(
      "InterstellarRadiation", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      cooling_data.G0,
      "The interstellar radiation field strength in Habing units, as "
      "passed to Grackle in the last cooling step.");
  num++;

  list[num] = io_make_output_field(
      "NumberOfTimesCoolingThisStep", INT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      cooling_data.ncool_this_step,
      "Number of times the particle was cooled in Grackle this step.");
  num++;
#endif
#endif

  return num;
}

/**
 * @brief Parser the parameter file and initialize the #cooling_function_data
 *
 * @param parameter_file The parser parameter file
 * @param cooling The cooling properties to initialize
 * @param phys_const The #phys_const.
 * @param us The internal #unit_system.
 */
__attribute__((always_inline)) INLINE static void cooling_read_parameters(
    struct swift_params *parameter_file, struct cooling_function_data *cooling,
    const struct phys_const *phys_const, const struct unit_system *us) {

  parser_get_param_string(parameter_file, "KIARACooling:cloudy_table",
                          cooling->cloudy_table);

  cooling->with_uv_background =
      parser_get_param_int(parameter_file, "KIARACooling:with_UV_background");

  cooling->with_radiative_transfer = parser_get_opt_param_int(
      parameter_file, "KIARACooling:with_radiative_transfer", 0);

  if (cooling->with_radiative_transfer > 0) {
    if (cooling->with_uv_background == 1) {
      warning(
          "When setting with_radiative_transfer=1, cannot use a UVB; setting "
          "with_uv_background to 0.");
      cooling->with_uv_background = 0;
    }
  }

  cooling->redshift =
      parser_get_param_double(parameter_file, "KIARACooling:redshift");

  cooling->with_metal_cooling =
      parser_get_param_int(parameter_file, "KIARACooling:with_metal_cooling");

  cooling->metal_line_cooling_factor = parser_get_opt_param_float(
      parameter_file, "KIARACooling:metal_line_cooling_factor", 1.f);

  cooling->provide_volumetric_heating_rates = parser_get_opt_param_int(
      parameter_file, "KIARACooling:provide_volumetric_heating_rates", 0);

  cooling->provide_specific_heating_rates = parser_get_opt_param_int(
      parameter_file, "KIARACooling:provide_specific_heating_rates", 1);

  /* Use lookup tables when outside ISM */
  cooling->use_tables_outside_ism = parser_get_opt_param_int(
      parameter_file, "KIARACooling:use_tables_outside_ism", 0);

  /* Self shielding */
  cooling->self_shielding_method = parser_get_opt_param_int(
      parameter_file, "KIARACooling:self_shielding_method", 3);
  cooling->HeII_reionization_redshift = parser_get_opt_param_double(
      parameter_file, "KIARACooling:HeII_reionization_redshift", -1.);
  cooling->HeII_reionization_width = parser_get_opt_param_double(
      parameter_file, "KIARACooling:HeII_reionization_width", 0.5);
  if (cooling->HeII_reionization_redshift >= 0. &&
      cooling->HeII_reionization_width <= 0.)
    error("KIARACooling:HeII_reionization_width must be > 0");
  if (cooling->self_shielding_method < 0 || cooling->self_shielding_method > 4)
    error(
        "KIARACooling:self_shielding_method must be 0 (none), 1 (HI), 2 (HI, "
        "HeI), 3 (HI, HeI; HeII photoionization off) or 4 (HI, HeI, HeII)");

  /* What to do with adiabatic du/dt when in ISM mode */
  cooling->ism_adiabatic_heating_method = parser_get_opt_param_int(
      parameter_file, "KIARACooling:ism_adiabatic_heating_method", 1);

  /* Initial step convergence */
  cooling->max_step = parser_get_opt_param_int(
      parameter_file, "KIARACooling:grackle_max_steps", 500);

  cooling->timestep_accuracy = parser_get_opt_param_double(
      parameter_file, "KIARACooling:timestep_accuracy", 0.2);

  cooling->grackle_damping_interval = parser_get_opt_param_double(
      parameter_file, "KIARACooling:grackle_damping_interval", 5);

  cooling->thermal_time = parser_get_opt_param_double(
      parameter_file, "KIARACooling:thermal_time_myr", 0.);
  cooling->thermal_time *= phys_const->const_year * 1e6;

  /* flag to turn on dust evolution option, only works for GRACKLE_CHEMISTRY>=2
   * (KIARA) */
  cooling->use_grackle_dust_evol = parser_get_opt_param_int(
      parameter_file, "KIARACooling:use_grackle_dust_evol", 1);
#if COOLING_GRACKLE_MODE <= 1
  message("WARNING: Dust evol not implemented in SIMBA; use KIARA instead.");
  cooling->use_grackle_dust_evol = 0;
#endif

  /* The SNe that stellar feedback deposits on the gas are used here, so
   * their smoothing time is read with the cooling */
  cooling->SNe_smoothing_time =
      parser_get_opt_param_double(
          parameter_file, "KIARAFeedback:SNe_smoothing_time_in_Myr", 0.) *
      phys_const->const_year * 1e6;

  /* These are dust parameters for KIARA's dust model (MODE>=2); irrelevant
   * otherwise */
  cooling->dust_destruction_eff = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_destruction_eff", 0.3);

  cooling->dust_sne_coeff = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_sne_coeff", 1.0);

  cooling->dust_sne_shockspeed = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_sne_shockspeed", 100.0);

  cooling->dust_grainsize = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_grainsize", 0.1);

  cooling->dust_oxygen_stoichiometric_cap = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_oxygen_stoichiometric_cap", 0);

#if KIARA_DUST_N_BINS > 0
  /* Grain-size grid and the source spectrum of dust without a size history
   * (see doc/RTD/source/SubgridModels/KIARA) */
  kiara_dust_read_grid(parameter_file, cooling->dust_grain_sizes);
  cooling->dust_initial_source =
      kiara_dust_read_initial_source(parameter_file, cooling->dust_grain_sizes,
                                     cooling->dust_initial_distribution);

  /* Grain-grain collisions between the size bins */
  cooling->dust_coagulation = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_coagulation", 1);
  cooling->dust_shattering = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_shattering", 1);
  cooling->dust_coagulation_boost = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_coagulation_boost", 1.);
  if (!(cooling->dust_coagulation_boost > 0.) ||
      !isfinite(cooling->dust_coagulation_boost))
    error("KIARACooling:dust_coagulation_boost must be positive");
  cooling->dust_grain_density = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_grain_density", 2.4);
  if (!(cooling->dust_grain_density > 0.) ||
      !isfinite(cooling->dust_grain_density))
    error("KIARACooling:dust_grain_density must be positive");
  cooling->dust_collision_velocity_cap = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_collision_velocity_cap", 1.);
  cooling->dust_collision_phases = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_collision_phases", 0);
  if (cooling->dust_collision_phases != 0 &&
      cooling->dust_collision_phases != 1 &&
      cooling->dust_collision_phases != 3 &&
      cooling->dust_collision_phases != 4)
    error("KIARACooling:dust_collision_phases must be 0, 1, 3 or 4");
#if KIARA_DUST_N_BINS == 0
  if (cooling->dust_collision_phases >= 3)
    error("KIARACooling:dust_collision_phases 3 and 4 need the dust size bins");
#endif
  /* The coagulation boost only in the molecular clouds of
   * dust_collision_phases 4 */
  cooling->dust_coagulation_boost_molecular = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_coagulation_boost_molecular", 0);
  if (cooling->dust_coagulation_boost_molecular != 0 &&
      cooling->dust_coagulation_boost_molecular != 1)
    error("KIARACooling:dust_coagulation_boost_molecular must be 0 or 1");
  if (cooling->dust_coagulation_boost_molecular &&
      cooling->dust_collision_phases != 4)
    error(
        "KIARACooling:dust_coagulation_boost_molecular needs "
        "KIARACooling:dust_collision_phases 4");
#if COOLING_GRACKLE_MODE < 2
  if (cooling->dust_coagulation_boost_molecular)
    error(
        "KIARACooling:dust_coagulation_boost_molecular needs H2 "
        "(COOLING_GRACKLE_MODE >= 2)");
#endif
  /* The top of the lognormal of dust_collision_phases 3 and 4 is the
   * star-forming gas of the lognormal star formation: its critical density (rho
   * / m_H, as there) and the characteristic density 10^-1.5 Msun/pc^3 of Wada &
   * Norman (2007) */
  cooling->dust_dense_cloud_density =
      parser_get_opt_param_double(
          parameter_file, "KIARAStarFormation:lognormal_critical_density",
          1.e3) *
      1.673e-24 / units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
  cooling->dust_lognormal_rho0 =
      pow(10., -1.5) * 1.98841e33 / pow(3.08567758149e18, 3.) /
      units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
  cooling->dust_dense_cloud_T_min = parser_get_opt_param_double(
      parameter_file, "SPH:minimal_temperature", 0.); /* internal units */
  cooling->dust_grain_velocity_model = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_grain_velocity_model", 0);
  if (cooling->dust_grain_velocity_model != 0 &&
      cooling->dust_grain_velocity_model != 1)
    error("KIARACooling:dust_grain_velocity_model must be 0 or 1");
  cooling->dust_grain_velocity_mach_cold = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_grain_velocity_mach_cold", 1.);
  cooling->dust_grain_velocity_mach_warm = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_grain_velocity_mach_warm", 3.);
  if (!(cooling->dust_grain_velocity_mach_cold > 0.) ||
      !(cooling->dust_grain_velocity_mach_warm > 0.) ||
      !isfinite(cooling->dust_grain_velocity_mach_cold) ||
      !isfinite(cooling->dust_grain_velocity_mach_warm))
    error("KIARACooling:dust_grain_velocity_mach_cold/warm must be positive");
  cooling->dust_shock_destruction_model = parser_get_opt_param_int(
      parameter_file, "KIARACooling:dust_shock_destruction_model", 0);
  if (cooling->dust_shock_destruction_model != 0 &&
      cooling->dust_shock_destruction_model != 1)
    error("KIARACooling:dust_shock_destruction_model must be 0 or 1");
  cooling->dust_destruction_eff_carbon = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_destruction_eff_carbon",
      cooling->dust_destruction_eff);
  /* crackle reads 0 as dust_destruction_eff */
  if (!(cooling->dust_destruction_eff_carbon > 0. ||
        cooling->dust_destruction_eff_carbon ==
            cooling->dust_destruction_eff) ||
      !isfinite(cooling->dust_destruction_eff_carbon))
    error("KIARACooling:dust_destruction_eff_carbon must be positive");
  cooling->dust_aromatisation_time_Myr = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_aromatisation_time_Myr", 0.);
  if (!(cooling->dust_aromatisation_time_Myr >= 0.) ||
      !isfinite(cooling->dust_aromatisation_time_Myr))
    error("KIARACooling:dust_aromatisation_time_Myr must be >= 0");
  cooling->dust_aromatic_balance_G0 = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_aromatic_balance_G0", 0.);
  if (!(cooling->dust_aromatic_balance_G0 >= 0.) ||
      !isfinite(cooling->dust_aromatic_balance_G0))
    error("KIARACooling:dust_aromatic_balance_G0 must be >= 0");
  cooling->dust_aromatic_Z_threshold = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_aromatic_Z_threshold", 0.);
  if (!(cooling->dust_aromatic_Z_threshold >= 0.) ||
      !isfinite(cooling->dust_aromatic_Z_threshold))
    error("KIARACooling:dust_aromatic_Z_threshold must be >= 0");
  cooling->dust_carbon_growth_Z_threshold = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_carbon_growth_Z_threshold", 0.);
  if (!(cooling->dust_carbon_growth_Z_threshold >= 0.) ||
      !isfinite(cooling->dust_carbon_growth_Z_threshold))
    error("KIARACooling:dust_carbon_growth_Z_threshold must be >= 0");
  cooling->dust_carbon_growth_Z_width = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_carbon_growth_Z_width", 0.);
  if (!(cooling->dust_carbon_growth_Z_width >= 0.) ||
      !isfinite(cooling->dust_carbon_growth_Z_width))
    error("KIARACooling:dust_carbon_growth_Z_width must be >= 0");
  cooling->dust_carbon_growth_boost = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_carbon_growth_boost", 1.);
  if (!(cooling->dust_carbon_growth_boost > 0.) ||
      !isfinite(cooling->dust_carbon_growth_boost))
    error("KIARACooling:dust_carbon_growth_boost must be positive");
  cooling->dust_carbon_growth_tau_threshold = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_carbon_growth_tau_threshold", 0.);
  if (!(cooling->dust_carbon_growth_tau_threshold >= 0.) ||
      !isfinite(cooling->dust_carbon_growth_tau_threshold))
    error("KIARACooling:dust_carbon_growth_tau_threshold must be >= 0");
#endif

  /* Dust grows by accretion only in a cold phase colder than this */
  cooling->dust_growth_cold_T = parser_get_opt_param_double(
      parameter_file, "KIARAStarFormation:threshold_temperature_K", 1.e3) /
      units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  cooling->H2_isrf_dissociation = parser_get_opt_param_int(
      parameter_file, "KIARACooling:H2_isrf_dissociation", 0);

  /* Sternberg+14: 5.8e-11 s^-1 for the Draine field, which is 1.71 Habing */
  cooling->H2_isrf_dissociation_rate = parser_get_opt_param_double(
      parameter_file, "KIARACooling:H2_isrf_dissociation_rate_cgs", 3.4e-11);

  /* Sternberg+14: 1.9e-21 cm^2 per H at solar metallicity */
  cooling->H2_dust_shielding_cross_section = parser_get_opt_param_double(
      parameter_file, "KIARACooling:H2_dust_shielding_cross_section_cgs",
      1.9e-21);

  cooling->H2_shield_mean_density = parser_get_opt_param_int(
      parameter_file, "KIARACooling:H2_shield_mean_density", 0);

  cooling->H2_sternberg_limit = parser_get_opt_param_int(
      parameter_file, "KIARACooling:H2_sternberg_limit", 0);

  cooling->dust_growth_densref = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_growth_densref", 2.3e-20);

  /* The growth time-scale is fixed at 1 Gyr at dust_growth_densref, since only
   * their product sets it; an old tauref must be folded into densref */
  const double dust_growth_tauref = parser_get_opt_param_double(
      parameter_file, "KIARACooling:dust_growth_tauref", 1.0);
  if (dust_growth_tauref != 1.0)
    error(
        "KIARACooling:dust_growth_tauref is no longer used: the dust growth "
        "time-scale is 1 Gyr at dust_growth_densref. Remove it and set "
        "dust_growth_densref to %g (densref x tauref) for the same growth.",
        cooling->dust_growth_densref * dust_growth_tauref);
  cooling->dust_growth_tauref = 1.0;

  cooling->cold_ISM_frac = parser_get_opt_param_double(
      parameter_file, "KIARACooling:cold_ISM_frac", 1.0);

  cooling->G0_computation_method = parser_get_opt_param_int(
      parameter_file, "KIARACooling:G0_computation_method", 3);
#ifndef RT_KIARA
  if (cooling->G0_computation_method == 8)
    error(
        "KIARACooling:G0_computation_method 8 takes G0 from the FUV photon "
        "group of KIARA-RT; this run has no KIARA-RT");
#endif

  cooling->G0_multiplier = parser_get_opt_param_double(
      parameter_file, "KIARACooling:G0_multiplier", 1.0);

  cooling->cosmic_ray_ionization_rate_MW = parser_get_opt_param_double(
      parameter_file, "KIARACooling:cosmic_ray_ionization_rate_MW", 0.);
  if (cooling->cosmic_ray_ionization_rate_MW < 0.)
    error("KIARACooling:cosmic_ray_ionization_rate_MW must be >= 0");
  /* Milky Way: SFR 1.65 Msun/yr, M* 6.1e10 Msun (Licquia & Newman 2015) */
  cooling->cosmic_ray_ssfr_MW = parser_get_opt_param_double(
      parameter_file, "KIARACooling:cosmic_ray_ssfr_MW_per_Gyr", 0.027);
  if (cooling->cosmic_ray_ssfr_MW <= 0.)
    error("KIARACooling:cosmic_ray_ssfr_MW_per_Gyr must be > 0");
  cooling->cosmic_ray_max_factor = parser_get_opt_param_double(
      parameter_file, "KIARACooling:cosmic_ray_max_factor", 0.);
  if (cooling->cosmic_ray_max_factor < 0.)
    error("KIARACooling:cosmic_ray_max_factor must be >= 0");
  /* ~10 eV of heat per primary+secondary ionization in atomic/molecular gas
   * (Glassgold et al. 2012) */
  cooling->cosmic_ray_heat_per_ionization =
      parser_get_opt_param_double(parameter_file,
                                  "KIARACooling:cosmic_ray_heating_eV", 10.) *
      1.60218e-12;
  if (cooling->cosmic_ray_heat_per_ionization < 0.)
    error("KIARACooling:cosmic_ray_heating_eV must be >= 0");
#if COOLING_GRACKLE_MODE < 2
  if (cooling->cosmic_ray_ionization_rate_MW > 0.)
    error("KIARACooling:cosmic_ray_ionization_rate_MW needs COOLING_GRACKLE_MODE >= 2");
#endif

  cooling->G0_local_fraction = parser_get_opt_param_double(
      parameter_file, "KIARACooling:G0_local_fraction", 0.5);
  if (cooling->G0_local_fraction < 0. || cooling->G0_local_fraction > 1.)
    error("KIARACooling:G0_local_fraction must be in [0, 1]");

  cooling->max_subgrid_density = parser_get_opt_param_double(
      parameter_file, "KIARACooling:max_subgrid_density_g_p_cm3", FLT_MAX);
  /* convert to internal units */
  cooling->max_subgrid_density /=
      units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);

  /* Number density rho / m_H in physical cm^-3 (as
   * KIARAStarFormation:lognormal_critical_density); 0 = no floor */
  cooling->min_subgrid_density =
      parser_get_opt_param_double(
          parameter_file, "KIARACooling:min_subgrid_number_density_cm3", 0.) *
      1.673e-24 / units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
  if (cooling->min_subgrid_density > cooling->max_subgrid_density)
    error(
        "KIARACooling:min_subgrid_number_density_cm3 is above "
        "max_subgrid_density_g_p_cm3");

  cooling->subgrid_threshold_n_H_inv = parser_get_opt_param_double(
      parameter_file, "KIARACooling:subgrid_threshold_n_H_cgs", 0.13);
  /* convert to internal units, take inverse to save compute time */
  cooling->subgrid_threshold_n_H_inv /=
      units_cgs_conversion_factor(us, UNIT_CONV_NUMBER_DENSITY);
  cooling->subgrid_threshold_n_H_inv = 1.f / cooling->subgrid_threshold_n_H_inv;

  cooling->subgrid_threshold_T = parser_get_opt_param_double(
      parameter_file, "KIARACooling:subgrid_threshold_T_K", 1.e4);
  /* convert to internal units */
  cooling->subgrid_threshold_T /=
      units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  cooling->subgrid_warm_ism_EOS = parser_get_opt_param_double(
      parameter_file, "KIARACooling:subgrid_warm_ism_EOS", 0.f);

  cooling->entropy_floor_margin = parser_get_opt_param_double(
      parameter_file, "KIARACooling:entropy_floor_margin_dex", 1.0);
  cooling->entropy_floor_margin = pow(10.f, cooling->entropy_floor_margin);

  cooling->self_enrichment_metallicity = parser_get_opt_param_double(
      parameter_file, "KIARACooling:self_enrichment_metallicity", 0.f);

  cooling->do_cooling_in_rt = parser_get_opt_param_int(
      parameter_file, "KIARACooling:do_cooling_in_rt", 0);
}

#endif /* SWIFT_COOLING_KIARA_IO_H */
