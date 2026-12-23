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
#ifndef SWIFT_CHEMISTRY_KIARA_H
#define SWIFT_CHEMISTRY_KIARA_H

/**
 * @file src/chemistry/KIARA/chemistry.h
 * @brief Empty infrastructure for the cases without chemistry function
 */

/* Some standard headers. */
#include <float.h>
#include <math.h>
#include <signal.h>
#include <string.h>

/* Local includes. */
#include "chemistry/KIARA/dust_sources.h"
#include "chemistry_struct.h"
#include "error.h"
#include "hydro.h"
#include "parser.h"
#include "part.h"
#include "physical_constants.h"
#include "timestep_sync_part.h"
#include "units.h"

/**
 * @brief Initializes summed particle quantities for the firehose wind model
 *
 * This is called from chemistry_init_part.
 *
 * @param p The particle to act upon
 * @param cd #chemistry_global_data containing chemistry informations.
 */
__attribute__((always_inline)) INLINE static void
firehose_init_ambient_quantities(struct part *restrict p,
                                 const struct chemistry_global_data *cd) {

  struct chemistry_part_data *cpd = &p->chemistry_data;

  cpd->w_ambient = 0.f;
  cpd->rho_ambient = 0.f;
  cpd->rho_ambient_full = -1.f;
  cpd->u_ambient = 0.f;
  for (int k = 0; k < 3; k++) cpd->v_ambient[k] = 0.f;
}

/**
 * @brief Print the properties of a decoupled wind particle to the log.
 *
 * Only prints when compiled with CHEMISTRY_OUTPUT_FIREHOSE_LOG; coupled
 * particles are ignored. Quantities are converted to physical kpc, cm^-3, K
 * and Myr.
 *
 * @param pi The wind #part.
 * @param cosmo The current cosmological model.
 * @param cd #chemistry_global_data containing chemistry information.
 */
__attribute__((always_inline)) INLINE static void logger_windprops_printprops(
    struct part *pi, const struct cosmology *cosmo,
    const struct chemistry_global_data *cd) {

  /* Ignore COUPLED particles */
  if (!pi->decoupled) return;

#ifdef CHEMISTRY_OUTPUT_FIREHOSE_LOG
  /* Print wind properties */
  const float length_convert = cosmo->a * cd->length_to_kpc;
  const float rho_convert = cosmo->a3_inv * cd->rho_to_n_cgs;
  const float u_convert =
      cosmo->a_factor_internal_energy / cd->temp_to_u_factor;

  message(
      "FIREHOSE: z=%.3f id=%lld Mgal=%g h=%g T=%g rho=%g Rs=%g Z=%g tdel=%g "
      "Ndec=%d rhoamb=%g Tamb=%g tcmix=%g\n",
      cosmo->z, pi->id,
      (pi->galaxy_data.gas_mass + pi->galaxy_data.stellar_mass) *
          cd->mass_to_solar_mass,
      pi->h * cosmo->a * cd->length_to_kpc,
      hydro_get_drifted_comoving_internal_energy(pi) * u_convert,
      pi->rho * rho_convert, pi->chemistry_data.radius_stream * length_convert,
      pi->chemistry_data.metal_mass_fraction_total,
      pi->feedback_data.decoupling_delay_time * cd->time_to_Myr,
      pi->feedback_data.number_of_times_decoupled,
      pi->chemistry_data.rho_ambient * cd->rho_to_n_cgs * cosmo->a3_inv,
      pi->chemistry_data.u_ambient * cosmo->a_factor_internal_energy /
          cd->temp_to_u_factor,
      pi->cooling_data.mixing_layer_cool_time);
#endif

  return;
}

/**
 * @brief Finishes up ambient quantity calculation for the firehose wind model
 *
 * This is called from chemistry_end_density. For decoupled particles the
 * kernel-weighted sums are normalised to the ambient density, internal
 * energy and velocity (falling back to the particle's own values if no
 * ambient gas was found); the ambient density is then capped at
 * firehose_ambient_rho_max and the internal energy floored at
 * firehose_u_floor.
 *
 * @param p The particle to act upon
 * @param xp The #xpart associated with p.
 * @param cd #chemistry_global_data containing chemistry informations.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void
firehose_end_ambient_quantities(struct part *restrict p,
                                struct xpart *restrict xp,
                                const struct chemistry_global_data *cd,
                                const struct cosmology *cosmo) {

  const float u_floor = cd->firehose_u_floor / cosmo->a_factor_internal_energy;
  const float rho_max =
      cd->firehose_ambient_rho_max * cosmo->a * cosmo->a * cosmo->a;

  /* No ambient properties for non-wind particles */
  if (p->decoupled) {

    /* Some smoothing length multiples. */
    const float h = p->h;
    const float h_inv = 1.0f / h;                 /* 1/h */
    const float h_inv_dim = pow_dimension(h_inv); /* 1/h^d */

#ifdef FIREHOSE_DEBUG_CHECKS
    message(
        "FIREHOSE_prelim: id=%lld rhoamb=%g wamb=%g uamb=%g"
        "h=%g h_inv=%g h_inv_dim=%g",
        p->id, p->chemistry_data.rho_ambient, p->chemistry_data.w_ambient,
        p->chemistry_data.u_ambient, h, h_inv, h_inv_dim);
#endif

    /* h_inv_dim can sometimes lead to rho_ambient -> 0 after normalization */
    p->chemistry_data.rho_ambient *= h_inv_dim;

    /* Uncapped ambient density, for the recoupling criteria */
    p->chemistry_data.rho_ambient_full =
        (p->chemistry_data.rho_ambient > 0.f) ? p->chemistry_data.rho_ambient
                                              : 0.f;

    if (p->chemistry_data.rho_ambient > 0.f) {
      const float norm = h_inv_dim / p->chemistry_data.rho_ambient;
      p->chemistry_data.u_ambient *= norm;
      for (int k = 0; k < 3; k++) p->chemistry_data.v_ambient[k] *= norm;
    } else {
      p->chemistry_data.rho_ambient = hydro_get_comoving_density(p);
      p->chemistry_data.u_ambient = u_floor;
      for (int k = 0; k < 3; k++) p->chemistry_data.v_ambient[k] = p->v[k];
    }

#ifdef FIREHOSE_DEBUG_CHECKS
    message("FIREHOSE_lim: id=%lld rhoamb=%g wamb=%g uamb=%g ufloor=%g\n",
            p->id, p->chemistry_data.rho_ambient, p->chemistry_data.w_ambient,
            p->chemistry_data.u_ambient,
            cd->firehose_u_floor / cd->temp_to_u_factor);
#endif
  } else {
    /* Set them to reasonable values for non-wind, just in case */
    p->chemistry_data.rho_ambient = hydro_get_comoving_density(p);
    p->chemistry_data.u_ambient = hydro_get_drifted_comoving_internal_energy(p);
    for (int k = 0; k < 3; k++) p->chemistry_data.v_ambient[k] = p->v[k];
  }

  /* Limit ambient density to the user settings */
  p->chemistry_data.rho_ambient = min(p->chemistry_data.rho_ambient, rho_max);
  p->chemistry_data.u_ambient = max(p->chemistry_data.u_ambient, u_floor);
#ifdef FIREHOSE_DEBUG_CHECKS
  if (p->decoupled) {
    message(
        "FIREHOSE_AMB: z=%g id=%lld nH=%g nHamb=%g u=%g uamb=%g T=%g "
        "Tamb=%g tcool=%g",
        cosmo->z, p->id, p->rho * cd->rho_to_n_cgs * cosmo->a3_inv,
        p->chemistry_data.rho_ambient * cd->rho_to_n_cgs * cosmo->a3_inv,
        hydro_get_drifted_comoving_internal_energy(p),
        p->chemistry_data.u_ambient,
        hydro_get_drifted_comoving_internal_energy(p) *
            cosmo->a_factor_internal_energy / cd->temp_to_u_factor,
        p->chemistry_data.u_ambient * cosmo->a_factor_internal_energy /
            cd->temp_to_u_factor,
        p->cooling_data.mixing_layer_cool_time);
  }
#endif

#ifdef FIREHOSE_DEBUG_CHECKS
  logger_windprops_printprops(p, cosmo, cd);
#endif
}

/**
 * @brief Return a string containing the name of a given #chemistry_element.
 *
 * @param elem The element.
 * @return The name of the element.
 */
__attribute__((always_inline)) INLINE static const char *
chemistry_get_element_name(enum chemistry_element elem) {

  static const char *symbols[chemistry_element_count] = {
#define KIARA_ELEMENT_SYMBOL(e) #e,
      KIARA_ELEMENTS(KIARA_ELEMENT_SYMBOL)
#undef KIARA_ELEMENT_SYMBOL
  };
  static const char *chem5_symbols[] = {
#define KIARA_CHEM5_SYMBOL(e, name) #e,
      KIARA_CHEM5_ELEMENTS(KIARA_CHEM5_SYMBOL)
#undef KIARA_CHEM5_SYMBOL
  };
  static const char *chem5_names[] = {
#define KIARA_CHEM5_NAME(e, name) #name,
      KIARA_CHEM5_ELEMENTS(KIARA_CHEM5_NAME)
#undef KIARA_CHEM5_NAME
  };

  for (size_t i = 0; i < sizeof(chem5_symbols) / sizeof(chem5_symbols[0]); i++)
    if (strcmp(symbols[elem], chem5_symbols[i]) == 0) return chem5_names[i];
  return symbols[elem];
}

/**
 * @brief Prepares a particle for the smooth metal calculation.
 *
 * Zeroes all the relevant arrays in preparation for the sums taking place in
 * the various smooth metallicity tasks
 *
 * @param p The particle to act upon
 * @param cd #chemistry_global_data containing chemistry informations.
 */
__attribute__((always_inline)) INLINE static void chemistry_init_part(
    struct part *restrict p, const struct chemistry_global_data *cd) {

  struct chemistry_part_data *cpd = &p->chemistry_data;

  /* Reset the shear tensor */
  for (int i = 0; i < 3; i++) {
    cpd->shear_tensor[i][0] = 0.f;
    cpd->shear_tensor[i][1] = 0.f;
    cpd->shear_tensor[i][2] = 0.f;

    /* Accumulated velocity from the firehose model */
    cpd->dv[i] = 0.f;
  }

  /* Reset the diffusion. */
  cpd->diffusion_coefficient = 0.f;

  /* Reset the changes for the accumulated properties */
  cpd->dZ_dt_total = 0.f;
  cpd->du = 0.;
  cpd->dm = 0.f;
  cpd->dm_dust = 0.f;
  cpd->dm_Z_total = 0.f;
  for (int elem = 0; elem < chemistry_element_count; ++elem) {
    cpd->dZ_dt[elem] = 0.f;
    cpd->dm_Z[elem] = 0.f;
  }
  for (int d = 0; d < dust_element_count; ++d) {
    cpd->dm_dust_Z[d] = 0.f;
#if COOLING_GRACKLE_MODE >= 2
    cpd->dZ_dust_dt[d] = 0.f;
#endif
  }
#if COOLING_GRACKLE_MODE >= 2 && KIARA_DUST_N_BINS > 0
  kiara_dust_distribution_zero(cpd->dZ_dust_bins_dt);
  cpd->dZ_dust_aromatic_dt = 0.f;
#endif

#if COOLING_GRACKLE_MODE >= 2
  cpd->local_sfr_density = 0.f;
#endif

  /* Always reset: the density loop accumulates these whether or not the
   * firehose model is on */
  firehose_init_ambient_quantities(p, cd);
}

/**
 * @brief Finishes the smooth metal calculation.
 *
 * Multiplies the metallicity and number of neighbours by the
 * appropiate constants and add the self-contribution term.
 *
 * This function requires the #hydro_end_density to have been called.
 *
 * @param p The particle to act upon.
 * @param xp The #xpart associated with p.
 * @param cd #chemistry_global_data containing chemistry informations.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void chemistry_end_density(
    struct part *restrict p, struct xpart *restrict xp,
    const struct chemistry_global_data *cd, const struct cosmology *cosmo) {

  /* Some smoothing length multiples. */
  const float h = p->h;
  const float h_inv = 1.0f / h;                 /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv); /* 1/h^d */

  struct chemistry_part_data *cpd = &p->chemistry_data;

#if KIARA_DUST_N_BINS > 0
  /* Not known without the shear tensor */
  cpd->velocity_dispersion = -1.f;
#endif

  /* If diffusion is on, finish up shear tensor & particle's diffusion coeff */
  if (cd->diffusion_flag == 1 && cd->C_Smagorinsky > 0.f) {
    const float h_inv_dim_plus_one = h_inv_dim * h_inv; /* 1/h^(d+1) */
    const float rho = hydro_get_comoving_density(p);

    /* convert the shear factor into physical */
    const float factor_shear = h_inv_dim_plus_one * cosmo->a2_inv / rho;
    for (int k = 0; k < 3; k++) {
      cpd->shear_tensor[k][0] *= factor_shear;
      cpd->shear_tensor[k][1] *= factor_shear;
      cpd->shear_tensor[k][2] *= factor_shear;
    }

    /* Compute the trace over 3 and add the hubble flow. */
    float trace_3 = 0.f;
    for (int i = 0; i < 3; i++) {
      cpd->shear_tensor[i][i] += cosmo->H;
      trace_3 += cpd->shear_tensor[i][i];
    }
    trace_3 /= 3.f;

    float shear_tensor[3][3] = {{0.f}};
    for (int i = 0; i < 3; i++) {
      /* Make the tensor symmetric. */
      float avg = 0.5f * (cpd->shear_tensor[i][0] + cpd->shear_tensor[0][i]);
      shear_tensor[i][0] = avg;
      shear_tensor[0][i] = avg;

      avg = 0.5f * (cpd->shear_tensor[i][1] + cpd->shear_tensor[1][i]);
      shear_tensor[i][1] = avg;
      shear_tensor[1][i] = avg;

      avg = 0.5f * (cpd->shear_tensor[i][2] + cpd->shear_tensor[2][i]);
      shear_tensor[i][2] = avg;
      shear_tensor[2][i] = avg;

      /* Remove the trace. */
      shear_tensor[i][i] -= trace_3;
    }

    /* Compute the norm. */
    float velocity_gradient_norm = 0.f;
    for (int i = 0; i < 3; i++) {
      velocity_gradient_norm += shear_tensor[i][0] * shear_tensor[i][0];
      velocity_gradient_norm += shear_tensor[i][1] * shear_tensor[i][1];
      velocity_gradient_norm += shear_tensor[i][2] * shear_tensor[i][2];

      /* Copy the final values into the particle quantity */
      cpd->shear_tensor[i][0] = shear_tensor[i][0];
      cpd->shear_tensor[i][1] = shear_tensor[i][1];
      cpd->shear_tensor[i][2] = shear_tensor[i][2];
    }

    velocity_gradient_norm = sqrtf(velocity_gradient_norm);

#if KIARA_DUST_N_BINS > 0
    /* The velocity difference across the kernel, for the dust collisions */
    cpd->velocity_dispersion =
        cosmo->a * p->h * kernel_gamma * velocity_gradient_norm;
#endif

    /* Never set D for wind, or ISM particles */
    if (!(p->decoupled) && !(p->cooling_data.subgrid_temp > 0.f)) {

      const float h_phys = cosmo->a * p->h * kernel_gamma;

      /* Compute the diffusion coefficient in physical coordinates.
       * The norm is already in physical coordinates.
       * kernel_gamma is necessary (see Rennehan 2021)
       */
      const float rho_phys = hydro_get_physical_density(p, cosmo);
      const float smag_length_scale = cd->C_Smagorinsky * h_phys;
      const float D_phys = rho_phys * smag_length_scale * smag_length_scale *
                           velocity_gradient_norm;

      /* Cap D so that the diffusion time-step beta rho h^2 / D is no shorter
       * than the minimum time-step. Otherwise the floor in
       * chemistry_timestep would make the explicit update unstable. Capping
       * D (rather than limiting the update) keeps the pairwise fluxes
       * symmetric, so metal mass stays conserved. */
      float D_capped = D_phys;
      if (cd->time_step_min > 0.f) {
        const float D_max =
            cd->diffusion_beta * rho_phys * h_phys * h_phys / cd->time_step_min;
        D_capped = min(D_capped, D_max);
      }

      cpd->diffusion_coefficient = D_capped;

      /* Turn off diffusion in underdense IGM */
      if (rho_phys < cosmo->mean_density_Omega_b) {
        /* Exactly 0 (rather than a tiny value) so these particles skip the
         * diffusion pair calculations entirely */
        cpd->diffusion_coefficient = 0.f;
      }
    }
  } /* end Smagorinsky diffusion */

#if COOLING_GRACKLE_MODE >= 2
  /* Finish SFR density calculation, adding the particle's own SFR. The
   * kernel sum uses comoving h, so convert to the physical density that the
   * G0 calculation expects. */
  cpd->local_sfr_density += kernel_root * max(0.f, p->sf_data.SFR);
  cpd->local_sfr_density *= h_inv_dim * cosmo->a3_inv;
#endif

  if (cd->use_firehose_wind_model) {
    firehose_end_ambient_quantities(p, xp, cd, cosmo);
  } else {
    /* Without the firehose model nothing may use the (unnormalised) ambient
     * sums of the density loop: zero them, so that decoupled winds get no
     * mixing-layer cooling time (and are sputtered as other decoupled gas)
     * and jets recouple on the timer and density alone, without a Mach test
     * against meaningless ambient values */
    firehose_init_ambient_quantities(p, cd);
  }

  /* The shear tensor shares memory with dZ_dt and is no longer needed, so
   * start the force-loop accumulation of dZ_dt from zero. */
  for (int elem = 0; elem < chemistry_element_count; ++elem) {
    cpd->dZ_dt[elem] = 0.f;
  }
}

/**
 * @brief Sets all particle fields to sensible values when the #part has 0 ngbs.
 *
 * @param p The particle to act upon
 * @param xp The extended particle data to act upon
 * @param cd #chemistry_global_data containing chemistry informations.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void
chemistry_part_has_no_neighbours(struct part *restrict p,
                                 struct xpart *restrict xp,
                                 const struct chemistry_global_data *cd,
                                 const struct cosmology *cosmo) {

  /* Just make all the smoothed fields default to the un-smoothed values */
  struct chemistry_part_data *cpd = &p->chemistry_data;
  /* Reset the shear tensor */
  for (int i = 0; i < 3; i++) {
    cpd->shear_tensor[i][0] = 0.f;
    cpd->shear_tensor[i][1] = 0.f;
    cpd->shear_tensor[i][2] = 0.f;
  }

  /* Reset the diffusion. */
  cpd->diffusion_coefficient = 0.f;
#if KIARA_DUST_N_BINS > 0
  cpd->velocity_dispersion = 0.f;
#endif

  /* Reset the change in metallicity */
  cpd->dZ_dt_total = 0.f;
  for (int elem = 0; elem < chemistry_element_count; ++elem) {
    cpd->dZ_dt[elem] = 0.f;
  }
#if COOLING_GRACKLE_MODE >= 2
  for (int d = 0; d < dust_element_count; ++d) {
    cpd->dZ_dust_dt[d] = 0.f;
  }
#if KIARA_DUST_N_BINS > 0
  kiara_dust_distribution_zero(cpd->dZ_dust_bins_dt);
  cpd->dZ_dust_aromatic_dt = 0.f;
#endif
#endif

#if COOLING_GRACKLE_MODE >= 2
  /* No neighbours, so only the particle's own SFR contributes */
  const float h_inv = 1.0f / p->h;
  cpd->local_sfr_density = kernel_root * max(0.f, p->sf_data.SFR) *
                           pow_dimension(h_inv) * cosmo->a3_inv;
#endif
}

/**
 * @brief Sets the chemistry properties of the (x-)particles to a valid start
 * state.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param data The global chemistry information.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
__attribute__((always_inline)) INLINE static void chemistry_first_init_part(
    const struct phys_const *restrict phys_const,
    const struct unit_system *restrict us,
    const struct cosmology *restrict cosmo,
    const struct chemistry_global_data *data, struct part *restrict p,
    struct xpart *restrict xp) {

  /* Initialize mass fractions for total metals and each metal individually */
  if (data->initial_metal_mass_fraction_total != -1) {
    p->chemistry_data.metal_mass_fraction_total =
        data->initial_metal_mass_fraction_total;

    for (int elem = 0; elem < chemistry_element_count; ++elem) {
      p->chemistry_data.metal_mass_fraction[elem] =
          data->initial_metal_mass_fraction[elem];
    }
  }
  chemistry_init_part(p, data);
}

/**
 * @brief Sets the chemistry properties of the sparticles to a valid start
 * state.
 *
 * @param data The global chemistry information.
 * @param sp Pointer to the sparticle data.
 */
__attribute__((always_inline)) INLINE static void chemistry_first_init_spart(
    const struct chemistry_global_data *data, struct spart *restrict sp) {

  /* Initialize mass fractions for total metals and each metal individually */
  if (data->initial_metal_mass_fraction_total != -1) {
    sp->chemistry_data.metal_mass_fraction_total =
        data->initial_metal_mass_fraction_total;

    for (int elem = 0; elem < chemistry_element_count; ++elem)
      sp->chemistry_data.metal_mass_fraction[elem] =
          data->initial_metal_mass_fraction[elem];
  }
}

/**
 * @brief Sets the chemistry properties of the sink particles to a valid start
 * state.
 *
 * @param data The global chemistry information.
 * @param sink Pointer to the sink particle data.
 * Required by space_first_init.c
 */
__attribute__((always_inline)) INLINE static void chemistry_first_init_sink(
    const struct chemistry_global_data *data, struct sink *restrict sink) {}

/**
 * @brief Initialises the chemistry properties.
 *
 * @param parameter_file The parsed parameter file.
 * @param us The current internal system of units.
 * @param phys_const The physical constants in internal units.
 * @param data The properties to initialise.
 */
static INLINE void chemistry_init_backend(struct swift_params *parameter_file,
                                          const struct unit_system *us,
                                          const struct phys_const *phys_const,
                                          struct chemistry_global_data *data) {

  /* Set some useful unit conversions */
  const double Msun_cgs = phys_const->const_solar_mass *
                          units_cgs_conversion_factor(us, UNIT_CONV_MASS);
  const double unit_mass_cgs = units_cgs_conversion_factor(us, UNIT_CONV_MASS);
  data->mass_to_solar_mass = unit_mass_cgs / Msun_cgs;
  data->temp_to_u_factor =
      phys_const->const_boltzmann_k /
      (hydro_gamma_minus_one * phys_const->const_proton_mass *
       units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE));
  data->T_to_internal =
      1. / units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);
  const double X_H = 0.752;
  data->rho_to_n_cgs =
      (X_H / phys_const->const_proton_mass) *
      units_cgs_conversion_factor(us, UNIT_CONV_NUMBER_DENSITY);
  data->kms_to_internal =
      1.0e5 / units_cgs_conversion_factor(us, UNIT_CONV_SPEED);
  data->time_to_Myr = units_cgs_conversion_factor(us, UNIT_CONV_TIME) /
                      (1.e6 * 365.25 * 24. * 60. * 60.);
  data->length_to_kpc =
      units_cgs_conversion_factor(us, UNIT_CONV_LENGTH) / 3.08567758e21;

  /* Is metal diffusion turned on? */
  data->diffusion_flag =
      parser_get_param_int(parameter_file, "KIARAChemistry:diffusion_on");

  /* Read the diffusion coefficient */
  data->C_Smagorinsky = parser_get_opt_param_float(
      parameter_file, "KIARAChemistry:diffusion_coefficient", 0.23f);

  /* Time-step restriction to <= 0.15*rho*h^2 / D from
     Parshikov & Medin 2002 equation 41 */
  data->diffusion_beta = parser_get_opt_param_float(
      parameter_file, "KIARAChemistry:diffusion_beta", 0.1f);
  if (data->diffusion_beta < 0.f || data->diffusion_beta > 0.1f) {
    error("diffusion_beta must be >= 0 and <= 0.1");
  }

  data->time_step_min = parser_get_opt_param_float(
      parameter_file, "KIARAChemistry:minimum_timestep_Myr", 0.1f);
  data->time_step_min /= data->time_to_Myr;
  if (data->time_step_min < 0.f) {
    error("time_step_min must be > 0");
  }

  /* No longer used (see chemistry_struct.h); read for compatibility */
  data->max_fractional_Z_transfer = parser_get_opt_param_float(
      parameter_file, "KIARAChemistry:max_fractional_Z_transfer", 0.25f);
  if (data->max_fractional_Z_transfer < 0.f ||
      data->max_fractional_Z_transfer > 1.f) {
    error("max_fractional_Z_transfer must be >= 0 and <= 1");
  }

  /* Are we using the firehose wind model? */
  data->use_firehose_wind_model = parser_get_opt_param_int(
      parameter_file, "KIARAChemistry:use_firehose_wind_model", 0);

  if (data->use_firehose_wind_model) {
    /* Firehose model parameters */
    data->firehose_ambient_rho_max = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_nh_ambient_max_cgs", 0.1f);
    data->firehose_ambient_rho_max /= data->rho_to_n_cgs;

    data->firehose_u_floor = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_temp_floor", 1.e4f);
    data->firehose_u_floor *= data->temp_to_u_factor * data->T_to_internal;

    /* Firehose recoupling parameters */
    data->firehose_recoupling_mach = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_recoupling_mach", 0.5f);

    data->firehose_recoupling_u_factor = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_recoupling_u_factor", 0.5f);

    data->firehose_recoupling_fmix = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_recoupling_fmix", 0.9f);

    data->firehose_max_velocity = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_max_velocity", 2000.f);
    data->firehose_max_velocity *= data->kms_to_internal;

    data->firehose_max_fmix_per_step = parser_get_opt_param_float(
        parameter_file, "KIARAChemistry:firehose_max_fmix_per_step", 0.1f);

    data->firehose_log_energy = parser_get_opt_param_int(
        parameter_file, "KIARAChemistry:firehose_log_energy", 0);
  }

  /* Read the total metallicity */
  data->initial_metal_mass_fraction_total = parser_get_opt_param_float(
      parameter_file, "KIARAChemistry:init_abundance_metal", -1);

  if (data->initial_metal_mass_fraction_total != -1) {
    /* Read the individual mass fractions */
    for (int elem = 0; elem < chemistry_element_count; ++elem) {
      char buffer[50];
      sprintf(buffer, "KIARAChemistry:init_abundance_%s",
              chemistry_get_element_name((enum chemistry_element)elem));

      /* H and He are required; a metal not given starts at zero */
      if (elem == chemistry_element_H || elem == chemistry_element_He)
        data->initial_metal_mass_fraction[elem] =
            parser_get_param_float(parameter_file, buffer);
      else
        data->initial_metal_mass_fraction[elem] =
            parser_get_opt_param_float(parameter_file, buffer, 0.f);
    }

    /* Let's check that things make sense (broadly) */

    /* H + He + Z should be ~1 */
    float total_frac = data->initial_metal_mass_fraction[chemistry_element_H] +
                       data->initial_metal_mass_fraction[chemistry_element_He] +
                       data->initial_metal_mass_fraction_total;

    if (total_frac < 0.98 || total_frac > 1.02)
      error("The abundances provided seem odd! H + He + Z = %f =/= 1.",
            total_frac);

    /* Sum of metal elements should be <= Z */
    total_frac = 0.f;
    for (int elem = 0; elem < chemistry_element_count; ++elem) {
      if (elem != chemistry_element_H && elem != chemistry_element_He) {
        total_frac += data->initial_metal_mass_fraction[elem];
      }
    }

    if (!data->diffusion_flag) {
      if (total_frac > 1.02 * data->initial_metal_mass_fraction_total) {
        error(
            "The abundances provided seem odd! \\sum metal elements (%f) > Z "
            "(%f)",
            total_frac, data->initial_metal_mass_fraction_total);
      }
    } else {
      /* If diffusion is on, need a metallicity floor so reset Z total */
      if (total_frac > 1.02 * data->initial_metal_mass_fraction_total) {
        warning("Resetting total Z to the sum of all available metals.");
        data->initial_metal_mass_fraction_total = total_frac;

        /* H + He + Z should be ~1 */
        float total_frac_check =
            data->initial_metal_mass_fraction[chemistry_element_H] +
            data->initial_metal_mass_fraction[chemistry_element_He] +
            data->initial_metal_mass_fraction_total;

        if (total_frac_check < 0.98 || total_frac_check > 1.02) {
          error(
              "After resetting, the abundances provided seem odd! "
              "H + He + Z = %f =/= 1.",
              total_frac_check);
        }
      }
    }

    /* Sum of all elements should be <= 1 */
    total_frac = 0.f;
    for (int elem = 0; elem < chemistry_element_count; ++elem) {
      total_frac += data->initial_metal_mass_fraction[elem];
    }

    if (total_frac > 1.02) {
      error("The abundances provided seem odd! \\sum elements (%f) > 1",
            total_frac);
    }
  }
}

/**
 * @brief Prints the properties of the chemistry model to stdout.
 *
 * @param data The #chemistry_global_data containing information about the
 * current model.
 */
static INLINE void chemistry_print_backend(
    const struct chemistry_global_data *data) {

  if (data->use_firehose_wind_model) {
    if (data->diffusion_flag) {
      message(
          "Chemistry model is 'KIARA' tracking %d elements with the "
          "firehose wind model and metal diffusion.",
          chemistry_element_count);
    } else {
      message(
          "Chemistry model is 'KIARA' tracking %d elements with "
          "the firehose wind model.",
          chemistry_element_count);
    }
  } else {
    if (data->diffusion_flag) {
      message(
          "Chemistry model is 'KIARA' tracking %d elements with "
          " metal diffusion on.",
          chemistry_element_count);
    } else {
      message("Chemistry model is 'KIARA' tracking %d elements.",
              chemistry_element_count);
    }
  }
}

/**
 * @brief Check the recoupling criterion for a decoupled wind particle.
 *
 * A particle recouples once it is subsonic relative to the ambient gas with
 * a similar internal energy, or (for a firehose stream) once it has
 * exchanged more than firehose_recoupling_fmix of its mass. The actual
 * recoupling is done in feedback.h.
 *
 * @param p Wind particle (not updated).
 * @param Mach Stream Mach number vs ambient
 * @param r_stream Current radius of stream
 * @param cd #chemistry_global_data containing chemistry information.
 * @return -1 if the particle should recouple, otherwise r_stream (0 if the
 * firehose model is off).
 */
__attribute__((always_inline)) INLINE static float
firehose_recoupling_criterion(struct part *p, const float Mach,
                              const float r_stream,
                              const struct chemistry_global_data *cd) {

  if (!cd->use_firehose_wind_model) return 0.f;

  float rs = r_stream;

  /* Recouple once the wind has slowed to subsonic relative to the ambient
   * gas, with a similar internal energy. This applies to all decoupled
   * particles (also BH-driven winds, which are not firehose streams). */
  const double u = hydro_get_drifted_comoving_internal_energy(p);
  const double u_max = max(u, p->chemistry_data.u_ambient);
  const double u_diff = fabs(u - p->chemistry_data.u_ambient) / u_max;
  if (Mach < cd->firehose_recoupling_mach &&
      u_diff < cd->firehose_recoupling_u_factor)
    rs = -1.f;

  /* A firehose stream (r_stream > 0) also recouples once it has mixed
   * enough mass */
  if (r_stream > 0.f) {
    const float exchanged_mass_frac =
        p->chemistry_data.exchanged_mass / hydro_get_mass(p);
    if (exchanged_mass_frac > cd->firehose_recoupling_fmix) rs = -1.f;
  }

  return rs;
}

/**
 * @brief Initial radius of a firehose stream launched by a galaxy's winds.
 *
 * The stream is the smaller of the radius at which the wind mass flux
 * mdot = pi R^2 rho v fills a volume at n_H = 0.1 cm^-3, and twice the
 * observed effective radius of disk galaxies of that stellar mass (Ward+2024
 * CEERS); it is never smaller than the launching particle's kernel. Used for
 * both stellar- and BH-driven winds.
 *
 * @param galaxy_stellar_mass Host galaxy stellar mass (internal units).
 * @param minimum_galaxy_stellar_mass Floor on the galaxy stellar mass.
 * @param mass_to_solar_mass Internal mass to Msun.
 * @param length_to_kpc Internal length to kpc.
 * @param rho_to_n_cgs Internal density to n_H in cm^-3.
 * @param m_dot_wind Wind mass outflow rate (internal units), <= 0 if unknown.
 * @param v_wind_phys Physical wind speed (internal units).
 * @param h_launch Comoving smoothing length of the launching particle.
 * @param cosmo The #cosmology.
 * @return The comoving stream radius.
 */
__attribute__((always_inline)) INLINE static float
firehose_initial_stream_radius(
    const float galaxy_stellar_mass, const float minimum_galaxy_stellar_mass,
    const double mass_to_solar_mass, const double length_to_kpc,
    const double rho_to_n_cgs, const double m_dot_wind, const float v_wind_phys,
    const float h_launch, const struct cosmology *cosmo) {

  /* Twice the effective radius of disk galaxies, physical kpc, converted to
   * internal comoving units */
  const float galaxy_stellar_mass_Msun =
      fmaxf(galaxy_stellar_mass, minimum_galaxy_stellar_mass) *
      mass_to_solar_mass;
  const float redge_obs_kpc = 2.f * 7.1f * powf(cosmo->a, 0.63f) *
                              powf(galaxy_stellar_mass_Msun / 5.e10f, 0.16f);
  const float redge_obs = cosmo->a_inv * redge_obs_kpc / length_to_kpc;

  float r_stream = redge_obs;

  /* Radius for the wind mass flux to fill a volume-filling density */
  if (galaxy_stellar_mass > 0.f && m_dot_wind > 0. && v_wind_phys > 0.f) {
    const double stream_init_density = 0.1; /* n_H, cgs */
    const double rho_volumefilling_phys = stream_init_density / rho_to_n_cgs;
    const float redge_est =
        sqrt(m_dot_wind / (M_PI * rho_volumefilling_phys * v_wind_phys)) *
        cosmo->a_inv;
    r_stream = fminf(redge_est, redge_obs);
  }

  /* Stream cannot be smaller than the smoothing length */
  return fmaxf(r_stream, kernel_gamma * h_launch);
}

/**
 * @brief Finishes the gradient calculation.
 *
 * Nothing to do here.
 *
 * @param p The particle to act upon.
 * @param cd The global properties of the chemistry scheme.
 */
__attribute__((always_inline)) INLINE static void chemistry_end_gradient(
    struct part *p, const struct chemistry_global_data *cd) {}

/**
 * @brief Prepare a particle for the force calculation.
 *
 * Nothing to do here.
 *
 * @param p The particle to act upon
 * @param xp The extended particle data to act upon
 * @param cosmo The current cosmological model.
 * @param dt_alpha The time-step used to evolve non-cosmological quantities such
 *                 as the artificial viscosity.
 * @param dt_therm The time-step used to evolve hydrodynamical quantities.
 * @param cd The global properties of the chemistry scheme.
 */
__attribute__((always_inline)) INLINE static void chemistry_prepare_force(
    struct part *restrict p, struct xpart *restrict xp,
    const struct cosmology *cosmo, const float dt_alpha, const float dt_therm,
    const struct chemistry_global_data *cd) {}

/**
 * @brief Firehose exchange and diffusion of the metals and dust at the end of
 * the force loop (the body of chemistry_end_force()).
 */
__attribute__((always_inline)) INLINE static void chemistry_end_force_body(
    struct part *restrict p, struct xpart *xp, const struct cosmology *cosmo,
    const int with_cosmology, const double time, const double dt,
    const struct chemistry_global_data *cd) {

  if (dt == 0.) return;

  struct chemistry_part_data *ch = &p->chemistry_data;

  if (cd->use_firehose_wind_model && ch->dm > 0.f) {
    struct cooling_part_data *co = &p->cooling_data;

    const float m = hydro_get_mass(p);

    /* The per-step mixing cap (applied pairwise in the force loop) already
     * bounds the velocity change to a fraction of the relative velocity of
     * the two phases, so no further (frame-dependent) limit on the kinetic
     * energy is needed. Always apply the exchange, so that it stays
     * conservative between the pair. */
    const float dv2 =
        ch->dv[0] * ch->dv[0] + ch->dv[1] * ch->dv[1] + ch->dv[2] * ch->dv[2];
    const float dv_phys = sqrtf(dv2) * cosmo->a_inv;

    if (dv_phys > 0.f)
      hydro_set_v_sig_based_on_velocity_kick(p, cosmo, dv_phys);

    /* The exchange must change the kicked velocity (v_full, also that of the
     * gpart): p->v is only the predicted velocity, which the kick right after
     * this resets to v_full. Changing p->v alone discards the momentum
     * exchange while keeping the dissipated kinetic energy (added to u
     * below), so a stream never slows down and keeps heating its ambient
     * neighbours every step, creating energy. */
    for (int k = 0; k < 3; k++) {
      p->v[k] += ch->dv[k];
      xp->v_full[k] += ch->dv[k];
    }
    if (p->gpart != NULL) {
      p->gpart->v_full[0] = xp->v_full[0];
      p->gpart->v_full[1] = xp->v_full[1];
      p->gpart->v_full[2] = xp->v_full[2];
    }

    /* Grab the comoving internal energy at last kick */
    const double u = hydro_get_drifted_comoving_internal_energy(p);

    double u_new = u + ch->du;
    const double u_floor =
        cd->firehose_u_floor / cosmo->a_factor_internal_energy;
    if (u_new < u_floor) {
      u_new = u_floor;
      ch->du = u_new - u;
    }

    /* Ignore small changes to the internal energy */
    const double u_eps = fabs(ch->du) / u;

    if (u_eps > FIREHOSE_EPSILON_TOLERANCE) {
#ifdef FIREHOSE_DEBUG_CHECKS
      if (!isfinite(u) || !isfinite(ch->du)) {
        message("FIREHOSE_BAD p=%lld u=%g du=%g dv_phys=%g m=%g dm=%g", p->id,
                u, ch->du, dv_phys, m, ch->dm);
      }
#endif

      /* No limit on the change of u: the pairwise exchange conserves energy
       * and is already bounded (u_new is a convex mix with at most
       * firehose_max_fmix_per_step from the other phase, plus dissipated
       * kinetic energy), and capping it here discarded energy the partner
       * had already given up. Log large jumps (diagnostic). */
      const double energy_frac = (u > 0.) ? u_new / u : 1.;
      if (cd->firehose_log_energy && energy_frac > FIREHOSE_HEATLIM) {
        /* Energy above FIREHOSE_HEATLIM u (physical internal units), which
         * the old cap discarded */
        message(
            "FIREHOSE_HEAT z=%g pid=%lld stream=%d jet=%d m=%g u=%g u_new=%g "
            "excess=%g",
            cosmo->z, p->id, p->decoupled > 0, p->feedback_data.jet_decoupled,
            m, u * cosmo->a_factor_internal_energy,
            u_new * cosmo->a_factor_internal_energy,
            m * (u_new - FIREHOSE_HEATLIM * u) *
                cosmo->a_factor_internal_energy);
      }

      /* If it's in subgrid ISM mode, use additional heat to
       * lower ISM cold fraction */
      const int firehose_add_heat_to_ISM =
          (p->cooling_data.subgrid_temp > 0.f &&
           p->cooling_data.subgrid_fcold > 0.f && ch->du > 0.);

      if (firehose_add_heat_to_ISM) {

        /* 0.8125 is 1/mu for a fully neutral gas with XH=0.75;
         * approximate but good enough */
        const double T_conv =
            cd->temp_to_u_factor / cosmo->a_factor_internal_energy;
        const double u_cold = 0.8125 * p->cooling_data.subgrid_temp * T_conv;

        /* The particle's u is the mass-weighted mix of the two phases,
         * u = f_c u_cold + (1 - f_c) u_warm, so recover u_warm from it.
         * Turning a mass fraction df of cold gas into warm gas costs
         * df (u_warm - u_cold) per unit particle mass. */
        const double f_c = p->cooling_data.subgrid_fcold;
        const double u_warm = (f_c < 1.) ? (u - f_c * u_cold) / (1. - f_c) : u;
        const double delta_u = u_warm - u_cold;

        /* Fraction of the particle mass evaporated, at most all the cold
         * gas. The heat stays in the particle (u_new = u + du), which is
         * exactly the mixture energy after the evaporation, plus any
         * heat left over once all the cold gas is gone. */
        double f_evap = f_c;
        if (delta_u > FIREHOSE_EPSILON_TOLERANCE * u) {
          f_evap = min(ch->du / delta_u, f_c);
        }

        if (f_evap > 0.) {
          p->cooling_data.subgrid_fcold -= f_evap;

          if (p->cooling_data.subgrid_fcold <= 0.f) {
            /* All cold gas evaporated (so is its H2) */
            cooling_subgrid_exit(&p->cooling_data, &xp->cooling_data,
                                 hydro_get_physical_density(p, cosmo));
          }
        }
      }

      double u_phys = u_new * cosmo->a_factor_internal_energy;

      hydro_set_physical_internal_energy(p, xp, cosmo, u_phys);
      hydro_set_drifted_physical_internal_energy(p, cosmo, NULL, u_phys);
    } else {
      ch->du = 0.;
    }

    /* Check dust change (a dust-free particle can still receive dust) */
    float dust_eps = 0.f;
    if (co->dust_mass > 0.f) {
      dust_eps = fabs(ch->dm_dust) / co->dust_mass;
    } else if (ch->dm_dust > 0.f) {
      dust_eps = 1.f;
    }

    float new_dust_mass = co->dust_mass;
    if (dust_eps >= FIREHOSE_EPSILON_TOLERANCE) new_dust_mass += ch->dm_dust;

    for (int elem = 0; elem < chemistry_element_count; ++elem) {
      const float old_mass_Z = ch->metal_mass_fraction[elem] * m;
      /* An element-free particle can still receive that element */
      const float Z_eps = (old_mass_Z > 0.f)
                              ? fabs(ch->dm_Z[elem]) / old_mass_Z
                              : ((ch->dm_Z[elem] > 0.f) ? 1.f : 0.f);
      if (Z_eps >= FIREHOSE_EPSILON_TOLERANCE) {
        ch->metal_mass_fraction[elem] = (old_mass_Z + ch->dm_Z[elem]) / m;
      }
    }

    /* The total metallicity (all metals, tracked or not) is exchanged in
     * the same way */
    const float old_mass_Z_total = ch->metal_mass_fraction_total * m;
    const float Z_total_eps = (old_mass_Z_total > 0.f)
                                  ? fabs(ch->dm_Z_total) / old_mass_Z_total
                                  : ((ch->dm_Z_total > 0.f) ? 1.f : 0.f);
    if (Z_total_eps >= FIREHOSE_EPSILON_TOLERANCE) {
      ch->metal_mass_fraction_total =
          max((old_mass_Z_total + ch->dm_Z_total) / m, 0.f);
    }

    if (dust_eps >= FIREHOSE_EPSILON_TOLERANCE) {
      for (int d = 0; d < dust_element_count; ++d) {
        const float old_dust_mass_Z = co->dust_mass_fraction[d] * co->dust_mass;
        co->dust_mass_fraction[d] =
            (old_dust_mass_Z + ch->dm_dust_Z[d]) / new_dust_mass;
      }
    }

    /* Set the new dust mass from the exchange */
    /* A denormal dust mass counts as none (its inverse overflows; this is
     * what the flush-to-zero of -ffast-math builds does anyway) */
    co->dust_mass = (new_dust_mass >= FLT_MIN) ? new_dust_mass : 0.f;
    if (co->dust_mass <= 0.f) {
      for (int d = 0; d < dust_element_count; ++d) {
        co->dust_mass_fraction[d] = 0.f;
      }

      co->dust_mass = 0.f;
    }

    /* Make sure that X + Y + Z + D = 1 (Z is gas-phase only) */
    const float Y_He = ch->metal_mass_fraction[chemistry_element_He];
    ch->metal_mass_fraction[chemistry_element_H] =
        1.f - Y_He - ch->metal_mass_fraction_total - co->dust_mass / m;

    /* Make sure H fraction does not go out of bounds */
    if (ch->metal_mass_fraction[chemistry_element_H] > 1.f ||
        ch->metal_mass_fraction[chemistry_element_H] < 0.f) {
      for (int i = chemistry_element_H; i < chemistry_element_count; i++) {
        warning("\telem[%d] is %g", i, ch->metal_mass_fraction[i]);
      }

      error(
          "Hydrogen fraction exeeds unity or is negative for"
          " particle id=%lld due to firehose exchange",
          p->id);
    }

    /* Update stream radius for stream particle */
    if (p->decoupled) {
      const float stream_growth_factor = 1.f + ch->dm / hydro_get_mass(p);
      ch->radius_stream *= sqrtf(stream_growth_factor);
    }
  }

  /* Check whether the stream should recouple: it has slowed to subsonic
   * relative to its surroundings with a similar energy, or has mixed enough
   * mass. Do this every step, not only when mass was exchanged: a slow
   * stream inside dense, rapidly cooling gas grows rather than mixes, and
   * would otherwise stay decoupled (pressureless) and collapse. Only with
   * ambient neighbours, otherwise v_ambient is the particle's own velocity. */
  if (cd->use_firehose_wind_model && p->decoupled && ch->w_ambient > 0.f) {

    /* Mach number of the stream relative to the ambient gas (physical) */
    float v_rel2 = 0.f;
    for (int k = 0; k < 3; k++) {
      const float dv_k = p->v[k] - ch->v_ambient[k];
      v_rel2 += dv_k * dv_k;
    }
    const float v_rel_phys = sqrtf(v_rel2) * cosmo->a_inv;
    const double c_s =
        sqrt(ch->u_ambient * hydro_gamma * hydro_gamma_minus_one);
    const float Mach = v_rel_phys / (cosmo->a_factor_sound_speed * c_s);
    ch->radius_stream =
        firehose_recoupling_criterion(p, Mach, ch->radius_stream, cd);
  }

  /* Are we a decoupled wind? Skip diffusion. */
  if (p->decoupled) return;

  /* No diffusion fluxes unless this particle diffuses (pairs need D > 0 on
   * both sides) */
  if (ch->diffusion_coefficient <= 0.f) return;

  /* The kernel term (1/r) dW/dr (h factors included in iact) was computed
   * with comoving h and r, while D and rho are physical: convert it to
   * physical with a^-(d+2) (= a^-5 in 3D). */
  const float factor = cosmo->a3_inv * cosmo->a2_inv;

  /* The diffusion time-step and the cap on D keep the explicit update
   * stable, so only reject clearly unphysical results here. (A fractional
   * limiter would break the pairwise symmetry and so metal conservation.) */
  bool reset_time_derivatives = false;
  float dZ[chemistry_element_count];
  for (int elem = 0; elem < chemistry_element_count; elem++) {
    dZ[elem] = ch->dZ_dt[elem] * dt * factor;
    const float new_metal_fraction_elem =
        ch->metal_mass_fraction[elem] + dZ[elem];

    /* Make sure that the metallicity is 0 <= x <= 1 */
    if (new_metal_fraction_elem < 0.f) {
      warning(
          "Z[elem] < 0! pid=%lld, dt=%g, elem=%d, Z=%g, dZ_dt=%g, dZ=%g, "
          "Ztot=%g Zdust=%g.",
          p->id, dt, elem, ch->metal_mass_fraction[elem], ch->dZ_dt[elem],
          dZ[elem], ch->metal_mass_fraction_total,
          (dust_element_of_chemistry(elem) >= 0)
              ? p->cooling_data
                    .dust_mass_fraction[dust_element_of_chemistry(elem)]
              : 0.f);
      reset_time_derivatives = true;
    }

    if (new_metal_fraction_elem > 1.f) {
      warning(
          "Z[elem] > 1! pid=%lld, dt=%g, elem=%d, Z=%g, dZ_dt=%g, "
          "dZ=%g, Ztot=%g.",
          p->id, dt, elem, ch->metal_mass_fraction[elem], ch->dZ_dt[elem],
          dZ[elem], ch->metal_mass_fraction_total);
      reset_time_derivatives = true;
    }
  }

  /* Found weird dZ_dt values so we should reset everything and exit */
  if (reset_time_derivatives) {
    ch->dZ_dt_total = 0.f;
    for (int elem = 0; elem < chemistry_element_count; elem++) {
      ch->dZ_dt[elem] = 0.f;
    }
#if COOLING_GRACKLE_MODE >= 2
    for (int d = 0; d < dust_element_count; d++) {
      ch->dZ_dust_dt[d] = 0.f;
    }
#if KIARA_DUST_N_BINS > 0
    kiara_dust_distribution_zero(ch->dZ_dust_bins_dt);
    ch->dZ_dust_aromatic_dt = 0.f;
#endif
#endif
    return;
  }

  /* Treating Z like a passive scalar */
  for (int elem = 0; elem < chemistry_element_count; elem++) {
    ch->metal_mass_fraction[elem] += dZ[elem];
  }

  /* The total metallicity (all metals, tracked or not) diffuses as its own
   * passive scalar */
  ch->metal_mass_fraction_total =
      max(ch->metal_mass_fraction_total + ch->dZ_dt_total * dt * factor, 0.f);

#if COOLING_GRACKLE_MODE >= 2
  /* Diffuse dust per element as a passive scalar, then rebuild the total
   * dust mass and the per-element fractions of it */
  struct cooling_part_data *co = &p->cooling_data;
  const float m = hydro_get_mass(p);
  float new_dust_mass = 0.f;
  float dust_mass_elem[dust_element_count];
  for (int d = 0; d < dust_element_count; d++) {
    dust_mass_elem[d] = co->dust_mass_fraction[d] * co->dust_mass +
                        ch->dZ_dust_dt[d] * dt * factor * m;
    if (dust_mass_elem[d] < 0.f) dust_mass_elem[d] = 0.f;
    new_dust_mass += dust_mass_elem[d];
  }
  /* A denormal dust mass counts as none (1/new_dust_mass would overflow;
   * this is what the flush-to-zero of -ffast-math builds does anyway) */
  if (new_dust_mass >= FLT_MIN) {
    const float inv = 1.f / new_dust_mass;
    for (int d = 0; d < dust_element_count; d++) {
      co->dust_mass_fraction[d] = dust_mass_elem[d] * inv;
    }
    co->dust_mass = new_dust_mass;
  } else {
    for (int d = 0; d < dust_element_count; d++) {
      co->dust_mass_fraction[d] = 0.f;
    }
    co->dust_mass = 0.f;
  }
#endif

  /* Make sure that X + Y + Z + D = 1 (Z is gas-phase only) */
  const float Y_He = ch->metal_mass_fraction[chemistry_element_He];
  float X_H = 1.f - Y_He - ch->metal_mass_fraction_total;
#if COOLING_GRACKLE_MODE >= 2
  X_H -= p->cooling_data.dust_mass / hydro_get_mass(p);
#endif
  ch->metal_mass_fraction[chemistry_element_H] = X_H;

  /* Make sure H fraction does not go out of bounds */
  if (ch->metal_mass_fraction[chemistry_element_H] > 1.f ||
      ch->metal_mass_fraction[chemistry_element_H] < 0.f) {
    for (int i = chemistry_element_H; i < chemistry_element_count; i++) {
      warning("\telem[%d] is %g", i, ch->metal_mass_fraction[i]);
    }

    error(
        "Hydrogen fraction exeeds unity or is negative for"
        " particle id=%lld due to metal diffusion",
        p->id);
  }
}

/**
 * @brief Updates to the chemistry data after the hydro force loop.
 *
 * Finish off the diffusion by actually exchanging the metals
 *
 * @param p The particle to act upon.
 * @param xp The #xpart associated with p.
 * @param cosmo The current cosmological model.
 * @param with_cosmology Are we running with the cosmology?
 * @param time Current time of the simulation.
 * @param dt Time step (in physical units).
 * @param cd #chemistry_global_data containing chemistry information.
 */
__attribute__((always_inline)) INLINE static void chemistry_end_force(
    struct part *restrict p, struct xpart *xp, const struct cosmology *cosmo,
    const int with_cosmology, const double time, const double dt,
    const struct chemistry_global_data *cd) {
#if COOLING_GRACKLE_MODE >= 2 && KIARA_DUST_N_BINS > 0
  if (dt == 0.) return;

  /* The dust in each material and size bin before the exchanges */
  struct cooling_part_data *co = &p->cooling_data;
  double mass[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS];
  kiara_dust_bin_masses(co->dust_size_distribution, co->dust_mass,
                        co->dust_mass_fraction[dust_element_C], NULL, mass);
  double carbon_before = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; i++)
    carbon_before += mass[kiara_dust_carbonaceous][i];
  const double aromatic_before = co->dust_aromatic_fraction * carbon_before;

  chemistry_end_force_body(p, xp, cosmo, with_cosmology, time, dt, cd);

  /* Add the exchanged dust (a rate per unit gas mass, as dZ_dust_dt) and
   * rescale the rows to the new dust of each material */
  const double to_mass = dt * cosmo->a3_inv * cosmo->a2_inv * hydro_get_mass(p);
  for (int material = 0; material < KIARA_DUST_N_MATERIALS; material++)
    for (int i = 0; i < KIARA_DUST_N_BINS; i++)
      mass[material][i] +=
          p->chemistry_data.dZ_dust_bins_dt[material][i] * to_mass;

  /* The aromatic share of the carbon after the exchanges */
  double carbon_after = 0.;
  for (int i = 0; i < KIARA_DUST_N_BINS; i++)
    carbon_after += mass[kiara_dust_carbonaceous][i];
  if (carbon_after > 0.) {
    const double aromatic_after =
        aromatic_before + p->chemistry_data.dZ_dust_aromatic_dt * to_mass;
    co->dust_aromatic_fraction =
        fminf(fmaxf((float)(aromatic_after / carbon_after), 0.f), 1.f);
  }
  const double f_C = co->dust_mass_fraction[dust_element_C];
  const double m_material[KIARA_DUST_N_MATERIALS] = {
      f_C * co->dust_mass, (1. - f_C) * co->dust_mass};
  kiara_dust_set_distribution(co->dust_size_distribution, mass, m_material,
                              NULL);
#else
  chemistry_end_force_body(p, xp, cosmo, with_cosmology, time, dt, cd);
#endif
}

/**
 * @brief Computes the chemistry-related time-step constraint.
 *
 * The constraints are the metal diffusion time-step and, with the firehose
 * model, a Courant condition for decoupled winds on their speed relative to
 * the ambient gas.
 *
 * @param phys_const The physical constants in internal units.
 * @param cosmo The current cosmological model.
 * @param us The internal system of units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cd The global properties of the chemistry scheme.
 * @param p Pointer to the particle data.
 * @return The time-step (FLT_MAX if not limited).
 */
__attribute__((always_inline)) INLINE static float chemistry_timestep(
    const struct phys_const *restrict phys_const,
    const struct cosmology *restrict cosmo,
    const struct unit_system *restrict us,
    const struct hydro_props *hydro_props,
    const struct chemistry_global_data *cd, const struct part *restrict p) {

  float dt_chem = FLT_MAX;
  if (cd->diffusion_flag) {
    if (p->chemistry_data.diffusion_coefficient > 0.f) {
      const struct chemistry_part_data *ch = &p->chemistry_data;

      /* Parshikov & Medin 2002 equation 41 */
      const float h_phys = p->h * cosmo->a * kernel_gamma;
      const float D_phys = ch->diffusion_coefficient;
      const float rho_phys = hydro_get_physical_density(p, cosmo);
      dt_chem = cd->diffusion_beta * rho_phys * h_phys * h_phys / D_phys;
      /*if (dt_chem < cd->time_step_min) {
        message(
            "dZ_dt timestep low: id=%lld (%g Myr) is below "
            "time_step_min (%g Myr): n=%g h=%g D=%g",
            p->id, dt_chem * cd->time_to_Myr,
            cd->time_step_min * cd->time_to_Myr,
            rho_phys * cd->rho_to_n_cgs, h_phys * cd->length_to_kpc,
            D_phys * cd->mass_to_solar_mass / (cd->time_to_Myr *
      cd->length_to_kpc));
      }*/

      dt_chem = max(dt_chem, cd->time_step_min);
    }
  }

  if (cd->use_firehose_wind_model) {
    /* Decoupled winds have no hydro time-step: limit them to a Courant step
     * on their speed relative to the ambient gas (plus their own sound
     * speed), so that they do not cross many smoothing lengths, and so skip
     * the recoupling checks and firehose mixing, in a single step. */
    if (p->decoupled == 1) {
      const struct chemistry_part_data *ch = &p->chemistry_data;
      float dv2 = 0.f;
      for (int k = 0; k < 3; k++) {
        const float dv_k = p->v[k] - ch->v_ambient[k];
        dv2 += dv_k * dv_k;
      }
      const float h = kernel_gamma * cosmo->a * p->h;
      const float v_sig =
          sqrtf(dv2) * cosmo->a_inv + hydro_get_physical_soundspeed(p, cosmo);
      if (v_sig > 0.f) {
        dt_chem = min(dt_chem, 2.f * hydro_props->CFL_condition * h / v_sig);
      }
    }

    /* About-to-recouple winds need the hydro time-step. */
    if (p->decoupled == 2) {
      const float CFL_condition = hydro_props->CFL_condition;
      const float h = kernel_gamma * cosmo->a * p->h;
      const float v_sig = 2.f * hydro_get_physical_soundspeed(p, cosmo);
      const float dt_cfl = 2.f * CFL_condition * h / v_sig;

      /* The actual minimum time-step is handled in the runner file. */
      dt_chem = min(dt_chem, dt_cfl);
    }
  }

  return dt_chem;
}

/**
 * @brief Initialise the chemistry properties of a black hole with
 * the chemistry properties of the gas it is born from.
 *
 * Black holes don't store fractions so we need to use element masses.
 *
 * @param bp_data The black hole data to initialise.
 * @param p_data The gas data to use.
 * @param gas_mass The mass of the gas particle.
 */
__attribute__((always_inline)) INLINE static void chemistry_bpart_from_part(
    struct chemistry_bpart_data *bp_data,
    const struct chemistry_part_data *p_data, const double gas_mass) {

  bp_data->metal_mass_total = p_data->metal_mass_fraction_total * gas_mass;
  for (int i = 0; i < chemistry_element_count; ++i) {
    bp_data->metal_mass[i] = p_data->metal_mass_fraction[i] * gas_mass;
  }

  bp_data->formation_metallicity = p_data->metal_mass_fraction_total;
}

/**
 * @brief Add the chemistry data of a gas particle to a black hole.
 *
 * Black holes don't store fractions so we need to add element masses.
 *
 * @param bp_data The black hole data to add to.
 * @param p_data The gas data to use.
 * @param gas_mass The mass of the gas particle.
 */
__attribute__((always_inline)) INLINE static void chemistry_add_part_to_bpart(
    struct chemistry_bpart_data *bp_data,
    const struct chemistry_part_data *p_data, const double gas_mass) {

  bp_data->metal_mass_total += p_data->metal_mass_fraction_total * gas_mass;
  for (int i = 0; i < chemistry_element_count; ++i) {
    bp_data->metal_mass[i] += p_data->metal_mass_fraction[i] * gas_mass;
  }
}

/**
 * @brief Transfer chemistry data of a gas particle to a black hole.
 *
 * In contrast to `chemistry_add_part_to_bpart`, only a fraction of the
 * masses stored in the gas particle are transferred here. Absolute masses
 * of the gas particle are adjusted as well.
 * Black holes don't store fractions so we need to add element masses.
 *
 * We expect the nibble_mass to be the gas particle mass multiplied by the
 * nibble_fraction.
 *
 * @param bp_data The black hole data to add to.
 * @param p_data The gas data to use.
 * @param nibble_mass The mass to be removed from the gas particle.
 * @param nibble_fraction The fraction of the (original) mass of the gas
 *        particle that is removed.
 */
__attribute__((always_inline)) INLINE static void
chemistry_transfer_part_to_bpart(struct chemistry_bpart_data *bp_data,
                                 struct chemistry_part_data *p_data,
                                 const double nibble_mass,
                                 const double nibble_fraction) {

  bp_data->metal_mass_total += p_data->metal_mass_fraction_total * nibble_mass;
  for (int i = 0; i < chemistry_element_count; ++i)
    bp_data->metal_mass[i] += p_data->metal_mass_fraction[i] * nibble_mass;
}

#if COOLING_GRACKLE_MODE >= 2
/**
 * @brief Add a fraction of a gas particle's dust to the metals of a black hole
 * that accretes it (the dust is metals, by element).
 *
 * @param bp_data The black hole data to add to.
 * @param co The cooling data of the gas particle (its dust).
 * @param fraction The fraction of the particle's dust accreted.
 */
__attribute__((always_inline)) INLINE static void chemistry_add_dust_to_bpart(
    struct chemistry_bpart_data *bp_data, const struct cooling_part_data *co,
    const double fraction) {

  const double dust_mass = fraction * co->dust_mass;
  for (int d = 0; d < dust_element_count; d++) {
    const double mass = dust_mass * co->dust_mass_fraction[d];
    bp_data->metal_mass[chemistry_element_of_dust(d)] += mass;
    bp_data->metal_mass_total += mass;
  }
}
#endif

/**
 * @brief Add the chemistry data of a black hole to another one.
 *
 * @param bp_data The black hole data to add to.
 * @param swallowed_data The black hole data to use.
 */
__attribute__((always_inline)) INLINE static void chemistry_add_bpart_to_bpart(
    struct chemistry_bpart_data *bp_data,
    const struct chemistry_bpart_data *swallowed_data) {

  bp_data->metal_mass_total += swallowed_data->metal_mass_total;
  for (int i = 0; i < chemistry_element_count; ++i) {
    bp_data->metal_mass[i] += swallowed_data->metal_mass[i];
  }
}

/**
 * @brief Split the metal content of a particle into n pieces
 *
 * We only need to split the fields that are not fractions.
 *
 * @param p The #part.
 * @param n The number of pieces to split into.
 */
__attribute__((always_inline)) INLINE static void chemistry_split_part(
    struct part *p, const double n) {}

/**
 * @brief Returns the total metallicity (metal mass fraction) of the
 * gas particle to be used in feedback/enrichment related routines.
 *
 * We return the un-smoothed quantity here as the star will smooth
 * over its gas neighbours.
 *
 * @param p Pointer to the particle data.
 * @return The total metal mass fraction.
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_total_metal_mass_fraction_for_feedback(
    const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction_total;
}

/**
 * @brief Returns the abundance array (metal mass fractions) of the
 * gas particle to be used in feedback/enrichment related routines.
 *
 * We return the un-smoothed quantity here as the star will smooth
 * over its gas neighbours.
 *
 * @param p Pointer to the particle data.
 * @return Pointer to the element mass fractions.
 */
__attribute__((always_inline)) INLINE static float const *
chemistry_get_metal_mass_fraction_for_feedback(const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction;
}

/**
 * @brief Returns the total metallicity (metal mass fraction) of the
 * star particle to be used in feedback/enrichment related routines.
 *
 * KIARA uses smooth abundances for everything.
 *
 * @param sp Pointer to the particle data.
 * @return The total metal mass fraction.
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_star_total_metal_mass_fraction_for_feedback(
    const struct spart *restrict sp) {

  return sp->chemistry_data.metal_mass_fraction_total;
}

/**
 * @brief Returns the abundance array (metal mass fractions) of the
 * star particle to be used in feedback/enrichment related routines.
 *
 * KIARA uses smooth abundances for everything.
 *
 * @param sp Pointer to the particle data.
 * @return Pointer to the element mass fractions.
 */
__attribute__((always_inline)) INLINE static float const *
chemistry_get_star_metal_mass_fraction_for_feedback(
    const struct spart *restrict sp) {

  return sp->chemistry_data.metal_mass_fraction;
}

/**
 * @brief Returns the total metallicity (metal mass fraction) of the
 * gas particle to be used in cooling related routines.
 *
 * KIARA uses smooth abundances for everything.
 *
 * @param p Pointer to the particle data.
 * @return The total metal mass fraction.
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_total_metal_mass_fraction_for_cooling(
    const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction_total;
}

/**
 * @brief Returns the abundance array (metal mass fractions) of the
 * gas particle to be used in cooling related routines.
 *
 * KIARA uses smooth abundances for everything.
 *
 * @param p Pointer to the particle data.
 * @return Pointer to the element mass fractions.
 */
__attribute__((always_inline)) INLINE static float const *
chemistry_get_metal_mass_fraction_for_cooling(const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction;
}

/**
 * @brief Returns the total metallicity (metal mass fraction) of the
 * gas particle to be used in star formation related routines.
 *
 * KIARA uses smooth abundances for everything.
 *
 * @param p Pointer to the particle data.
 * @return The total metal mass fraction.
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_total_metal_mass_fraction_for_star_formation(
    const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction_total;
}

/**
 * @brief Returns the abundance array (metal mass fractions) of the
 * gas particle to be used in star formation related routines.
 *
 * KIARA uses smooth abundances for everything.
 *
 * @param p Pointer to the particle data.
 * @return Pointer to the element mass fractions.
 */
__attribute__((always_inline)) INLINE static float const *
chemistry_get_metal_mass_fraction_for_star_formation(
    const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction;
}

/**
 * @brief Returns the total metal mass of the
 * gas particle to be used in the stats related routines.
 *
 * @param p Pointer to the particle data.
 * @return The metal mass (internal units).
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_total_metal_mass_for_stats(const struct part *restrict p) {

  return p->chemistry_data.metal_mass_fraction_total * hydro_get_mass(p);
}

/**
 * @brief Returns the total metal mass of the
 * star particle to be used in the stats related routines.
 *
 * @param sp Pointer to the star particle data.
 * @return The metal mass (internal units).
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_star_total_metal_mass_for_stats(const struct spart *restrict sp) {

  return sp->chemistry_data.metal_mass_fraction_total * sp->mass;
}

/**
 * @brief Returns the total metal mass of the
 * black hole particle to be used in the stats related routines.
 *
 * @param bp Pointer to the BH particle data.
 * @return The metal mass (internal units).
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_bh_total_metal_mass_for_stats(const struct bpart *restrict bp) {

  return bp->chemistry_data.metal_mass_total;
}

/**
 * @brief Returns the total metallicity (metal mass fraction) of the
 * star particle to be used in the luminosity calculations.
 *
 * @param sp Pointer to the star particle data.
 * @return The total metal mass fraction.
 */
__attribute__((always_inline)) INLINE static float
chemistry_get_star_total_metal_mass_fraction_for_luminosity(
    const struct spart *restrict sp) {

  return sp->chemistry_data.metal_mass_fraction_total;
}

/**
 * @brief Extra chemistry operations to be done during the drift.
 *
 * @param p Particle to act upon.
 * @param xp The extended particle data to act upon.
 * @param dt_drift The drift time-step for positions.
 * @param dt_therm The drift time-step for thermal quantities.
 * @param cosmo The current cosmological model.
 * @param chem_data The global properties of the chemistry scheme.
 */
__attribute__((always_inline)) INLINE static void chemistry_predict_extra(
    struct part *p, struct xpart *xp, float dt_drift, float dt_therm,
    const struct cosmology *cosmo,
    const struct chemistry_global_data *chem_data) {}

#endif /* SWIFT_CHEMISTRY_KIARA_H */
