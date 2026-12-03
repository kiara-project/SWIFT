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
#ifndef SWIFT_CHEMISTRY_STRUCT_KIARA_H
#define SWIFT_CHEMISTRY_STRUCT_KIARA_H

#include "inline.h"

/* The particle layout depends on the configured number of dust size bins:
 * never fall back to the stand-alone default of dust.h here */
#ifndef KIARA_DUST_N_BINS
#error "config.h must be included before the KIARA chemistry headers"
#endif
#include "chemistry/KIARA/dust.h"

#define FIREHOSE_HEATLIM 10.f /* u_new / u above which firehose_log_energy logs */
#define FIREHOSE_EPSILON_TOLERANCE 1.e-6 /* Minimum rel. difference to add */

/**
 * @brief All the elements chem5 computes yields for (symbol, name), in the
 * order of its tables.
 */
#define KIARA_CHEM5_ELEMENTS(X)                                              \
  X(H, Hydrogen) X(He, Helium) X(Li, Lithium) X(Be, Beryllium) X(B, Boron) \
  X(C, Carbon) X(N, Nitrogen) X(O, Oxygen) X(F, Fluorine) X(Ne, Neon)      \
  X(Na, Sodium) X(Mg, Magnesium) X(Al, Aluminium) X(Si, Silicon)           \
  X(P, Phosphorus) X(S, Sulfur) X(Cl, Chlorine) X(Ar, Argon)               \
  X(K, Potassium) X(Ca, Calcium) X(Sc, Scandium) X(Ti, Titanium)           \
  X(V, Vanadium) X(Cr, Chromium) X(Mn, Manganese) X(Fe, Iron)              \
  X(Co, Cobalt) X(Ni, Nickel) X(Cu, Copper) X(Zn, Zinc) X(Ga, Gallium)     \
  X(Ge, Germanium)

/**
 * @brief The elements tracked individually, by symbol (any of
 * #KIARA_CHEM5_ELEMENTS).
 *
 * Edit this list to change the elements (compile-time; not restart
 * compatible). H and He must come first, in that order; every other element
 * is a metal. Fe is required ([Fe/H] of the SNIa yields), and so are the dust
 * elements (KIARA_DUST_ELEMENTS); leaving one of them out is a compile
 * error. The total metallicity includes all of chem5's metals, whichever are
 * tracked. Each element costs 12 bytes per gas particle and 12 per star.
 */
#define KIARA_ELEMENTS(X) \
  X(H) X(He) X(C) X(N) X(O) X(Ne) X(Mg) X(Si) X(S) X(Ca) X(Fe)

/**
 * @brief The individual elements traced in the KIARA model.
 */
enum chemistry_element {
#define KIARA_ELEMENT_ENUM(e) chemistry_element_##e,
  KIARA_ELEMENTS(KIARA_ELEMENT_ENUM)
#undef KIARA_ELEMENT_ENUM
  chemistry_element_count
};

_Static_assert(chemistry_element_H == 0 && chemistry_element_He == 1,
               "KIARA_ELEMENTS must start with H, He");

/**
 * @brief The elements that can be locked in dust, in the order of the
 * per-element dust arrays (dust_mass_fraction, dZ_dust_dt, dm_dust_Z,
 * delta_dust_mass). Each must be one of the #chemistry_element; changing
 * this list is all that is needed to change the dust elements.
 */
#define KIARA_DUST_ELEMENTS(X) X(C) X(O) X(Mg) X(Si) X(S) X(Ca) X(Fe)

/**
 * @brief The elements locked in dust (indices into the dust arrays).
 */
enum dust_element {
#define KIARA_DUST_ENUM(e) dust_element_##e,
  KIARA_DUST_ELEMENTS(KIARA_DUST_ENUM)
#undef KIARA_DUST_ENUM
  dust_element_count
};

/*! The names of the dust elements, in order (for the snapshot metadata) */
#define KIARA_DUST_NAME(e) " " #e
#define KIARA_DUST_ELEMENT_NAMES KIARA_DUST_ELEMENTS(KIARA_DUST_NAME)

/**
 * @brief The #chemistry_element of a dust element.
 *
 * @param d The #dust_element.
 */
__attribute__((always_inline)) INLINE static int chemistry_element_of_dust(
    const int d) {
  static const int elem[dust_element_count] = {
#define KIARA_DUST_ELEM(e) chemistry_element_##e,
      KIARA_DUST_ELEMENTS(KIARA_DUST_ELEM)
#undef KIARA_DUST_ELEM
  };
  return elem[d];
}

/**
 * @brief The #dust_element of a chemistry element, or -1 if that element is
 * not locked in dust.
 *
 * @param elem The #chemistry_element.
 */
__attribute__((always_inline)) INLINE static int dust_element_of_chemistry(
    const int elem) {
  for (int d = 0; d < dust_element_count; d++)
    if (chemistry_element_of_dust(d) == elem) return d;
  return -1;
}

/**
 * @brief Global chemical abundance information in the KIARA model.
 */
struct chemistry_global_data {

  /*! Fraction of the particle mass in given elements at the start of the run */
  float initial_metal_mass_fraction[chemistry_element_count];

  /*! Fraction of the particle mass in *all* metals at the start of the run */
  float initial_metal_mass_fraction_total;

  /*! Is metal diffusion turned on? */
  int diffusion_flag;

  /*! The timestep beta value from Parshikov & Medin 2002 equation 41 */
  float diffusion_beta;

  /*! The minimum time step size in internal units for diffusion */
  float time_step_min;

  /*! No longer used: diffusion is kept stable by the time-step and a cap on
   * D, which conserve metal mass (a fractional limiter did not). Still read
   * so existing parameter files work. */
  float max_fractional_Z_transfer;

  /*! The metal diffusion coefficient (Smag ~0.23) */
  float C_Smagorinsky;

  /*! Use Firehose wind model (1) or standard decoupled winds (0) */
  int use_firehose_wind_model;

  /*! Firehose wind model maximum density */
  float firehose_ambient_rho_max;

  /*! Above firehose_ambient_rho_max: no exchange (0), or growth (cooling-
   * driven entrainment) only, without shear mixing (1) */
  int firehose_dense_growth_only;

  /*! Firehose wind model minimum thermal energy */
  float firehose_u_floor;

  /*! Firehose wind model Mach number threshold for recoupling */
  float firehose_recoupling_mach;

  /*! Firehose wind model thermal energy ratio threshold for recoupling */
  float firehose_recoupling_u_factor;

  /*! Firehose wind model mixing mass threshold for recoupling */
  float firehose_recoupling_fmix;

  /*! Firehose threshold relative velocity (km/s) above which model is turned
   * off */
  float firehose_max_velocity;

  /*! Firehose maximum fraction of particles' mass that can be mixed in a single
   * step */
  float firehose_max_fmix_per_step;

  /*! Log FIREHOSE_HEAT lines for particles whose firehose heating this step
   * exceeds FIREHOSE_HEATLIM times their energy, and FIREHOSE_DKE lines for
   * pairs whose dissipated kinetic energy is limited (diagnostic) */
  int firehose_log_energy;

  /*! Dust sputtering constant */
  float dust_sputtering_const;

  /*! Conversion factor from internal mass unit to solar mass */
  double mass_to_solar_mass;

  /*! Conversion factor from density in internal units to Hydrogen number
   * density in cgs */
  double rho_to_n_cgs;

  /*! Converts temperature to internal energy */
  float temp_to_u_factor;

  /*! Converst temperature to internal units */
  float T_to_internal;

  /*! Factor to convert km/s to internal units */
  float kms_to_internal;

  /*! Convert internal units to kpc */
  float length_to_kpc;

  /*! Convert internal time to Myr */
  float time_to_Myr;
};

/**
 * @brief Chemical abundances traced by the #part in the KIARA model.
 */
struct chemistry_part_data {

  /*! Fraction of the particle mass in a given element */
  float metal_mass_fraction[chemistry_element_count];

  /*! Fraction of the particle mass in *all* metals */
  float metal_mass_fraction_total;

  /*! Diffusion coefficient */
  float diffusion_coefficient;

#if KIARA_DUST_N_BINS > 0
  /*! Velocity dispersion of the gas across the kernel, H |S| from the
   * trace-free shear (physical internal units; < 0 if not computed), which
   * caps the grain velocities in the dust collisions */
  float velocity_dispersion;
#endif

  /*! Variation of the total metal mass */
  float dZ_dt_total;

  /* The shear tensor is only used in the density loop (it gives the
   * diffusion coefficient in chemistry_end_density) and dZ_dt only in the
   * force loop and chemistry_end_force, so they share memory. dZ_dt is
   * zeroed at the end of chemistry_end_density. */
  union {
    /*! Velocity shear tensor in internal and physical units. */
    float shear_tensor[3][3];

    /*! Variation of the metal mass by element */
    float dZ_dt[chemistry_element_count];
  };

#if COOLING_GRACKLE_MODE >= 2
  /*! Variation of the dust mass (per unit gas mass) by dust element */
  float dZ_dust_dt[dust_element_count];

#if KIARA_DUST_N_BINS > 0
  /*! Variation of the dust mass (per unit gas mass) in each material and
   * size bin from diffusion and Firehose mixing. Only its shape is used: the
   * amounts are those of dZ_dust_dt and dm_dust_Z */
  float dZ_dust_bins_dt[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS];
#endif
#endif

#if COOLING_GRACKLE_MODE >= 2
  /*! SFR density (physical) within smoothing kernel needed for G0 calculation
   */
  float local_sfr_density;
#endif

  /*! Firehose ambient gas thermal energy */
  float u_ambient;

  /*! Firehose ambient gas density */
  float rho_ambient;

  /*! Ambient (coupled-neighbour) gas density of a decoupled particle before
   * the firehose cap, comoving; 0 if it has no coupled neighbours, -1 if not
   * computed (non-wind particle or firehose model off). Used for recoupling */
  float rho_ambient_full;

  /*! Firehose ambient gas (mass-weighted) velocity, internal units */
  float v_ambient[3];

  /*! Summed kernel weight of neighbours in the other phase: ambient
   * neighbours for a stream particle (normalizes the ambient sums), stream
   * neighbours for an ambient particle (shares its per-step mixing cap) */
  float w_ambient;

  /*! Firehose radius of outflowing stream */
  float radius_stream;

  /*! Firehose initial mass of the stream */
  float exchanged_mass;

  /*! Firehose exchanged mass this step */
  float dm;

  /*! Firehose exchanged metal fractions */
  float dm_Z[chemistry_element_count];

  /*! Firehose exchanged metal mass (all metals) */
  float dm_Z_total;

  /*! Firehose exchanged dust mass */
  float dm_dust;

  /*! Firehose exchanged dust mass by dust element */
  float dm_dust_Z[dust_element_count];

  /*! Firehose exchanged internal energy, internal units */
  double du;

  /*! Firehose exchanged velocities, internal units */
  float dv[3];
};

/**
 * @brief Chemical abundances traced by the #spart in the KIARA model.
 *
 * Only what a star needs (its composition at birth); the gas particles'
 * diffusion and firehose fields are not carried.
 */
struct chemistry_spart_data {

  /*! Fraction of the particle mass in a given element */
  float metal_mass_fraction[chemistry_element_count];

  /*! Fraction of the particle mass in *all* metals */
  float metal_mass_fraction_total;
};

/**
 * @brief Chemical abundances traced by the #bpart in the KIARA model.
 */
struct chemistry_bpart_data {

  /*! Mass in a given element */
  float metal_mass[chemistry_element_count];

  /*! Mass in *all* metals */
  float metal_mass_total;

  /*! Metallicity of converted part. */
  float formation_metallicity;
};

/**
 * @brief Chemical abundances traced by the #sink in the KIARA model.
 *
 * Nothing here.
 */
struct chemistry_sink_data {};

#endif /* SWIFT_CHEMISTRY_STRUCT_KIARA_H */
