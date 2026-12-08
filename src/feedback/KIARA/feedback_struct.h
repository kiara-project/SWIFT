/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2018 Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2022 Doug Rennehan (douglas.rennehan@gmail.com)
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
#ifndef SWIFT_FEEDBACK_STRUCT_KIARA_H
#define SWIFT_FEEDBACK_STRUCT_KIARA_H

#include "chemistry_struct.h"

/**
 * @brief Feedback fields carried by each hydro particles
 */
struct feedback_part_data {
  /*! remaining time left for decoupling */
  float decoupling_delay_time;

  /*! Time since this particle was decoupled (internal units) */
  float decoupled_time;

  /*! Kernel crossing time at launch, kernel size / launch speed (internal
   * units); 0 = no escape-time recoupling (jets, or not decoupled); < 0 =
   * bound in a BH kernel, recouple (ObsidianAGN:recouple_bound_kernel_winds)
   */
  float escape_crossing_time;

  /*! Number of times decoupled */
  int number_of_times_decoupled;

  /*! Is the particle currently decoupled as a BH jet? */
  int jet_decoupled;

  /*! The time to shut off cooling for this particle */
  float cooling_shutoff_delay_time;

  /*! The ID of the star particle that is kicking this particle */
  long long kick_id;

#if COOLING_GRACKLE_MODE >= 2
  /*! Number of SNe (of any type) deposited by neighbouring stars and not
   * yet used (see cooling_get_SNe_rate()) */
  float SNe_ThisTimeStep;
#endif
};

/**
 * @brief Extra feedback fields carried by each hydro particles
 */
struct feedback_xpart_data {

  /*! Comoving position where a BH (or a star, see bh_launch_type) last
   * kicked this particle */
  double bh_launch_pos[3];

  /*! Cosmic time (internal units) of that BH kick */
  float bh_launch_time;

  /*! 0 = not in a recorded flight, 1 = jet, 2 = other BH wind, 3 = stellar
   * wind (recorded only with wind_recouple_log_fraction > 0) */
  int bh_launch_type;
};

/**
 * @brief Feedback fields carried by each star particles
 */
struct feedback_spart_data {

  /*! Normalisation factor used for the enrichment */
  float kernel_wt_sum;

  /*! Normalisation factor used for the kicking */
  float wind_wt_sum;

  /*! Total mass (unweighted) of neighbouring gas particles */
  float ngb_mass;

  /*! Total mass (unweighted) of neighbouring gas particles eligible for wind */
  float wind_ngb_mass;

  /*! Mass released */
  double mass;

  /*! Total metal mass released */
  double total_metal_mass;

  /*! Total mass released by each element */
  double metal_mass[chemistry_element_count];

  /*! Energy change due to thermal and kinetic energy of ejecta */
  double energy;

  /*! Cumulative SNII energy available to launch wind */
  double physical_energy_reservoir;

  /*! Number of particles launched over the stars' lifetime */
  int N_launched;

  /*! Total mass left to be ejected in winds by this star */
  float mass_to_launch;

  /*! Total mass kicked over the stars' lifetime */
  float total_mass_kicked;

  /*! Kick velocity for gas launched by this star COMOVING */
  float wind_velocity;

#if COOLING_GRACKLE_MODE >= 2
  /*! Number of SNe (of any type) going off within the star over its last
   * enrichment interval */
  double SNe_ThisTimeStep;

  /*! Dust mass formed in each #dust_element this step (float, like the gas
   * dust masses it is added to) */
  float delta_dust_mass[dust_element_count];

#if KIARA_DUST_N_BINS > 0
  /*! Channel of that dust, for its size spectrum: 0 = SNII, 1 = AGB */
  int dust_source_agb;
#endif
#endif

  /*! Initial stream radius for firehose model */
  float firehose_radius_stream;

  /*! Normalisation of the SFR-weighted launch weights (use_sfr_weighted_launch)
   */
  float wind_wt_sum_sfr;
};

#endif /* SWIFT_FEEDBACK_STRUCT_KIARA_H */
