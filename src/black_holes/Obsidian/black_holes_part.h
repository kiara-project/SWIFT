/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2019 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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
#ifndef SWIFT_OBSIDIAN_BLACK_HOLE_PART_H
#define SWIFT_OBSIDIAN_BLACK_HOLE_PART_H

#include "black_holes_struct.h"
#include "chemistry_struct.h"
#ifdef WITH_FOF_GALAXIES
#include "fof_struct.h"
#endif
#include "particle_splitting_struct.h"
#include "timeline.h"

/**
 * @brief Particle fields for the black hole particles.
 *
 * All quantities related to gravity are stored in the associate #gpart.
 */
struct bpart {

  /*! Particle ID. */
  long long id;

  /*! Pointer to corresponding gravity part. */
  struct gpart *gpart;

  /*! Particle position. */
  double x[3];

  /* Offset between current position and position at last tree rebuild. */
  float x_diff[3];

  /*! Particle velocity. */
  float v[3];

  /*! Black hole mass */
  float mass;

  /*! Black hole mass at the start of each step, prior to any nibbling */
  float mass_at_start_of_step;

  /* Particle cutoff radius. */
  float h;

  /*! Particle time bin */
  timebin_t time_bin;

  /*! Tree-depth at which size / 2 <= h * gamma < size */
  char depth_h;

  struct {

    /* Number of neighbours. */
    float wcount;

    /* Number of neighbours spatial derivative. */
    float wcount_dh;

  } density;

#ifdef WITH_FOF_GALAXIES
  /*! Struct for host galaxy information */
  struct fof_galaxy_data galaxy_data;

  /*! ID of the most massive BH of the FoF galaxy this (secondary) BH sits
   * in, whose dynamical-friction merger clock is running (0 if none) */
  long long df_primary_id;

  /*! Time at which the dynamical-friction clock started */
  double df_t_start;

  /*! Dynamical-friction time to sink onto df_primary_id */
  float df_merger_time;

  /*! Satellite mass (former galaxy stars + BH) in the dynamical-friction time
   */
  float df_sat_mass;
#endif

  /*! Union for the formation time and formation scale factor */
  union {

    /*! Formation time */
    float formation_time;

    /*! Formation scale factor */
    float formation_scale_factor;
  };

  /*! Physical density of the converted part (internal units) */
  float formation_gas_density;

  /*! Subgrid mass of the black hole */
  float subgrid_mass;

  /*! Total accreted mass of the black hole (not including mass merged in
   * from other black holes) */
  float total_accreted_mass;

  /*! Instantaneous accretion rate */
  float accretion_rate;

  /*! Instantaneous Bondi component of accretion rate */
  float bondi_accretion_rate;

  /*! Density of the gas surrounding the black hole. */
  float rho_gas;

  /*! Internal energy of the gas surrounding the black hole. */
  float internal_energy_gas;

  /*! The mass of hot gas surrounding the black hole */
  float hot_gas_mass;

  /*! The mass of cold gas surrounding the black hole */
  float cold_gas_mass;

  /*! The total SFR of cold gas surrounding the black hole */
  float gas_SFR;

  /*! The current state of the black hole */
  int state;

  /* ---- Spin tracking (NLT) ---- */

  /*! Dimensionless spin (negative for retrograde accretion) */
  float spin;

  /*! Direction of jet launch */
  float jet_direction[3];

  /*! The normalised spin/angular momentum vector of the BH */
  float angular_momentum_direction[3];

  /*! Angular momentum of the accreting gas around the black hole, selected
   * as for torque_accretion_method (only its direction is used, for the
   * spin evolution) */
  float angular_momentum_accreting_gas[3];

  /*! Spin-evolution limited time-step of the BH */
  float dt_ang_mom;

  /*! Spin-dependent jet efficiency of a magnetically arrested disk (before
   * the ADAF flux factor, see get_black_hole_jet_efficiency) */
  float jet_efficiency;

  /*! Bondi share of this step's inflow (the rest is torque-fed) */
  float bondi_fraction;

  /*! Spin-dependent slim-disk coefficients */
  float A_sd;
  float B_sd;
  float C_sd;

  /*! The radiative efficiency associated with M_dot,bh */
  float radiative_efficiency;

  /*! The large scale accretion rate onto the black hole */
  float m_dot_inflow;

  /*! The amount of jet energy available */
  float jet_mass_reservoir;

  /*! The amount of jet mass kicked this time step */
  float jet_mass_kicked_this_step;

  /*! The mass loading in the jet for the variable velocity scheme */
  float jet_mass_loading;

  /*! The amount of unresolved mass available to kick */
  float unresolved_mass_reservoir;

  /*! The amount of unresolved mass kicked this step */
  float unresolved_mass_kicked_this_step;

  /*! Energy to dump this step via the ADAF hot-wind, kernel-weighted */
  float adaf_energy_to_dump;

  /*! Energy injected this step in the ADAF mode */
  float adaf_energy_used_this_step;

  /*! ADAF energy not taken up by the gas, kept for later steps
   * (adaf_energy_reservoir; decays on the feedback time-scale) */
  float adaf_energy_reservoir;

  /*! Energy the ADAF-eligible kernel gas can take up this step (kick up to
   * the speed cap plus heating up to the temperature cap), from the swallow
   * loop (adaf_energy_reservoir) */
  float adaf_capacity;

  /*! sum(mi * wi) weights for accretion/feedback */
  float kernel_wt_sum;

  /*! Feedback energy accounting (diagnostics, BH_DETAILS). Per step: mass
   * and sum(mi * wi) of the kernel gas eligible for feedback */
  float fb_eligible_mass;
  float fb_eligible_wt_sum;

  /*! sum(mi * wi) over the gas eligible for feedback, with the feedback
   * selection weight (feedback_weight_r0_softening) */
  float fb_sel_wt_sum;

  /*! Highest (comoving) gravitational potential of the gas in the kernel,
   * about that at the kernel edge (recouple_bound_kernel_winds) */
  float kernel_max_potential;

  /*! Cumulative since formation (summed in mergers), physical internal
   * units: ADAF energy available (whole-kernel mode), given as kicks, given
   * as heat, discarded above the kick speed cap, discarded above the heating
   * temperature cap; jet energy; gas mass kicked and heated by the ADAF mode.
   * The ADAF split is evaluated in the swallow loop with the feedback loop's
   * rules. The swallow loop runs before this step's ADAF energy is computed,
   * so it uses the previous step's energy (fb_adaf_E_step), and E_avail
   * counts the same energies. Energy on jet particles is not given (as in
   * the feedback loop), so it shows up only in E_avail. With
   * adaf_energy_reservoir, the energy offered but kept in the reservoir is
   * taken out of the lost columns, so they hold only the energy that left
   * the reservoir and did not reach the gas. */
  double fb_adaf_E_avail;
  double fb_adaf_E_kick;
  double fb_adaf_E_heat;
  double fb_adaf_E_lost_vcap;
  double fb_adaf_E_lost_Tcap;
  double fb_jet_E;
  double fb_adaf_M_kick;
  double fb_adaf_M_heat;

  /*! Cumulative jet feedback actually given (physical internal units): kick
   * energy (jet speed only; ADAF energy added to the kick is in E_kick
   * above), jet heating not paid by the ADAF energy, jet mass kicked */
  double fb_jet_E_kick;
  double fb_jet_E_heat;
  double fb_jet_M_kick;

  /*! ADAF energy of the last step (whole-kernel mode), used by the accounting
   * in the next swallow loop */
  double fb_adaf_E_step;

  /*! New ADAF energy of the last step (with adaf_energy_reservoir the
   * energy offered, fb_adaf_E_step, also holds the reservoir), and the
   * cumulative ADAF energy that decayed out of the reservoir (diagnostics) */
  double fb_adaf_E_new_step;
  double fb_adaf_E_decayed;

  /*! With adaf_energy_reservoir: the energy offered in the last step that
   * stayed in the reservoir, and the lost columns before this step's swallow
   * loop (diagnostics: the swallow loop counts the whole offer, so the kept
   * part is taken out of what it adds to the lost columns) */
  double fb_adaf_E_kept_step;
  double fb_adaf_E_lost_vcap_start;
  double fb_adaf_E_lost_Tcap_start;

  /*! sum(mi * wi) weights for adaf heating */
  float adaf_wt_sum;

  /*! The mass of cold disk around the black hole */
  float corot_gas_mass;

  /*! Mass in accretion disk from which BH accretes */
  float accretion_disk_mass;

  /*! Part of accretion_disk_mass that came in via Bondi accretion */
  float accretion_disk_bondi_mass;

  /*! The mass-weighted internal energy surrounding the black hole (unsmoothed)
   */
  float hot_gas_internal_energy;

  /*! Smoothed sound speed of the gas surrounding the black hole. */
  float sound_speed_gas;

  /*! Subgrid physical sound speed of the gas (updated when using the subgrid
   * Bondi model) */
  float sound_speed_subgrid_gas;

  /*! Smoothed velocity of the gas surrounding the black hole,
   * in the frame of the black hole (internal units) */
  float velocity_gas[3];

  /*! The real angular momentum of the gas in the kernel */
  float angular_momentum_gas[3];

  /*! Gas angular momentum in the kernel from the previous step, used to
   * classify corotating gas in the density loop (not reset each step) */
  float angular_momentum_gas_prev[3];

  /*! Circular velocity of the gas around the black hole at the smoothing
   * radius (calculated as j_gas / h_BH, where j is specific ang. mom.) */
  float circular_velocity_gas[3];

  /*! Total mass of the gas neighbours. */
  float ngb_mass;

  /*! Gas neighbour mass within the torque-accretion radius, and that radius
   * (comoving; 0 if the whole kernel is used) */
  float torque_ngb_mass;
  float torque_radius;

  /*! Integer number of neighbours */
  int num_ngbs;

  /*! Number of star-forming gas neighbours that are eligible repositioning
   * targets (within the repositioning radius, not winds, in a galaxy at
   * least as massive). Fewer than reposition_min_sf_ngbs: any gas is used */
  int num_sf_repos_ngbs;

  /*! Number of seeds in this BH (i.e. itself + the merged ones) */
  int cumulative_number_seeds;

  /*! Total number of BH merger events (i.e. not including all progenies) */
  int number_of_mergers;

  /*! Total number of gas particles swallowed (including particles swallowed
   * by merged-in black holes) */
  int number_of_gas_swallows;

  /*! Total number of gas particles swallowed (excluding particles swallowed
   * by merged-in black holes) */
  int number_of_direct_gas_swallows;

  /*! Total number of times the black hole has been repositioned (excluding
   * repositionings of merged-in black holes) */
  int number_of_repositions;

  /*! Total number of times a black hole attempted repositioning (including
   * cases where it was aborted because the black hole was already at a
   * lower potential than all eligible neighbours) */
  int number_of_reposition_attempts;

  /*! Of these, the number that used a target in the rest of the kernel
   * (reposition_kernel_fallback) */
  int number_of_kernel_fallback_attempts;

  /* Velocity of most recent reposition jump */
  float last_repos_vel;

  /*! Gas dynamical-friction acceleration, in the comoving units of the
   * gravity kick (physical acceleration times a^2); zero when the BH uses
   * repositioning */
  float df_accel[3];

  /*! Maximal velocity change (internal units) the dynamical friction may
   * apply per half kick, so that it cannot reverse the BH-gas motion */
  float df_dv_max;

  /*! Kernel-smoothed density, sound speed and velocity (in the BH frame) of
   * the gas used for the dynamical friction (no decoupled or non-cooling
   * gas); comoving, internal units */
  float df_rho_gas;
  float df_sound_speed_gas;
  float df_velocity_gas[3];

  /*! Total number of time steps in which the black hole was active. */
  int number_of_time_steps;

  /*! Total (physical) angular momentum accumulated by swallowing particles */
  float swallowed_angular_momentum[3];

  /*! Total (physical) angular momentum accumulated from subgrid accretion */
  float accreted_angular_momentum[3];

  /*! Eddington fractions */
  float eddington_fraction;

  /*! Wind velocity kick */
  float v_kick;

  /*! Fraction of Mdot,inflow that should be accreted, the rest is a wind */
  float f_accretion;

  /*! Bulge mass of stars within the kernel (twice the counter-rotating mass) */
  float stellar_bulge_mass;

  /*! The mass of stars within the kernel */
  float stellar_mass;

  /*! Host halo virial temperature estimate (internal units), set once per
   * step in black_holes_prepare_feedback */
  float virial_temperature;

  /*! The radiative luminosity of the black hole */
  float radiative_luminosity;

  /*! Kinetic power of the launched jet this step (internal units) */
  float jet_power;

  /*! How much energy has been given away in this timestep? */
  float delta_energy_this_timestep;

  /*! Union for the last minor merger point in time */
  union {

    /*! Last time the BH had a a high Eddington fraction */
    float last_minor_merger_time;

    /*! Last scale factor the BH had a a high Eddington fraction */
    float last_minor_merger_scale_factor;
  };

  /*! Union for the last major merger point in time */
  union {

    /*! Last time the BH had a a high Eddington fraction */
    float last_major_merger_time;

    /*! Last scale factor the BH had a major merger */
    float last_major_merger_scale_factor;
  };

  struct {

    /*! Gravitational potential copied from the #gpart. */
    float potential;

    /*! Value of the minimum potential across all neighbours. */
    float min_potential;

    /*! Delta position to apply after the reposition procedure */
    double delta_x[3];

    /*! Minimum potential and delta position of the gas in the rest of the
     * kernel (beyond the repositioning radius), the fallback target with
     * reposition_kernel_fallback */
    float min_potential_far;
    double delta_x_far[3];

  } reposition;

  /*! Splitting structure */
  struct particle_splitting_data split_data;

  /*! Chemistry information (e.g. metal content at birth, swallowed metal
   * content, etc.) */
  struct chemistry_bpart_data chemistry_data;

  /*! Black holes merger information (e.g. merging ID) */
  struct black_holes_bpart_data merger_data;

  /*! Tracer structure */
  struct tracers_bpart_data tracers_data;

#ifdef SWIFT_DEBUG_CHECKS

  /* Time of the last drift */
  integertime_t ti_drift;

  /* Time of the last kick */
  integertime_t ti_kick;

#endif

#ifdef DEBUG_INTERACTIONS_BLACK_HOLES
  /*! Number of interactions in the density SELF and PAIR */
  int num_ngb_density;

  /*! List of interacting particles in the density SELF and PAIR */
  long long ids_ngbs_density[MAX_NUM_OF_NEIGHBOURS_BLACK_HOLES];

  /*! Number of interactions in the force SELF and PAIR */
  int num_ngb_force;

  /*! List of interacting particles in the force SELF and PAIR */
  long long ids_ngbs_force[MAX_NUM_OF_NEIGHBOURS_BLACK_HOLES];
#endif

#ifdef RT_KIARA
  /*! KIARA-RT: radiation energy (per photon group) of the gas particles the
   * black hole was seeded from or swallowed, and of the black holes it
   * merged with, still to be handed to the neighbouring gas
   * (black_holes_rt_take_radiation()) */
  float rt_carry[RT_NGROUPS];

  /*! KIARA-RT: the part of rt_carry handed to the gas in the feedback loop
   * of the current step (set in black_holes_reset_feedback()) */
  float rt_carry_out[RT_NGROUPS];

  /*! KIARA-RT: ionizing photon counters (rt_part_data.ion_photons_injected,
   * ion_photons_absorbed) of the gas taken in, less the radiation handed to
   * the black hole (which is injected into the gas again) */
  double rt_ion_photons_injected;
  double rt_ion_photons_absorbed;

  /*! KIARA-RT: cumulative energy emitted as AGN RT photons (after the
   * escape fraction; internal units) */
  double rt_agn_energy_emitted;

#ifdef SWIFT_KIARA_RT_DEBUG
  /*! DEBUG: photon energy budget (rt_part_data.debug_dE) of the gas taken
   * in, so that each column can be summed over gas, stars and black holes */
  float rt_debug_dE[6];
#endif
#endif

} SWIFT_STRUCT_ALIGN;

#endif /* SWIFT_OBSIDIAN_BLACK_HOLE_PART_H */
