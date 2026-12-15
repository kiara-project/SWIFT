/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2018 Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2021 Edo Altamura (edoardo.altamura@manchester.ac.uk)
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
#ifndef SWIFT_OBSIDIAN_BH_IACT_H
#define SWIFT_OBSIDIAN_BH_IACT_H

/* Local includes */
#include "black_holes_parameters.h"
#include "black_holes_properties.h"
#include "entropy_floor.h"
#include "equation_of_state.h"
#include "gravity.h"
#include "gravity_iact.h"
#include "hydro.h"
#include "random.h"
#include "space.h"
#include "timestep_sync_part.h"
#include "tracers.h"

/**
 * @brief Square of the (comoving) maximal repositioning distance of a BH.
 *
 * max_reposition_distance_ratio times the Plummer-equivalent baryon
 * softening (as in EAGLE), or, with reposition_radius_from_softening = 0,
 * times h_BH / (Plummer-equivalent factor) (the earlier Obsidian choice).
 */
__attribute__((always_inline)) INLINE static float
black_holes_max_reposition_distance2(const struct bpart *bi,
                                     const struct black_holes_props *bh_props,
                                     const struct gravity_props *grav_props) {
  const float l = bh_props->reposition_radius_from_softening
                      ? grav_props->epsilon_baryon_cur
                      : bi->h;
  const float d = kernel_gravity_softening_plummer_equivalent_inv *
                  bh_props->max_reposition_distance_ratio * l;
  return d * d;
}

/**
 * @brief Square of the (comoving) maximal BH-BH merging distance.
 *
 * merger_max_distance_ratio times the Plummer-equivalent baryon softening
 * (as in EAGLE), or, with merger_radius_from_softening = 0, times
 * h_BH / (Plummer-equivalent factor) of the swallowing BH (the earlier
 * Obsidian choice). Only BHs within the swallowing BH's kernel are tested.
 */
__attribute__((always_inline)) INLINE static float
black_holes_max_merging_distance2(const struct bpart *bi,
                                  const struct black_holes_props *bh_props,
                                  const struct gravity_props *grav_props) {
  const float l = bh_props->merger_radius_from_softening
                      ? grav_props->epsilon_baryon_cur
                      : bi->h;
  const float d = kernel_gravity_softening_plummer_equivalent_inv *
                  bh_props->max_merging_distance_ratio * l;
  return d * d;
}

// #define OBSIDIAN_DEBUG_CHECKS

/**
 * @brief Set direction of black hole feedback kick
 *
 * Along an axis (dir_flag 1, 2, 4), the kick points away from the BH: its
 * sign is that of (x_gas - x_BH) . axis, so the gas on either side of the
 * BH is kicked to its own side (bipolar within each step).
 *
 * @param bi Black hole particle.
 * @param pj Gas particle being kicked.
 * @param dx Comoving separation (x_BH - x_gas), periodically wrapped.
 * @param ti_current Current integer time value (for random numbers).
 * @param dir_flag Flag to choose direction: 0=random, 1=L_gas, 2=L_BH,
 * 3=outwards, 4=BH spin axis.
 * @param dir Direction of kick (returned).
 */
__attribute__((always_inline)) INLINE static float
black_hole_set_kick_direction(const struct bpart *bi, const struct part *pj,
                              const float dx[3],
                              const integertime_t ti_current,
                              const int dir_flag, float *dir) {

  float kick_dir = 1.f;
  int along_axis = 0;
  switch (dir_flag) {
    /* Isotropic: one random direction per BH per step (same for all
     * particles, for coherence); theta and phi use independent streams */
    case 0: {
      const double random_for_theta = random_unit_interval(
          bi->id, ti_current, random_number_isotropic_AGN_feedback_ray_theta);
      const double random_for_phi = random_unit_interval(
          bi->id, ti_current, random_number_isotropic_AGN_feedback_ray_phi);

      const float theta = acosf(2.f * random_for_theta - 1.f);
      const float phi = 2.f * M_PI * random_for_phi;

      dir[0] = sinf(theta) * cosf(phi);
      dir[1] = sinf(theta) * sinf(phi);
      dir[2] = cosf(theta);
      break;
    }

    /* Along the angular momentum vector of the gas */
    case 1:
      dir[0] = bi->angular_momentum_gas[0];
      dir[1] = bi->angular_momentum_gas[1];
      dir[2] = bi->angular_momentum_gas[2];
      along_axis = 1;
      break;

    /* Along the accreted angular momentum of the gas */
    case 2:
      dir[0] =
          bi->accreted_angular_momentum[0] + bi->swallowed_angular_momentum[0];
      dir[1] =
          bi->accreted_angular_momentum[1] + bi->swallowed_angular_momentum[1];
      dir[2] =
          bi->accreted_angular_momentum[2] + bi->swallowed_angular_momentum[2];
      along_axis = 1;
      break;

    /* Outwards from BH*/
    case 3:
      dir[0] = -dx[0];
      dir[1] = -dx[1];
      dir[2] = -dx[2];
      break;

    /* Along the BH spin axis (bipolar) */
    case 4:
      dir[0] = bi->jet_direction[0];
      dir[1] = bi->jet_direction[1];
      dir[2] = bi->jet_direction[2];
      along_axis = 1;
      break;

    default:
      error("dir_flag=%d but must be 0, 1, 2, 3 or 4", dir_flag);
      break;
  }

  /* Along an axis: kick away from the BH, to the side the gas is on. Gas
   * exactly in the mid-plane gets a random side. */
  if (along_axis) {
    const float side = -(dx[0] * dir[0] + dx[1] * dir[1] + dx[2] * dir[2]);
    if (side > 0.f)
      kick_dir = 1.f;
    else if (side < 0.f)
      kick_dir = -1.f;
    else
      kick_dir = (random_unit_interval_two_IDs(bi->id, pj->id, ti_current,
                                               random_number_BH_feedback) > 0.5)
                     ? 1.f
                     : -1.f;
  }

  return kick_dir;
}

/**
 * @brief Determine if a gas particle is eligible for
 * BH accretion and/or feedback.
 *
 * @param bi First particle (black hole).
 * @param pj Second particle (gas, not updated).
 * @param dv 3D velocity difference between gas and BH.
 * @param dx 3D position difference between gas and BH.
 */
__attribute__((always_inline)) INLINE static int black_hole_gas_is_eligible(
    const struct bpart *bi, const struct part *pj, const float dv[3],
    const float dx[3]) {

  /* Ignore wind/non-cooling particles */
  if (pj->decoupled || pj->feedback_data.cooling_shutoff_delay_time > 0.f)
    return 0;

  /* If there is no gas, skip */
  if (bi->ngb_mass <= 0.f) return 0;

  /* Collect information about galaxy that the particle belongs to */
  float galaxy_mstar = bi->galaxy_data.stellar_mass;

  /* A black hole should never accrete/feedback if it is not in a galaxy */
  if (galaxy_mstar <= 0.f) return 0;

  /* Black hole should only accrete gas within the same galaxy */
  if (galaxy_mstar != pj->galaxy_data.stellar_mass) return 0;

  /* Gas particle must be moving towards the BH
  const float dvdr = dv[0] * dx[0] + dv[1] * dx[1] + dv[2] * dx[2];
  if (dvdr > 0.f) return 0;*/

  /* Gas particle must be bound to BH to be swallowed. *** DOESN'T WORK ***
  const float u_kinetic = 0.5 * (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
  const float u_potential =
      bh_props->const_newton_G * (bi->ngb_mass + bi->mass) / r;
  if (u_kinetic > u_potential) return;*/

  /* Gas is eligible for accretion/feedback */
  return 1;
}

/**
 * @brief Is this gas particle a decoupled wind that gets its share of the
 * whole-kernel ADAF energy (ObsidianAGN:adaf_heat_decoupled_gas)?
 *
 * Decoupled winds are never eligible for accretion or feedback (see
 * black_hole_gas_is_eligible()); with this option, non-jet winds with
 * cooling on are heated and kicked by the ADAF energy like the other kernel
 * gas, but keep their decoupling. Winds are not in FoF galaxies, so only the
 * BH has to be in one.
 *
 * @param bi The black hole.
 * @param pj The gas particle.
 * @param bh_props The properties of the BH scheme.
 */
__attribute__((always_inline)) INLINE static int
black_hole_gas_is_adaf_decoupled_target(
    const struct bpart *bi, const struct part *pj,
    const struct black_holes_props *bh_props) {

  return bh_props->adaf_heat_decoupled_gas &&
         bh_props->adaf_wind_mass_loading == 0.f && pj->decoupled &&
         !pj->feedback_data.jet_decoupled &&
         pj->feedback_data.cooling_shutoff_delay_time <= 0.f &&
         bi->galaxy_data.stellar_mass > 0.f;
}

/**
 * @brief Feedback selection weight of a gas particle.
 *
 * With ObsidianAGN:feedback_weight_r0_softening > 0, the kernel weight times
 * r0^2 / (r^2 + r0^2), which puts the feedback on the gas nearest the BH and
 * only reaches further out when there is little eligible gas near it;
 * otherwise the kernel weight.
 *
 * @param wi The kernel weight W(r/h).
 * @param r2 Comoving square distance to the BH.
 * @param grav_props The properties of the gravity scheme.
 * @param bh_props The properties of the BH scheme.
 */
__attribute__((always_inline)) INLINE static float black_hole_feedback_weight(
    const float wi, const float r2, const struct gravity_props *grav_props,
    const struct black_holes_props *bh_props) {

  if (bh_props->feedback_weight_r0_softening <= 0.f) return wi;
  const float r0 = bh_props->feedback_weight_r0_softening *
                   grav_props->epsilon_baryon_cur /
                   kernel_gravity_softening_plummer_equivalent;
  const float r02 = r0 * r0;
  return wi * r02 / (r2 + r02);
}

/**
 * @brief Weight of a gas particle in the whole-kernel ADAF energy sharing.
 */
__attribute__((always_inline)) INLINE static float black_hole_adaf_weight(
    const float wi, const float r2, const struct gravity_props *grav_props,
    const struct black_holes_props *bh_props) {

  return bh_props->feedback_weight_adaf
             ? black_hole_feedback_weight(wi, r2, grav_props, bh_props)
             : wi;
}

/**
 * @brief Normalised selection weight (Bernoulli probability per unit mass)
 * of an eligible gas particle for jets, nibbling and wind kicks.
 */
__attribute__((always_inline)) INLINE static float
black_hole_selection_weight(const struct bpart *bi, const float wi,
                            const float r2,
                            const struct gravity_props *grav_props,
                            const struct black_holes_props *bh_props) {

  if (bh_props->feedback_weight_r0_softening > 0.f)
    return (bi->fb_sel_wt_sum > 0.f)
               ? black_hole_feedback_weight(wi, r2, grav_props, bh_props) /
                     bi->fb_sel_wt_sum
               : 0.f;
  return (bi->kernel_wt_sum > 0.f) ? wi / bi->kernel_wt_sum : 0.f;
}

/**
 * @brief Categorise gas temperature as hot/cold/neither for BH accretion.
 *
 * @param bi First particle (black hole).
 * @param pj Second particle (gas, not updated).
 * @param cosmo The cosmological model.
 * @param bh_props The properties of the BH scheme
 */
__attribute__((always_inline)) INLINE static int black_hole_gas_hot_or_cold(
    const struct bpart *bi, const struct part *pj,
    const struct cosmology *cosmo, const struct black_holes_props *bh_props) {
  /* Ignore wind/non-cooling particles */
  if (pj->decoupled || pj->feedback_data.cooling_shutoff_delay_time > 0.f)
    return 0;

  /* Ignore gas of another galaxy (a satellite's ISM passing through the
   * kernel), which can be neither swallowed nor receive the BH's feedback
   * (black_hole_gas_is_eligible()). Gas in no galaxy (most hot and diffuse
   * gas is not linked by the galaxy FoF) is still accreted. */
  if (pj->galaxy_data.stellar_mass > 0.f &&
      pj->galaxy_data.stellar_mass != bi->galaxy_data.stellar_mass)
    return 0;

  /* Neighbour internal energy */
  const float uj = hydro_get_drifted_comoving_internal_energy(pj);

  /* Determine if it is hot or cold gas surrounding the SMBH */
  int gas_state = 0;
  const float Tj =
      uj * cosmo->a_factor_internal_energy / bh_props->temp_to_u_factor;
  if (Tj > bh_props->environment_temperature_cut && pj->sf_data.SFR <= 0.f) {
    gas_state = 1;
  }
  /* Cold gas must be cool and SF'ing */
  if (Tj < bh_props->cold_gas_temperature_cut && pj->sf_data.SFR > 0.) {
    gas_state = -1;
  }

  return gas_state;
}

/**
 * @brief Density interaction between two particles (non-symmetric).
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param bi First particle (black hole).
 * @param pj Second particle (gas, not updated).
 * @param xpj The extended data of the second particle (not updated).
 * @param with_cosmology Are we doing a cosmological run?
 * @param cosmo The cosmological model.
 * @param grav_props The properties of the gravity scheme (softening, G, ...).
 * @param bh_props The properties of the BH scheme
 * @param ti_current Current integer time value (for random numbers).
 * @param time Current physical time in the simulation.
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_bh_gas_density(
    const float r2, const float dx[3], const float hi, const float hj,
    struct bpart *bi, const struct part *pj, const struct xpart *xpj,
    const int with_cosmology, const struct cosmology *cosmo,
    const struct gravity_props *grav_props,
    const struct black_holes_props *bh_props,
    const struct entropy_floor_properties *floor_props,
    const integertime_t ti_current, const double time) {

  /* Get the total gravitationally interacting mass within the kernel */
  const float mj = hydro_get_mass(pj);

  /* Compute total mass that contributes to the dynamical time */
  bi->ngb_mass += mj;
  bi->num_ngbs += 1;

  float wi, wi_dx;

  /* Compute the kernel function; note that r cannot be optimised
   * to r2 / sqrtf(r2) because of 1 / 0 behaviour. */
  const float r = sqrtf(r2);

  /* Only gas within the torque radius feeds the torque accretion */
  int in_torque_region = 1;
  if (bh_props->torque_accretion_max_radius_softening > 0.f) {
    const float r_torque = bh_props->torque_accretion_max_radius_softening *
                           grav_props->epsilon_baryon_cur /
                           kernel_gravity_softening_plummer_equivalent;
    bi->torque_radius = r_torque;
    in_torque_region = (r < r_torque);
  }
  if (in_torque_region) bi->torque_ngb_mass += mj;
  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;
  kernel_deval(ui, &wi, &wi_dx);

  /* Contribution to the BH gas density */
  bi->rho_gas += mj * wi;

  /* Compute contribution to the number of neighbours */
  bi->density.wcount += wi;
  bi->density.wcount_dh -= (hydro_dimension * wi + ui * wi_dx);

  /* Contribution to the smoothed sound speed */
  const float cj = hydro_get_comoving_soundspeed(pj);
  bi->sound_speed_gas += mj * wi * cj;

  /* Neighbour internal energy */
  const float uj = hydro_get_drifted_comoving_internal_energy(pj);

  /* Contribution to the smoothed internal energy */
  bi->internal_energy_gas += mj * uj * wi;

  /* weighting for feedback */
  bi->kernel_wt_sum += mj * wi;

  /* Potential at about the kernel edge (recouple_bound_kernel_winds) */
  bi->kernel_max_potential =
      max(bi->kernel_max_potential, pj->black_holes_data.potential);

  /* Gas eligible for feedback, as in black_hole_gas_is_eligible(), and
   * decoupled winds that get ADAF energy (diagnostics) */
  const int fb_eligible =
      !pj->decoupled && pj->feedback_data.cooling_shutoff_delay_time <= 0.f &&
      bi->galaxy_data.stellar_mass > 0.f &&
      bi->galaxy_data.stellar_mass == pj->galaxy_data.stellar_mass;
  if (fb_eligible || black_hole_gas_is_adaf_decoupled_target(bi, pj, bh_props)) {
    bi->fb_eligible_mass += mj;
    bi->fb_eligible_wt_sum +=
        mj * black_hole_adaf_weight(wi, r2, grav_props, bh_props);
  }
  if (fb_eligible)
    bi->fb_sel_wt_sum +=
        mj * black_hole_feedback_weight(wi, r2, grav_props, bh_props);

  /* Neighbour's (drifted) velocity in the frame of the black hole
   * (we don't include a Hubble term since we are interested in the
   * velocity contribution at the location of the black hole) */
  const float dv[3] = {pj->v[0] - bi->v[0], pj->v[1] - bi->v[1],
                       pj->v[2] - bi->v[2]};

  const float L_x = mj * (dx[1] * dv[2] - dx[2] * dv[1]);
  const float L_y = mj * (dx[2] * dv[0] - dx[0] * dv[2]);
  const float L_z = mj * (dx[0] * dv[1] - dx[1] * dv[0]);

  /* Count the star-forming gas that is an eligible repositioning target
   * (same static cuts as runner_iact_nonsym_bh_gas_repos) */
  if (!pj->decoupled && pj->feedback_data.cooling_shutoff_delay_time <= 0.f &&
      pj->sf_data.SFR > 0.f &&
      bi->galaxy_data.stellar_mass == pj->galaxy_data.stellar_mass &&
      r2 < black_holes_max_reposition_distance2(bi, bh_props, grav_props))
    bi->num_sf_repos_ngbs++;

  /* Gas for the dynamical friction: as for repositioning, no decoupled
   * winds or jets and no gas with cooling shut off (an outflow must not
   * drag the BH along with it) */
  if (bh_props->dynamical_friction_model && !pj->decoupled &&
      pj->feedback_data.cooling_shutoff_delay_time <= 0.f) {
    bi->df_rho_gas += mj * wi;
    bi->df_sound_speed_gas += mj * wi * cj;
    bi->df_velocity_gas[0] += mj * wi * dv[0];
    bi->df_velocity_gas[1] += mj * wi * dv[1];
    bi->df_velocity_gas[2] += mj * wi * dv[2];
  }

  /* Classify gas as hot or cold for accretion */
  const int gas_temperature_state =
      black_hole_gas_hot_or_cold(bi, pj, cosmo, bh_props);

  if (gas_temperature_state == 1) {
    bi->hot_gas_mass += mj;
    bi->hot_gas_internal_energy += mj * uj; /* Not kernel weighted */
  } else if (gas_temperature_state == -1 && in_torque_region) {
#if COOLING_GRACKLE_MODE >= 2
    /* With subgrid ISM model, only allow cold dense component to be accreted */
    // bi->cold_gas_mass += mj * pj->cooling_data.subgrid_fcold *
    // pj->sf_data.H2_fraction;
    const float m_cold =
        mj * pj->cooling_data.subgrid_fcold * pj->sf_data.dense_gas_fraction;
#else
    const float m_cold = mj;
#endif
    bi->cold_gas_mass += m_cold;

    /* Cold gas corotating with the kernel gas angular momentum. The total is
     * not known until this loop completes, so use the previous step's vector
     * (the gas L accumulated below is -L_x etc.). With no previous vector
     * (new BH), treat all cold gas as corotating. */
    const float *L_prev = bi->angular_momentum_gas_prev;
    const int have_L_prev =
        (L_prev[0] != 0.f || L_prev[1] != 0.f || L_prev[2] != 0.f);
    const float proj = -(L_x * L_prev[0] + L_y * L_prev[1] + L_z * L_prev[2]);
    const int corotating = (!have_L_prev || proj > 0.f);
    if (corotating) bi->corot_gas_mass += m_cold;

    /* Angular momentum of the accreting gas about the BH, which sets the
     * disk direction for the spin evolution (the gas L is -L_x etc.). Use
     * the same cold component as the torque accretion: corotating cold gas
     * for method 0, all cold gas for methods 1 (whose disk mass is corotating
     * minus counter-rotating) and 3. Method 2 uses all gas (below). */
    const int method = bh_props->torque_accretion_method;
    if (method == 1 || method == 3 || (method == 0 && corotating)) {
      const float f_cold = m_cold / mj;
      bi->angular_momentum_accreting_gas[0] -= f_cold * L_x;
      bi->angular_momentum_accreting_gas[1] -= f_cold * L_y;
      bi->angular_momentum_accreting_gas[2] -= f_cold * L_z;
    }

    bi->gas_SFR += max(pj->sf_data.SFR, 0.);
    // if (bi->id == 19280572) message("BH_SFR z=%g bid=%lld pid=%lld mj=%g
    // psfr=%g nH=%g nsub=%g T=%g Tsub=%g Mc=%g Mn=%g fc=%g", cosmo->z, bi->id,
    // pj->id, mj * bh_props->mass_to_solar_mass, pj->sf_data.SFR *
    // bh_props->mass_to_solar_mass / bh_props->time_to_yr, pj->rho *
    // bh_props->conv_factor_density_to_cgs / 1.673e-24 * pow(cosmo->a, -3.),
    // cooling_get_subgrid_density(pj, xpj) *
    // bh_props->conv_factor_density_to_cgs / 1.673e-24, pj->u *
    // cosmo->a_factor_internal_energy / (bh_props->T_K_to_int *
    // bh_props->temp_to_u_factor), pj->cooling_data.subgrid_temp,
    // bi->cold_gas_mass * bh_props->mass_to_solar_mass, bi->ngb_mass *
    // bh_props->mass_to_solar_mass, pj->cooling_data.subgrid_fcold);
  }

  /* Gas angular momentum in kernel */
  bi->angular_momentum_gas[0] -= L_x;
  bi->angular_momentum_gas[1] -= L_y;
  bi->angular_momentum_gas[2] -= L_z;

  /* With the Simba-like torque accretion all gas sets the spin's disk */
  if (bh_props->torque_accretion_method == 2) {
    bi->angular_momentum_accreting_gas[0] -= L_x;
    bi->angular_momentum_accreting_gas[1] -= L_y;
    bi->angular_momentum_accreting_gas[2] -= L_z;
  }

  /* Contribution to the velocity (gas w.r.t. black hole) */
  bi->velocity_gas[0] += mj * dv[0];
  bi->velocity_gas[1] += mj * dv[1];
  bi->velocity_gas[2] += mj * dv[2];

  /* Contribution to the specific angular momentum of gas, which is later
   * converted to the circular velocity */
  bi->circular_velocity_gas[0] -= L_x;
  bi->circular_velocity_gas[1] -= L_y;
  bi->circular_velocity_gas[2] -= L_z;

#ifdef DEBUG_INTERACTIONS_BH
  /* Update ngb counters */
  if (si->num_ngb_density < MAX_NUM_OF_NEIGHBOURS_BH)
    bi->ids_ngbs_density[si->num_ngb_density] = pj->id;

  /* Update ngb counters */
  ++si->num_ngb_density;
#endif
}

/**
 * @brief Repositioning interaction between two particles (non-symmetric).
 *
 * Function used to identify the gas particle that this BH may move towards.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param bi First particle (black hole).
 * @param pj Second particle (gas)
 * @param xpj The extended data of the second particle.
 * @param with_cosmology Are we doing a cosmological run?
 * @param cosmo The cosmological model.
 * @param grav_props The properties of the gravity scheme (softening, G, ...).
 * @param bh_props The properties of the BH scheme
 * @param ti_current Current integer time value (for random numbers).
 * @param time Current physical time in the simulation.
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_bh_gas_repos(
    const float r2, const float dx[3], const float hi, const float hj,
    struct bpart *bi, const struct part *pj, const struct xpart *xpj,
    const int with_cosmology, const struct cosmology *cosmo,
    const struct gravity_props *grav_props,
    const struct black_holes_props *bh_props,
    const struct entropy_floor_properties *floor_props,
    const integertime_t ti_current, const double time) {

  /* Ignore decoupled wind and non-cooling particles for repositioning BH */
  if (pj->decoupled || pj->feedback_data.cooling_shutoff_delay_time > 0.f)
    return;

  /* Only reposition onto currently star-forming gas (SFR > 0; SFR < 0 marks
   * gas that formed stars in the past and may now be hot), unless there is
   * too little of it, in which case any gas is a target */
  if (pj->sf_data.SFR <= 0.f &&
      bi->num_sf_repos_ngbs >= bh_props->reposition_min_sf_ngbs)
    return;

  /* Only reposition BH onto gas in its own galaxy (not onto a more massive
   * neighbour: that is what BH mergers are for) */
  if (bi->galaxy_data.stellar_mass != pj->galaxy_data.stellar_mass) return;

  float wi;

  /* Compute the kernel function; note that r cannot be optimised
   * to r2 / sqrtf(r2) because of 1 / 0 behaviour. */
  const float r = sqrtf(r2);
  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;
  kernel_eval(ui, &wi);

  /* (Square of) Max repositioning distance allowed */
  const float max_dist_repos2 =
      black_holes_max_reposition_distance2(bi, bh_props, grav_props);

  /* Is this gas neighbour close enough that we can consider its potential
     for repositioning? With reposition_kernel_fallback, the rest of the
     kernel gives a fallback target, used only if there is none this close */
  const int near = (r2 < max_dist_repos2);
  if (near || bh_props->reposition_kernel_fallback) {

    /* Flag to check whether neighbour is slow enough to be considered
     * as repositioning target. Always true if velocity cut is switched off. */
    int neighbour_is_slow_enough = 1;
    if (bh_props->with_reposition_velocity_threshold) {

      /* Compute relative peculiar velocity between the two BHs
       * Recall that in SWIFT v is (v_pec * a) */
      const float delta_v[3] = {bi->v[0] - pj->v[0], bi->v[1] - pj->v[1],
                                bi->v[2] - pj->v[2]};
      const float v2 = delta_v[0] * delta_v[0] + delta_v[1] * delta_v[1] +
                       delta_v[2] * delta_v[2];
      const float v2_pec = v2 * cosmo->a2_inv;

      /* Compute the maximum allowed velocity */
      float v2_max = bh_props->max_reposition_velocity_ratio *
                     bh_props->max_reposition_velocity_ratio *
                     bi->sound_speed_gas * bi->sound_speed_gas *
                     cosmo->a_factor_sound_speed * cosmo->a_factor_sound_speed;

      /* If desired, limit the value of the threshold (v2_max) to be no
       * smaller than a user-defined value */
      if (bh_props->min_reposition_velocity_threshold > 0) {
        const float v2_min_thresh =
            bh_props->min_reposition_velocity_threshold *
            bh_props->min_reposition_velocity_threshold;
        v2_max = max(v2_max, v2_min_thresh);
      }

      /* Is the neighbour too fast to jump to? */
      if (v2_pec >= v2_max) neighbour_is_slow_enough = 0;
    }

    if (neighbour_is_slow_enough) {
      float potential = pj->black_holes_data.potential;

      if (bh_props->correct_bh_potential_for_repositioning) {

        /* Let's not include the contribution of the BH
         * itself to the potential of the gas particle */

        /* Note: This assumes the BH and gas have the same
         * softening, which is currently true */
        const float eps = gravity_get_softening(bi->gpart, grav_props);
        const float eps2 = eps * eps;
        const float eps_inv = 1.f / eps;
        const float eps_inv3 = eps_inv * eps_inv * eps_inv;
        const float BH_mass = bi->mass;

        /* Compute the Newtonian or truncated potential the BH
         * exherts onto the gas particle */
        float dummy, pot_ij;
        runner_iact_grav_pp_full(r2, eps2, eps_inv, eps_inv3, BH_mass, &dummy,
                                 &pot_ij);

        /* Deduct the BH contribution */
        potential -= pot_ij * grav_props->G_Newton;
      }

      /* Is the potential lower? */
      if (near && potential < bi->reposition.min_potential) {

        /* Store this as our new best */
        bi->reposition.min_potential = potential;
        bi->reposition.delta_x[0] = -dx[0];
        bi->reposition.delta_x[1] = -dx[1];
        bi->reposition.delta_x[2] = -dx[2];
      } else if (!near && potential < bi->reposition.min_potential_far) {

        /* Best fallback target in the rest of the kernel */
        bi->reposition.min_potential_far = potential;
        bi->reposition.delta_x_far[0] = -dx[0];
        bi->reposition.delta_x_far[1] = -dx[1];
        bi->reposition.delta_x_far[2] = -dx[2];
      }
    }
  }
}

/**
 * @brief Energy of the jet heating of a jet particle (physical internal
 * units), as in runner_iact_nonsym_bh_gas_feedback().
 *
 * @param bi The black hole.
 * @param u_init Physical internal energy of the gas before the heating.
 * @param mj Mass of the gas particle.
 * @param jet_ramp Ramp-up of the jet energy above the ADAF mass limit.
 * @param bh_props The properties of the BH scheme.
 */
__attribute__((always_inline)) INLINE static double
black_holes_jet_heating_energy(const struct bpart *bi, const double u_init,
                               const double mj, const float jet_ramp,
                               const struct black_holes_props *bh_props) {
  double T_jet = bh_props->jet_temperature;
  if (T_jet < 0.) T_jet = fabs(T_jet) * bi->virial_temperature;
  const double u_jet = T_jet * bh_props->temp_to_u_factor;
  return (u_jet > u_init) ? jet_ramp * (u_jet - u_init) * mj : 0.;
}

/**
 * @brief Split of the ADAF energy of a jet particle with
 * adaf_energy_to_jet_particles: it first pays for the jet heating, then adds
 * to the jet kick in energy up to the ADAF kick speed cap, then heats the
 * particle up to the ADAF temperature cap; the rest is lost. With
 * adaf_energy_to_jet_particles 2 all of the rest adds to the jet kick, with
 * no speed cap, so nothing is lost.
 *
 * @param bi The black hole.
 * @param E ADAF energy of this particle.
 * @param mj Mass of the gas particle.
 * @param u_jet Physical internal energy after the jet heating.
 * @param dE_jet Energy of the jet heating.
 * @param bh_props The properties of the BH scheme.
 * @param E_paid (return) Part of the jet heating paid by the ADAF energy.
 * @param v_add (return) Speed added to the jet kick in energy.
 * @param E_heat (return) Extra heating above the jet heating.
 * @param E_lost (return) Energy lost at the temperature cap.
 */
__attribute__((always_inline)) INLINE static void
black_holes_adaf_energy_on_jet_particle(
    const struct bpart *bi, const double E, const double mj,
    const double u_jet, const double dE_jet,
    const struct black_holes_props *bh_props, double *E_paid, double *v_add,
    double *E_heat, double *E_lost) {

  *E_paid = fmin(E, dE_jet);
  const double E_rest = E - *E_paid;
  double v = sqrt(2. * E_rest / mj);
  if (bh_props->adaf_wind_speed != 0.f &&
      bh_props->adaf_energy_to_jet_particles != 2)
    v = fmin(v, fabs(bh_props->adaf_wind_speed));
  *v_add = v;
  const double E_left = fmax(E_rest - 0.5 * mj * v * v, 0.);

  const double T_max =
      (bh_props->adaf_maximum_temperature > 0.f)
          ? bh_props->adaf_maximum_temperature
          : fabs(bh_props->adaf_maximum_temperature) * bi->virial_temperature;
  const double u_max = T_max * bh_props->temp_to_u_factor;
  const double u_new = fmin(u_jet + E_left / mj, u_max);
  *E_heat = (u_new > u_jet) ? (u_new - u_jet) * mj : 0.;
  *E_lost = E_left - *E_heat;
}

/**
 * @brief Will the jet selection of the swallow loop mark this particle as a
 * jet particle of this BH (and is it treated as one in the feedback loop)?
 * Same random draw as in runner_iact_nonsym_bh_gas_swallow().
 *
 * @param bi The black hole.
 * @param pj The gas particle.
 * @param kernel_wt Its normalised jet selection weight
 * (black_hole_selection_weight()).
 * @param cosmo The cosmological model.
 * @param bh_props The properties of the BH scheme.
 * @param ti_current Current integer time value (for random numbers).
 */
__attribute__((always_inline)) INLINE static int black_holes_swallow_will_jet(
    const struct bpart *bi, const struct part *pj, const float kernel_wt,
    const struct cosmology *cosmo, const struct black_holes_props *bh_props,
    const integertime_t ti_current) {

  if (bi->jet_mass_reservoir < bh_props->jet_minimum_reservoir_mass ||
      bi->ngb_mass < bh_props->jet_minimum_reservoir_mass ||
      pj->black_holes_data.jet_id >= bi->id ||
      black_hole_compute_jet_energy_ramp(bi, cosmo, bh_props) <= 0.f)
    return 0;
  const float rand_jet = random_unit_interval_two_IDs(
      bi->id, pj->id, ti_current, random_number_BH_kick);
  return (rand_jet < bi->jet_mass_reservoir * kernel_wt);
}

/**
 * @brief Feedback energy accounting of a jet particle (diagnostics only, no
 * effect on the gas). Called from the swallow loop when the particle is
 * marked as a jet particle; with adaf_energy_to_jet_particles it also
 * accounts the particle's ADAF energy (previous step's, as in
 * black_holes_account_adaf_feedback()).
 *
 * @param bi The black hole.
 * @param pj The gas particle.
 * @param mj The mass of the gas particle after nibbling.
 * @param w_adaf The ADAF weight (black_hole_adaf_weight()).
 * @param cosmo The cosmological model.
 * @param bh_props The properties of the BH scheme.
 */
__attribute__((always_inline)) INLINE static void
black_holes_account_jet_feedback(struct bpart *bi, const struct part *pj,
                                 const float mj, const float w_adaf,
                                 const struct cosmology *cosmo,
                                 const struct black_holes_props *bh_props) {

  const float jet_ramp =
      black_hole_compute_jet_energy_ramp(bi, cosmo, bh_props);
  if (jet_ramp <= 0.f) return;
  const double v_jet =
      black_hole_compute_jet_velocity(bi, cosmo, bh_props) * sqrt(jet_ramp);

  /* Drifted energy: the swallow loop also sees foreign gas, which has no
   * xpart */
  const double u_init = hydro_get_drifted_physical_internal_energy(pj, cosmo);
  const double dE_jet =
      black_holes_jet_heating_energy(bi, u_init, mj, jet_ramp, bh_props);

  double E_paid = 0.;
  if (bh_props->adaf_energy_to_jet_particles &&
      bh_props->adaf_wind_mass_loading == 0.f &&
      bi->state == BH_states_adaf && bi->fb_adaf_E_step > 0. &&
      bi->fb_eligible_wt_sum > 0.f) {
    const double E = bi->fb_adaf_E_step * mj * w_adaf / bi->fb_eligible_wt_sum;
    double v_add, E_heat, E_lost;
    black_holes_adaf_energy_on_jet_particle(bi, E, mj, u_init + dE_jet, dE_jet,
                                            bh_props, &E_paid, &v_add, &E_heat,
                                            &E_lost);
    bi->fb_adaf_E_kick += 0.5 * mj * v_add * v_add;
    bi->fb_adaf_E_heat += E_paid + E_heat;
    bi->fb_adaf_E_lost_Tcap += E_lost;
    if (v_add > 0.) bi->fb_adaf_M_kick += mj;
  }

  bi->fb_jet_E_kick += 0.5 * mj * v_jet * v_jet;
  bi->fb_jet_E_heat += dE_jet - E_paid;
  bi->fb_jet_M_kick += mj;
}

/**
 * @brief Feedback energy accounting of the whole-kernel ADAF mode
 * (diagnostics only, no effect on the gas).
 *
 * Splits this particle's share of the ADAF energy into kick, heat and the
 * parts discarded above the kick speed cap and the heating temperature cap,
 * with the rules of runner_iact_nonsym_bh_gas_feedback(). Called from the
 * swallow loop, where the BH can be updated. The swallow loop sees this
 * step's gas but runs before this step's ADAF energy is computed, so the
 * previous step's energy is used; the share is normalised with the eligible
 * gas of the density loop. Jet particles are accounted in
 * black_holes_account_jet_feedback().
 *
 * @param bi The black hole.
 * @param pj The gas particle.
 * @param mj The mass of the gas particle after nibbling.
 * @param wi The ADAF weight (black_hole_adaf_weight()).
 * @param cosmo The cosmological model.
 * @param bh_props The properties of the BH scheme.
 * @param floor_props The properties of the entropy floor.
 * @param ti_current Current integer time value (for random numbers).
 * @param can_be_jet Can the particle be drawn for a jet?
 * @param kernel_wt Its normalised jet selection weight
 * (black_hole_selection_weight()).
 */
__attribute__((always_inline)) INLINE static void
black_holes_account_adaf_feedback(
    struct bpart *bi, const struct part *pj, const float mj, const float wi,
    const struct cosmology *cosmo,
    const struct black_holes_props *bh_props,
    const struct entropy_floor_properties *floor_props,
    const integertime_t ti_current, const int can_be_jet,
    const float kernel_wt) {

  if (bi->fb_eligible_wt_sum <= 0.f || bi->fb_adaf_E_step <= 0.) return;

  /* Jet particles: see black_holes_account_jet_feedback() */
  if (can_be_jet && black_holes_swallow_will_jet(bi, pj, kernel_wt, cosmo,
                                                 bh_props, ti_current))
    return;

  const double E = bi->fb_adaf_E_step * mj * wi / bi->fb_eligible_wt_sum;
  if (E <= 0.) return;

  /* Drifted energy: the swallow loop also sees foreign gas, which has no
   * xpart */
  const double u_init = hydro_get_drifted_physical_internal_energy(pj, cosmo);

#if COOLING_GRACKLE_MODE >= 2
  const int is_ism = (pj->cooling_data.subgrid_temp > 0.f);
#else
  const double n_H_cgs =
      hydro_get_physical_density(pj, cosmo) * bh_props->rho_to_n_cgs;
  const double T_gas_cgs =
      u_init / (bh_props->temp_to_u_factor * bh_props->T_K_to_int);
  const double T_EoS_cgs =
      entropy_floor_temperature(pj, cosmo, floor_props) / bh_props->T_K_to_int;
  const int is_ism =
      (n_H_cgs > bh_props->adaf_heating_n_H_threshold_cgs &&
       (T_gas_cgs < bh_props->adaf_heating_T_threshold_cgs ||
        T_gas_cgs < T_EoS_cgs * bh_props->fixed_T_above_EoS_factor)) ||
      pj->sf_data.SFR > 0.f;
#endif

  /* adaf_heat_first: heat up to the temperature cap, then kick with the rest
   * (see runner_iact_nonsym_bh_gas_feedback()) */
  if (bh_props->adaf_heat_first) {
    const double T_max =
        (bh_props->adaf_maximum_temperature > 0.f)
            ? bh_props->adaf_maximum_temperature
            : fabs(bh_props->adaf_maximum_temperature) * bi->virial_temperature;
    const double u_max = T_max * bh_props->temp_to_u_factor;
    const double E_h = fmin(E, fmax((u_max - u_init) * mj, 0.));
    bi->fb_adaf_E_heat += E_h;
    if (E_h > 0.) bi->fb_adaf_M_heat += mj;
    const double E_rest = E - E_h;
    if (E_rest <= 0.) return;
    const float rand_adaf_kick = random_unit_interval_two_IDs(
        bi->id, pj->id, ti_current, random_number_BH_feedback);
    if ((bh_props->adaf_kick_all_gas || is_ism) &&
        bh_props->adaf_kick_factor > rand_adaf_kick) {
      const double v_kick =
          fmin(sqrt(2. * E_rest / mj), fabs(bh_props->adaf_wind_speed));
      const float v_min = bh_props->adaf_wind_min_speed;
      if (v_min > 0.f && v_kick < v_min) {
        bi->fb_adaf_E_kick += E_rest;
        bi->fb_adaf_M_kick += mj * (v_kick * v_kick) / (v_min * v_min);
      } else {
        const double E_kick = 0.5 * mj * v_kick * v_kick;
        bi->fb_adaf_E_kick += E_kick;
        bi->fb_adaf_M_kick += mj;
        bi->fb_adaf_E_lost_vcap += E_rest - E_kick;
      }
    } else {
      /* Not kicked: what the cap left is not used */
      bi->fb_adaf_E_lost_Tcap += E_rest;
    }
    return;
  }

  double E_heat = E;
  if (bh_props->adaf_kick_all_gas || is_ism) {
    const float rand_adaf_kick = random_unit_interval_two_IDs(
        bi->id, pj->id, ti_current, random_number_BH_feedback);
    if (bh_props->adaf_kick_factor > rand_adaf_kick) {
      double v_kick = bi->v_kick;
      if (bh_props->adaf_wind_speed < 0.f)
        v_kick = fmin(sqrt(2. * E / mj), fabs(bh_props->adaf_wind_speed));
      const float v_min = bh_props->adaf_wind_min_speed;
      if (v_min > 0.f && bh_props->adaf_wind_speed < 0.f && v_kick < v_min) {
        /* Stochastic kick at v_min: on average all of E, as a kick */
        bi->fb_adaf_E_kick += E;
        bi->fb_adaf_M_kick += mj * (v_kick * v_kick) / (v_min * v_min);
        E_heat = 0.;
      } else {
        const double E_kick = 0.5 * mj * v_kick * v_kick;
        bi->fb_adaf_E_kick += E_kick;
        bi->fb_adaf_M_kick += mj;
        const double E_rest = fmax(E - E_kick, 0.);
        if (bh_props->adaf_kick_all_gas) {
          E_heat = E_rest;
        } else {
          bi->fb_adaf_E_lost_vcap += E_rest;
          E_heat = 0.;
        }
      }
    }
    /* Gas not drawn for a kick is heated with all of E */
  }

  if (E_heat > 0.) {
    const double T_max =
        (bh_props->adaf_maximum_temperature > 0.f)
            ? bh_props->adaf_maximum_temperature
            : fabs(bh_props->adaf_maximum_temperature) * bi->virial_temperature;
    const double u_max = T_max * bh_props->temp_to_u_factor;
    const double u_new = fmin(u_init + E_heat / mj, u_max);
    const double E_used = (u_new > u_init) ? (u_new - u_init) * mj : 0.;
    bi->fb_adaf_E_heat += E_used;
    bi->fb_adaf_E_lost_Tcap += E_heat - E_used;
    if (E_used > 0.) bi->fb_adaf_M_heat += mj;
  }
}

/**
 * @brief Swallowing interaction between two particles (non-symmetric).
 *
 * Function used to flag the gas particles that will be swallowed
 * by the black hole particle.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param bi First particle (black hole).
 * @param pj Second particle (gas)
 * @param xpj The extended data of the second particle.
 * @param with_cosmology Are we doing a cosmological run?
 * @param cosmo The cosmological model.
 * @param grav_props The properties of the gravity scheme (softening, G, ...).
 * @param bh_props The properties of the BH scheme
 * @param ti_current Current integer time value (for random numbers).
 * @param time Current physical time in the simulation.
 */
/**
 * @brief Energy a gas particle can take up from the whole-kernel ADAF mode
 * this step, with the feedback loop's caps: a kick up to the ADAF speed cap
 * plus heating up to the ADAF temperature cap (heating only if it is not
 * drawn for a kick; only the kick for ISM gas without adaf_kick_all_gas).
 * A jet particle first pays its jet heating (adaf_energy_to_jet_particles 1)
 * and is then already at the jet temperature. Used by
 * adaf_energy_reservoir to keep what the gas cannot take up.
 *
 * @param bi The black hole.
 * @param pj The gas particle.
 * @param mj The mass of the gas particle after nibbling.
 * @param cosmo The cosmological model.
 * @param bh_props The properties of the BH scheme.
 * @param floor_props The properties of the entropy floor.
 * @param ti_current Current integer time value (for random numbers).
 * @param can_be_jet Can the particle be drawn for a jet?
 * @param kernel_wt Its normalised jet selection weight.
 */
__attribute__((always_inline)) INLINE static double
black_holes_adaf_capacity(const struct bpart *bi, const struct part *pj,
                          const float mj, const struct cosmology *cosmo,
                          const struct black_holes_props *bh_props,
                          const struct entropy_floor_properties *floor_props,
                          const integertime_t ti_current, const int can_be_jet,
                          const float kernel_wt) {

  /* Drifted energy: the swallow loop also sees foreign gas */
  const double u_init = hydro_get_drifted_physical_internal_energy(pj, cosmo);
  const double T_max =
      (bh_props->adaf_maximum_temperature > 0.f)
          ? bh_props->adaf_maximum_temperature
          : fabs(bh_props->adaf_maximum_temperature) * bi->virial_temperature;
  const double u_max = T_max * bh_props->temp_to_u_factor;
  const double v_cap = (bh_props->adaf_wind_speed < 0.f)
                           ? fabs(bh_props->adaf_wind_speed)
                           : bi->v_kick;
  const double E_kick_max = 0.5 * mj * v_cap * v_cap;

  /* Jet particles: see black_holes_adaf_energy_on_jet_particle(). Below the
   * ADAF mass limit (no jet energy) they are treated as other gas. */
  const float jet_ramp = black_hole_compute_jet_energy_ramp(bi, cosmo, bh_props);
  if (can_be_jet && jet_ramp > 0.f &&
      black_holes_swallow_will_jet(bi, pj, kernel_wt, cosmo, bh_props,
                                   ti_current)) {
    if (!bh_props->adaf_energy_to_jet_particles) return 0.;
    const double dE_jet =
        black_holes_jet_heating_energy(bi, u_init, mj, jet_ramp, bh_props);
    const double u_jet = u_init + dE_jet / mj;
    return dE_jet + E_kick_max + fmax((u_max - u_jet) * mj, 0.);
  }

  const double E_heat_max = fmax((u_max - u_init) * mj, 0.);

#if COOLING_GRACKLE_MODE >= 2
  const int is_ism = (pj->cooling_data.subgrid_temp > 0.f);
#else
  const double n_H_cgs =
      hydro_get_physical_density(pj, cosmo) * bh_props->rho_to_n_cgs;
  const double T_gas_cgs =
      u_init / (bh_props->temp_to_u_factor * bh_props->T_K_to_int);
  const double T_EoS_cgs =
      entropy_floor_temperature(pj, cosmo, floor_props) / bh_props->T_K_to_int;
  const int is_ism =
      (n_H_cgs > bh_props->adaf_heating_n_H_threshold_cgs &&
       (T_gas_cgs < bh_props->adaf_heating_T_threshold_cgs ||
        T_gas_cgs < T_EoS_cgs * bh_props->fixed_T_above_EoS_factor)) ||
      pj->sf_data.SFR > 0.f;
#endif

  /* Not kickable: heating only */
  if (!(bh_props->adaf_kick_all_gas || is_ism)) return E_heat_max;
  const float rand_adaf_kick = random_unit_interval_two_IDs(
      bi->id, pj->id, ti_current, random_number_BH_feedback);
  if (!(bh_props->adaf_kick_factor > rand_adaf_kick)) return E_heat_max;

  /* Kicked: the excess above the kick cap heats only with adaf_kick_all_gas
   * (or with adaf_heat_first, which heats first) */
  if (bh_props->adaf_kick_all_gas || bh_props->adaf_heat_first)
    return E_kick_max + E_heat_max;
  return E_kick_max;
}

__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_bh_gas_swallow(
    const float r2, const float dx[3], const float hi, const float hj,
    struct bpart *bi, struct part *pj, struct xpart *xpj,
    const int with_cosmology, const struct cosmology *cosmo,
    const struct gravity_props *grav_props,
    const struct black_holes_props *bh_props,
    const struct entropy_floor_properties *floor_props,
    const integertime_t ti_current, const double time) {

  const float dv[3] = {bi->v[0] - pj->v[0], bi->v[1] - pj->v[1],
                       bi->v[2] - pj->v[2]};

  if (black_hole_gas_is_eligible(bi, pj, dv, dx) == 0) {

    /* A decoupled wind is not swallowed or made a jet, but may get its
     * share of the whole-kernel ADAF energy */
    if (bi->state == BH_states_adaf &&
        black_hole_gas_is_adaf_decoupled_target(bi, pj, bh_props)) {
      float wi;
      kernel_eval(sqrtf(r2) / hi, &wi);
      const float w_adaf = black_hole_adaf_weight(wi, r2, grav_props, bh_props);
      const float mj = hydro_get_mass(pj);
      const float adaf_wt = mj * w_adaf;
      bi->adaf_wt_sum += adaf_wt;
      bi->adaf_energy_used_this_step += bi->adaf_energy_to_dump * adaf_wt;
      if (bh_props->adaf_energy_reservoir && adaf_wt > 0.f)
        bi->adaf_capacity += black_holes_adaf_capacity(
            bi, pj, mj, cosmo, bh_props, floor_props, ti_current,
            /*can_be_jet=*/0, /*kernel_wt=*/0.f);
      black_holes_account_adaf_feedback(bi, pj, mj, w_adaf, cosmo, bh_props,
                                        floor_props, ti_current,
                                        /*can_be_jet=*/0, /*kernel_wt=*/0.f);
    }
    return;
  }

  /* Compute the kernel function */
  const float r = sqrtf(r2);
  float wi;
  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;
  kernel_eval(ui, &wi);

  /* Corotating cold gas mass is now summed in the density loop */
  const float mj = hydro_get_mass(pj);

  /* Probability to swallow this particle */
  float prob = -1.f;
  float f_accretion = bi->f_accretion;

  /* Note: no early return without accretion. The ADAF weights and the jet
   * selection below need every eligible particle; returning here when
   * f_accretion = 0 (no inflow this step, the BH accreting from its subgrid
   * disk) gave the ADAF energy to no particle and delayed the jet. */
  const float pj_mass_orig = mj;
  const float nibbled_mass = f_accretion * pj_mass_orig;

  /* Normalize the weights (feedback_weight_r0_softening: over the eligible
   * gas, with the r0^2/(r^2+r0^2) factor) */
  const float kernel_wt =
      black_hole_selection_weight(bi, wi, r2, grav_props, bh_props);
  const float w_adaf = black_hole_adaf_weight(wi, r2, grav_props, bh_props);

  /* Radiation was already accounted for in bi->subgrid_mass
   * so if is is bigger than bi->mass we can simply
   * flag particles to eat and satisfy the mass constraint.
   *
   * If bi->subgrid_mass < bi->mass then there is a problem,
   * but we use the full accretion rate to select particles
   * and then don't actually take anything away from them.
   * The bi->mass variable is decreased previously to account
   * for the radiative losses.
   */
  const float mass_deficit = bi->subgrid_mass - bi->mass_at_start_of_step;

  /* Is there accretion to do (nibbling), or else unresolved mass to kick? */
  const int nibble = (f_accretion > 0.f && mass_deficit > 0.f);
  if (nibble) {
    /* Just enough to satisfy M_dot,inflow; don't nibble from particles that
     * are too small already */
    if (mj >= bh_props->min_gas_mass_for_nibbling)
      prob = (mass_deficit / f_accretion) * kernel_wt;
  } else {
    /* Do not grow the physical mass, only kick */
    f_accretion = 0.f;

    /* Check the accretion reservoir and if it has passed the limit */
    if (bi->unresolved_mass_reservoir > 0.f) {
      prob = bi->unresolved_mass_reservoir * kernel_wt;
    }
  }

  /* Draw a random number (both IDs, mixed non-linearly so that different
   * pairs do not share a number) */
  const float rand = random_unit_interval_two_IDs(bi->id, pj->id, ti_current,
                                                  random_number_BH_swallow);
  float new_gas_mass = pj_mass_orig;

  /* Are we lucky? Not if nibbling would leave the particle below the
   * minimum mass (for stability) */
  const int lucky =
      (rand < prob) &&
      !(f_accretion > 0.f && pj_mass_orig - nibbled_mass <
                                 bh_props->min_gas_mass_for_nibbling);
  if (lucky) {

    if (f_accretion > 0.f) {
      const float bi_mass_orig = bi->mass;
      new_gas_mass = pj_mass_orig - nibbled_mass;

      bi->mass += nibbled_mass;
      hydro_set_mass(pj, new_gas_mass);

      // if (bi->id == 19280572) message("BH_SWALLOW z=%g bid=%lld pid=%lld
      // state=%d %d dm=%g facc=%g prob=%g mnib=%g", cosmo->z, bi->id, pj->id,
      // bi->state, BH_states_adaf, mass_deficit, f_accretion, prob,
      // nibbled_mass);

      /* Add the angular momentum of the accreted gas to the BH total.
       * Note no change to gas here. The cosmological conversion factors for
       * velocity (a^-1) and distance (a) cancel out, so the angular momentum
       * is already in physical units. */
      bi->swallowed_angular_momentum[0] +=
          nibbled_mass * (dx[1] * dv[2] - dx[2] * dv[1]);
      bi->swallowed_angular_momentum[1] +=
          nibbled_mass * (dx[2] * dv[0] - dx[0] * dv[2]);
      bi->swallowed_angular_momentum[2] +=
          nibbled_mass * (dx[0] * dv[1] - dx[1] * dv[0]);

      /* Update the BH momentum and velocity. Again, no change to gas here. */
      const float bi_mom[3] = {
          bi_mass_orig * bi->v[0] + nibbled_mass * pj->v[0],
          bi_mass_orig * bi->v[1] + nibbled_mass * pj->v[1],
          bi_mass_orig * bi->v[2] + nibbled_mass * pj->v[2]};

      /* TODO: Spoke to Matthieu about this, it is a bug cannot assign here. */
      bi->v[0] = bi_mom[0] / bi->mass;
      bi->v[1] = bi_mom[1] / bi->mass;
      bi->v[2] = bi_mom[2] / bi->mass;

      /* Update the BH and also gas metal masses */
      struct chemistry_bpart_data *bi_chem = &bi->chemistry_data;
      struct chemistry_part_data *pj_chem = &pj->chemistry_data;
      chemistry_transfer_part_to_bpart(bi_chem, pj_chem, nibbled_mass,
                                       nibbled_mass / pj_mass_orig);
#if defined(CHEMISTRY_KIARA) && COOLING_GRACKLE_MODE >= 2
      /* The nibbled gas takes its share of the dust with it */
      chemistry_add_dust_to_bpart(bi_chem, &pj->cooling_data,
                                  nibbled_mass / pj_mass_orig);
      pj->cooling_data.dust_mass *= new_gas_mass / pj_mass_orig;
#endif
    }

    /* This particle is swallowed by the BH with the largest ID of all the
     * candidates wanting to swallow it */
    if (pj->black_holes_data.swallow_id < bi->id) {
      /* Handle the ADAF heating separately */
      if (bi->state != BH_states_adaf) {
        pj->black_holes_data.swallow_id = bi->id;

        /* A luminous slim disk also makes its kicked particles jet particles
         * in the feedback loop (diagnostics) */
        float lum_thresh_always_jet = bh_props->lum_thresh_always_jet;
        if (lum_thresh_always_jet < 0.f)
          lum_thresh_always_jet *= -pow(10.f, fmax(2.f - cosmo->z, 0));
        if (bi->state == BH_states_slim_disk &&
            bi->radiative_luminosity > lum_thresh_always_jet &&
            !black_holes_swallow_will_jet(bi, pj, kernel_wt, cosmo, bh_props,
                                          ti_current))
          black_holes_account_jet_feedback(bi, pj, new_gas_mass, w_adaf, cosmo,
                                           bh_props);
      }

      /* Keep track of unresolved mass kicks */
      if (!nibble) {
        bi->unresolved_mass_kicked_this_step += new_gas_mass;
      }
    } else {
      message(
          "BH %lld wants to swallow gas particle %lld BUT CANNOT (old "
          "swallow id=%lld)",
          bi->id, pj->id, pj->black_holes_data.swallow_id);
    }
  }  // lucky

  /* When there is zero mass loading the ADAF mode heats the entire kernel
   * so all of the weights are required in the sum. */
  if (bi->state == BH_states_adaf) {
    /* Zero mass loading implies entire kernel heating */
    if (bh_props->adaf_wind_mass_loading == 0.f) {
      const float adaf_wt = new_gas_mass * w_adaf;
      bi->adaf_wt_sum += adaf_wt;

      /* Normalized later */
      bi->adaf_energy_used_this_step += bi->adaf_energy_to_dump * adaf_wt;

      /* What this particle can take up (adaf_energy_reservoir) */
      if (bh_props->adaf_energy_reservoir && adaf_wt > 0.f)
        bi->adaf_capacity += black_holes_adaf_capacity(
            bi, pj, new_gas_mass, cosmo, bh_props, floor_props, ti_current,
            /*can_be_jet=*/1, kernel_wt);

      /* Where this energy goes (diagnostics) */
      black_holes_account_adaf_feedback(bi, pj, new_gas_mass, w_adaf, cosmo,
                                        bh_props, floor_props, ti_current,
                                        /*can_be_jet=*/1, kernel_wt);
    } else {
      /* --- The entire kernel is NOT heated here ---- */

      /* Heating is based on specific energy and the mass loading */
      if (bi->adaf_energy_to_dump > 0.f && bi->v_kick > 0.f) {
        const float adaf_v2 = bi->v_kick * bi->v_kick;
        // bh_props->adaf_wind_speed * bh_props->adaf_wind_speed;
        const float adaf_mass_to_heat = 2.f * bi->adaf_energy_to_dump / adaf_v2;

        /* Bernoulli trial P = M_adaf * wi / sum(mj * wj) */
        const float adaf_heat_prob = adaf_mass_to_heat * kernel_wt;

        /* Draw a random number independent of the swallow draw above */
        const float adaf_rand = random_unit_interval_two_IDs(
            bi->id, pj->id, ti_current, random_number_BH_feedback);
        /* Identify ADAF heating particles by their ID, and only heat those! */
        if (adaf_rand < adaf_heat_prob) {
          if (pj->black_holes_data.adaf_id < bi->id) {
            pj->black_holes_data.adaf_id = bi->id;

            /* New normalization for ADAF heating. Use new gas mass since that
             * is what is in the feedback loop. */
            const float adaf_wt = new_gas_mass * w_adaf;
            bi->adaf_wt_sum += adaf_wt;
            /* Will be normalized at the end when reducing the reservoir */
            bi->adaf_energy_used_this_step += bi->adaf_energy_to_dump * adaf_wt;
          } else {
            message(
                "BH %lld wants to heat particle %lld BUT CANNOT (old "
                "adaf_id=%lld)",
                bi->id, pj->id, pj->black_holes_data.adaf_id);
          }
        }
      }
    }
  }  // ADAF

  /* Check jet reservoir regardless of the state, allows simultaneous
   * ADAF heating and a kinetic jet. */
  if (bi->jet_mass_reservoir >= bh_props->jet_minimum_reservoir_mass) {

    /* Make sure there is enough gas to kick */
    if (bi->ngb_mass < bh_props->jet_minimum_reservoir_mass) return;

    float jet_prob = bi->jet_mass_reservoir * kernel_wt;
    const float rand_jet = random_unit_interval_two_IDs(
        bi->id, pj->id, ti_current, random_number_BH_kick);

    /* Here the particle is also identified to be kicked out as a jet */
    if (rand_jet < jet_prob) {

      /* If we also are accreting above, the mass loss is already taken
       * into account */

      if (pj->black_holes_data.jet_id < bi->id) {
        bi->jet_mass_kicked_this_step += new_gas_mass;
        pj->black_holes_data.jet_id = bi->id;

        /* What this jet particle gets (diagnostics) */
        black_holes_account_jet_feedback(bi, pj, new_gas_mass, w_adaf, cosmo,
                                         bh_props);
      } else {
        message(
            "BH %lld wants to kick jet particle %lld BUT CANNOT (old "
            "jet_id=%lld)",
            bi->id, pj->id, pj->black_holes_data.jet_id);
      }
    }
  }
}

/**
 * @brief Swallowing interaction between two BH particles (non-symmetric).
 *
 * Function used to identify the BH particle that this BH may move towards.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param bi First particle (black hole).
 * @param bj Second particle (black hole)
 * @param cosmo The cosmological model.
 * @param grav_props The properties of the gravity scheme (softening, G, ...).
 * @param bh_props The properties of the BH scheme
 * @param ti_current Current integer time value (for random numbers).
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_bh_bh_repos(const float r2, const float dx[3],
                               const float hi, const float hj, struct bpart *bi,
                               const struct bpart *bj,
                               const struct cosmology *cosmo,
                               const struct gravity_props *grav_props,
                               const struct black_holes_props *bh_props,
                               const integertime_t ti_current) {

  /* Only reposition/swallow bi onto bj if bj is in a larger galaxy */
  if (bi->galaxy_data.stellar_mass > bj->galaxy_data.stellar_mass) return;

  /* Compute relative peculiar velocity between the two BHs
   * Recall that in SWIFT v is (v_pec * a) */
  const float delta_v[3] = {bi->v[0] - bj->v[0], bi->v[1] - bj->v[1],
                            bi->v[2] - bj->v[2]};
  const float v2 = delta_v[0] * delta_v[0] + delta_v[1] * delta_v[1] +
                   delta_v[2] * delta_v[2];

  const float v2_pec = v2 * cosmo->a2_inv;

  /* (Square of) Max repositioning distance allowed */
  const float max_dist_repos2 =
      black_holes_max_reposition_distance2(bi, bh_props, grav_props);

  /* Is this BH neighbour close enough that we can consider its potential
     for repositioning? */
  if (r2 < max_dist_repos2) {

    /* Flag to check whether neighbour is slow enough to be considered
     * as repositioning target. Always true if velocity cut switched off */
    int neighbour_is_slow_enough = 1;
    if (bh_props->with_reposition_velocity_threshold) {

      /* Compute the maximum allowed velocity */
      float v2_max = bh_props->max_reposition_velocity_ratio *
                     bh_props->max_reposition_velocity_ratio *
                     bi->sound_speed_gas * bi->sound_speed_gas *
                     cosmo->a_factor_sound_speed * cosmo->a_factor_sound_speed;

      /* If desired, limit the value of the threshold (v2_max) to be no
       * smaller than a user-defined value */
      if (bh_props->min_reposition_velocity_threshold > 0) {
        const float v2_min_thresh =
            bh_props->min_reposition_velocity_threshold *
            bh_props->min_reposition_velocity_threshold;
        v2_max = max(v2_max, v2_min_thresh);
      }

      /* Is the neighbour too fast to jump to? */
      if (v2_pec >= v2_max) neighbour_is_slow_enough = 0;
    }

    if (neighbour_is_slow_enough) {
      float potential = bj->reposition.potential;

      if (bh_props->correct_bh_potential_for_repositioning) {

        /* Let's not include the contribution of the BH i
         * to the potential of the BH j */
        const float eps = gravity_get_softening(bi->gpart, grav_props);
        const float eps2 = eps * eps;
        const float eps_inv = 1.f / eps;
        const float eps_inv3 = eps_inv * eps_inv * eps_inv;
        const float BH_mass = bi->mass;

        /* Compute the Newtonian or truncated potential the BH
         * exherts onto the gas particle */
        float dummy, pot_ij;
        runner_iact_grav_pp_full(r2, eps2, eps_inv, eps_inv3, BH_mass, &dummy,
                                 &pot_ij);

        /* Deduct the BH contribution */
        potential -= pot_ij * grav_props->G_Newton;
      }

      /* Is the potential lower? */
      if (potential < bi->reposition.min_potential) {

        /* Store this as our new best */
        bi->reposition.min_potential = potential;
        bi->reposition.delta_x[0] = -dx[0];
        bi->reposition.delta_x[1] = -dx[1];
        bi->reposition.delta_x[2] = -dx[2];
      }
    }
  }
}

/**
 * @brief Swallowing interaction between two BH particles (non-symmetric).
 *
 * Function used to flag the BH particles that will be swallowed
 * by the black hole particle.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param bi First particle (black hole).
 * @param bj Second particle (black hole)
 * @param cosmo The cosmological model.
 * @param grav_props The properties of the gravity scheme (softening, G, ...).
 * @param bh_props The properties of the BH scheme
 * @param ti_current Current integer time value (for random numbers).
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_bh_bh_swallow(const float r2, const float dx[3],
                                 const float hi, const float hj,
                                 struct bpart *bi, struct bpart *bj,
                                 const struct cosmology *cosmo,
                                 const struct gravity_props *grav_props,
                                 const struct black_holes_props *bh_props,
                                 const integertime_t ti_current) {

  /* Compute relative peculiar velocity between the two BHs
   * Recall that in SWIFT v is (v_pec * a) */
  const float delta_v[3] = {bi->v[0] - bj->v[0], bi->v[1] - bj->v[1],
                            bi->v[2] - bj->v[2]};
  const float v2 = delta_v[0] * delta_v[0] + delta_v[1] * delta_v[1] +
                   delta_v[2] * delta_v[2];

  const float v2_pec = v2 * cosmo->a2_inv;

  /* Find the most massive of the two BHs */
  float M = bi->subgrid_mass;
  float h = hi;
  if (bj->subgrid_mass > M) {
    M = bj->subgrid_mass;
    h = hj;
  }

  /* (Square of) max swallowing distance allowed */
  const float max_dist_merge2 =
      black_holes_max_merging_distance2(bi, bh_props, grav_props);

  const float G_Newton = grav_props->G_Newton;

  /* The BH with the smaller mass will be merged onto the one with the
   * larger mass.
   * To avoid rounding issues, we additionally check for IDs if the BHs
   * have the exact same mass. */
  if ((bj->subgrid_mass < bi->subgrid_mass) ||
      (bj->subgrid_mass == bi->subgrid_mass && bj->id < bi->id)) {

    /* Merge if gravitationally bound AND if within max distance
     * Note that we use the kernel support here as the size and not just the
     * smoothing length */

    /* Maximum velocity difference between BHs allowed to merge */
    float v2_threshold;

    /* Physical separation and smoothing length (r2 and h are comoving,
     * whereas v2_pec is a physical peculiar velocity) */
    const float r_phys = cosmo->a * sqrtf(r2);
    const float h_phys = cosmo->a * h;

    if (bh_props->merger_threshold_type == BH_mergers_circular_velocity) {

      /* 'Old-style' merger threshold using circular velocity at the
       * edge of the more massive BH's kernel */
      v2_threshold = G_Newton * M / (kernel_gamma * h_phys);
    } else {

      /* Arguably better merger threshold using the escape velocity at
       * the distance between the BHs */

      if (bh_props->merger_threshold_type == BH_mergers_escape_velocity) {

        /* Standard formula (not softening BH interactions) */
        v2_threshold = 2.f * G_Newton * M / r_phys;
      } else if (bh_props->merger_threshold_type ==
                 BH_mergers_dynamical_escape_velocity) {

        /* General two-body escape velocity based on dynamical masses */
        v2_threshold = 2.f * G_Newton * (bi->mass + bj->mass) / r_phys;
      } else {
        /* Cannot happen! */
#ifdef SWIFT_DEBUG_CHECKS
        error("Invalid choice of BH merger threshold type");
#endif
        v2_threshold = 0.f;
      }
    } /* Ends sections for different merger thresholds */

    if ((v2_pec < v2_threshold) && (r2 < max_dist_merge2)) {

      /* This particle is swallowed by the BH with the largest mass of all the
       * candidates wanting to swallow it (we use IDs to break ties)*/
      if ((bj->merger_data.swallow_mass < bi->subgrid_mass) ||
          (bj->merger_data.swallow_mass == bi->subgrid_mass &&
           bj->merger_data.swallow_id < bi->id)) {

#ifdef OBSIDIAN_DEBUG_CHECKS
        if (bi->mass * bh_props->mass_to_solar_mass > 1.e8)
          message(
              "BH_MERGER: z=%g bid=%lld to swallow bid=%lld: MBHi=%g MBHj=%g "
              "Mgali=%g Mgalj=%g ai=%g aj=%g",
              cosmo->z, bi->id, bj->id,
              bi->subgrid_mass * bh_props->mass_to_solar_mass,
              bj->subgrid_mass * bh_props->mass_to_solar_mass,
              bi->galaxy_data.stellar_mass * bh_props->mass_to_solar_mass,
              bj->galaxy_data.stellar_mass * bh_props->mass_to_solar_mass,
              bi->spin, bj->spin);
#endif

        bj->merger_data.swallow_id = bi->id;
        bj->merger_data.swallow_mass = bi->subgrid_mass;
        bj->merger_data.swallow_dx[0] = dx[0];
        bj->merger_data.swallow_dx[1] = dx[1];
        bj->merger_data.swallow_dx[2] = dx[2];

      } else {

        message(
            "BH %lld wants to swallow bh particle %lld BUT CANNOT (old "
            "swallow id=%lld)",
            bi->id, bj->id, bj->merger_data.swallow_id);
      }
    }
  }
}

/**
 * @brief Feedback interaction between two particles (non-symmetric).
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param bi First particle (black hole).
 * @param pj Second particle (gas)
 * @param xpj The extended data of the second particle.
 * @param with_cosmology Are we doing a cosmological run?
 * @param cosmo The cosmological model.
 * @param grav_props The properties of the gravity scheme (softening, G, ...).
 * @param bh_props The properties of the BH scheme
 * @param ti_current Current integer time value (for random numbers).
 * @param time current physical time in the simulation
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_bh_gas_feedback(
    const float r2, const float dx[3], const float hi, const float hj,
    const struct bpart *bi, struct part *pj, struct xpart *xpj,
    const int with_cosmology, const struct cosmology *cosmo,
    const struct gravity_props *grav_props,
    const struct black_holes_props *bh_props,
    const struct entropy_floor_properties *floor_props,
    const integertime_t ti_current, const double time) {

  const float dv[3] = {bi->v[0] - pj->v[0], bi->v[1] - pj->v[1],
                       bi->v[2] - pj->v[2]};

#ifdef RT_KIARA
  /* KIARA-RT: hand the radiation the black hole took over from gas (seeding,
   * swallowing, mergers; see black_holes_rt_take_radiation()) to all its gas
   * neighbours (winds too: the RT shed passes it on), with the mass-weighted
   * kernel shares of the density loop, which add up to 1. As the stellar
   * emission, each neighbour adds it to its radiation over the black hole's
   * time step (rt_inject_pending_emission()). The dependency
   * black_holes_out -> rt_in orders this before the RT step. */
  if (bi->kernel_wt_sum > 0.f) {
    float E_out = 0.f;
    for (int g = 0; g < RT_NGROUPS; g++) E_out += bi->rt_carry_out[g];
    if (E_out > 0.f) {
      const integertime_t ti_step_rt = get_integer_timestep(bi->time_bin);
      const integertime_t ti_begin_rt =
          get_integer_time_begin(ti_current - 1, bi->time_bin);
      const double dt_rt = cosmology_get_delta_time(cosmo, ti_begin_rt,
                                                    ti_begin_rt + ti_step_rt);
      float w_rt;
      kernel_eval(sqrtf(r2) / hi, &w_rt);
      const float share = hydro_get_mass(pj) * w_rt / bi->kernel_wt_sum;
      for (int g = 0; g < RT_NGROUPS; g++) {
        const float E_share = bi->rt_carry_out[g] * share;
        if (E_share <= 0.f) continue;
        pj->rt_data.emission_pending[g] += E_share;
        /* No time step: add it all in the next RT step */
        pj->rt_data.emission_rate[g] +=
            (dt_rt > 0.) ? E_share / dt_rt : FLT_MAX;
      }
    }
  }
#endif

  /* A (non-jet) wind that cannot climb out of the BH kernel is no longer an
   * outflow: flag it to recouple (see feedback_recouple_part()). Bound if
   * its kinetic energy relative to the BH is below the potential difference
   * to the kernel edge (the highest potential of the kernel gas); physical
   * v = v_int / a and phi = phi_com / a. */
  if (bh_props->recouple_bound_kernel_winds && pj->decoupled &&
      !pj->feedback_data.jet_decoupled &&
      bi->kernel_max_potential > -FLT_MAX) {
    const float dv2 = dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2];
    if (0.5f * dv2 <
        cosmo->a * (bi->kernel_max_potential - pj->black_holes_data.potential))
      pj->feedback_data.escape_crossing_time = -1.f;
  }

  /* Decoupled winds only get their share of the whole-kernel ADAF energy
   * (adaf_heat_decoupled_gas): no jet, no swallow kick, no relaunch */
  const int adaf_decoupled =
      !black_hole_gas_is_eligible(bi, pj, dv, dx) &&
      black_hole_gas_is_adaf_decoupled_target(bi, pj, bh_props);
  if (!adaf_decoupled && black_hole_gas_is_eligible(bi, pj, dv, dx) == 0)
    return;

  /* Need time-step for decoupling and ADAF heating */
  double dt;
  if (with_cosmology) {
    const integertime_t ti_step = get_integer_timestep(bi->time_bin);
    const integertime_t ti_begin =
        get_integer_time_begin(ti_current - 1, bi->time_bin);

    dt = cosmology_get_delta_time(cosmo, ti_begin, ti_begin + ti_step);
  } else {
    error("Kiara BH model can only be run with cosmology.");
    dt = 0.;
  }

  /* set max cooling shutoff time (probably should be an input param) */
  float max_cooling_shutoff_delay_time = 10. * dt;

  /* Save gas density and entropy before feedback */
  tracers_before_black_holes_feedback(pj, xpj, cosmo->a);

  float v_kick = bi->v_kick; /* PHYSICAL */

#ifdef OBSIDIAN_DEBUG_CHECKS
  const float bh_mass_msun = bi->subgrid_mass * bh_props->mass_to_solar_mass;
#endif

  /* Host halo T_vir (internal units), from black_holes_prepare_feedback */
  const double T_vir = bi->virial_temperature;

  /* In the swallow loop the particle was marked as a kick particle */
  const int swallow_flag =
      !adaf_decoupled && (pj->black_holes_data.swallow_id == bi->id);

  /* Can get reset if there is a adaf_kick_factor > 0 and heating */
  int adaf_kick_flag = 0;

  /* Initialize heating */
  const double u_init = hydro_get_physical_internal_energy(pj, xpj, cosmo);
  double E_heat = 0.;
  double E_inject = 0.;
  double u_new = u_init;
  double T_new = u_new / bh_props->temp_to_u_factor;

  int adaf_energy_flag =
      (bi->state == BH_states_adaf && bi->adaf_energy_to_dump > 0.f);
  int adaf_heat_flag =
      (bi->state == BH_states_adaf && pj->black_holes_data.adaf_id == bi->id);

  /* In the case of non-zero mass loading, require only certain particles
   * to be heated to satisfy M_dot,ADAF  = psi_ADAF * M_dot,acc */
  if (bh_props->adaf_wind_mass_loading > 0.f) {
    adaf_heat_flag = (adaf_energy_flag && adaf_heat_flag);
  } else {
    /* In this case, all of the kernel is heated with adaf_energy_to_dump */
    adaf_heat_flag = adaf_energy_flag;
  }

  /* In the swallow loop the particle was marked as a jet particle */
  int jet_flag = !adaf_decoupled && (pj->black_holes_data.jet_id == bi->id);

  /* If we have a luminous AGN in slim disk mode, also have a jet */
  float lum_thresh_always_jet = bh_props->lum_thresh_always_jet;
  if (lum_thresh_always_jet < 0.f)
    lum_thresh_always_jet *= -pow(10.f, fmax(2.f - cosmo->z, 0));

  /* Compute ramp-up in energy above ADAF mass limit */
  float jet_ramp = black_hole_compute_jet_energy_ramp(bi, cosmo, bh_props);

  if (bi->radiative_luminosity > lum_thresh_always_jet && swallow_flag &&
      !jet_flag && bi->state == BH_states_slim_disk) {
    jet_flag = 1;
  }

  /* No jet energy below the ADAF mass limit: treat the particle as a non-jet
   * particle, so that wind particles keep their wind kick */
  if (jet_ramp <= 0.f) jet_flag = 0;

  /* ADAF heating/kicking: Only heat this particle if it is NOT a jet particle
   */
  if (adaf_heat_flag && !jet_flag) {

    float wk;
    kernel_eval(sqrtf(r2) / hi, &wk);
    const float wj = black_hole_adaf_weight(wk, r2, grav_props, bh_props);

    /* compute kernel weights */
    const float mj = hydro_get_mass(pj);

    /* Below is equivalent to
     * E_inject_i = E_ADAF * (w_j * m_j) / Sum(w_i * mi) */
    if (bi->adaf_wt_sum > 0.f) {
      E_inject = bi->adaf_energy_to_dump * mj * wj / bi->adaf_wt_sum;
      /* Initialise heat energy to injection energy */
      E_heat = E_inject;
    }

    /* Heat and/or kick the particle */
    if (E_inject > 0.f) {

      /* adaf_heat_first: the share first heats the particle up to the
       * temperature cap; only the rest is available for the kick */
      double E_kick_avail = E_inject;
      if (bh_props->adaf_heat_first) {
        const double T_max_hf =
            (bh_props->adaf_maximum_temperature > 0.f)
                ? bh_props->adaf_maximum_temperature
                : fabs(bh_props->adaf_maximum_temperature) * T_vir;
        const double u_max_hf = T_max_hf * bh_props->temp_to_u_factor;
        E_heat = fmin(E_inject, fmax((u_max_hf - u_init) * mj, 0.));
        E_kick_avail = E_inject - E_heat;
      }

#if COOLING_GRACKLE_MODE >= 2
      /* subgrid_temp == 0 flags gas that is not in the subgrid ISM */
      if (bh_props->adaf_kick_all_gas || pj->cooling_data.subgrid_temp > 0.f) {
#else
      const double n_H_cgs =
          hydro_get_physical_density(pj, cosmo) * bh_props->rho_to_n_cgs;
      const double T_gas_cgs =
          u_init / (bh_props->temp_to_u_factor * bh_props->T_K_to_int);
      const double T_EoS_cgs =
          entropy_floor_temperature(pj, cosmo, floor_props) /
          bh_props->T_K_to_int;

      /* Check whether we are close to the entropy floor or SF/ing. If we are,
       * we classify the gas as cold regardless of temperature. */
      if (bh_props->adaf_kick_all_gas ||
          (n_H_cgs > bh_props->adaf_heating_n_H_threshold_cgs &&
           (T_gas_cgs < bh_props->adaf_heating_T_threshold_cgs ||
            T_gas_cgs < T_EoS_cgs * bh_props->fixed_T_above_EoS_factor)) ||
          pj->sf_data.SFR > 0.f) {
#endif
        /* Decide if we will kick the gas, if not it will be heated */
        /* Streams independent of the jet decision (BH_kick) */
        const float rand_adaf_kick = random_unit_interval_two_IDs(
            bi->id, pj->id, ti_current, random_number_BH_feedback);

        /* If kicking, set wind speed using the available energy */
        if (bh_props->adaf_kick_factor > rand_adaf_kick &&
            E_kick_avail > 0.) {

          /* Compute kick velocity */
          if (bh_props->adaf_wind_speed < 0.f) {
            v_kick = fmin(sqrt(2. * E_kick_avail / mj),
                          fabs(bh_props->adaf_wind_speed));
          }

          /* Energy left above the kick speed cap: heats the particle with
           * adaf_kick_all_gas, otherwise it is not used (with
           * adaf_heat_first the heating is already set, and what is above
           * the kick cap is not used) */
          if (!bh_props->adaf_heat_first)
            E_heat = bh_props->adaf_kick_all_gas
                         ? fmax(E_inject - 0.5 * mj * v_kick * v_kick, 0.)
                         : 0.;

          /* Later will apply velocity as if it was flagged to swallow */
          adaf_kick_flag = 1;

          /* Too little energy for the minimum speed: kick at that speed with
           * probability E_inject / (m v_min^2 / 2), so the expected energy is
           * unchanged but it goes into fewer, faster kicks */
          const float v_min = bh_props->adaf_wind_min_speed;
          if (v_min > 0.f && bh_props->adaf_wind_speed < 0.f &&
              v_kick < v_min) {
            const float p_kick = (v_kick * v_kick) / (v_min * v_min);
            const float rand_min = random_unit_interval_two_IDs(
                bi->id, pj->id, ti_current, random_number_BH_reposition);
            if (rand_min < p_kick) {
              v_kick = v_min;
            } else {
              v_kick = 0.f;
              adaf_kick_flag = 0;
            }
          }

        } else {
          v_kick = 0.f;
        }
      } /* If in ISM */

      /* Heat gas with remaining energy, if any */
      if (E_heat > 0.) {

        /* Compute new energy per unit mass of this particle */
        u_new = u_init + E_heat / mj;

        /* New temperature */
        T_new = u_new / bh_props->temp_to_u_factor;

        /* Limit heating.  There can sometimes be VERY large amounts of
         * energy to deposit */
        if (bh_props->adaf_maximum_temperature > 0.f) {
          if (T_new > bh_props->adaf_maximum_temperature) {
            u_new =
                bh_props->adaf_maximum_temperature * bh_props->temp_to_u_factor;
          }
        } else {
          const float T_max = fabs(bh_props->adaf_maximum_temperature) * T_vir;
          if (T_new > T_max) {
            u_new = T_max * bh_props->temp_to_u_factor;
            T_new = T_max;
          }
        }

        /* Only heat if the (possibly clipped) energy is above the current
         * one; never cool a particle already hotter than the cap */
        if (u_new > u_init) {

          /* Reset in case clipped at the upper limit */
          E_heat = (u_new - u_init) * mj;

          /* Heat particle: We are overwriting the internal energy of the
           * particle */
          hydro_set_physical_internal_energy(pj, xpj, cosmo, u_new);
          hydro_set_drifted_physical_internal_energy(pj, cosmo, NULL, u_new);

#if COOLING_GRACKLE_MODE >= 2
          /* Take AGN-heated gas out of subgrid ISM mode */
          cooling_subgrid_exit(&pj->cooling_data, &xpj->cooling_data,
                               hydro_get_physical_density(pj, cosmo));
          pj->sf_data.dense_gas_fraction = 0.f;
#endif

          /* Cooling shutoff is set below for all particles touched by
           * BH feedback */
        } else {
          E_heat = 0.;
          u_new = u_init;
        }

      } /* E_heat > 0 */

    } /* E_inject > 0 */

  } /* non-jet ADAF mode */

  /* ----- If particle is marked as a jet, do jet feedback ----- */

  /* Heat the particle and set kinetic kick information if jet particle */
  if (jet_flag) {

    /* Set jet velocity, accounting for energy ramp-up */
    float v_jet = black_hole_compute_jet_velocity(bi, cosmo, bh_props);
    v_jet *= sqrtf(jet_ramp);

    /* Jet particles get the jet speed only, not the wind speed as well */
    v_kick = v_jet;

    /* Heat jet particle */
    float new_Tj = bh_props->jet_temperature;

    /* Scale target T by the halo's T_vir? */
    if (bh_props->jet_temperature < 0.f) {
      new_Tj = fabs(bh_props->jet_temperature) * T_vir;
    }

    /* Compute new energy per unit mass of this particle */
    u_new = new_Tj * bh_props->temp_to_u_factor;

    /* Only increase the gas temperature if it's below the target T */
    if (u_new > u_init) {
      /* account for energy ramp-up */
      u_new = jet_ramp * (u_new - u_init) + u_init;
      /* We are overwriting the internal energy of the particle */
      hydro_set_physical_internal_energy(pj, xpj, cosmo, u_new);
      hydro_set_drifted_physical_internal_energy(pj, cosmo, NULL, u_new);

      const double delta_energy = (u_new - u_init) * hydro_get_mass(pj);
      E_heat += delta_energy;

      tracers_after_black_holes_feedback(pj, xpj, with_cosmology, cosmo->a,
                                         time, delta_energy);
    }

    /* The particle's share of the ADAF energy: pays for the jet heating,
     * then adds to the jet kick, then heats */
    if (bh_props->adaf_energy_to_jet_particles && adaf_heat_flag &&
        bh_props->adaf_wind_mass_loading == 0.f && bi->adaf_wt_sum > 0.f) {
      float wk;
      kernel_eval(sqrtf(r2) / hi, &wk);
      const float wj = black_hole_adaf_weight(wk, r2, grav_props, bh_props);
      const double mj = hydro_get_mass(pj);
      const double E_adaf = bi->adaf_energy_to_dump * mj * wj / bi->adaf_wt_sum;
      const double u_jet = hydro_get_physical_internal_energy(pj, xpj, cosmo);
      const double dE_jet = (u_jet - u_init) * mj;
      double E_paid, v_add, E_heat_adaf, E_lost;
      black_holes_adaf_energy_on_jet_particle(bi, E_adaf, mj, u_jet, dE_jet,
                                              bh_props, &E_paid, &v_add,
                                              &E_heat_adaf, &E_lost);
      v_kick = sqrtf(v_jet * v_jet + v_add * v_add);
      if (E_heat_adaf > 0.) {
        u_new = u_jet + E_heat_adaf / mj;
        hydro_set_physical_internal_energy(pj, xpj, cosmo, u_new);
        hydro_set_drifted_physical_internal_energy(pj, cosmo, NULL, u_new);
        E_heat += E_heat_adaf;
        tracers_after_black_holes_feedback(pj, xpj, with_cosmology, cosmo->a,
                                           time, E_heat_adaf);
      }
    }

  } /* jet_flag */

  /* HERE WE WILL DO THE ACTUAL KICKING */
  /* Flagged if it is a jet particle, marked to swallow (i.e. kick) or
   * if there was an ADAF kick because of energy splitting. */
  int flagged_to_kick =
      jet_flag || (swallow_flag && !adaf_heat_flag) || adaf_kick_flag;

  /* Diagnostic: no quasar/slim-disk wind kicks (jets and ADAF unaffected) */
  if (!bh_props->quasar_wind_kicks && !jet_flag && !adaf_heat_flag &&
      (bi->state == BH_states_quasar || bi->state == BH_states_slim_disk))
    flagged_to_kick = 0;

  /* Kick the particle if is was tagged only */
  if (v_kick > 0.f && flagged_to_kick) {

    /* Set direction of launch: 0=random, 1=L_gas, 2=L_BH, 3=outwards,
     * 4=BH spin axis */
    float dir[3] = {0.f, 0.f, 0.f};
    int dir_flag = 0;

    if (jet_flag) {
      dir_flag = bh_props->jet_launch_dir;
    } else if (adaf_heat_flag) {
      dir_flag = bh_props->adaf_wind_dir;
    } else if (bi->state == BH_states_quasar) {
      dir_flag = bh_props->quasar_wind_dir;
    } else if (bi->state == BH_states_slim_disk) {
      dir_flag = bh_props->slim_disk_wind_dir;
    } else {
      warning(
          "Cannot determine wind direction (BH state=%d) for v_kick=%g, "
          "setting to random",
          bi->state, v_kick / bh_props->kms_to_internal);
    }

    float dirsign =
        black_hole_set_kick_direction(bi, pj, dx, ti_current, dir_flag, dir);

    /* Do the kick */
    const float norm =
        sqrtf(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);

    if (norm > 0.f) {
      const float prefactor = v_kick * cosmo->a * dirsign / norm;

      xpj->v_full[0] += prefactor * dir[0];
      xpj->v_full[1] += prefactor * dir[1];
      xpj->v_full[2] += prefactor * dir[2];

#ifdef OBSIDIAN_DEBUG_CHECKS
      const float v_mag = sqrtf(xpj->v_full[0] * xpj->v_full[0] +
                                xpj->v_full[1] * xpj->v_full[1] +
                                xpj->v_full[2] * xpj->v_full[2]);

      if (prefactor * norm > 1.e3 * v_mag) {
        warning(
            "LARGE KICK! z=%g bid=%lld id=%lld dv=%g vkick=%g %g vadaf=%g "
            "vjet=%g v=%g "
            "(%g,%g,%g) dir=%g,%g,%g",
            cosmo->z, bi->id, pj->id, prefactor, v_kick, bi->v_kick,
            bh_props->adaf_wind_speed, bh_props->jet_velocity, v_mag,
            xpj->v_full[0], xpj->v_full[1], xpj->v_full[2], dir[0], dir[1],
            dir[2]);
      }
#endif

      /* Update the signal velocity of the particle based
       * on the PHYSICAL velocity kick. */
      hydro_set_v_sig_based_on_velocity_kick(pj, cosmo, v_kick);
      pj->chemistry_data.diffusion_coefficient = 0.f;

      /* A decoupled wind hit by the ADAF energy keeps its decoupling, stream
       * and launch record: it is not relaunched */
      if (!adaf_decoupled) {
        float f_decouple = 0.f;
        switch (bi->state) {
          case BH_states_adaf:
            f_decouple = bh_props->adaf_decouple_time_factor;
            break;
          case BH_states_quasar:
            f_decouple = bh_props->quasar_decouple_time_factor;
            break;
          case BH_states_slim_disk:
            f_decouple = bh_props->slim_disk_decouple_time_factor;
            break;
        }

        /* Hubble time in internal units */
        const double t_H = cosmology_get_time_since_big_bang(cosmo, cosmo->a);

        /* Set delay time to at least the time-step*/
        pj->feedback_data.decoupling_delay_time = dt + f_decouple * t_H;
        pj->decoupled = 1;
        pj->feedback_data.jet_decoupled = jet_flag;

        pj->feedback_data.decoupled_time = 0.f;

        /* Give the wind a firehose stream radius, as for stellar winds, from
         * the BH's wind mass outflow rate (accretion rate times the jet or
         * wind mass loading), so that it mixes with and is entrained by the
         * ambient gas, and recouples */
        double m_dot_wind = 0.;
        if (jet_flag) {
          m_dot_wind = bi->jet_mass_loading * bi->accretion_rate;
        } else if (bi->f_accretion > 0.f) {
          m_dot_wind =
              bi->accretion_rate * (1.f - bi->f_accretion) / bi->f_accretion;
        }
        pj->chemistry_data.radius_stream = firehose_initial_stream_radius(
            bi->galaxy_data.stellar_mass, bh_props->minimum_galaxy_stellar_mass,
            bh_props->mass_to_solar_mass, bh_props->length_to_parsec * 1.e-3,
            bh_props->rho_to_n_cgs, m_dot_wind, v_kick, bi->h, cosmo);
        pj->chemistry_data.exchanged_mass = 0.f;

        /* Crossing time for the escape-time recoupling (not for jets, which
         * have their own criteria), over the launch kernel or the initial
         * stream radius */
        const float escape_length =
            (bh_props->recouple_escape_length == 1 &&
             pj->chemistry_data.radius_stream > 0.f)
                ? pj->chemistry_data.radius_stream
                : kernel_gamma * pj->h;
        pj->feedback_data.escape_crossing_time =
            (!jet_flag && v_kick > 0.f) ? escape_length * cosmo->a / v_kick
                                        : 0.f;

        /* Record the launch, for the optional recoupling log */
        xpj->feedback_data.bh_launch_pos[0] = pj->x[0];
        xpj->feedback_data.bh_launch_pos[1] = pj->x[1];
        xpj->feedback_data.bh_launch_pos[2] = pj->x[2];
        xpj->feedback_data.bh_launch_time = cosmo->time;
        xpj->feedback_data.bh_launch_type = jet_flag ? 1 : 2;

        /* Count number of decouplings, also reset decoupling for jets */
        if (jet_flag) {
          if (bh_props->jet_decouple_time_factor > 0.f) {
            pj->feedback_data.decoupling_delay_time =
                dt + bh_props->jet_decouple_time_factor * t_H;
          } else {
            pj->feedback_data.decoupling_delay_time = 0.f;
          }
          pj->feedback_data.number_of_times_decoupled += 100000;
        } else {
          pj->feedback_data.number_of_times_decoupled += 1000;
        }
      }
    } else {  // norm == 0
      v_kick = 0.f;
    }
  }

  /* This particle was touched by BH feedback, so reset some variables */
  if ((v_kick > 0.f && flagged_to_kick) || E_heat > 0.f) {
    /* set SFR=0 for BH feedback particle */
    if (pj->sf_data.SFR > 0.f) {
      /* Record the current time as an indicator of when this particle was last
        star-forming. */
      if (with_cosmology) {
        pj->sf_data.SFR = -cosmo->a;
      } else {
        pj->sf_data.SFR = -time;
      }
    }

    /* Destroy all H2 and put into HI */
    xpj->cooling_data.HI_frac += xpj->cooling_data.HM_frac +
                                 xpj->cooling_data.H2I_frac +
                                 xpj->cooling_data.H2II_frac;
    xpj->cooling_data.HM_frac = 0.f;
    xpj->cooling_data.H2I_frac = 0.f;
    xpj->cooling_data.H2II_frac = 0.f;

    /* Turn off cooling for a bit so it won't immediately drop back into ISM
     * mode */
    const double u_com = u_new / cosmo->a_factor_internal_energy;
    const double cs = gas_soundspeed_from_internal_energy(pj->rho, u_com);
    const float h_phys = kernel_gamma * pj->h * cosmo->a;
    const float cs_physical = cs * cosmo->a_factor_sound_speed;
    const float dt_sound_phys = h_phys / cs_physical;
    /* Cooling shutoff for ADAF+quasar winds */
    switch (bi->state) {
      case BH_states_adaf:
        pj->feedback_data.cooling_shutoff_delay_time =
            bh_props->adaf_cooling_shutoff_factor *
            min(dt_sound_phys, max_cooling_shutoff_delay_time);
        break;
      case BH_states_quasar:
        pj->feedback_data.cooling_shutoff_delay_time =
            bh_props->quasar_cooling_shutoff_factor *
            min(dt_sound_phys, max_cooling_shutoff_delay_time);
        break;
      case BH_states_slim_disk:
        pj->feedback_data.cooling_shutoff_delay_time =
            bh_props->quasar_cooling_shutoff_factor *
            min(dt_sound_phys, max_cooling_shutoff_delay_time);
        break;
    }
    /* We will immediately decrement this by dt in recouple_part(), so
     * we add dt here to ensure it will have an effect for >=1 timestep */
    if (pj->feedback_data.cooling_shutoff_delay_time > 0.f) {
      pj->feedback_data.cooling_shutoff_delay_time += dt;
    }

#if COOLING_GRACKLE_MODE >= 2
    /* Take particle out of subgrid ISM mode */
    cooling_subgrid_exit(&pj->cooling_data, &xpj->cooling_data,
                         hydro_get_physical_density(pj, cosmo));
    pj->sf_data.dense_gas_fraction = 0.f;

    /* Destroy all dust in jet, return it to gas phase metals */
    if (jet_flag) {
      const float old_dust_mass = pj->cooling_data.dust_mass;
      pj->cooling_data.dust_mass = 0.f;
      for (int elem = chemistry_element_He; elem < chemistry_element_count;
           ++elem) {
        const float old_metal_mass_elem =
            pj->chemistry_data.metal_mass_fraction[elem] * hydro_get_mass(pj);
        const int d = dust_element_of_chemistry(elem);
        const float old_dust_mass_elem =
            (d >= 0) ? pj->cooling_data.dust_mass_fraction[d] * old_dust_mass
                     : 0.f;

        pj->chemistry_data.metal_mass_fraction[elem] =
            (old_metal_mass_elem + old_dust_mass_elem) / hydro_get_mass(pj);
      }
      for (int d = 0; d < dust_element_count; d++) {
        pj->cooling_data.dust_mass_fraction[d] = 0.f;
      }
#if KIARA_DUST_N_BINS > 0
      kiara_dust_distribution_zero(pj->cooling_data.dust_size_distribution);
#endif

      /* All of the dust is metals */
      pj->chemistry_data.metal_mass_fraction_total +=
          old_dust_mass / hydro_get_mass(pj);
    }
#endif

    /* Impose maximal viscosity */
    hydro_diffusive_feedback_reset(pj);

    /* Synchronize the particle on the timeline */
    timestep_sync_part(pj);

#ifdef OBSIDIAN_DEBUG_CHECKS
    if (bi->id == 26060757) {
      if (v_kick > 0.f && flagged_to_kick) {
        message(
            "BH_KICK: z=%g bid=%lld pid=%lld Mg=%g %g Tsub=%g state=%d jet=%d "
            "kick=%d mbh=%g E=%g "
            "v_kick=%g tdel=%g tc/dt=%g T_fact=%g T=%g",
            cosmo->z, bi->id, pj->id, bi->galaxy_data.stellar_mass,
            pj->galaxy_data.stellar_mass, pj->cooling_data.subgrid_temp,
            bi->state, jet_flag, flagged_to_kick, bh_mass_msun, E_inject,
            v_kick / bh_props->kms_to_internal,
            pj->feedback_data.decoupling_delay_time * bh_props->time_to_yr *
                1.e-6,
            pj->feedback_data.cooling_shutoff_delay_time / dt, u_new / u_init,
            hydro_get_physical_internal_energy(pj, xpj, cosmo) /
                (bh_props->T_K_to_int * bh_props->temp_to_u_factor));
      }
      if (E_heat > 0.f) {
        message(
            "BH_HEAT_ADAF: z=%g bid=%lld pid=%lld state=%d jet=%d kick=%d "
            "mbh=%g Msun u=%g T=%g K "
            "Tvir=%g K",
            cosmo->z, bi->id, pj->id, bi->state, jet_flag, adaf_kick_flag,
            bh_mass_msun, pj->u, T_new / bh_props->T_K_to_int,
            T_vir / bh_props->T_K_to_int);
      }

      switch (bi->state) {
        case BH_states_quasar:
          message(
              "BH_KICK_QSO: z=%g bid=%lld mbh=%g Msun v_kick=%g km/s "
              "v_kick=%g T=%g K",
              cosmo->z, bi->id, bh_mass_msun,
              v_kick / bh_props->kms_to_internal, v_kick * cosmo->a,
              hydro_get_physical_internal_energy(pj, xpj, cosmo) /
                  (bh_props->T_K_to_int * bh_props->temp_to_u_factor));
          break;
        case BH_states_slim_disk:
          message(
              "BH_KICK_SLIM: z=%g bid=%lld mbh=%g Msun v_kick=%g km/s T=%g K",
              cosmo->z, bi->id, bh_mass_msun,
              v_kick / bh_props->kms_to_internal,
              hydro_get_physical_internal_energy(pj, xpj, cosmo) /
                  (bh_props->T_K_to_int * bh_props->temp_to_u_factor));
          break;
        case BH_states_adaf:
          if (jet_flag) {
            message(
                "BH_KICK_JET: z=%g bid=%lld mbh=%g Msun v_kick=%g km/s "
                "v_kick=%g T=%g",
                cosmo->z, bi->id, bh_mass_msun,
                v_kick / bh_props->kms_to_internal, v_kick * cosmo->a,
                hydro_get_physical_internal_energy(pj, xpj, cosmo) /
                    (bh_props->T_K_to_int * bh_props->temp_to_u_factor));
          } else {
            message(
                "BH_KICK_ADAF: z=%g bid=%lld pid=%lld mbh=%g Msun "
                "v_kick=%g km/s "
                "v_kick=%g u=%g T=%g",
                cosmo->z, bi->id, pj->id, bh_mass_msun,
                v_kick / bh_props->kms_to_internal, v_kick * cosmo->a, pj->u,
                hydro_get_physical_internal_energy(pj, xpj, cosmo) /
                    (bh_props->T_K_to_int * bh_props->temp_to_u_factor));
          }
          break;
      }
    }
#endif
  }

  if (swallow_flag) {
    /* IMPORTANT: The particle MUST NOT be swallowed.
     * We are taking a f_accretion from each particle, and then
     * kicking the rest. We used the swallow marker as a temporary
     * passer in order to remember which particles have been "nibbled"
     * so that we can kick them out.
     */
    black_holes_mark_part_as_not_swallowed(&pj->black_holes_data);
  }
}

#endif /* SWIFT_OBSIDIAN_BH_IACT_H */
