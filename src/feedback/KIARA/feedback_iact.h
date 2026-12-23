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
#ifndef SWIFT_KIARA_FEEDBACK_IACT_H
#define SWIFT_KIARA_FEEDBACK_IACT_H

/* Local includes */
#include "cooling.h"
#include "random.h"
#include "timestep_sync_part.h"
#include "tools.h"
#include "tracers.h"

#include <assert.h>

#define KIARA_WIND_LOG

/**
 * @brief Set direction of stellar feedback kick
 *
 * Random numbers are seeded with the gas particle's ID, so that each particle
 * kicked by a star in a given step gets its own direction (or sign).
 *
 * @param si Star particle.
 * @param pj Gas particle being kicked.
 * @param dx Comoving vector separating the particles (si - pj), with the
 * periodic wrapping already applied.
 * @param ti_current Current integer time value (for random numbers).
 * @param dir_flag Flag to choose direction: 0=random, 1=v x a, 2=outwards.
 * @param dir Direction of kick (returned).
 * @return The sign (+1 or -1) to apply to the direction (random for the
 * v x a direction, +1 otherwise).
 */
__attribute__((always_inline)) INLINE static float feedback_set_kick_direction(
    const struct spart *si, const struct part *pj, const float dx[3],
    const integertime_t ti_current, const int dir_flag, float *dir) {

  float kick_dir = 1.f;
  double random_number = 1.;

  switch (dir_flag) {
    /* Isotropic */
    case 0: {
      const double random_for_theta = random_unit_interval(
          pj->id, ti_current, random_number_isotropic_SNII_feedback_ray_theta);
      const double random_for_phi = random_unit_interval(
          pj->id, ti_current, random_number_isotropic_SNII_feedback_ray_phi);

      const float theta = acosf(2.f * random_for_theta - 1.f);
      const float phi = 2.f * M_PI * random_for_phi;

      dir[0] = sinf(theta) * cosf(phi);
      dir[1] = sinf(theta) * sinf(phi);
      dir[2] = cosf(theta);
      break;
    }

    /* Along the v x a direction */
    case 1: {
      dir[0] = pj->gpart->a_grav[1] * pj->gpart->v_full[2] -
               pj->gpart->a_grav[2] * pj->gpart->v_full[1];
      dir[1] = pj->gpart->a_grav[2] * pj->gpart->v_full[0] -
               pj->gpart->a_grav[0] * pj->gpart->v_full[2];
      dir[2] = pj->gpart->a_grav[0] * pj->gpart->v_full[1] -
               pj->gpart->a_grav[1] * pj->gpart->v_full[0];

      random_number = random_unit_interval(
          pj->id, ti_current, random_number_isotropic_SNII_feedback_ray_theta);
      kick_dir = (random_number > 0.5) ? 1.f : -1.f;
      break;
    }
    /* Outwards from star */
    case 2:
      dir[0] = -dx[0];
      dir[1] = -dx[1];
      dir[2] = -dx[2];
      break;

    default:
      error("dir_flag=%d but must be 0, 1, or 2", dir_flag);
      break;
  }

  return kick_dir;
}

/**
 * @brief Launch weight of a gas neighbour of a star (includes the mass).
 *
 * The weight is zero beyond kick_radius_over_h. Otherwise it is m_j W_ij,
 * or with sfr_weighted (use_sfr_weighted_launch, and at least one
 * star-forming neighbour) m_j W_ij SFR_j, zero for gas that does not form
 * stars. The launch probability is the weight over the sum of the weights,
 * so the SFR weighting does not depend on the unit system: winds are drawn
 * from the star-forming gas in proportion to its SFR (as in Simba), biased
 * towards the star, and from all nearby gas when none forms stars.
 *
 * @param pj gas particle.
 * @param wi SPH kernel weight at location of pj
 * @param ui Distance to pj in units of the star's smoothing length.
 * @param fb_props Properties of the feedback scheme.
 * @param sfr_weighted Use the SFR-weighted form.
 * @return The (mass-weighted) launch weight of pj.
 */
__attribute__((always_inline)) INLINE static float feedback_kernel_weight(
    const struct part *pj, const float wi, const float ui,
    const struct feedback_props *fb_props, const int sfr_weighted) {

  /* If it's beyond the kick radius, then the weighting is zero */
  if (ui >= fb_props->kick_radius_over_h) return 0.f;

  const float weight = hydro_get_mass(pj) * wi;
  if (!sfr_weighted) return weight;
  return (pj->sf_data.SFR > 0.f) ? weight * pj->sf_data.SFR : 0.f;
}

/**
 * @brief Density interaction between two particles (non-symmetric).
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param si First sparticle.
 * @param pj Second particle (not updated).
 * @param xpj Extra particle data (not updated).
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time value
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_feedback_density(const float r2, const float dx[3],
                                    const float hi, const float hj,
                                    struct spart *si, const struct part *pj,
                                    const struct xpart *xpj,
                                    const struct cosmology *cosmo,
                                    const struct feedback_props *fb_props,
                                    const integertime_t ti_current) {

  const float rho = hydro_get_comoving_density(pj);
  if (rho <= 0.f) return;

  /* Get the gas mass. */
  const float mj = hydro_get_mass(pj);

  /* Get r. */
  const float r = sqrtf(r2);

  /* Compute the kernel function */
  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;

  float wi;
  kernel_eval(ui, &wi);

  /* Add mass of pj to neighbour mass of si  */
  si->feedback_data.ngb_mass += mj;

  /* sum(mj * wj) */
  si->feedback_data.kernel_wt_sum += mj * wi;

  /* If pj is being kicked in this step, don't kick again */
  if (pj->feedback_data.kick_id > -1) return;

  /* Existing winds (decoupled) are not kicked again, so they do not take
   * part in the launch weights; they are still in kernel_wt_sum above, as
   * they still receive their share of the enrichment */
  if (pj->decoupled) return;

  /* Sum up the weights for normalizing the kernel later */
  const float wt = feedback_kernel_weight(pj, wi, ui, fb_props, 0);
  si->feedback_data.wind_wt_sum += wt;
  if (wt > 0.f) si->feedback_data.wind_ngb_mass += mj;
  if (fb_props->use_sfr_weighted_launch == 1)
    si->feedback_data.wind_wt_sum_sfr +=
        feedback_kernel_weight(pj, wi, ui, fb_props, 1);
}

/**
 * @brief First feedback preparation loop: select the gas particles to kick.
 *
 * Each eligible neighbour within kick_radius_over_h of the star is kicked
 * with probability mass_to_launch * w_j / sum(w), where the launched mass is
 * capped at max_frac_of_kernel_to_launch of the eligible neighbour mass. A
 * selected particle is tagged with the star's ID in kick_id; particles
 * already tagged by another star are skipped.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (si - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param si First (star) particle (not updated).
 * @param pj Second (gas) particle.
 * @param xpj Extra particle data (not updated).
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time (seeds the random numbers).
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_feedback_prep1(const float r2, const float dx[3],
                                  const float hi, const float hj,
                                  const struct spart *si, struct part *pj,
                                  const struct xpart *xpj,
                                  const struct cosmology *cosmo,
                                  const struct feedback_props *fb_props,
                                  const integertime_t ti_current) {

  /* No need to even check anything else if there is no mass or energy to launch
   */
  if (si->feedback_data.mass_to_launch <= 0.f) return;

  if (si->feedback_data.physical_energy_reservoir <= 0.f) return;

  /* No (eligible) mass surrounding the star, no kick */
  if (si->feedback_data.wind_wt_sum <= 0.f) return;

  /* A particle selected by more than one star is kicked by the one with
   * the largest ID (below), so the outcome does not depend on the order in
   * which the stars are processed. All selections are complete before
   * prep2 (hydro.prep1_ghost), so the losing star does not count it. */

  /* If pj is already a wind particle, don't kick again (that would reset
   * its decoupling timer and stream) */
  if (pj->decoupled) return;

  /* Get r. */
  const float r = sqrtf(r2);

  /* No kicks far away from the star */
  if (r >= fb_props->kick_radius_over_h * hi) return;

  /* Compute the kernel function */
  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;

  float wi;
  kernel_eval(ui, &wi);

  /* Launch weight (contains mj): by SFR if any neighbour forms stars */
  const int sfr_weighted = fb_props->use_sfr_weighted_launch == 1 &&
                           si->feedback_data.wind_wt_sum_sfr > 0.f;
  const float wt = feedback_kernel_weight(pj, wi, ui, fb_props, sfr_weighted);
  const float wt_sum = sfr_weighted ? si->feedback_data.wind_wt_sum_sfr
                                    : si->feedback_data.wind_wt_sum;

  /* No kick if weight is zero */
  if (wt <= 0.f) return;

  /* Total wind ngb mass in kernel */
  const float ngb_mass = si->feedback_data.wind_ngb_mass;

  /* Total mass to launch for this star particle */
  float mass_to_launch = si->feedback_data.mass_to_launch;

  /* Estimated number of particles to kick out of the kernel */
  const float mass_frac_to_launch = mass_to_launch / ngb_mass;

  if (mass_frac_to_launch > fb_props->max_frac_of_kernel_to_launch) {
    mass_to_launch = fb_props->max_frac_of_kernel_to_launch * ngb_mass;
  }

  /* Correct the weight term for the proper Bernoulli trial */
  const float wj = wt / hydro_get_mass(pj);

  /* Probability to swallow this particle */
  const float prob = mass_to_launch * wj / wt_sum;

  /* Draw a random number (both IDs, mixed non-linearly so that different
   * star-gas pairs do not share a number), up to max probability */
  const float rand = random_unit_interval_two_IDs(
      si->id, pj->id, ti_current, random_number_stellar_feedback_1);

  /* We kick! (unless a star with a larger ID also selected it) */
  if (rand < prob && si->id > pj->feedback_data.kick_id) {
    pj->feedback_data.kick_id = si->id;
  }

#ifdef KIARA_DEBUG_CHECKS
  message(
      "KICK_PROB: z=%g sid=%lld, gid=%lld, prob=%g, rand=%g, eta=%g, "
      "mlaunch=%g, "
      "m*=%g, wj=%g, wt_sum=%g, kicked? %d",
      cosmo->z, si->id, pj->id, prob, rand,
      si->feedback_data.mass_to_launch / si->mass_init,
      si->feedback_data.mass_to_launch, si->mass_init, wj,
      wt_sum, pj->feedback_data.kick_id == si->id);
#endif
}

/**
 * @brief Compile gas particles to be kicked by stellar feedback in this step,
 *
 *
 * @param r2 Distance squared from star i to gas j.
 * @param dx[3] x,y,z distance from star i to gas j.
 * @param hi Smoothing length of star.
 * @param hj Smoothing length of gas.
 * @param si First (star) particle.
 * @param pj Second (gas) particle (not updated).
 * @param xpj Extra particle data.
 * @param cosmo The cosmological model.
 * @param ti_current Current integer time.
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_feedback_prep2(const float r2, const float dx[3],
                                  const float hi, const float hj,
                                  struct spart *si, const struct part *pj,
                                  const struct xpart *xpj,
                                  const struct cosmology *cosmo,
                                  const integertime_t ti_current) {

  /* Remove mass from the mass_to_launch reservoir */
  if (pj->feedback_data.kick_id == si->id) {

    si->feedback_data.mass_to_launch -= hydro_get_mass(pj);
    si->feedback_data.total_mass_kicked += hydro_get_mass(pj);

    /* Work done on the particle */
    const float v2 =
        si->feedback_data.wind_velocity * si->feedback_data.wind_velocity;
    const double energy_phys = 0.5 * hydro_get_mass(pj) * v2 * cosmo->a2_inv;

    /* Remove energy used to kick particle from the SNII energy reservoir.
     * Kicks are of whole particles, so this can overdraw it: keep the
     * deficit (no launches until later SN energy has paid it back). */
    si->feedback_data.physical_energy_reservoir -= energy_phys;

    /* Keep track of how many particles launched */
    si->feedback_data.N_launched += 1;
  }
}

/**
 * @brief Kick and sometimes heat gas particle near a star,
 * if star has enough mass and energy for an ejection event.
 *
 * @param dx Comoving vector separating the particles (si - pj).
 * @param si First (star) particle (not updated).
 * @param pj Second (gas) particle.
 * @param xpj Extra particle data
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time used value for seeding random number
 * generator
 */
__attribute__((always_inline)) INLINE static void feedback_kick_gas_around_star(
    const float dx[3], const struct spart *si, struct part *pj,
    struct xpart *xpj, const struct cosmology *cosmo,
    const struct feedback_props *fb_props, const integertime_t ti_current) {

  if (pj->feedback_data.kick_id == si->id) {

    /* Need time-step for decoupling */
    const integertime_t ti_step = get_integer_timestep(pj->time_bin);
    const integertime_t ti_begin =
        get_integer_time_begin(ti_current - 1, pj->time_bin);

    /* TODO: Requires always having with_cosmology! */
    const double dt =
        cosmology_get_delta_time(cosmo, ti_begin, ti_begin + ti_step);

    /* Compute velocity and KE of wind event.
     * Note that xpj->v_full = a^2 * dx/dt, with x the comoving
     * coordinate. Therefore, a physical kick, dv, gets translated into a
     * code velocity kick, a * dv.
     */
    const float wind_velocity = si->feedback_data.wind_velocity;
    const float wind_velocity_phys = fabs(wind_velocity * cosmo->a_inv);
    float dir[3] = {0.f, 0.f, 0.f};
    const int dir_flag = fb_props->kick_direction_flag;
    const float dirsign =
        feedback_set_kick_direction(si, pj, dx, ti_current, dir_flag, dir);

    float norm = sqrtf(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);

    /* Zero normalization (should basically never happen); randomize direction
     */
    if (norm <= 0.f) {
      warning(
          "z=%g sid=%lld pid=%lld normalization of wind direction is "
          "zero!\n(x, y, z) "
          "= (%g, %g, %g); vw=%g. Randomizing direction.",
          cosmo->z, si->id, pj->id, dir[0], dir[1], dir[2],
          fabs(wind_velocity * cosmo->a_inv));
      /* Indexed draws: the plain (pj->id, stellar_feedback_2/3) numbers
       * are used for the hot-wind decision below */
      for (int k = 0; k < 3; k++)
        dir[k] = 2. * random_unit_interval_part_ID_and_index(
                          pj->id, k + 1, ti_current,
                          random_number_stellar_feedback_1) -
                 1.;
      norm = sqrtf(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
    }

    const float prefactor = dirsign * wind_velocity / norm;

    /* Do the kicks by updating the particle velocity. */
    xpj->v_full[0] += dir[0] * prefactor;
    xpj->v_full[1] += dir[1] * prefactor;
    xpj->v_full[2] += dir[2] * prefactor;

    /* Take particle out of subgrid ISM mode, so that its species (hence mu)
     * are those it leaves with */
    cooling_subgrid_exit(&pj->cooling_data, &xpj->cooling_data,
                         hydro_get_physical_density(pj, cosmo));

    /* DO WIND HEATING: cold winds are at cold_wind_temperature_K for the
     * particle's own mean molecular weight (the one the cooling uses), or
     * keep their own temperature if it is 0 */
    double u_new =
        (fb_props->cold_wind_temperature > 0.f)
            ? fb_props->cold_wind_temperature *
                  fb_props->temp_to_u_factor_mu1 * cooling_get_inverse_mu(xpj)
            : hydro_get_physical_internal_energy(pj, xpj, cosmo);
    if (!fb_props->use_firehose_model) {
      float galaxy_stellar_mass = si->galaxy_data.stellar_mass;

      if (galaxy_stellar_mass < fb_props->minimum_galaxy_stellar_mass) {
        galaxy_stellar_mass = fb_props->minimum_galaxy_stellar_mass;
      }
      const float galaxy_stellar_mass_Msun =
          galaxy_stellar_mass * fb_props->mass_to_solar_mass;

      /* Based on Pandya et al 2022 FIRE results */
      float pandya_slope = 0.f;
      if (galaxy_stellar_mass_Msun > 3.16e10) {
        pandya_slope = -2.1f;
      } else {
        pandya_slope = -0.1f;
      }

      /* 0.2511886 = pow(10., -0.6) */
      const float f_warm =
          0.2511886f * pow(galaxy_stellar_mass_Msun / 3.16e10f, pandya_slope);
      /* additional 10% removed for cold phase */
      const float hot_wind_fraction = max(0.f, 0.9f - f_warm);
      const float rand_for_hot = random_unit_interval(
          pj->id, ti_current, random_number_stellar_feedback_2);
      const float rand_for_spread = random_unit_interval(
          pj->id, ti_current, random_number_stellar_feedback_3);

      /* If selected, heat the particle */
      const double u_wind = 0.5 * wind_velocity_phys * wind_velocity_phys;
      if (rand_for_hot < hot_wind_fraction &&
          fb_props->hot_wind_internal_energy > u_wind) {
        u_new = (fb_props->hot_wind_internal_energy - u_wind) *
                (0.5 + rand_for_spread);
        u_new += hydro_get_physical_internal_energy(pj, xpj, cosmo);
      }
    }

    /* Set the wind particle internal energy */
    hydro_set_physical_internal_energy(pj, xpj, cosmo, u_new);
    hydro_set_drifted_physical_internal_energy(pj, cosmo, NULL, u_new);

#ifdef FIREHOSE_DEBUG_CHECKS
    /* For firehose model, set initial radius of stream */
    if (si->feedback_data.firehose_radius_stream <= 0.f) {
      error(
          "Firehose error: firehose_radius_stream <= 0. sid=%lld "
          "pid=%lld Rstream=%g",
          si->id, pj->id, si->feedback_data.firehose_radius_stream);
    }
#endif

    pj->chemistry_data.radius_stream = si->feedback_data.firehose_radius_stream;
    pj->chemistry_data.exchanged_mass = 0.f;

    /* FINISH UP FEEDBACK */
    /* Turn off any star formation in wind particle.
     * Record exp factor of when this particle was last ejected as -SFR. */
    pj->sf_data.SFR = -cosmo->a;

    /* Update the signal velocity of the particle based on the velocity kick,
      wind_velocity must be PHYSICAL passed into this function */
    hydro_set_v_sig_based_on_velocity_kick(pj, cosmo, wind_velocity_phys);

    /* Impose maximal viscosity */
    hydro_diffusive_feedback_reset(pj);

    /* Synchronize the particle on the timeline */
    timestep_sync_part(pj);

    if (fb_props->wind_decouple_time_factor > 0.f) {
      /* Decouple the particles from the hydrodynamics */
      pj->feedback_data.decoupling_delay_time =
          dt + fb_props->wind_decouple_time_factor *
                   cosmology_get_time_since_big_bang(cosmo, cosmo->a);
      pj->decoupled = 1;
      pj->feedback_data.jet_decoupled = 0;
      pj->feedback_data.decoupled_time = 0.f;
      /* Escape length: the launch kernel, or the initial stream radius,
       * which scales with the galaxy size (and is >= the star's kernel) */
      const float escape_length =
          (fb_props->recouple_escape_length == 1 &&
           si->feedback_data.firehose_radius_stream > 0.f)
              ? si->feedback_data.firehose_radius_stream
              : kernel_gamma * pj->h;
      pj->feedback_data.escape_crossing_time =
          (wind_velocity_phys > 0.f)
              ? escape_length * cosmo->a / wind_velocity_phys
              : 0.f;
    } else {
      pj->feedback_data.decoupling_delay_time = 0.f;
      pj->decoupled = 0;
    }

    /* TODO: Move to chemistry module */
    pj->chemistry_data.diffusion_coefficient = 0.f;

    pj->feedback_data.number_of_times_decoupled += 1;
    xpj->feedback_data.bh_launch_type = 0;

    /* Record the launch for the optional wind recoupling log */
    if (fb_props->wind_recouple_log_fraction > 0.f) {
      xpj->feedback_data.bh_launch_pos[0] = pj->x[0];
      xpj->feedback_data.bh_launch_pos[1] = pj->x[1];
      xpj->feedback_data.bh_launch_pos[2] = pj->x[2];
      xpj->feedback_data.bh_launch_time = cosmo->time;
      xpj->feedback_data.bh_launch_type = 3;
    }

    /* Kicked and handled */
    pj->feedback_data.kick_id = -1;

#ifdef KIARA_WIND_LOG
    /** Log the wind event.
     * z starid gasid dt M* vkick vkx vky vkz h x y z vx vy vz T rho v_sig tdec
     * Ndec Z
     */
    const float length_convert = cosmo->a * fb_props->length_to_kpc;
    const float velocity_convert = cosmo->a_inv / fb_props->kms_to_internal;
    const float rho_convert = cosmo->a3_inv * fb_props->rho_to_n_cgs;
    const float u_convert =
        cosmo->a_factor_internal_energy /
        (fb_props->temp_to_u_factor_mu1 * cooling_get_inverse_mu(xpj));
    /* Collect information about galaxy that the particle belongs to */
    const float galaxy_mstar = si->galaxy_data.stellar_mass;
    const float galaxy_ssfr = si->galaxy_data.specific_sfr;

    message(
        "WIND_LOG z=%.5f sid=%lld mlaunch=%g mkicked=%g Nkicked=%g zbirth=%g "
        "M*=%g sSFR=%g pid=%lld vw=%g vwx=%g vwy=%g vwz=%g h=%g x=%g "
        "y=%g z=%g vx=%g vy=%g vz=%g "
        "T=%g nH=%g tdel=%g Ndec=%d fZ=%g",
        cosmo->z, si->id,
        si->feedback_data.mass_to_launch * fb_props->mass_to_solar_mass,
        si->feedback_data.total_mass_kicked * fb_props->mass_to_solar_mass,
        si->feedback_data.total_mass_kicked / si->mass,
        1.f / si->birth_scale_factor - 1.f,
        galaxy_mstar * fb_props->mass_to_solar_mass,
        galaxy_ssfr / fb_props->time_to_yr, pj->id,
        fabs(wind_velocity) * velocity_convert,
        prefactor * dir[0] * velocity_convert,
        prefactor * dir[1] * velocity_convert,
        prefactor * dir[2] * velocity_convert, pj->h * length_convert,
        pj->x[0] * length_convert, pj->x[1] * length_convert,
        pj->x[2] * length_convert, xpj->v_full[0] * velocity_convert,
        xpj->v_full[1] * velocity_convert, xpj->v_full[2] * velocity_convert,
        hydro_get_comoving_internal_energy(pj, xpj) * u_convert,
        pj->rho * rho_convert,
        pj->feedback_data.decoupling_delay_time * fb_props->time_to_Myr,
        pj->feedback_data.number_of_times_decoupled,
        pj->chemistry_data.metal_mass_fraction_total);
#endif
  }
}

/**
 * @brief Feedback interaction between two particles (non-symmetric).
 * Used for updating properties of gas particles neighbouring a star particle
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (si - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param si First (star) particle (not updated).
 * @param pj Second (gas) particle.
 * @param xpj Extra particle data
 * @param cosmo The cosmological model.
 * @param hydro_props Properties of the hydro scheme.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time used value for seeding random number
 * generator
 */
__attribute__((always_inline)) INLINE static void
feedback_do_chemical_enrichment_of_gas_around_star(
    const float r2, const float dx[3], const float hi, const float hj,
    const struct spart *si, struct part *pj, struct xpart *xpj,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const integertime_t ti_current) {

  /* Nothing to distribute */
  if (si->feedback_data.mass <= 0.f || si->feedback_data.kernel_wt_sum <= 0.f)
    return;

  /* Gas particle density */
  const float rho_j = hydro_get_comoving_density(pj);
  if (rho_j <= 0.f) return;

  /* Get r. */
  const float r = sqrtf(r2);

  /* Compute the kernel function */
  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;
  float wi;
  kernel_eval(ui, &wi);

  const double current_mass = hydro_get_mass(pj);
  /* Compute weighting for distributing feedback quantities.
   * f = (mi * wi) / sum(mj * wj) */
  float Omega_frac = current_mass * wi / si->feedback_data.kernel_wt_sum;

  /* Never apply feedback if Omega_frac is bigger than or equal to unity */
  if (Omega_frac < 0.f || (Omega_frac > 1.f && ui < 1.f)) {
    warning(
        "Invalid fraction of material to distribute for star ID=%lld "
        "Omega_frac=%e count since last enrich=%d kernel_wt_sum=%g "
        "wi=%g rho_j=%g",
        si->id, Omega_frac, si->count_since_last_enrichment,
        si->feedback_data.kernel_wt_sum, wi, rho_j);
    Omega_frac = 0.f;
    // if (Omega_frac < 0.f || (Omega_frac > 1.01f && ui < 1.f)) {
    //   error("Omega_frac negative or too large! aborting");
    // }

    Omega_frac = fmin(Omega_frac, 1.f);
  }

  /* ------ Handle mass from SN explosions ------ */

  /* Update particle mass */
  double delta_mass = si->feedback_data.mass * Omega_frac;
  double new_mass = current_mass + delta_mass;
  const double max_new_mass = current_mass * fb_props->max_mass_increase_factor;

  if (new_mass > max_new_mass) {
    /* Limit the mass growth and any other quantity below */
    delta_mass = max_new_mass - current_mass;
    Omega_frac = delta_mass / si->feedback_data.mass;

    new_mass = current_mass + delta_mass;

#ifdef KIARA_DEBUG_CHECKS
    warning("New mass %g exceeds maximum %g for particle id=%lld --- limiting!",
            new_mass, max_new_mass, pj->id);
#endif
  }

  hydro_set_mass(pj, new_mass);

  /* Inverse of the new mass */
  const double new_mass_inv = 1. / new_mass;

  /* ------ Energy from SN explosions ------ */

  if (si->feedback_data.energy > 0.f) {
    /* Update particle energy */
    double injected_energy = si->feedback_data.energy * Omega_frac;

    /* Compute the current thermal energy */
    const double current_thermal_energy =
        current_mass * hydro_get_physical_internal_energy(pj, xpj, cosmo);

    /* To check overheating */
    const double current_u_phys = current_thermal_energy / current_mass;

    /* Check if we are gonna blow up */
    double new_u_phys = current_u_phys + injected_energy * new_mass_inv;

    const double max_new_u_phys =
        fb_props->max_energy_increase_factor * current_u_phys;

    /* PHYSICAL comparison */
    if (new_u_phys > max_new_u_phys) {

      injected_energy =
          max_new_u_phys * new_mass - current_u_phys * current_mass;

      /* Make sure the injected energy doesn't decrease */
      if (injected_energy < 0.) injected_energy = 0.;

#ifdef KIARA_DEBUG_CHECKS
      warning(
          "Injected energy %g exceeds maximum %g for particle id=%lld"
          " --- limiting!",
          new_u_phys, max_new_u_phys, pj->id);
#endif
    }

    const double new_thermal_energy = current_thermal_energy + injected_energy;

    /* Update after momentum conservation and limiting */
    new_u_phys = new_thermal_energy * new_mass_inv;

    /* Do we want to move things off of the ISM if there is sufficient heating?
     */
    if (fb_props->SNIa_add_heat_to_ISM) {

      if (pj->cooling_data.subgrid_temp > 0.f &&
          pj->cooling_data.subgrid_fcold > 0.f) {

        /* 0.8125 is 1/mu for a fully neutral gas with XH=0.75;
         * approximate but good enough */
        const double u_cold_phys = 0.8125 * pj->cooling_data.subgrid_temp *
                                   fb_props->temp_to_u_factor_mu1;

        /* The particle's u is the mass-weighted mix of the two phases,
         * u = f_c u_cold + (1 - f_c) u_warm, so recover u_warm from it.
         * Turning a mass fraction df of cold gas into warm gas costs
         * df (u_warm - u_cold) per unit particle mass. */
        const double f_c = pj->cooling_data.subgrid_fcold;
        const double u_warm_phys =
            (f_c < 1.) ? (current_u_phys - f_c * u_cold_phys) / (1. - f_c)
                       : current_u_phys;
        const double delta_u_ISM_phys = u_warm_phys - u_cold_phys;
        const double du_phys = new_u_phys - current_u_phys;

        /* Use the extra heat to evaporate cold gas, at most all of it. The
         * heat stays in the particle (new_u_phys), which is the mixture
         * energy after the evaporation. */
        if (du_phys > 0.) {
          const double u_phys_tol =
              fb_props->SNIa_add_heat_to_ISM_tolerance * current_u_phys;

          double f_evap = f_c;
          if (delta_u_ISM_phys > u_phys_tol) {
            f_evap = min(du_phys / delta_u_ISM_phys, f_c);
          }

          if (f_evap > 0.) {
            pj->cooling_data.subgrid_fcold -= f_evap;

            if (pj->cooling_data.subgrid_fcold <= 0.f) {
              /* All cold gas evaporated (so is its H2) */
              cooling_subgrid_exit(&pj->cooling_data, &xpj->cooling_data,
                                   hydro_get_physical_density(pj, cosmo));
            }
          }
        }
      }
    }

    hydro_set_physical_internal_energy(pj, xpj, cosmo, new_u_phys);
    hydro_set_drifted_physical_internal_energy(pj, cosmo, /*pfloor=*/NULL,
                                               new_u_phys);
  } /* si->feedback_data.energy > 0.f */

  /* ------ Handle metal injection from SN explosions ------ */

  /* The total metallicity gets all of the ejected metals (chem5's total,
   * tracked elements or not; gas phase, without the dust formed) */
  pj->chemistry_data.metal_mass_fraction_total =
      (pj->chemistry_data.metal_mass_fraction_total * current_mass +
       si->feedback_data.total_metal_mass * Omega_frac) *
      new_mass_inv;

  /* Update mass fraction of each tracked element  */
  for (int elem = 0; elem < chemistry_element_count; elem++) {
    const double current_metal_mass =
        pj->chemistry_data.metal_mass_fraction[elem] * current_mass;
    const double delta_metal_mass =
        si->feedback_data.metal_mass[elem] * Omega_frac;
    const double new_metal_mass = current_metal_mass + delta_metal_mass;

    pj->chemistry_data.metal_mass_fraction[elem] =
        new_metal_mass * new_mass_inv;
  }

#if COOLING_GRACKLE_MODE >= 2
  /* Kernel-weighted share of the SNe that went off in the star */
  pj->feedback_data.SNe_ThisTimeStep +=
      si->feedback_data.SNe_ThisTimeStep * Omega_frac;
  pj->feedback_data.SNe_ThisTimeStep =
      fmax(pj->feedback_data.SNe_ThisTimeStep, 0.);

#if KIARA_DUST_N_BINS > 0
  /* The gas's dust in each material and size bin, plus the star's dust with
   * the size spectrum of its channel (SNII or AGB) */
  const double *source_shape =
      fb_props->dust_source_shape[si->feedback_data.dust_source_agb];
  double bin_mass[KIARA_DUST_N_MATERIALS][KIARA_DUST_N_BINS];
  const double carbon_before =
      pj->cooling_data.dust_mass_fraction[dust_element_C] *
      pj->cooling_data.dust_mass;
  kiara_dust_bin_masses(pj->cooling_data.dust_size_distribution,
                        pj->cooling_data.dust_mass,
                        pj->cooling_data.dust_mass_fraction[dust_element_C],
                        fb_props->dust_source_shape[0], bin_mass);
  {
    double delta_C = 0., delta_sil = 0.;
    for (int d = 0; d < dust_element_count; d++) {
      const double delta = si->feedback_data.delta_dust_mass[d] * Omega_frac;
      if (d == dust_element_C)
        delta_C += delta;
      else
        delta_sil += delta;
    }
    for (int b = 0; b < KIARA_DUST_N_BINS; b++) {
      bin_mass[kiara_dust_carbonaceous][b] += delta_C * source_shape[b];
      bin_mass[kiara_dust_silicate][b] += delta_sil * source_shape[b];
    }
  }
#endif

  /* Spread dust ejecta to gas */
  for (int d = 0; d < dust_element_count; d++) {
    const double current_dust_mass =
        pj->cooling_data.dust_mass_fraction[d] * pj->cooling_data.dust_mass;
    const double delta_dust_mass =
        si->feedback_data.delta_dust_mass[d] * Omega_frac;

    /* at the moment this stores the mass (not mass frac) in each elem */
    pj->cooling_data.dust_mass_fraction[d] =
        (current_dust_mass + delta_dust_mass);
  }

  /* Sum up each element to get total new dust mass */
  pj->cooling_data.dust_mass = 0.;
  for (int d = 0; d < dust_element_count; d++) {
    pj->cooling_data.dust_mass += pj->cooling_data.dust_mass_fraction[d];
  }

  /* Compute inverse of new dust mass (a denormal dust mass counts as none,
   * as with the flush-to-zero of -ffast-math builds) */
  if (pj->cooling_data.dust_mass >= FLT_MIN) {
    const double dust_mass_inv = 1. / pj->cooling_data.dust_mass;

    /* Divide by new dust mass to get the fractions */
    for (int d = 0; d < dust_element_count; d++) {
      pj->cooling_data.dust_mass_fraction[d] *= dust_mass_inv;
    }

    /* Check for inconsistency */
    if (pj->cooling_data.dust_mass > 0.2f * pj->mass) {
      for (int d = 0; d < dust_element_count; d++) {
        const int elem = chemistry_element_of_dust(d);
        message("DUST EXCEEDS MASS id=%lld elem=%d mZ=%g md=%g delta=%g \n",
                pj->id, elem,
                pj->chemistry_data.metal_mass_fraction[elem] * pj->mass,
                pj->cooling_data.dust_mass_fraction[d] *
                    pj->cooling_data.dust_mass,
                si->feedback_data.delta_dust_mass[d] * Omega_frac);
      }
      warning("TOTAL DUST EXCEEDS MASS mgas=%g  mdust=%g\n", pj->mass,
              pj->cooling_data.dust_mass);
    }
  } else {
    /* For some reason the dust mass is zero or negative */
    for (int d = 0; d < dust_element_count; d++) {
      pj->cooling_data.dust_mass_fraction[d] = 0.f;
    }
  }

#if KIARA_DUST_N_BINS > 0
  /* The new size distribution, rescaled to the new dust of each material */
  {
    const double dust = (pj->cooling_data.dust_mass >= FLT_MIN)
                            ? pj->cooling_data.dust_mass
                            : 0.;
    const double f_C = pj->cooling_data.dust_mass_fraction[dust_element_C];
    const double m_material[KIARA_DUST_N_MATERIALS] = {f_C * dust,
                                                       (1. - f_C) * dust};
    kiara_dust_set_distribution(pj->cooling_data.dust_size_distribution,
                                bin_mass, m_material, source_shape);

    /* The star's carbon dust is not aromatic: it dilutes the aromatic share */
    if (fb_props->dust_aromatic_tracking &&
        m_material[kiara_dust_carbonaceous] > carbon_before)
      pj->cooling_data.dust_aromatic_fraction *=
          (float)(fmax(carbon_before, 0.) /
                  m_material[kiara_dust_carbonaceous]);
  }
#endif

#endif

  /* Make sure that X + Y + Z + D = 1 (Z is gas-phase only). Done after the
   * dust ejecta above so that the updated dust mass is used. */
  const float Y_He =
      pj->chemistry_data.metal_mass_fraction[chemistry_element_He];
  const float Z = pj->chemistry_data.metal_mass_fraction_total;
#if COOLING_GRACKLE_MODE >= 2
  const float D = pj->cooling_data.dust_mass * new_mass_inv;
#else
  const float D = 0.f;
#endif
  const float X_H = 1.f - Y_He - Z - D;

  if (X_H < 0.f || X_H > 1.f) {
    for (int elem = 0; elem < chemistry_element_count; elem++) {
      warning("\telem[%d] is %g", elem,
              pj->chemistry_data.metal_mass_fraction[elem]);
    }

    error(
        "Hydrogen fraction exeeds unity or is negative for"
        " particle id=%lld due to stellar feedback (dust fraction %g).",
        pj->id, D);
  }

  pj->chemistry_data.metal_mass_fraction[chemistry_element_H] = X_H;
}

/**
 * @brief Feedback interaction between two particles (non-symmetric).
 * Used for updating properties of gas particles neighbouring a star particle
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (si - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param si First (star) particle (not updated).
 * @param pj Second (gas) particle.
 * @param xpj Extra particle data
 * @param cosmo The cosmological model.
 * @param hydro_props Properties of the hydro scheme.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time used value for seeding random number
 * generator
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_feedback_apply(
    const float r2, const float dx[3], const float hi, const float hj,
    const struct spart *si, struct part *pj, struct xpart *xpj,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const integertime_t ti_current) {

  /* Decoupled particles are enriched like the others (they are in
   * kernel_wt_sum); they are never kicked, as prep1 skips them */

  /* Do chemical enrichment of gas, metals and dust from star */
  feedback_do_chemical_enrichment_of_gas_around_star(
      r2, dx, hi, hj, si, pj, xpj, cosmo, hydro_props, fb_props, ti_current);

  /* Do kinetic wind feedback */
  feedback_kick_gas_around_star(dx, si, pj, xpj, cosmo, fb_props, ti_current);

#if COOLING_GRACKLE_MODE >= 2
  /* NOT USED: Compute G0 contribution from star to the gas particle in Habing
  units of
   * 1.6e-3 erg/s/cm^2. Note that this value includes the 4*pi geometric factor
  if (0) {
    const float length_to_physical_cm = cosmo->a * fb_props->length_to_kpc
  * 3.08567758e21f;
    // Compute a softened distance from star to gas particle
    const double r2_in_cm = (r2 + 0.01*hi*hi) * length_to_physical_cm *
  length_to_physical_cm; const double r_in_cm = sqrt(r2_in_cm);

    // Compute self-shielding from H2, from Schauer et al. 2015 eq 8,9
    // H attenuation factor
    const double NH_cgs = hydro_get_physical_density(pj, cosmo) *
  fb_props->rho_to_n_cgs * r_in_cm; const double xH = NH_cgs / 2.85e23; const
  double fH_shield = pow(1.f+xH,-1.62) * exp(-0.149*xH);
    // H2 attenuation factor
    const double NH2_cgs = pj->sf_data.H2_fraction * NH_cgs;
    const double DH2_cgs = 1.e-5 *
  sqrt(2.*1.38e-16*cooling_get_subgrid_temperature(pj, xpj) / 3.346e-24); const
  double xH2 = NH2_cgs / 8.465e13; const double fH2_shield =
  0.9379/pow(1.f+xH2/DH2_cgs,1.879) + 0.03465/pow(1.f+xH2,0.473) *
  exp(-2.293e-4*sqrt(1+xH2));
    //message("G0 shield: r=%g xH2=%g xH=%g fH2=%g
  fH=%g\n",r_in_cm/3.086e21,xH2,xH,fH2_shield,fH_shield);

    if (si->feedback_data.lum_habing > -10.) {
      pj->chemistry_data.G0 += fH2_shield * fH_shield *
  pow(10.,si->feedback_data.lum_habing) / (1.6e-3 * r2_in_cm);
    }
  }*/
#endif
}

#endif /* SWIFT_KIARA_FEEDBACK_IACT_H */
