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
#ifndef SWIFT_FEEDBACK_KIARA_H
#define SWIFT_FEEDBACK_KIARA_H

#include "cosmology.h"
#include "engine.h"
#include "error.h"
#include "feedback_properties.h"
#include "hydro_properties.h"
#include "part.h"
#include "star_formation.h"
#include "timers.h"
#include "timestep_sync.h"
#include "timestep_sync_part.h"
#include "units.h"

#include <stdint.h>
#include <string.h>
#include <strings.h>

double feedback_get_lum_from_star_particle(
    const struct spart *sp, double age, const struct feedback_props *fb_props);
void feedback_get_ejecta_from_star_particle(
    const struct spart *sp, double age, const struct feedback_props *fb_props,
    double dt, double *N_SNe, double *ejecta_energy, double *SN_energy,
    double *SN_energy_thermal, double *ejecta_mass, double *ejecta_unprocessed,
    double ejecta_metal_mass[chem5_element_count]);
void feedback_dust_production_condensation(
    struct spart *sp, double star_age, const struct feedback_props *fb_props);
double feedback_life_time(const struct feedback_props *fb_props, const double m,
                          const double z);
double feedback_imf(const struct feedback_props *fb_props, const double m);
void feedback_set_turnover_mass(const struct feedback_props *fb_props,
                                const double z, double *LFLT2);
double feedback_get_turnover_mass(const struct feedback_props *fb_props,
                                  const double t, const double z);
void feedback_prepare_interpolation_tables(
    const struct feedback_props *fb_props);

/**
 * @brief Check that a double is finite (not NaN or inf) from its bits.
 *
 * isnan()/isfinite() are folded to constants under -ffast-math
 * (-ffinite-math-only), so test the exponent bits directly instead.
 *
 * @param x The value to check.
 * @return 1 if x is finite, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int feedback_double_is_finite(
    const double x) {
  uint64_t bits;
  memcpy(&bits, &x, sizeof(bits));
  return ((bits >> 52) & 0x7ff) != 0x7ff;
}

/**
 * @brief Set the flags and reset the wind quantities of a particle that
 * recouples.
 *
 * Clears the decoupling and cooling shut-off times and the stream radius,
 * resets the subgrid ISM properties and syncs the particle on the timeline.
 *
 * @param p The #part to consider.
 * @param xp The #xpart to consider.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void feedback_recouple_set_flags(
    struct part *p, struct xpart *xp, const struct cosmology *cosmo) {

  p->feedback_data.decoupling_delay_time = 0.f;
  p->feedback_data.decoupled_time = 0.f;
  p->feedback_data.escape_crossing_time = 0.f;
  p->feedback_data.cooling_shutoff_delay_time = 0.f;
  p->feedback_data.jet_decoupled = 0;
  p->decoupled = 0;
  p->chemistry_data.radius_stream = 0.f;

  /* Reset subgrid properties */
  cooling_subgrid_exit(&p->cooling_data, &xp->cooling_data,
                       hydro_get_physical_density(p, cosmo));

  /* Make sure to sync the newly coupled part on the timeline */
  timestep_sync_part(p);
}

/**
 * @brief Recouple wind particles.
 *
 * @param p The #part to consider.
 * @param xp The #xpart to consider.
 * @param e The #engine.
 * @param with_cosmology Is this a cosmological simulation?
 * @param cosmo The cosmology of the simulation.
 * @param fb_props The #feedback_props feedback parameters.
 */
__attribute__((always_inline)) INLINE static void feedback_recouple_part(
    struct part *p, struct xpart *xp, const struct engine *e,
    const int with_cosmology, const struct cosmology *cosmo,
    const struct feedback_props *fb_props) {

  double dt_part;
  if (p->feedback_data.cooling_shutoff_delay_time > 0.f || p->decoupled) {
    /* Get particle time-step */
    const integertime_t ti_step = get_integer_timestep(p->time_bin);
    const integertime_t ti_begin =
        get_integer_time_begin(e->ti_current - 1, p->time_bin);
    if (with_cosmology) {
      dt_part =
          cosmology_get_delta_time(e->cosmology, ti_begin, ti_begin + ti_step);
    } else {
      dt_part = get_timestep(p->time_bin, e->time_base);
    }

    /* Decrement cooling shutoff time. Its expiry only turns cooling back
     * on: a particle that is also decoupled (e.g. a BH wind) stays
     * decoupled until its own recoupling criteria below are met. */
    if (p->feedback_data.cooling_shutoff_delay_time > 0.f) {
      p->feedback_data.cooling_shutoff_delay_time -= dt_part;
      if (p->feedback_data.cooling_shutoff_delay_time < 0.f) {
        p->feedback_data.cooling_shutoff_delay_time = 0.f;
      }
    }

    /* Handle decoupled particles */
    if (p->decoupled) {
      /* Decrement the counter */
      p->feedback_data.decoupling_delay_time -= dt_part;
      p->feedback_data.decoupled_time += dt_part;

      /**
       * Recouple under these conditions (and (4) escape time and (5) bound
       * in a BH kernel, below):
       * (1) Below the density threshold (ambient density, see below).
       * (2) If the stream radius is negative.
       * (3) If the timer runs out within the next step (the remaining delay
       *     is at most the current step, the timer's resolution; waiting for
       *     it in state 2, on the much shorter hydro step of a fast wind,
       *     took tens of tiny steps). A jet particle then also has to be
       *     outside the ISM or no longer highly supersonic: recoupling a
       *     ~5000 km/s particle inside dense gas can drive a runaway in the
       *     viscous heating.
       */
      const double rho_nH_cgs =
          hydro_get_physical_density(p, cosmo) * fb_props->rho_to_n_cgs;
      const double rho_recouple_cgs = fb_props->recouple_density_factor *
                                      fb_props->recouple_ism_density_nH_cgs;

      /* The density criteria use the density of the coupled neighbours (from
       * the firehose ambient sums, before its cap): the SPH density includes
       * the other wind particles, and a group of them keeps each other above
       * any threshold. Without ambient sums, the SPH density as before. */
      const double rho_amb_nH_cgs =
          (p->chemistry_data.rho_ambient_full >= 0.f)
              ? p->chemistry_data.rho_ambient_full * cosmo->a3_inv *
                    fb_props->rho_to_n_cgs
              : rho_nH_cgs;

      /* (4) Escape time: a non-jet wind still, or again, in ambient gas
       * above recouple_escape_nH_cgs (by default ISM density; 0 = anywhere)
       * after recouple_escape_kernels escape crossing times (over the launch
       * kernel or the initial stream radius, see recouple_escape_length)
       * either never left the galaxy (e.g. slow BH winds) or has stalled or
       * fallen back (a fountain), so it is no longer an outflow */
      const int escape_recouple =
          (fb_props->recouple_escape_kernels > 0.f &&
           p->feedback_data.escape_crossing_time > 0.f &&
           !p->feedback_data.jet_decoupled &&
           p->feedback_data.decoupled_time >
               fb_props->recouple_escape_kernels *
                   p->feedback_data.escape_crossing_time &&
           (fb_props->recouple_escape_nH_cgs <= 0.f ||
            rho_amb_nH_cgs > fb_props->recouple_escape_nH_cgs));

      int timer_recouple = (p->feedback_data.decoupling_delay_time <= dt_part);
      if (timer_recouple && p->feedback_data.jet_decoupled) {
        int jet_ok = (rho_nH_cgs < fb_props->jet_recouple_nH_cgs);

        /* Mach number relative to the ambient (non-stream) gas, only if
         * there is any; a jet among other jet particles has v_ambient = v */
        if (!jet_ok && p->chemistry_data.w_ambient > 0.f) {
          float v_rel2 = 0.f;
          for (int k = 0; k < 3; k++) {
            const float dv_k = p->v[k] - p->chemistry_data.v_ambient[k];
            v_rel2 += dv_k * dv_k;
          }
          const float v_rel_phys = sqrtf(v_rel2) * cosmo->a_inv;
          const float c_s_phys =
              cosmo->a_factor_sound_speed *
              sqrtf(p->chemistry_data.u_ambient * hydro_gamma *
                    hydro_gamma_minus_one);
          jet_ok = (v_rel_phys < fb_props->jet_recouple_mach * c_s_phys);
        }
        timer_recouple = jet_ok;
      }

      /* (5) A non-jet wind bound in a BH kernel (flagged by the BH feedback
       * loop, ObsidianAGN:recouple_bound_kernel_winds) */
      const int bh_bound_recouple =
          (p->feedback_data.escape_crossing_time < 0.f);

      const int recouple = (timer_recouple ||
                            p->chemistry_data.radius_stream < 0.f ||
                            rho_amb_nH_cgs < rho_recouple_cgs ||
                            escape_recouple || bh_bound_recouple);

      const int reason = (timer_recouple ? 1 : 0) +
                         (p->chemistry_data.radius_stream < 0.f ? 2 : 0) +
                         (rho_amb_nH_cgs < rho_recouple_cgs ? 4 : 0) +
                         (escape_recouple ? 8 : 0) +
                         (bh_bound_recouple ? 16 : 0);

      /* Optional log of a sample (by ID hash) of all wind recouplings, when
       * decided */
      const unsigned long long id_hash =
          ((unsigned long long)p->id * 2654435761ULL) % 4294967296ULL;
      if (recouple && p->decoupled == 1 &&
          fb_props->wind_recouple_log_fraction > 0.f &&
          (double)id_hash <
              fb_props->wind_recouple_log_fraction * 4294967296.) {
        const int type = xp->feedback_data.bh_launch_type;
        double d2 = 0.;
        for (int k = 0; k < 3; k++) {
          double dx = p->x[k] - xp->feedback_data.bh_launch_pos[k];
          const double box = e->s->dim[k];
          if (dx > 0.5 * box) dx -= box;
          if (dx < -0.5 * box) dx += box;
          d2 += dx * dx;
        }
        float v_rel2 = 0.f;
        if (p->chemistry_data.w_ambient > 0.f) {
          for (int k = 0; k < 3; k++) {
            const float dv_k = p->v[k] - p->chemistry_data.v_ambient[k];
            v_rel2 += dv_k * dv_k;
          }
        }
        const float u_phys = hydro_get_physical_internal_energy(p, xp, cosmo);
        const float m = hydro_get_mass(p);
        message(
            "WIND_RECOUPLE: z=%.4f id=%lld type=%d reason=%d fexch=%.3g "
            "t_dec=%.4g Myr dist=%.4g pkpc v_rel=%.4g km/s nH=%.3g "
            "nHamb=%.3g T=%.3g m=%.4g",
            cosmo->z, p->id, type, reason,
            (m > 0.f) ? p->chemistry_data.exchanged_mass / m : 0.f,
            p->feedback_data.decoupled_time * fb_props->time_to_Myr,
            type > 0 ? sqrt(d2) * cosmo->a * fb_props->length_to_kpc : -1.,
            sqrtf(v_rel2) * cosmo->a_inv / fb_props->kms_to_internal,
            rho_nH_cgs, rho_amb_nH_cgs, u_phys / fb_props->temp_to_u_factor,
            m * fb_props->mass_to_solar_mass);
      }

      /* Optional log of where and why BH-launched particles recouple */
      if (recouple && p->decoupled != 1 && fb_props->bh_recouple_log &&
          (xp->feedback_data.bh_launch_type == 1 ||
           xp->feedback_data.bh_launch_type == 2)) {
        double d2 = 0.;
        float v2 = 0.f;
        for (int k = 0; k < 3; k++) {
          double dx = p->x[k] - xp->feedback_data.bh_launch_pos[k];
          const double box = e->s->dim[k];
          if (dx > 0.5 * box) dx -= box;
          if (dx < -0.5 * box) dx += box;
          d2 += dx * dx;
          v2 += xp->v_full[k] * xp->v_full[k];
        }
        const double t_flight =
            (cosmo->time - xp->feedback_data.bh_launch_time) *
            fb_props->time_to_Myr;
        const float u_phys = hydro_get_physical_internal_energy(p, xp, cosmo);
        message(
            "BH_RECOUPLE: z=%.4f id=%lld type=%d reason=%d t_flight=%.3g Myr "
            "dist=%.3g pkpc v=%.4g km/s nH=%.3g T=%.3g",
            cosmo->z, p->id, xp->feedback_data.bh_launch_type, reason, t_flight,
            sqrt(d2) * cosmo->a * fb_props->length_to_kpc,
            sqrtf(v2) * cosmo->a_inv / fb_props->kms_to_internal, rho_nH_cgs,
            u_phys / fb_props->temp_to_u_factor);
      }

      if (recouple && p->decoupled == 1) {
        /* If it is recoupling, do one more decoupled step to set timestep etc
         * (state 2 only when it recouples: a jet waiting for its density or
         * Mach condition stays in state 1, on its firehose time-step). The
         * timer is then over: the next step is much shorter than the one
         * that tested it */
        p->decoupled = 2;
        if (timer_recouple) p->feedback_data.decoupling_delay_time = 0.f;
      } else if (!recouple && p->decoupled == 2) {
        /* No longer recoupling (e.g. a jet back in dense gas) */
        p->decoupled = 1;
        cooling_subgrid_exit(&p->cooling_data, &xp->cooling_data,
                             hydro_get_physical_density(p, cosmo));
      } else if (recouple) {
        /* extra decoupled step is done, now properly recouple */
        feedback_recouple_set_flags(p, xp, cosmo);
        xp->feedback_data.bh_launch_type = 0;
      } else {
        /* Reset subgrid properties if decoupled for safety */
        cooling_subgrid_exit(&p->cooling_data, &xp->cooling_data,
                             hydro_get_physical_density(p, cosmo));
      }
    }
  }
  return;
}

/**
 * @brief Update the properties of a particle due to feedback effects after
 * the cooling was applied.
 *
 * Nothing to do here in the KIARA model.
 *
 * @param p The #part to consider.
 * @param xp The #xpart to consider.
 * @param e The #engine.
 */
__attribute__((always_inline)) INLINE static void feedback_update_part(
    struct part *p, struct xpart *xp, const struct engine *e) {}

/**
 * @brief Reset the gas particle-carried fields related to feedback at the
 * start of a step.
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 */
__attribute__((always_inline)) INLINE static void feedback_reset_part(
    struct part *p, struct xpart *xp) {}

/**
 * @brief Should this particle be doing any feedback-related operation?
 *
 * @param sp The #spart.
 * @param e The #engine.
 * @return 1 at the start of the run or if the star is due to enrich this
 * step, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int feedback_is_active(
    const struct spart *sp, const struct engine *e) {

  // message("FEEDBACK_IS_ACTIVE %d %g %d yes? %d", e->step, sp->birth_time,
  // sp->count_since_last_enrichment, e->step <= 0 ||
  //        ((sp->birth_time != -1.) && (sp->count_since_last_enrichment ==
  //        0)));
  return e->step <= 0 ||
         ((sp->birth_time != -1.) && (sp->count_since_last_enrichment == 0));
}

/**
 * @brief Should this particle be doing any DM looping?
 *
 * @param sp The #spart.
 * @param e The #engine.
 * @return 0: KIARA stars do not do the DM loop.
 */
__attribute__((always_inline)) INLINE static int stars_dm_loop_is_active(
    const struct spart *sp, const struct engine *e) {
  /* KIARA stars do not do the DM loop */
  return 0;
}

/**
 * @brief Prepares a s-particle for its feedback interactions
 *
 * @param sp The particle to act upon
 */
__attribute__((always_inline)) INLINE static void feedback_init_spart(
    struct spart *sp) {

  sp->feedback_data.kernel_wt_sum = 0.f;
  sp->feedback_data.wind_wt_sum = 0.f;
  sp->feedback_data.wind_wt_sum_sfr = 0.f;
  sp->feedback_data.ngb_mass = 0.f;
  sp->feedback_data.wind_ngb_mass = 0.f;

  /* Reset an overshot launch budget (it is recomputed from the total mass
   * kicked). The energy reservoir keeps any deficit from the last kick, so
   * that it is paid back by later SN energy before more winds launch. */
  if (sp->feedback_data.mass_to_launch < 0.f) {
    sp->feedback_data.mass_to_launch = 0.f;
  }

#ifdef SWIFT_STARS_DENSITY_CHECKS
  sp->has_done_feedback = 0;
#endif
}

/**
 * @brief Returns the length of time since the particle last did
 * enrichment/feedback.
 *
 * @param sp The #spart.
 * @param with_cosmology Are we running with cosmological time integration on?
 * @param cosmo The cosmological model.
 * @param time The current time (since the Big Bang / start of the run) in
 * internal units.
 * @param dt_star the length of this particle's time-step in internal units.
 * @return The length of the enrichment step in internal units.
 */
INLINE static double feedback_get_enrichment_timestep(
    const struct spart *sp, const int with_cosmology,
    const struct cosmology *cosmo, const double time, const double dt_star) {

  if (with_cosmology) {
    return cosmology_get_delta_time_from_scale_factors(
        cosmo, (double)sp->last_enrichment_time, cosmo->a);
  } else {
    return time - (double)sp->last_enrichment_time;
  }
}

/**
 * @brief Prepares a star's feedback field before computing what
 * needs to be distributed.
 *
 * @param sp The #spart.
 * @param feedback_props The #feedback_props structure.
 */
__attribute__((always_inline)) INLINE static void feedback_reset_feedback(
    struct spart *sp, const struct feedback_props *feedback_props) {

  /* Zero the amount of mass that is distributed */
  sp->feedback_data.mass = 0.;

  /* Zero the metal enrichment quantities */
  for (int i = 0; i < chemistry_element_count; i++) {
    sp->feedback_data.metal_mass[i] = 0.;
  }
#if COOLING_GRACKLE_MODE >= 2
  for (int d = 0; d < dust_element_count; d++) {
    sp->feedback_data.delta_dust_mass[d] = 0.;
  }
  /* No SNe to deposit either */
  sp->feedback_data.SNe_ThisTimeStep = 0.;
#endif
  sp->feedback_data.total_metal_mass = 0.;

  /* Zero the energy to inject */
  sp->feedback_data.energy = 0.;
}

/**
 * @brief Initialises the s-particles feedback props for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions.
 *
 * @param sp The particle to act upon.
 * @param feedback_props The properties of the feedback model.
 */
__attribute__((always_inline)) INLINE static void feedback_first_init_spart(
    struct spart *sp, const struct feedback_props *feedback_props) {

  feedback_init_spart(sp);
#if COOLING_GRACKLE_MODE >= 2
  sp->feedback_data.SNe_ThisTimeStep = 0.;
#endif
  sp->feedback_data.firehose_radius_stream = 0.f;
  sp->feedback_data.mass_to_launch = 0.f;
  sp->feedback_data.total_mass_kicked = 0.f;
  sp->feedback_data.wind_velocity = 0.f;
  sp->feedback_data.physical_energy_reservoir = 0.;
  sp->feedback_data.N_launched = 0;
}

/**
 * @brief Initialises the particles for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions or assignments between the particle
 * and extended particle fields.
 *
 * @param p The particle to act upon
 * @param xp The extended particle data to act upon
 */
__attribute__((always_inline)) INLINE static void feedback_first_init_part(
    struct part *restrict p, struct xpart *restrict xp) {

  p->feedback_data.decoupling_delay_time = 0.f;
  p->feedback_data.decoupled_time = 0.f;
  p->feedback_data.escape_crossing_time = 0.f;
  p->feedback_data.number_of_times_decoupled = 0;
  p->feedback_data.jet_decoupled = 0;
  p->feedback_data.cooling_shutoff_delay_time = 0.f;
  p->feedback_data.kick_id = -1;
#if COOLING_GRACKLE_MODE >= 2
  p->feedback_data.SNe_ThisTimeStep = 0.f;
#endif
  xp->feedback_data.bh_launch_pos[0] = 0.;
  xp->feedback_data.bh_launch_pos[1] = 0.;
  xp->feedback_data.bh_launch_pos[2] = 0.;
  xp->feedback_data.bh_launch_time = 0.f;
  xp->feedback_data.bh_launch_type = 0;
}

/**
 * @brief Initialises the s-particles feedback props for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions.
 *
 * @param sp The particle to act upon.
 * @param feedback_props The properties of the feedback model.
 */
__attribute__((always_inline)) INLINE static void feedback_prepare_spart(
    struct spart *sp, const struct feedback_props *feedback_props) {}

/**
 * @brief Compute kick velocity for particle sp based on host galaxy properties,
 *        in code units
 *
 * The circular velocity follows from the galaxy stellar mass (Dutton+11,
 * scaled with (H/H0)^(1/3), or (H/H0)^FIRE_velocity_Hz_exponent with the
 * extra factor capped at FIRE_velocity_Hz_max_boost); the wind speed is
 * FIRE_velocity_normalization
 * times v_circ (with an optional power of v_circ/200 km/s), with a uniform
 * random scatter and an optional high-redshift suppression.
 *
 * @param galaxy_stellar_mass Host galaxy stellar mass (internal units),
 * floored at minimum_galaxy_stellar_mass_vwind.
 * @param sp_id ID of the launching #spart (seeds the random scatter).
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time used value for seeding random number
 * @return The kick velocity (internal, comoving units, i.e. a times the
 * physical kick).
 */
__attribute__((always_inline)) INLINE static double
feedback_compute_kick_velocity(const float galaxy_stellar_mass,
                               const size_t sp_id,
                               const struct cosmology *cosmo,
                               const struct feedback_props *fb_props,
                               const integertime_t ti_current) {

  /* Compute galaxy mass. This is done in the RUNNER files. */
  float galaxy_stellar_mass_Msun =
      galaxy_stellar_mass;  // in code units for now
  if (galaxy_stellar_mass_Msun < fb_props->minimum_galaxy_stellar_mass_vwind) {
    galaxy_stellar_mass_Msun = fb_props->minimum_galaxy_stellar_mass_vwind;
  }
  galaxy_stellar_mass_Msun *= fb_props->mass_to_solar_mass;  // convert to Msun

  /* Physical circular velocity km/s from z=0-2 DEEP2
     measurements by Dutton+11 */

  /* Dutton+11 eq 6: log (M* / 1e10) = -0.61 + 4.51 log (vdisk / 100) */
  const float H_ratio = cosmo->H / cosmo->H0;
  float v_circ_km_s =
      100.f * powf(4.0738f * galaxy_stellar_mass_Msun * 1.e-10f, 0.221729f) *
      powf(H_ratio, 1.f / 3.f);

  /* Optional extra redshift dependence: v_circ ~ (H/H0)^FIRE_velocity_Hz_
   * exponent instead of the fixed-halo-mass 1/3, with the extra factor
   * optionally capped. Passes through the FIRE velocity slope below. */
  if (fb_props->FIRE_velocity_Hz_exponent != 1.f / 3.f) {
    float boost =
        powf(H_ratio, fb_props->FIRE_velocity_Hz_exponent - 1.f / 3.f);
    if (fb_props->FIRE_velocity_Hz_max_boost > 0.f)
      boost = fminf(boost, fb_props->FIRE_velocity_Hz_max_boost);
    v_circ_km_s *= boost;
  }

  const float rand_for_scatter =
      random_unit_interval(sp_id, ti_current, random_number_stellar_feedback_2);

  /* The wind velocity in internal units and COMOVING from FIRE scalings */
  float wind_velocity =
      fb_props->FIRE_velocity_normalization *
      powf(v_circ_km_s / 200.f, fb_props->FIRE_velocity_slope) *
      (1.f - fb_props->kick_velocity_scatter +
       2.f * fb_props->kick_velocity_scatter * rand_for_scatter) *
      v_circ_km_s * fb_props->kms_to_internal *
      /* Note that xpj->v_full = a^2 * dx/dt, with x the comoving coordinate.
       * Thus a physical kick, dv, gets translated into a code velocity kick,
       * a * dv */
      cosmo->a;

  const float a_suppress_inv =
      (1.f + fabs(fb_props->wind_velocity_suppression_redshift));
  if (fb_props->wind_velocity_suppression_redshift > 0 &&
      cosmo->z > fb_props->wind_velocity_suppression_redshift) {
    wind_velocity *= cosmo->a * cosmo->a * a_suppress_inv * a_suppress_inv;
  } else if (fb_props->wind_velocity_suppression_redshift < 0) {
    wind_velocity *= expf(-powf(cosmo->a * a_suppress_inv, -3.f));
  }

  /* internal, COMOVING units */
  return wind_velocity;
}

/**
 * @brief Factor by which to boost the wind velocity from the host galaxy's
 * SFR surface density.
 *
 * Sigma_SFR = SFR / (2 pi R^2), with R^2 = (2/3) r_SF^2 the projected
 * (random orientation) square of the SFR-weighted rms radius r_SF of the
 * galaxy's star-forming gas, floored at vwind_sigma_sfr_min_radius_kpc.
 * The factor is (Sigma_SFR / pivot)^slope, clipped to
 * [vwind_sigma_sfr_min_factor, vwind_sigma_sfr_max_factor]. It is 1 when the
 * scaling is off, or when the galaxy has no star-forming radius (too few
 * star-forming particles) or no SFR. The mass loading is multiplied by
 * factor^-vwind_sigma_sfr_eta_slope.
 *
 * @param sp The star particle.
 * @param cosmo The current cosmological model.
 * @param fb_props The properties of the feedback model.
 */
__attribute__((always_inline)) INLINE static float
feedback_sigma_sfr_velocity_factor(const struct spart *sp,
                                   const struct cosmology *cosmo,
                                   const struct feedback_props *fb_props) {

  if (fb_props->vwind_sigma_sfr_slope == 0.f) return 1.f;

  const float sfr = sp->galaxy_data.specific_sfr * sp->galaxy_data.stellar_mass;
  if (sp->galaxy_data.sfr_radius <= 0.f || sfr <= 0.f) return 1.f;

  /* Physical radius in kpc */
  const float r_kpc = fmaxf(
      sp->galaxy_data.sfr_radius * cosmo->a * fb_props->length_to_kpc,
      fb_props->vwind_sigma_sfr_min_radius_kpc);

  /* Msun/yr/kpc^2; 2 pi (2/3) = 4 pi / 3 */
  const float sfr_Msun_yr =
      sfr * fb_props->mass_to_solar_mass / fb_props->time_to_yr;
  const float sigma_sfr = sfr_Msun_yr / (4.18879f * r_kpc * r_kpc);

  const float factor = powf(sigma_sfr / fb_props->vwind_sigma_sfr_pivot,
                            fb_props->vwind_sigma_sfr_slope);
  return fminf(fmaxf(factor, fb_props->vwind_sigma_sfr_min_factor),
               fb_props->vwind_sigma_sfr_max_factor);
}

/**
 * @brief Prepare a #spart for the feedback task.
 *
 * In KIARA, this function does the stellar evolution for a #spart.
 *
 * @param sp The particle to act upon
 * @param feedback_props The #feedback_props structure.
 * @param cosmo The current cosmological model.
 * @param us The unit system.
 * @param phys_const The physical constants in internal units.
 * @param star_age_beg_step The age of the star at the star of the time-step in
 * internal units.
 * @param dt The time-step size of this star in internal units.
 * @param time The physical time in internal units.
 * @param ti_begin The integer time at the beginning of the step.
 * @param with_cosmology Are we running with cosmology on?
 */
__attribute__((always_inline)) INLINE static void feedback_prepare_feedback(
    struct spart *restrict sp, const struct feedback_props *feedback_props,
    const struct cosmology *cosmo, const struct unit_system *us,
    const struct phys_const *phys_const, const double star_age_beg_step,
    const double dt, const double time, const integertime_t ti_begin,
    const int with_cosmology) {

  if (sp->feedback_data.ngb_mass <= 0.f) {
    warning("Star %lld has zero neighbor gas density.", sp->id);
    return;
  }

#ifdef SWIFT_DEBUG_CHECKS
  if (sp->birth_time == -1.) error("Evolving a star particle that should not!");
#endif

  TIMER_TIC;

#if COOLING_GRACKLE_MODE >= 2
  /* Compute Habing luminosity of star for use in ISRF
     (only with Grackle subgrid ISM model) */
  /*sp->feedback_data.lum_habing =
      feedback_get_lum_from_star_particle(sp, star_age_beg_step,
    feedback_props); message("G0: age %g  Lhabing %g\n", star_age_beg_step *
    feedback_props->time_to_Myr, sp->feedback_data.lum_habing);
    */
#endif

  /* Zero out mass and energy return for this step */
  sp->feedback_data.mass = 0.;
  sp->feedback_data.energy = 0.;

  /* Do chem5 chemical evolution model */
  int elem;
  double N_SNe = 0.;
  double ejecta_energy = 0.;
  double SN_energy = 0.;
  double SN_energy_thermal = 0.;
  double ejecta_mass = 0.;
  double ejecta_unprocessed = 0.;
  double ejecta_metal_mass[chem5_element_count];
  for (elem = 0; elem < chem5_element_count; elem++) {
    ejecta_metal_mass[elem] = 0.;
  }

  /* Age at the end of the enrichment step: the ejecta are those of the
   * stars that die over [age - dt, age] */
  const double star_age_end_step = star_age_beg_step + dt;

  feedback_get_ejecta_from_star_particle(
      sp, star_age_end_step, feedback_props, dt, &N_SNe, &ejecta_energy,
      &SN_energy, &SN_energy_thermal, &ejecta_mass, &ejecta_unprocessed, ejecta_metal_mass);

  if (!feedback_double_is_finite(ejecta_mass)) {
    for (elem = 0; elem < chem5_element_count; elem++) {
      message("ejecta_metal_mass[%d]=%g", elem, ejecta_metal_mass[elem]);
    }

    message("[Fe/H] = %g",
            sp->chemistry_data.metal_mass_fraction[chemistry_element_Fe] /
                sp->chemistry_data.metal_mass_fraction[chemistry_element_H]);
    message("Z = %g", sp->chemistry_data.metal_mass_fraction_total);

    error(
        "Star particle %lld with mass %g (init_mass %g) is trying to give "
        "away NaN mass (Mejecta=%g, Energy=%g, Unprocessed=%g)!",
        sp->id, sp->mass, sp->mass_init, ejecta_mass, ejecta_energy,
        ejecta_unprocessed);
  }

  if (ejecta_energy < 0.f) {
    warning(
        "Star particle %lld with mass %g (init_mass %g) is trying to give "
        "away negative energy (Mejecta=%g, Energy=%g, Unprocessed=%g)!",
        sp->id, sp->mass, sp->mass_init, ejecta_mass, ejecta_energy,
        ejecta_unprocessed);
    feedback_reset_feedback(sp, feedback_props);
    return;
  }

  if (sp->mass - ejecta_mass < 0.2 * sp->mass_init) {
    warning(
        "Star particle %lld with mass %g is trying to lower its mass "
        "past 0.2 of initial (Mejecta=%g)!",
        sp->id, sp->mass, ejecta_mass);
    feedback_reset_feedback(sp, feedback_props);
    return;
  }

  /* Collect information about galaxy that the particle belongs to */
  const float M_star = sp->galaxy_data.stellar_mass;
  const float M_star_min = feedback_props->minimum_galaxy_stellar_mass;
  const float FIRE_eta_norm = feedback_props->FIRE_eta_normalization;
  const float FIRE_eta_break = feedback_props->FIRE_eta_break;
  const float FIRE_eta_lower_slope = feedback_props->FIRE_eta_lower_slope;
  const float FIRE_eta_upper_slope = feedback_props->FIRE_eta_upper_slope;
  const float FIRE_eta_lower_slope_EOR =
      feedback_props->FIRE_eta_lower_slope_EOR;
  const float wind_eta_suppression_redshift =
      feedback_props->wind_eta_suppression_redshift;

  float eta = feedback_mass_loading_factor(
      cosmo, M_star, M_star_min, FIRE_eta_norm, FIRE_eta_break,
      FIRE_eta_lower_slope, FIRE_eta_upper_slope, FIRE_eta_lower_slope_EOR,
      wind_eta_suppression_redshift);

  /* velocity in internal units which is a^2*comoving, or a*physical */
  float v_internal = feedback_compute_kick_velocity(M_star, sp->id, cosmo,
                                                    feedback_props, ti_begin);

  /* Boost the wind speed by the host galaxy's SFR surface density, and
   * optionally scale the mass loading inversely (eta_slope = 2 keeps
   * eta v^2 fixed) */
  const float sigma_sfr_factor =
      feedback_sigma_sfr_velocity_factor(sp, cosmo, feedback_props);
  v_internal *= sigma_sfr_factor;
  if (feedback_props->vwind_sigma_sfr_eta_slope != 0.f)
    eta *= powf(sigma_sfr_factor, -feedback_props->vwind_sigma_sfr_eta_slope);

  /* Early (non-SN) stellar feedback energy from Keller+22 eq. 10 */
  const float alpha = feedback_props->early_stellar_feedback_alpha;
  const float alpha_power = 4.f * alpha - 1.f;
  const float tfb_inv = feedback_props->early_stellar_feedback_tfb_inv;
  if (alpha_power > 0.f &&
      star_age_beg_step < feedback_props->early_stellar_feedback_tfb) {

    const float eps_term = feedback_props->early_stellar_feedback_epsterm;
    const float h_phys = kernel_gamma * sp->h * cosmo->a;
    const float v_phys = v_internal * cosmo->a_inv;

    /* p0 is momentum per unit mass in km/s from early feedback sources.
     * The momentum is deposited over this step, [age_beg, age_end], up to
     * t_fb. */
    const float p0 = h_phys * eps_term * M_PI * tfb_inv;
    const float t_prev = fmax(star_age_beg_step, 0.f);
    const float t_end =
        fmin(star_age_end_step, feedback_props->early_stellar_feedback_tfb);
    const float term1 = pow(t_end * tfb_inv, alpha_power);
    const float term2 = pow(t_prev * tfb_inv, alpha_power);
    const double delta_p = alpha * p0 * sp->mass * (term1 - term2);
    sp->feedback_data.physical_energy_reservoir += 0.5 * delta_p * v_phys;

#ifdef KIARA_DEBUG_CHECKS
    message(
        "ESF: id=%lld age=%g dt=%g Myr, Etot=%g E_ESF=%g f_inc=%g", sp->id,
        t_prev * feedback_props->time_to_Myr, dt * feedback_props->time_to_Myr,
        sp->feedback_data.physical_energy_reservoir, 0.5f * delta_p * v_phys,
        0.5f * delta_p * v_phys / sp->feedback_data.physical_energy_reservoir);
#endif
  }

  /**
   * Compute the mass loading and energy reservoirs for the stellar feedback.
   * Mass loading will be limited by the physical energy available from chem5
   * directly at each step. Later, when computing the probability to kick
   * a particle, the mass_to_launch will be limited by
   * max_frac_of_kernel_to_launch.
   */
  /* Boost wind speed and/or mass loading based on metallicity, which
   * governs photon energy output. Done before setting the total wind mass,
   * so that the eta boost applies to it. */
  float Z_fac = 1.f;
  const int vwind_boost_flag = feedback_props->metal_dependent_vwind;
  if (vwind_boost_flag != kiara_metal_boosting_off) {
    Z_fac = 2.61634f;
    const float Z_met = sp->chemistry_data.metal_mass_fraction_total;
    if (Z_met > 1.e-9f) {
      Z_fac =
          powf(10.f, -0.0029f * powf(log10f(Z_met) + 9.f, 2.5f) + 0.417694f);
    }

    Z_fac = max(Z_fac, 1.f);
  }

  /* The wind energy scales as eta * v^2, so the energy available is boosted
   * by Z_fac for each of the two that is boosted */
  float energy_Z_fac = Z_fac;
  switch (vwind_boost_flag) {
    case kiara_metal_boosting_vwind:
      v_internal *= sqrtf(Z_fac);
      break;
    case kiara_metal_boosting_eta:
      eta *= Z_fac;
      break;
    case kiara_metal_boosting_both:
      v_internal *= sqrtf(Z_fac);
      eta *= Z_fac;
      energy_Z_fac = Z_fac * Z_fac;
      break;
  }

  const float wind_mass = eta * sp->mass_init;
  const float total_mass_kicked = sp->feedback_data.total_mass_kicked;

  if (total_mass_kicked < wind_mass) {

    /* ------ SNII Energy and Wind Launch Setup ------ */

    /* Total SN energy this timestep (physical units): either chem5's own
     * SNII (incl. hypernova) + SNIa energy, which carries its metallicity
     * dependence, or 1e51 erg per SN times the metallicity boost */
    double E_SNII_phys;
    float energy_boost = feedback_props->SNII_energy_multiplier;
    if (feedback_props->with_wind_energy_from_chem5) {
      E_SNII_phys = SN_energy;
      /* This SN energy goes to the wind, so it is not also deposited as
       * thermal energy; once the wind is complete, it is deposited
       * thermally (per the use_*_energy_from_chem5 flags) */
      ejecta_energy = max(ejecta_energy - SN_energy_thermal, 0.);
    } else {
      E_SNII_phys = 1.e51 * N_SNe / feedback_props->energy_to_cgs;
      energy_boost *= energy_Z_fac;
    }

    /* Add to physical energy reservoir */
    sp->feedback_data.physical_energy_reservoir += E_SNII_phys * energy_boost;

    /* Store updated wind velocity */
    sp->feedback_data.wind_velocity = v_internal;

    /* ------ Compute allowable wind mass this step ------ */

    /* Wind energy per unit mass in physical units */
    const double specific_energy_phys =
        0.5 * v_internal * v_internal * cosmo->a2_inv;

    /* Max wind mass supportable by current energy */
    const double wind_mass_max =
        sp->feedback_data.physical_energy_reservoir / specific_energy_phys;

    /* Remaining mass left to launch */
    const double wind_mass_left = max(wind_mass - total_mass_kicked, 0.);

    /* Launch only what is both allowed by energy and remaining */
    const double mass_to_launch = min(wind_mass_max, wind_mass_left);

    sp->feedback_data.mass_to_launch = mass_to_launch;

#ifdef KIARA_DEBUG_CHECKS
    message(
        "ETA: z=%g id=%lld age=%g Eres=%g dE=%g NSNe=%g eta=%g "
        "eta_max_step=%g eta_kicked=%g mlaunch=%g Ntot=%d",
        cosmo->z, sp->id, star_age_beg_step * feedback_props->time_to_Myr,
        sp->feedback_data.physical_energy_reservoir *
            feedback_props->energy_to_cgs,
        E_SNII_phys * energy_boost * feedback_props->energy_to_cgs, N_SNe, eta,
        wind_mass_max / sp->mass_init, total_mass_kicked / sp->mass_init,
        sp->feedback_data.mass_to_launch, sp->feedback_data.N_launched);
#endif

    /* Set stream radius for firehose particles kicked by this star, from
     * the galaxy's wind mass outflow rate eta * SFR */
    const double m_dot_wind =
        (sp->galaxy_data.specific_sfr > 0.f && eta > 0.f)
            ? eta * sp->galaxy_data.specific_sfr * sp->galaxy_data.stellar_mass
            : 0.;
    sp->feedback_data.firehose_radius_stream = firehose_initial_stream_radius(
        sp->galaxy_data.stellar_mass,
        feedback_props->minimum_galaxy_stellar_mass,
        feedback_props->mass_to_solar_mass, feedback_props->length_to_kpc,
        feedback_props->rho_to_n_cgs, m_dot_wind,
        fabsf(sp->feedback_data.wind_velocity) * cosmo->a_inv, sp->h, cosmo);
  }

  /* Check that ejecta or metal masses are not <0 */
  if (ejecta_unprocessed < 0.f) {
    warning("STELLAR EJECTA <0: z=%g sid=%lld ej=%g, setting to 0", cosmo->z,
            sp->id, ejecta_unprocessed);
    ejecta_unprocessed = 0.f;
  }

  /* Add the unprocessed ejecta, which carry the star's own composition, to
   * the processed (net) yields. We can loop over the Swift elements only,
   * because the star has none of the other Chem5 elements. */
  for (elem = 0; elem < chemistry_element_count; elem++) {
    const int elem_conv = feedback_props->element_index_conversions[elem];
    ejecta_metal_mass[elem_conv] +=
        ejecta_unprocessed * sp->chemistry_data.metal_mass_fraction[elem];
  }
  /* ... and all of its metals, tracked or not */
  ejecta_metal_mass[chem5_element_Z] +=
      ejecta_unprocessed * sp->chemistry_data.metal_mass_fraction_total;

  /* Net yields can be negative (e.g. destruction of H, or of C and O by
   * hot-bottom burning, in AGB stars). For stars with almost none of an
   * element (e.g. nearly metal-free stars) the destruction can exceed what
   * the star had: clamp such elements at zero, and add the clamped mass to
   * the ejecta so that they remain the sum of the element masses. Only
   * warn when this is not negligible. */
  double clamped_mass = 0., clamped_metal_mass = 0.;
  for (elem = chem5_element_H; elem < chem5_element_count; elem++) {
    if (ejecta_metal_mass[elem] < 0.) {
      clamped_mass -= ejecta_metal_mass[elem];
      if (elem >= chem5_element_C)
        clamped_metal_mass -= ejecta_metal_mass[elem];
      ejecta_metal_mass[elem] = 0.;
    }
  }

  if (clamped_mass > 0.) {
    if (clamped_mass > 1.e-6 * ejecta_mass) {
      warning(
          "Negative net ejecta of some elements clamped: z=%g sid=%lld "
          "Z*=%g clamped/ejecta=%g",
          cosmo->z, sp->id, sp->chemistry_data.metal_mass_fraction_total,
          (ejecta_mass > 0.) ? clamped_mass / ejecta_mass : -1.);
    }
    ejecta_mass += clamped_mass;
    ejecta_metal_mass[chem5_element_Z] += clamped_metal_mass;
  }
  ejecta_metal_mass[chem5_element_Z] =
      max(ejecta_metal_mass[chem5_element_Z], 0.);

  /* Now we loop over the Swift metals and set the proper values using the
     conversion map */
  sp->feedback_data.total_metal_mass = ejecta_metal_mass[chem5_element_Z];
  for (elem = 0; elem < chemistry_element_count; elem++) {
    sp->feedback_data.metal_mass[elem] =
        ejecta_metal_mass[feedback_props->element_index_conversions[elem]];
  }

#if COOLING_GRACKLE_MODE >= 2
  /* Put some of the ejecta metals into dust.  Must be done after
     chem5->chemistry conversion map is applied */
  if (sp->feedback_data.total_metal_mass > 0.) {
    feedback_dust_production_condensation(sp, star_age_beg_step,
                                          feedback_props);
  }
#endif

  /* Limit the ejecta so that no gas neighbour can grow by more than
   * max_mass_increase_factor. Neighbour j receives a fraction
   * m_j w_j / kernel_wt_sum, with w_j <= W(0), so this holds for all of them
   * if ejecta <= (factor - 1) kernel_wt_sum / W(0). Whatever is not ejected
   * stays in the star, so mass is conserved (the per-particle limiter in
   * the enrichment loop is then only a backstop, e.g. for gas enriched by
   * several stars in one step). */
  const double max_ejecta_mass =
      (feedback_props->max_mass_increase_factor - 1.) *
      sp->feedback_data.kernel_wt_sum / kernel_root;
  if (ejecta_mass > max_ejecta_mass) {
    const double ejecta_scale =
        (ejecta_mass > 0.) ? max_ejecta_mass / ejecta_mass : 0.;
    ejecta_mass *= ejecta_scale;
    sp->feedback_data.total_metal_mass *= ejecta_scale;
    for (elem = 0; elem < chemistry_element_count; elem++) {
      sp->feedback_data.metal_mass[elem] *= ejecta_scale;
    }
#if COOLING_GRACKLE_MODE >= 2
    for (int d = 0; d < dust_element_count; d++) {
      sp->feedback_data.delta_dust_mass[d] *= ejecta_scale;
    }
#endif
  }

  /* Compute the total mass to distribute */
  sp->feedback_data.mass = ejecta_mass;
  sp->feedback_data.energy = ejecta_energy;

  /* Decrease star mass by amount of mass distributed to gas neighbours */
  sp->mass -= ejecta_mass;

  /* Mark this is the last time we did enrichment */
  sp->last_enrichment_time = (with_cosmology) ? cosmo->a : time;

#if COOLING_GRACKLE_MODE >= 2
  /* The number of SNe that went off over this enrichment interval, deposited
   * on the gas neighbours (dust destruction, SN-based G0) */
  sp->feedback_data.SNe_ThisTimeStep = N_SNe;
#endif

#ifdef SWIFT_STARS_DENSITY_CHECKS
  sp->has_done_feedback = 1;
#endif

  TIMER_TOC(timer_do_star_evol);
}

/**
 * @brief Will this star particle want to do feedback during the next time-step?
 *
 * This is called in the time step task and increases counters of time-steps
 * that have been performed.
 *
 * @param sp The particle to act upon
 * @param feedback_props The #feedback_props structure.
 * @param cosmo The current cosmological model.
 * @param us The unit system.
 * @param phys_const The #phys_const.
 * @param time The physical time in internal units.
 * @param with_cosmology Are we running with cosmology on?
 * @param ti_current The current time (in integer)
 * @param time_base The time base.
 * @param old_time_bin The star's time bin for the step that just finished
 */
__attribute__((always_inline)) INLINE static void feedback_will_do_feedback(
    struct spart *sp, const struct feedback_props *feedback_props,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const integertime_t ti_current, const double time_base,
    const timebin_t old_time_bin) {

  /* Special case for new-born stars */
  if (with_cosmology) {
    if (sp->birth_scale_factor == (float)cosmo->a) {

      /* Set the counter to "let's do enrichment" */
      sp->count_since_last_enrichment = 0;

      /* Ok, we are done. */
      return;
    }
  } else {
    if (sp->birth_time == (float)time) {

      /* Set the counter to "let's do enrichment" */
      sp->count_since_last_enrichment = 0;

      /* Ok, we are done. */
      return;
    }
  }

  /* Calculate age of the star at current time */
  double age_of_star;
  if (with_cosmology) {
    age_of_star = cosmology_get_delta_time_from_scale_factors(
        cosmo, (double)sp->birth_scale_factor, cosmo->a);
  } else {
    age_of_star = time - (double)sp->birth_time;
  }

  /* Is the star still young? */
  if (age_of_star < feedback_props->stellar_evolution_age_cut) {

    /* Set the counter to "let's do enrichment" */
    sp->count_since_last_enrichment = 0;

  } else {

    /* Increment counter */
    sp->count_since_last_enrichment++;

    if ((sp->count_since_last_enrichment %
         feedback_props->stellar_evolution_sampling_rate) == 0) {

      /* Reset counter */
      sp->count_since_last_enrichment = 0;
    }
  }
}

void feedback_clean(struct feedback_props *fp);

void feedback_props_resolve_gas_mass(struct feedback_props *fp,
                                     const double m_gas);
void feedback_struct_dump(const struct feedback_props *feedback, FILE *stream);

void feedback_struct_restore(struct feedback_props *feedback, FILE *stream);

#ifdef HAVE_HDF5
/**
 * @brief Writes the current model of feedback to the file
 *
 * @param feedback The properties of the feedback scheme.
 * @param h_grp The HDF5 group in which to write.
 */
INLINE static void feedback_write_flavour(struct feedback_props *feedback,
                                          hid_t h_grp) {

  io_write_attribute_s(h_grp, "Feedback Model",
                       "KIARA "
                       "(decoupled kinetic + chem5 enrichment)");
}
#endif  // HAVE_HDF5

#endif /* SWIFT_FEEDBACK_KIARA_H */
