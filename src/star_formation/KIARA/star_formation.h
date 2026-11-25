/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2018 Folkert Nobels (nobels@strw.leidenuniv.nl)
 *               2023 Doug Rennehan (douglas.rennehan@gmail.com)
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
 *******************************************************************************/
#ifndef SWIFT_KIARA_STAR_FORMATION_H
#define SWIFT_KIARA_STAR_FORMATION_H

/* Local includes */
#include "adiabatic_index.h"
#include "chemistry.h"
#include "cooling.h"
#include "cosmology.h"
#include "engine.h"
#include "entropy_floor.h"
#include "equation_of_state.h"
#include "exp10.h"
#include "fof.h"
#include "hydro.h"
#include "parser.h"
#include "part.h"
#include "physical_constants.h"
#include "random.h"
#include "stars.h"
#include "units.h"

#define star_formation_need_update_dx_max 0

/**
 * @file src/star_formation/KIARA/star_formation.h
 * @brief Star formation model used in the KIARA model
 */

/**
 * @brief Functional form of the star formation law and H2 model
 */
enum star_formation_H2_model {
  /*<! All eligible gas is fully star-forming (H2_frac=1) */
  kiara_star_formation_density_thresh,
  /*<! Use Krumholz+Gnedin 2011 subgrid model for H2 */
  kiara_star_formation_kmt_model,
  /*<! Use H2_frac computed by grackle (or 1-HI_frac) */
  kiara_star_formation_grackle_model
};

enum star_formation_SF_model {
  /*<! Use Kennicutt-Schmidt law based on free-fall time with const efficiency
   */
  kiara_star_formation_SchmidtLaw,
  /*<! Use model based on Wada & Norman 2007 to compute SFR */
  kiara_star_formation_WadaNorman,
  /*<! Use Schmidt Law with efficiency based on lognormal threshold density */
  kiara_star_formation_lognormal
};

/**
 * @brief Properties of the KIARA star formation model.
 */
struct star_formation {

  /*! Which SF model are we using? */
  enum star_formation_SF_model SF_model;

  /* The Schmidt law parameters */
  struct {

    /*! Star formation efficiency */
    double sfe;

    /*! star formation efficiency over free fall time constant (cm^1.5 g^-.5
     * s^-1) */
    double mdot_const;

  } schmidt_law;

  /*! Critical overdensity above which SF is allowed */
  double min_over_den;

  struct {

    /*! (Subgrid) temperature threshold for SF to use combined with the density
     * threshold */
    double T_threshold;

    /*! (Subgrid) Hydrogen number density threshold for SF */
    double nH_threshold;

  } subgrid_thresh;

  /* H2 model --------------------------------------------------------- */

  /*! Which H2 model are we using? */
  enum star_formation_H2_model H2_model;

  /*! Clumping factor <n^2>/<n>^2 at the resolved scale in the KMT H2 model
   * (~30 at ~1 kpc resolution, lower at higher resolution; >= 1) */
  float clumping_factor_scaling;

  /*! Convert g/cm^2 to Msun/pc^2 */
  double surface_rho_to_Msun_per_parsec2;

  /*! Convert code_mass/code_area to g/cm^2 */
  double conv_factor_surface_rho_to_cgs;

  /*! Total metal mass fraction in the Sun */
  float Z_solar;

  /*! PopIII: gas with total metal mass fraction <= this (the chem5 PopIII
   * threshold KIARAFeedback:popIII_max_metallicity; < 0 = off) forms stars
   * with at least popIII_H2_fraction in place of its H2 fraction */
  float popIII_max_metallicity;

  /*! PopIII: H2 fraction assumed for star formation in metal-free gas */
  float popIII_H2_fraction;

  /*! Gas below this metallicity (solar units; 0 = off) uses at least the KMT
   * H2 fraction at this metallicity for star formation (WadaNorman and
   * lognormal SF laws) */
  float lowZ_KMT_metallicity;

  /*! Atomic SF channel: efficiency of star formation from cold non-H2 gas
   * relative to H2 (0 = off), for WadaNorman and lognormal SF laws */
  float atomic_SF_efficiency;

  /*! Atomic SF channel: metallicity scale (solar units) of the taper */
  float atomic_SF_metallicity;

  /*! Atomic SF channel taper: 0 = step (off above atomic_SF_metallicity),
   * 1 = exp(-Z / atomic_SF_metallicity) */
  int atomic_SF_taper;

  /* The lognormal & WadaNorman SF model parameters */
  struct {
    /*! Characteristic density (approx 10^-1.5 Mo/pc^3) */
    double rho0;

    /*! Critical number density for SF (input parameter) */
    double ncrit;

    /*! Critical density in code units for SF */
    double rhocrit;

    /*! for WN07, time unit conversion factor to scale efficiency */
    double time_to_year_inverse;

    /*! for WN07, M* unit conversion factor to scale efficiency */
    double to_solar_mass;

    /*! for WN07, SFR unit conversion factor to scale efficiency */
    double to_msun_per_yr;

    /*! Multiplier of the model SFR (star_formation_efficiency) */
    double epsilon;

    /*! For lognormal, conversion factor for free fall time */
    double ff_const_inv;

    /*! For WN07, flag to set method used to compute epsc */
    int wn07_epsc_method;

    /*! For WN07, power q of the free-fall rate: SFR ~ 1/(t_ff^q t_ref^(1-q))
     * (1 = standard; 0.5 = Leroy+25 PHANGS tau_dep ~ t_ff^0.5) */
    double wn07_tff_exponent;

    /*! For WN07, reference density (code units) where t_ref = t_ff */
    double wn07_tff_ref_density;

    /*! For WN07, epsc is multiplied by a^k (0 = no redshift dependence) */
    double wn07_epsc_redshift_exponent;

  } lognormal;
};

/**
 * @brief Determine the mass loading factor for
 *        a given star particle based on its host galaxy.
 *
 * eta = FIRE_eta_normalization (M* / FIRE_eta_break)^slope, with the lower
 * slope below the break (FIRE_eta_lower_slope_EOR at z > 6), the upper slope
 * above it, and an optional high-redshift suppression.
 *
 * @param cosmo The current cosmological model.
 * @param group_stellar_mass The stellar mass of the host galaxy
 * @param minimum_galaxy_stellar_mass Floor for stellar mass in eta calculation
 * @param FIRE_eta_normalization Normalization of eta at FIRE_eta_break
 * @param FIRE_eta_break M* at which eta(M*) slope changes
 * @param FIRE_eta_lower_slope Slope below break
 * @param FIRE_eta_upper_slope Slope above break
 * @param FIRE_eta_lower_slope_EOR Slope below the break at z > 6.
 * @param wind_eta_suppression_redshift Suppress eta above this redshift as
 * (a (1 + z_s))^2 if > 0, or by exp(-[a (1 + |z_s|)]^-3) if < 0.
 * @return The mass loading factor (>= 0).
 */
__attribute__((always_inline)) INLINE static float feedback_mass_loading_factor(
    const struct cosmology *cosmo, const double group_stellar_mass,
    const float minimum_galaxy_stellar_mass, const float FIRE_eta_normalization,
    const float FIRE_eta_break, const float FIRE_eta_lower_slope,
    const float FIRE_eta_upper_slope, const float FIRE_eta_lower_slope_EOR,
    const float wind_eta_suppression_redshift) {

  const float m_star = fmax(group_stellar_mass, minimum_galaxy_stellar_mass);

  float slope = FIRE_eta_lower_slope;
  if (cosmo->z > 6) slope = FIRE_eta_lower_slope_EOR;
  if (m_star > FIRE_eta_break) {
    slope = FIRE_eta_upper_slope;
  }

  float eta = FIRE_eta_normalization * powf(m_star / FIRE_eta_break, slope);

  const float a_suppress_inv = (1.f + fabs(wind_eta_suppression_redshift));
  if (wind_eta_suppression_redshift > 0 &&
      cosmo->z > wind_eta_suppression_redshift) {
    eta *= cosmo->a * cosmo->a * a_suppress_inv * a_suppress_inv;
  } else if (wind_eta_suppression_redshift < 0) {
    eta *= expf(-powf(cosmo->a * a_suppress_inv, -3.f));
  }

  return fmax(eta, 0.f);
}

/**
 * @brief Calculate if the satisfies the conditions for star formation.
 *
 * @param starform the star formation law properties to use.
 * @param p the gas particles.
 * @param xp the additional properties of the gas particles.
 * @param phys_const the physical constants in internal units.
 * @param cosmo the cosmological parameters and properties.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cooling The cooling data struct.
 * @param entropy_floor_props The entropy floor assumed in this run.
 * @return 1 if the gas can form stars, 0 otherwise.
 */
INLINE static int star_formation_is_star_forming_subgrid(
    const struct part *p, const struct xpart *xp,
    const struct star_formation *starform, const struct phys_const *phys_const,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const struct entropy_floor_properties *entropy_floor_props) {

  const double number_density_to_cgs =
      units_cgs_conversion_factor(us, UNIT_CONV_NUMBER_DENSITY);

  /* Get the Hydrogen mass fraction */
  const double XH = chemistry_get_metal_mass_fraction_for_star_formation(
      p)[chemistry_element_H];

  /* Get the subgrid properties
   * Note these are both in physical frame already */
  const double subgrid_T_cgs = cooling_get_subgrid_temperature(p, xp);
  const double subgrid_rho = cooling_get_subgrid_density(p, xp);
  const double subgrid_n_H = subgrid_rho * XH / phys_const->const_proton_mass;
  const double subgrid_n_H_cgs = subgrid_n_H * number_density_to_cgs;

  /* Now, determine whether we are very cold or (cold and dense) enough
   *
   * This would typically be (T < 10^3 OR (T < 10^4.5 AND n_H > 10))
   * with T and n_H subgrid properties.
   *
   * Recall that particles above the EoS have T_sub = T and rho_sub = rho.
   */
  return ((subgrid_T_cgs < starform->subgrid_thresh.T_threshold) &&
          (subgrid_n_H_cgs > starform->subgrid_thresh.nH_threshold));
}

/**
 * @brief Calculate if the gas particle satisfies the conditions for star
 *        formation.
 *
 * @param starform the star formation law properties to use.
 * @param p the gas particles.
 * @param xp the additional properties of the gas particles.
 * @param phys_const the physical constants in internal units.
 * @param cosmo the cosmological parameters and properties.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cooling The cooling data struct.
 * @param entropy_floor_props The entropy floor assumed in this run.
 * @return 1 if the gas can form stars, 0 otherwise.
 */
INLINE static int star_formation_is_star_forming(
    const struct part *p, const struct xpart *xp,
    const struct star_formation *starform, const struct phys_const *phys_const,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const struct entropy_floor_properties *entropy_floor_props) {

  /* No star formation for particles in the wind or with cooling shut off */
  if (p->decoupled || p->feedback_data.cooling_shutoff_delay_time > 0.f)
    return 0;

  /* No star formation when outside subgrid model */
  if (cooling_get_subgrid_temperature(p, xp) <= 0.f) return 0;

  /* Minimal density (converted from mean baryonic density)
   * for star formation */
  const float rho_mean_b_times_min_over_den =
      cosmo->mean_density_Omega_b * starform->min_over_den;

  /* Physical density of the particle */
  const float physical_density = hydro_get_physical_density(p, cosmo);

  /* Check overdensity criterion */
  if (physical_density < rho_mean_b_times_min_over_den) return 0;

  return star_formation_is_star_forming_subgrid(p, xp, starform, phys_const,
                                                cosmo, hydro_props, us, cooling,
                                                entropy_floor_props);
}

/* Defined below (also used by the WadaNorman and lognormal SF laws) */
INLINE static float star_formation_KMT_H2_fraction(
    const struct part *p, const struct star_formation *starform,
    const struct cosmology *cosmo, const float physical_density,
    const float Z_min_solar);

/**
 * @brief Compute the star-formation rate of a given particle and store
 * it into the #part. The star formation is calculated as a simple
 * Schmidt law with an efficiency per free-fall time that can be specified,
 * the free-fall time is based on the total SPH density.
 *
 * @param p #part.
 * @param xp the #xpart.
 * @param starform the star formation law properties to use
 * @param phys_const the physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cosmo the cosmological parameters and properties.
 * @param dt_star The time-step of this particle.
 */
INLINE static void star_formation_compute_SFR_schmidt_law(
    struct part *p, struct xpart *xp, const struct star_formation *starform,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct cosmology *cosmo, const double dt_star) {

  /* Physical mass density of this particle */
  const float physical_density = cooling_get_subgrid_density(p, xp);

  /* Calculate the SFR per gas mass */
  const float SFRpergasmass =
      starform->schmidt_law.mdot_const * sqrt(physical_density);

  /* If we're here, we've already satisfied the (rho,T) criterion for SF */
  float H2_fraction = 1.f;

  /* Compute H2 fraction in KMT model if desired (Z' floored at 0.01) */
  if (starform->H2_model == kiara_star_formation_kmt_model)
    H2_fraction =
        star_formation_KMT_H2_fraction(p, starform, cosmo, physical_density,
                                       0.01f);

  /* Compute the SFR */
  p->sf_data.SFR = SFRpergasmass * H2_fraction * hydro_get_mass(p);

  /* Store dense gas fraction */
  p->sf_data.dense_gas_fraction = H2_fraction;
}

/**
 * @brief Compute the star-formation rate of a given particle and store
 * it into the #part. The star formation is calculated based on
 * the model of Wada & Norman 2007, eq. 17
 *
 * @param p #part.
 * @param xp the #xpart.
 * @param starform the star formation law properties to use
 * @param phys_const the physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cosmo the cosmological parameters and properties.
 * @param dt_star The time-step of this particle.
 */
/**
 * @brief H2 fraction of the Krumholz & Gnedin (2011) model (KMT), as in Simba.
 *
 * The gas surface density is rho^2 / |grad rho|, and the metallicity (in
 * solar units) is floored at Z_min_solar. f_H2 = 1 - (3/4) s / (1 + s/4) for
 * s < 2 and 0 above; 1 if the surface density cannot be estimated.
 *
 * @param p #part.
 * @param starform the star formation law properties to use.
 * @param cosmo the cosmological parameters and properties.
 * @param physical_density The (subgrid) physical density of the particle.
 * @param Z_min_solar Floor on the metallicity in solar units.
 */
INLINE static float star_formation_KMT_H2_fraction(
    const struct part *p, const struct star_formation *starform,
    const struct cosmology *cosmo, const float physical_density,
    const float Z_min_solar) {

  float H2_fraction = 1.f;
  double gas_sigma = 0.f;
  float chi = 0.f;
  float s = 0.f;
  /* Clumping factor <n^2>/<n>^2 at the resolved scale (>= 1) */
  float clumping_factor = starform->clumping_factor_scaling;
  float gas_gradrho_mag = 0.f;

  float gas_Z = p->chemistry_data.metal_mass_fraction_total;
  gas_Z /= starform->Z_solar;
  if (gas_Z < Z_min_solar) gas_Z = Z_min_solar;

  if (physical_density > 0.f) {
    gas_gradrho_mag = sqrtf(p->rho_gradient[0] * p->rho_gradient[0] +
                            p->rho_gradient[1] * p->rho_gradient[1] +
                            p->rho_gradient[2] * p->rho_gradient[2]);

    if (gas_gradrho_mag > 0) {
      gas_sigma = (p->rho * p->rho) / gas_gradrho_mag;

      /* surface density must be in Msun/pc^2 */
      gas_sigma *= starform->surface_rho_to_Msun_per_parsec2 * cosmo->a2_inv;

      if (clumping_factor < 1.f) {
        clumping_factor = 1.f;
      }

      /* chi ~ 1/R ~ 1/clump from KG11 eq. 3 */
      chi = 0.756f * (1.f + 3.1f * powf(gas_Z, 0.365f)) *
            (30.f / clumping_factor);
      s = logf(1.f + 0.6f * chi + 0.01f * chi * chi) /
          (0.0396f * powf(clumping_factor, 2.f / 3.f) * gas_Z * gas_sigma);
    }
  }
  /* KMT: f_H2 = 1 - (3/4) s / (1 + s/4) for s < 2, and 0 above */
  if (s > 0.f) {
    H2_fraction = (s < 2.f) ? 1.f - 0.75f * (s / (1.f + 0.25f * s)) : 0.f;
  }
  return H2_fraction;
}

/**
 * @brief The H2 fraction used by the WadaNorman and lognormal SF laws.
 *
 * This is the particle's (cold-phase) H2 fraction, except that gas below the
 * PopIII metallicity threshold uses at least popIII_H2_fraction: primordial
 * gas becomes fully molecular only in collapsing cores far below the
 * resolution (3-body H2 formation at n > 1e8 cm^-3), so its resolved H2
 * fraction does not trace its star formation.
 *
 * Gas below lowZ_KMT_metallicity (solar units; 0 = off) uses at least the
 * KMT H2 fraction at that metallicity: below ~1% solar, the H2 formation time
 * exceeds the free-fall time and stars form in cold atomic gas (Krumholz
 * 2012), so the (crackle) H2 fraction does not trace star formation there.
 * Simba floors Z' at 0.01 in KMT for the same reason.
 *
 * With atomic_SF_efficiency = eps_a > 0, the cold non-molecular gas also
 * forms stars, at eps_a times the H2 rate and weighted by w(Z) (a step at,
 * or exp(-Z/Z_a) with, Z_a = atomic_SF_metallicity): f -> f + eps_a w (1-f),
 * in gas whose host galaxy has stars (galaxy_data.stellar_mass > 0).
 * Where H2 forms more slowly than the gas collapses (low Z), cold atomic
 * gas forms stars (Krumholz 2012; Glover & Clark 2012); outer disks and
 * dwarfs bound this at <~10-20% of the H2 efficiency per unit HI
 * (Bigiel+10; Roychowdhury+14).
 *
 * @param p #part.
 * @param xp the #xpart.
 * @param starform the star formation law properties to use.
 * @param cosmo the cosmological parameters and properties.
 */
INLINE static float star_formation_H2_fraction(
    const struct part *p, const struct xpart *xp,
    const struct star_formation *starform, const struct cosmology *cosmo) {
  float H2_frac = xp->cooling_data.H2I_frac + xp->cooling_data.H2II_frac;
  if (starform->lowZ_KMT_metallicity > 0.f &&
      p->chemistry_data.metal_mass_fraction_total <
          starform->lowZ_KMT_metallicity * starform->Z_solar)
    H2_frac = fmaxf(H2_frac, star_formation_KMT_H2_fraction(
                                 p, starform, cosmo,
                                 cooling_get_subgrid_density(p, xp),
                                 starform->lowZ_KMT_metallicity));
  /* Atomic SF channel: cold non-molecular gas forms stars with a
   * fraction atomic_SF_efficiency of the H2 efficiency, tapered off with
   * metallicity. Only in galaxies that already have stars: the cold phase of
   * starless (near-pristine) haloes sits at T_CMB only because the subgrid
   * model gives it no heating, and has no metal cooling to form a CNM */
  if (starform->atomic_SF_efficiency > 0.f &&
      p->galaxy_data.stellar_mass > 0.f) {
    const float Z_solar_units =
        p->chemistry_data.metal_mass_fraction_total / starform->Z_solar;
    float w = 0.f;
    if (starform->atomic_SF_taper == 1)
      w = expf(-Z_solar_units / starform->atomic_SF_metallicity);
    else if (Z_solar_units < starform->atomic_SF_metallicity)
      w = 1.f;
    H2_frac += starform->atomic_SF_efficiency * w * fmaxf(1.f - H2_frac, 0.f);
  }
  if (starform->popIII_max_metallicity < 0.f) return H2_frac;
  /* Metallicity of the star that would form: gas-phase metals plus those
   * in dust (as in star_formation_copy_properties), which chem5 compares
   * with the same threshold to pick the PopIII IMF */
  float Z = p->chemistry_data.metal_mass_fraction_total;
#if COOLING_GRACKLE_MODE >= 2
  if (p->cooling_data.dust_mass > 0.f)
    Z += p->cooling_data.dust_mass / hydro_get_mass(p);
#endif
  if (Z <= starform->popIII_max_metallicity)
    H2_frac = fmaxf(H2_frac, starform->popIII_H2_fraction);
  return H2_frac;
}

INLINE static void star_formation_compute_SFR_wn07(
    struct part *p, struct xpart *xp, const struct star_formation *starform,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct cosmology *cosmo, const double dt_star) {

  p->sf_data.SFR = 0.f;
  /* Mean density of the gas described by a lognormal PDF (i.e. dense gas). */
  const double rho_V = cooling_get_subgrid_density(p, xp);
  const double rho_0 = starform->lognormal.rho0;

  /* Collect information about galaxy that the particle belongs to */
  const float galaxy_mstar = p->galaxy_data.stellar_mass;
  const float galaxy_ssfr = p->galaxy_data.specific_sfr;
  const float galaxy_sfr = galaxy_mstar * galaxy_ssfr;

  /* Density is too low, so no SF */
  if (rho_V <= 1.001 * rho_0) return;

  /* Calculate SFR efficiency, which WN07 suggests should
   * scale from 0.1 for starbursts to 0.001 for normal galaxies
   */
  double epsc = 0.01;
  /* if it's not in a galaxy, assume it's a small proto-galaxy so starburst */
  if (galaxy_mstar == 0.f) {
    epsc = 0.1;
  } else if (starform->lognormal.wn07_epsc_method == 0) { /* constant value */
    epsc = 0.01;
  }
  /* deviation from all-galaxies main sequence taken from Koprowski+24 */
  else if (starform->lognormal.wn07_epsc_method == 1 ||
           starform->lognormal.wn07_epsc_method == 2) {
    const double mstar = galaxy_mstar * starform->lognormal.to_solar_mass;
    const double sfrmax_data = pow(10., 3.69 - 3.81 * exp(-0.47 * cosmo->z));
    const double M0_data = pow(10., 11.91 - 2.48 * exp(-0.44 * cosmo->z));
    const double sfr_data = sfrmax_data / (1. + (M0_data / mstar));
    const double sfr_msun_per_yr =
        galaxy_sfr * starform->lognormal.to_msun_per_yr;
    if (starform->lognormal.wn07_epsc_method == 1) {
      epsc = 0.01 * sfr_msun_per_yr / sfr_data;
    } else {
      epsc = 0.01 * sqrtf(sfr_msun_per_yr / sfr_data);
    }
  }
  /* deviation from SF-galaxies main sequence data taken from Koprowski+24 */
  else if (starform->lognormal.wn07_epsc_method == 3 ||
           starform->lognormal.wn07_epsc_method == 4) {
    const double mstar = galaxy_mstar * starform->lognormal.to_solar_mass;
    const double sfrmax_data = pow(10., 3.47 - 3.13 * exp(-0.56 * cosmo->z));
    const double M0_data = pow(10., 11.69 - 1.66 * exp(-0.53 * cosmo->z));
    const double sfr_data = sfrmax_data / (1. + (M0_data / mstar));
    const double sfr_msun_per_yr =
        galaxy_sfr * starform->lognormal.to_msun_per_yr;
    epsc = 0.01 * sqrt(sfr_msun_per_yr / sfr_data);
  }
  /* based on direct scaling with sSFR */
  else if (starform->lognormal.wn07_epsc_method == 5) {
    epsc =
        min(galaxy_ssfr * starform->lognormal.time_to_year_inverse * 1.e7, 0.1);
  }
  /* Scale with galaxy SFR instead of SSFR */
  else if (starform->lognormal.wn07_epsc_method == 6) {
    const float sfr_msun_per_yr =
        galaxy_sfr * starform->lognormal.to_msun_per_yr;
    epsc = min(0.001 * cbrt(sfr_msun_per_yr * 300.), 0.1);
    epsc = max(epsc, 0.001);
  } else {
    error("wn07_epsc_method value of %d not recognised",
          starform->lognormal.wn07_epsc_method);
  }

  /* Galaxy-based efficiency, before any redshift scaling; the BH fuel
   * (dense_gas_fraction below) uses this one */
  const double epsc_galaxy = fmax(fmin(epsc, 0.1), 0.001);

  /* Optional redshift dependence, epsc ~ a^k: lower efficiency (longer
   * depletion times) at high redshift */
  if (starform->lognormal.wn07_epsc_redshift_exponent != 0.)
    epsc *= pow(cosmo->a, starform->lognormal.wn07_epsc_redshift_exponent);

  /* Restrict range to that specified in WN07 */
  epsc = min(epsc, 0.1);
  epsc = max(epsc, 0.001);

  /* Calculate parameters in WN07 model */
  const double sigma = sqrt(2. * log(rho_V / rho_0));
  const double z_num = log(starform->lognormal.rhocrit / rho_0) - sigma * sigma;
  const double z_den = sqrt(2.) * sigma;
  const double z = z_num / z_den;

  /* fraction of dense gas */
  const double f_c = 0.5 * erfc(z);

  /* Store dense gas fraction, corrected for sSFR dependence of SF efficiency.
   * It is the BH torque-accretion fuel, so the SF-law redshift scaling of
   * epsc (wn07_epsc_redshift_exponent) is left out of it */
  p->sf_data.dense_gas_fraction = fmin(f_c * epsc_galaxy / 0.01, 1.f);

  /* This is the SFR density from eq. 17, except use actual density rho_V
   * not estimated density rho_c, per free-fall time
   * 1/t_ff = sqrt(32 G rho / (3 pi)) as in the other SF models (the rho_V
   * prefactor is applied below). */
  double rhosfr = epsc * starform->lognormal.ff_const_inv * sqrt(rho_V) * f_c;

  /* Optionally weaken the density dependence of the free-fall rate:
   * 1/t_ff -> 1/(t_ff^q t_ref^(1-q)) = (1/t_ff) (rho_ref/rho_V)^((1-q)/2) */
  if (starform->lognormal.wn07_tff_exponent != 1.)
    rhosfr *= pow(starform->lognormal.wn07_tff_ref_density / rho_V,
                  0.5 * (1. - starform->lognormal.wn07_tff_exponent));

  /* multiply by dense gas effective volume to get SFR (rho_V appears in both
   * this eqn and previous one so it is cancelled out for efficiency) */
  const double sfr =
      rhosfr * (p->cooling_data.subgrid_fcold * hydro_get_mass(p));

  /* Multiply by the H2 fraction (PopIII: see star_formation_H2_fraction) */
  const float H2_frac = star_formation_H2_fraction(p, xp, starform, cosmo);
  p->sf_data.SFR = starform->lognormal.epsilon * sfr * H2_frac;
}

/**
 * @brief Compute the star-formation rate of a given particle and store
 * it into the #part. The star formation is calculated by assuming
 * a lognormal density distribution with a mean density given by the
 * subgrid density, above a critical density threshold that is an
 * input parameter.  Lognormal params based on sims by Wada & Norman 2007.
 *
 * @param p #part.
 * @param xp the #xpart.
 * @param starform the star formation law properties to use
 * @param phys_const the physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cosmo the cosmological parameters and properties.
 * @param dt_star The time-step of this particle.
 */
INLINE static void star_formation_compute_SFR_lognormal(
    struct part *p, struct xpart *xp, const struct star_formation *starform,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct cosmology *cosmo, const double dt_star) {

  /* Limit for Eq. 12 in Wada+Norman 2007 */
  const double rho_limit = 1.001 * starform->lognormal.rho0;

  /* H2 fraction in the particle (PopIII: see star_formation_H2_fraction) */
  const float H2_frac = star_formation_H2_fraction(p, xp, starform, cosmo);

  /* Mean density of the gas described by a lognormal PDF
   * (i.e. subgrid ISM gas) PHYSICAL */
  double rho_V = cooling_get_subgrid_density(p, xp);

  /* SF cannot occur below characteristic
   * density~1 cm^-3 (formulae below give nans)
   */
  if (rho_V < rho_limit || H2_frac <= 0.) {
    p->sf_data.SFR = 0.f;
    return;
  }

  /* Calculate the SFR based on a lognormal density distribution at rho0 with a
   * threshold density for star formation rhocrit.  sigma comes from WN07 model.
   */
  const double rho_0 = starform->lognormal.rho0;
  /* Width of the lognormal with mean density rho_V, as in WN07 */
  const double sigma = sqrt(2. * log(rho_V / rho_0));
  const double z_num =
      log(starform->lognormal.rhocrit / rho_0) - (sigma * sigma);
  const double z_den = sqrt(2.) * sigma;
  const double z = z_num / z_den;

  /* Calculate lognormal fraction from the WN07 model */
  const double f_c = 0.5 * erfc(z);

  /* Store dense gas fraction */
  p->sf_data.dense_gas_fraction = f_c;

  /* Calculate the SFR per gas mass, using lognormal mass fraction above
   * rhocrit as efficiency, with the free-fall time at the same (subgrid)
   * density as the lognormal
   */
  const double sSFR = f_c * starform->lognormal.ff_const_inv * sqrt(rho_V);

  const double mass =
      H2_frac * p->cooling_data.subgrid_fcold * hydro_get_mass(p);

  /* Store the SFR */
  p->sf_data.SFR = starform->lognormal.epsilon * sSFR * mass;
}

/**
 * @brief Compute the star-formation rate of a given particle and store
 * it into the #part.  This involves computing H2 fraction, then using
 * the chosen SF model to compute the SFR.
 *
 * @param p #part.
 * @param xp the #xpart.
 * @param starform the star formation law properties to use
 * @param phys_const the physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cosmo the cosmological parameters and properties.
 * @param dt_star The time-step of this particle.
 */
INLINE static void star_formation_compute_SFR(
    struct part *p, struct xpart *xp, const struct star_formation *starform,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct cosmology *cosmo, const double dt_star) {

  /* A non-positive SFR stores (minus) the scale-factor when the particle
   * was last star-forming; keep that record below if no SFR results. */
  const float SFR_old = p->sf_data.SFR;

  /* Abort early if time-step size is 0 */
  if (dt_star == 0.) {
    p->sf_data.SFR = 0.f;
    return;
  }

  /* No star formation for particles in the wind or with cooling shut off */
  if (p->decoupled || p->feedback_data.cooling_shutoff_delay_time > 0.f) {
    p->sf_data.SFR = 0.f;
    return;
  }

  /* Now compute the star formation rate and save it to the particle */
  switch (starform->SF_model) {
    case kiara_star_formation_SchmidtLaw:
      star_formation_compute_SFR_schmidt_law(p, xp, starform, phys_const,
                                             hydro_props, cosmo, dt_star);
      break;
    case kiara_star_formation_WadaNorman:
      star_formation_compute_SFR_wn07(p, xp, starform, phys_const, hydro_props,
                                      cosmo, dt_star);
      break;
    case kiara_star_formation_lognormal:
      star_formation_compute_SFR_lognormal(p, xp, starform, phys_const,
                                           hydro_props, cosmo, dt_star);
      break;
    default:
      error("Invalid SF model in star formation!!!");
      break;
  }

  /* Eligible gas can still get no SFR (e.g. below rho_0 or without H2):
   * treat it as not star-forming rather than erasing the record of when
   * it last was (KIARA runs are cosmological, so this is a scale-factor) */
  if (!(p->sf_data.SFR > 0.f)) {
    p->sf_data.SFR = (SFR_old > 0.f) ? -cosmo->a : min(SFR_old, 0.f);
  }
}

/**
 * @brief Returns the number of new star particles to create per SF event.
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param starform The properties of the star formation model.
 *
 * @return The number of extra star particles to generate per gas particles.
 *        (return 0 if the gas particle itself is to be converted)
 */
INLINE static int star_formation_number_spart_to_spawn(
    struct part *p, struct xpart *xp, const struct star_formation *starform) {

  return 0;
}

/**
 * @brief Returns the number of particles to convert per SF event.
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param starform The properties of the star formation model.
 *
 * @return The number of particles to generate per gas particles.
 *        (This has to be 0 or 1)
 */
INLINE static int star_formation_number_spart_to_convert(
    const struct part *p, const struct xpart *xp,
    const struct star_formation *starform) {

  return 1;
}

/**
 * @brief Decides whether a particle should be converted into a
 * star or not.
 *
 * Equation 21 of Schaye & Dalla Vecchia 2008.
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param starform The properties of the star formation model.
 * @param e The #engine (for random numbers).
 * @param dt_star The time-step of this particle
 * @return 1 if a conversion should be done, 0 otherwise.
 */
INLINE static int star_formation_should_convert_to_star(
    const struct part *p, const struct xpart *xp,
    const struct star_formation *starform, const struct engine *e,
    const double dt_star) {

  /* Calculate the propability of forming a star */
  const double prob = max(p->sf_data.SFR, 0.f) * dt_star / hydro_get_mass(p);

  /* Get a unique random number between 0 and 1 for star formation */
  const double random_number =
      random_unit_interval(p->id, e->ti_current, random_number_star_formation);

  /* Have we been lucky and need to form a star? */
  return (prob > random_number);
}

/**
 * @brief Decides whether a new particle should be created or if the hydro
 * particle needs to be transformed.
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param starform The properties of the star formation model.
 *
 * @return 1 if a new spart needs to be created.
 */
INLINE static int star_formation_should_spawn_spart(
    struct part *p, struct xpart *xp, const struct star_formation *starform) {
  return 0;
}

/**
 * @brief Update the SF properties of a particle that is not star forming.
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param e The #engine.
 * @param starform The properties of the star formation model.
 * @param with_cosmology Are we running with cosmology switched on?
 */
INLINE static void star_formation_update_part_not_SFR(
    struct part *p, struct xpart *xp, const struct engine *e,
    const struct star_formation *starform, const int with_cosmology) {

  /* Check if it is the first time steps after star formation */
  if (p->sf_data.SFR > 0.f) {

    /* Record the current time as an indicator of when this particle was last
       star-forming. */
    if (with_cosmology) {
      p->sf_data.SFR = -e->cosmology->a;
    } else {
      p->sf_data.SFR = -e->time;
    }
  }
}

/**
 * @brief Copies the properties of the gas particle over to the
 * star particle
 *
 * @param e The #engine
 * @param p the gas particles.
 * @param xp the additional properties of the gas particles.
 * @param sp the new created star particle with its properties.
 * @param starform the star formation law properties to use.
 * @param cosmo the cosmological parameters and properties.
 * @param with_cosmology if we run with cosmology.
 * @param phys_const the physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cooling The cooling data struct.
 * @param chem_data The global properties of the chemistry scheme.
 * @param convert_part Did we convert a part (or spawned one)?
 * @param displacement (return) The random displacement of the new star from
 * the gas particle position (up to 0.1 h per axis), to avoid zero
 * separations.
 */
INLINE static void star_formation_copy_properties(
    const struct part *p, const struct xpart *xp, struct spart *sp,
    const struct engine *e, const struct star_formation *starform,
    const struct cosmology *cosmo, const int with_cosmology,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const struct chemistry_global_data *chem_data, const int convert_part,
    float displacement[3]) {

  /* Store the current mass */
  sp->mass = hydro_get_mass(p);

  /* Store the current mass as the initial mass */
  sp->mass_init = hydro_get_mass(p);

  /* Store either the birth_scale_factor or birth_time depending  */
  if (with_cosmology) {
    sp->birth_scale_factor = cosmo->a;
  } else {
    sp->birth_time = e->time;
  }

  /* Move over the splitting data */
  sp->split_data = xp->split_data;

  /* Store the chemistry struct in the star particle */
  for (int elem = 0; elem < chemistry_element_count; elem++) {
    sp->chemistry_data.metal_mass_fraction[elem] =
        p->chemistry_data.metal_mass_fraction[elem];
  }
  sp->chemistry_data.metal_mass_fraction_total =
      p->chemistry_data.metal_mass_fraction_total;

#if COOLING_GRACKLE_MODE >= 2
  /* The gas metal fractions are gas-phase only (X + Y + Z + D = 1): the star
   * forms from all of the gas, so add the metals locked in dust back in */
  if (p->cooling_data.dust_mass > 0.f) {
    const float D = p->cooling_data.dust_mass / hydro_get_mass(p);
    for (int elem = 0; elem < chemistry_element_count; elem++) {
      const int d = dust_element_of_chemistry(elem);
      if (d >= 0) {
        sp->chemistry_data.metal_mass_fraction[elem] +=
            D * p->cooling_data.dust_mass_fraction[d];
      }
    }
    /* All of the dust is metals */
    sp->chemistry_data.metal_mass_fraction_total += D;
  }
#endif

  /* Store the tracers data */
  sp->tracers_data = xp->tracers_data;

  /* Store the birth density in the star particle */
  sp->birth_density = cooling_get_subgrid_density(p, xp);

  /* Store the birth temperature in the star particle */
  sp->birth_temperature = cooling_get_subgrid_temperature(p, xp);

  /* Flag that this particle has not done feedback yet
  sp->feedback_data.physical_energy_reservoir = 0.;
  sp->feedback_data.N_launched = 0;
  sp->feedback_data.mass_to_launch = 0.f;
  sp->feedback_data.total_mass_kicked = 0.f;
  sp->feedback_data.wind_velocity = 0.f;*/
  sp->last_enrichment_time = sp->birth_time;
  sp->count_since_last_enrichment = 0;

  /* Copy FoF galaxy data from spawning particle */
  sp->galaxy_data.stellar_mass = p->galaxy_data.stellar_mass;
  sp->galaxy_data.gas_mass = p->galaxy_data.gas_mass;
  sp->galaxy_data.specific_sfr = p->galaxy_data.specific_sfr;
  sp->galaxy_data.sfr_radius = p->galaxy_data.sfr_radius;
  sp->galaxy_data.centre_distance = p->galaxy_data.centre_distance;

  /* Slightly displace spawned particle to avoid zeros */
  if (1) {

    const float max_displacement = 0.1;
    /* Use streams other than random_number_star_formation: a converted
     * star keeps the gas ID, so that stream would give the same number as
     * the draw that formed the star (r < prob, i.e. delta_x ~ -1). These
     * enrichment streams are not used by the KIARA model. */
    const double delta_x =
        2.f * random_unit_interval(sp->id, e->ti_current,
                                   random_number_enrichment_1) -
        1.f;
    const double delta_y =
        2.f * random_unit_interval(sp->id, e->ti_current,
                                   random_number_enrichment_2) -
        1.f;
    const double delta_z =
        2.f * random_unit_interval(sp->id, e->ti_current,
                                   random_number_enrichment_3) -
        1.f;

    /* Update the displacement */
    displacement[0] = delta_x * max_displacement * p->h;
    displacement[1] = delta_y * max_displacement * p->h;
    displacement[2] = delta_z * max_displacement * p->h;

    /* Move the spart */
    sp->x[0] += displacement[0];
    sp->x[1] += displacement[1];
    sp->x[2] += displacement[2];

    /* Copy the position to the gpart */
    sp->gpart->x[0] = sp->x[0];
    sp->gpart->x[1] = sp->x[1];
    sp->gpart->x[2] = sp->x[2];
  }
}

/**
 * @brief initialization of the star formation law
 *
 * @param parameter_file The parsed parameter file
 * @param phys_const Physical constants in internal units
 * @param us The current internal system of units.
 * @param hydro_props The propertis of the hydro model.
 * @param cosmo The current cosmological model.
 * @param entropy_floor The properties of the entropy floor used in this
 * simulation.
 * @param starform the star formation law properties to initialize
 */
INLINE static void starformation_init_backend(
    struct swift_params *parameter_file, const struct phys_const *phys_const,
    const struct unit_system *us, const struct hydro_props *hydro_props,
    const struct cosmology *cosmo,
    const struct entropy_floor_properties *entropy_floor,
    struct star_formation *starform) {

  /* Get the Gravitational constant */
  const double G_newton = phys_const->const_newton_G;

  /* CGS density conversion */
  const double rho_to_cgs = units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);

  /* Get the surface density unit Msun / pc^2 in internal units */
  const double Msun_per_pc2 =
      phys_const->const_solar_mass /
      (phys_const->const_parsec * phys_const->const_parsec);

  starform->surface_rho_to_Msun_per_parsec2 = 1. / Msun_per_pc2;
  starform->conv_factor_surface_rho_to_cgs =
      rho_to_cgs * units_cgs_conversion_factor(us, UNIT_CONV_LENGTH);

  /* Read the SF model we are using */
  char SF_model[32];
  parser_get_param_string(parameter_file, "KIARAStarFormation:SF_model",
                          SF_model);

  if (strstr(SF_model, "SchmidtLaw") != NULL) {
    starform->SF_model = kiara_star_formation_SchmidtLaw;
  } else if (strstr(SF_model, "WadaNorman") != NULL) {
    starform->SF_model = kiara_star_formation_WadaNorman;
  } else if (strstr(SF_model, "lognormal") != NULL) {
    starform->SF_model = kiara_star_formation_lognormal;
  } else {
    error("Invalid SF model in SF params %s", SF_model);
  }

  /* Read the H2 model we are using */
  char H2_model[32];
  parser_get_param_string(parameter_file, "KIARAStarFormation:H2_model",
                          H2_model);

  if (strstr(H2_model, "Thresh") != NULL) {
    starform->H2_model = kiara_star_formation_density_thresh;
  } else if (strstr(H2_model, "KMT") != NULL) {
    starform->H2_model = kiara_star_formation_kmt_model;
    if (starform->SF_model != kiara_star_formation_SchmidtLaw) {
      error("KMT H2 model can only be used with Schmidt Law SF model");
    }
  } else if (strstr(H2_model, "Grackle") != NULL) {
    starform->H2_model = kiara_star_formation_grackle_model;
  } else {
    error("Invalid H2 model in SF params %s", H2_model);
  }

  /* Read the ISM subgrid clumping factor <n^2>/<n>^2 at the resolved
   * scale (KMT model only)
   */
  starform->clumping_factor_scaling = parser_get_opt_param_double(
      parameter_file, "KIARAStarFormation:clumping_factor_scaling", 30.f);

  /* Read the total metal mass fraction of the Sun */
  starform->Z_solar = parser_get_opt_param_double(
      parameter_file, "KIARAStarFormation:Z_solar", 0.0134f);

  /* Low-metallicity star formation from the KMT H2 fraction */
  starform->lowZ_KMT_metallicity = parser_get_opt_param_float(
      parameter_file, "KIARAStarFormation:lowZ_KMT_metallicity", 0.f);
  if (starform->lowZ_KMT_metallicity < 0.f)
    error("KIARAStarFormation:lowZ_KMT_metallicity must be >= 0");
  if (starform->lowZ_KMT_metallicity > 0.f &&
      starform->SF_model == kiara_star_formation_SchmidtLaw)
    error(
        "KIARAStarFormation:lowZ_KMT_metallicity is for the WadaNorman and "
        "lognormal SF models (use H2_model KMT with SchmidtLaw)");

  /* Atomic (non-H2) star formation channel */
  starform->atomic_SF_efficiency = parser_get_opt_param_float(
      parameter_file, "KIARAStarFormation:atomic_SF_efficiency", 0.f);
  starform->atomic_SF_metallicity = parser_get_opt_param_float(
      parameter_file, "KIARAStarFormation:atomic_SF_metallicity", 0.1f);
  starform->atomic_SF_taper = parser_get_opt_param_int(
      parameter_file, "KIARAStarFormation:atomic_SF_taper", 1);
  if (starform->atomic_SF_efficiency < 0.f ||
      starform->atomic_SF_efficiency > 1.f)
    error("KIARAStarFormation:atomic_SF_efficiency must be in [0, 1]");
  if (starform->atomic_SF_metallicity <= 0.f)
    error("KIARAStarFormation:atomic_SF_metallicity must be > 0");
  if (starform->atomic_SF_taper != 0 && starform->atomic_SF_taper != 1)
    error("KIARAStarFormation:atomic_SF_taper must be 0 (step) or 1 (exp)");
  if (starform->atomic_SF_efficiency > 0.f &&
      starform->SF_model == kiara_star_formation_SchmidtLaw)
    error(
        "KIARAStarFormation:atomic_SF_efficiency is for the WadaNorman and "
        "lognormal SF models");

  /* PopIII star formation: the threshold is chem5's PopIII metallicity, so
   * that the stars formed this way get the PopIII IMF */
  /* Same type and default as in feedback_props_init(): the parser refuses
   * a parameter read twice with different defaults */
  starform->popIII_max_metallicity = (float)parser_get_opt_param_double(
      parameter_file, "KIARAFeedback:popIII_max_metallicity", -999.);
  starform->popIII_H2_fraction = parser_get_opt_param_float(
      parameter_file, "KIARAStarFormation:popIII_H2_fraction", 1.f);
  if (starform->popIII_H2_fraction < 0.f || starform->popIII_H2_fraction > 1.f)
    error("KIARAStarFormation:popIII_H2_fraction must be in [0, 1]");
  if (starform->popIII_max_metallicity >= 0.f &&
      starform->SF_model == kiara_star_formation_SchmidtLaw &&
      starform->H2_model != kiara_star_formation_kmt_model)
    message(
        "PopIII: the SchmidtLaw SF model does not use the H2 fraction "
        "(except with KMT), so popIII_H2_fraction has no effect");

  /* Read the critical density contrast from the parameter file*/
  starform->min_over_den = parser_get_param_double(
      parameter_file, "KIARAStarFormation:min_over_density");

  /* Read threshold properties */
  starform->subgrid_thresh.T_threshold = parser_get_param_double(
      parameter_file, "KIARAStarFormation:threshold_temperature_K");

  starform->subgrid_thresh.nH_threshold = parser_get_param_double(
      parameter_file, "KIARAStarFormation:threshold_number_density_H_p_cm3");

  /* Calculate the ff constant */
  const double ff_const = sqrt(3. * M_PI / (32. * G_newton));

  /* Overall SFR normalisation, for all SF models: the efficiency per
   * free-fall time (SchmidtLaw) or a multiplier of the model SFR (WadaNorman,
   * lognormal). It replaces lognormal_epsilon; refuse the old name so that an
   * old parameter file cannot silently pick up a different value. */
  if (parser_does_param_exist(parameter_file,
                              "KIARAStarFormation:lognormal_epsilon"))
    error(
        "KIARAStarFormation:lognormal_epsilon has been renamed to "
        "KIARAStarFormation:star_formation_efficiency (used by all the KIARA "
        "SF models); please update the parameter file.");
  const double sfe = parser_get_opt_param_double(
      parameter_file, "KIARAStarFormation:star_formation_efficiency", 1.);

  if (starform->SF_model == kiara_star_formation_SchmidtLaw) {
    /* Get the star formation efficiency */
    starform->schmidt_law.sfe = sfe;

    /* Calculate the constant */
    starform->schmidt_law.mdot_const = starform->schmidt_law.sfe / ff_const;
  } else if (starform->SF_model == kiara_star_formation_WadaNorman ||
             starform->SF_model == kiara_star_formation_lognormal) {

    /* Critical density for SF (in physical cm^-3) for lognormal SF model */
    starform->lognormal.ncrit = parser_get_opt_param_double(
        parameter_file, "KIARAStarFormation:lognormal_critical_density", 1.e3);

    /* code units */
    starform->lognormal.rhocrit =
        starform->lognormal.ncrit * 1.673e-24 / rho_to_cgs;

    /* Set characeristic density of ISM lognormal (Table 1 of Wada+Norman07)
     * in code units */
    starform->lognormal.rho0 =
        pow(10., -1.5) * 1.98841e33 / (rho_to_cgs * pow(3.08567758149e18, 3.));

    /* Multiplier of the model SFR (star_formation_efficiency) */
    starform->lognormal.epsilon = sfe;

    /* used to scale epsilon_c (efficiency) in lognormal model to sSFR */
    starform->lognormal.time_to_year_inverse =
        (365.25 * 24. * 60. * 60.) /
        units_cgs_conversion_factor(us, UNIT_CONV_TIME);

    /* used to scale epsilon_c (efficiency) in lognormal model to SFR */
    starform->lognormal.to_solar_mass =
        units_cgs_conversion_factor(us, UNIT_CONV_MASS) / 1.98841e33;

    /* used to scale epsilon_c (efficiency) in lognormal model to SFR */
    starform->lognormal.to_msun_per_yr =
        units_cgs_conversion_factor(us, UNIT_CONV_SFR) / 1.98841e33 *
        (365.25 * 24. * 60. * 60.);

    /* Calculate the constant needed for the free-fall time */
    starform->lognormal.ff_const_inv = 1. / ff_const;

    if (starform->SF_model == kiara_star_formation_WadaNorman) {
      starform->lognormal.wn07_epsc_method = parser_get_opt_param_int(
          parameter_file, "KIARAStarFormation:wn07_epsc_method", 0);
      starform->lognormal.wn07_tff_exponent = parser_get_opt_param_double(
          parameter_file, "KIARAStarFormation:wn07_tff_exponent", 1.);
      /* Same convention as lognormal_critical_density: rho / m_H, cm^-3 */
      starform->lognormal.wn07_tff_ref_density =
          parser_get_opt_param_double(
              parameter_file, "KIARAStarFormation:wn07_tff_ref_density_cm3",
              500.) *
          1.673e-24 / rho_to_cgs;
      starform->lognormal.wn07_epsc_redshift_exponent =
          parser_get_opt_param_double(
              parameter_file, "KIARAStarFormation:wn07_epsc_redshift_exponent",
              0.);
      if (starform->lognormal.wn07_tff_exponent < 0. ||
          starform->lognormal.wn07_tff_exponent > 1.)
        error("KIARAStarFormation:wn07_tff_exponent must be in [0, 1]");
    }
  }
}

/**
 * @brief Prints the used parameters of the star formation law
 *
 * @param starform the star formation law properties.
 * */
INLINE static void starformation_print_backend(
    const struct star_formation *starform) {

  message("Star formation model is KIARA");

  message(
      "Particles are eligible for star formation if their have "
      "T < %e K, n_H > %e cm^-3, and overdensity > %e",
      starform->subgrid_thresh.T_threshold,
      starform->subgrid_thresh.nH_threshold, starform->min_over_den);

  if (starform->lowZ_KMT_metallicity > 0.f)
    message(
        "Low-metallicity star formation: gas with Z < %g Z_sun uses at least "
        "the KMT H2 fraction at %g Z_sun (clumping factor %g)",
        starform->lowZ_KMT_metallicity, starform->lowZ_KMT_metallicity,
        starform->clumping_factor_scaling);

  if (starform->atomic_SF_efficiency > 0.f)
    message(
        "Atomic star formation: cold non-H2 gas in galaxies with stars forms "
        "stars at %g x the H2 rate, weighted by %s %g Z_sun",
        starform->atomic_SF_efficiency,
        starform->atomic_SF_taper == 1 ? "exp(-Z/Z_a) with Z_a =" : "Z <",
        starform->atomic_SF_metallicity);

  if (starform->popIII_max_metallicity >= 0.f)
    message(
        "PopIII star formation: gas with Z <= %g forms stars with an H2 "
        "fraction of at least %g",
        starform->popIII_max_metallicity, starform->popIII_H2_fraction);

  if (starform->SF_model == kiara_star_formation_SchmidtLaw) {
    message(
        "Star formation law is a Schmidt law: Star formation "
        "efficiency = %e",
        starform->schmidt_law.sfe);
  } else if (starform->SF_model == kiara_star_formation_WadaNorman) {
    message(
        "Star formation based on Wada+Norman 2007: critical "
        "density (code units) = %e, efficiency = %e, free-fall rate "
        "~ t_ff^-%g with t_ref = t_ff at %e (code units), epsc ~ a^%g",
        starform->lognormal.rhocrit, starform->lognormal.epsilon,
        starform->lognormal.wn07_tff_exponent,
        starform->lognormal.wn07_tff_ref_density,
        starform->lognormal.wn07_epsc_redshift_exponent);
  } else if (starform->SF_model == kiara_star_formation_lognormal) {
    message(
        "Star formation based on lognormal density pdf: "
        "critical density (code units) = %e"
        "efficiency = %e",
        starform->lognormal.rhocrit, starform->lognormal.epsilon);
  } else {
    error("Invalid SF model in star formation!!!");
  }
}

/**
 * @brief Return the star formation rate of a particle.
 * Remember that SFR can be <0 because it stores last expansion factor
 * when it was SF.
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return The SFR (internal units), 0 if not star-forming.
 */
INLINE static float star_formation_get_SFR(const struct part *p,
                                           const struct xpart *xp) {
  if (p->sf_data.SFR <= 0.)
    return 0.f;
  else
    return p->sf_data.SFR;
}

/**
 * @brief Finishes the density calculation.
 *
 * Nothing to do here. We do not need to compute any quantity in the hydro
 * density loop for the KIARA star formation model.
 *
 * @param p The particle to act upon
 * @param xp The extra particle to act upon
 * @param cd The global star_formation information.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void star_formation_end_density(
    struct part *p, struct xpart *xp, const struct star_formation *cd,
    const struct cosmology *cosmo) {}

/**
 * @brief Sets all particle fields to sensible values when the #part has 0 ngbs.
 *
 * Nothing to do here. We do not need to compute any quantity in the hydro
 * density loop for the KIARA star formation model.
 *
 * @param p The particle to act upon
 * @param xp The extended particle data to act upon
 * @param cd #star_formation containing star_formation informations.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void
star_formation_part_has_no_neighbours(struct part *p, struct xpart *xp,
                                      const struct star_formation *cd,
                                      const struct cosmology *cosmo) {}

/**
 * @brief Sets the star_formation properties of the (x-)particles to a valid
 * state to start the density loop.
 *
 * @param data The global star_formation information used for this run.
 * @param p Pointer to the particle data.
 */
__attribute__((always_inline)) INLINE static void star_formation_init_part(
    struct part *p, const struct star_formation *data) {

  p->sf_data.dense_gas_fraction = 0.f;
}

/**
 * @brief Sets the star_formation properties of the (x-)particles to a valid
 * start state at the beginning of the simulation after the ICs have been read.
 *
 * @param phys_const The physical constant in internal units.
 * @param us The unit system.
 * @param cosmo The current cosmological model.
 * @param data The global star_formation information used for this run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
__attribute__((always_inline)) INLINE static void
star_formation_first_init_part(const struct phys_const *phys_const,
                               const struct unit_system *us,
                               const struct cosmology *cosmo,
                               const struct star_formation *data,
                               struct part *p, struct xpart *xp) {
  /* This may need to be updated elsewhere */
  star_formation_init_part(p, data);
}

/**
 * @brief Split the star formation content of a particle into n pieces
 *
 * We only need to split the SFR if it is positive, i.e. it is not
 * storing the redshift/time of last SF event.
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param n The number of pieces to split into.
 */
__attribute__((always_inline)) INLINE static void star_formation_split_part(
    struct part *p, struct xpart *xp, const double n) {

  if (p->sf_data.SFR > 0.) p->sf_data.SFR /= n;
}

/**
 * @brief Deal with the case where no spart are available for star formation.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 */
__attribute__((always_inline)) INLINE static void
star_formation_no_spart_available(const struct engine *e, const struct part *p,
                                  const struct xpart *xp) {
  /* Nothing to do, we just skip it and deal with it next step */
}

/**
 * @brief Compute some information for the star formation model based
 * on all the particles that were read in.
 *
 * This is called once on start-up of the code.
 *
 * Nothing to do here for KIARA.
 *
 * @param star_form The #star_formation structure.
 * @param e The #engine.
 */
__attribute__((always_inline)) INLINE static void
star_formation_first_init_stats(struct star_formation *star_form,
                                const struct engine *e) {}

#endif /* SWIFT_KIARA_STAR_FORMATION_H */
