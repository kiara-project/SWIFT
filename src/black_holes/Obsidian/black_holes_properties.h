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
#ifndef SWIFT_OBSIDIAN_BLACK_HOLES_PROPERTIES_H
#define SWIFT_OBSIDIAN_BLACK_HOLES_PROPERTIES_H

/* Config parameters. */
#include <config.h>

/* Local includes. */
#include "chemistry.h"
#include "parser_mass.h"
#include "exp10.h"
#include "hydro_properties.h"
#include "kernel_gravity.h"

/* Includes. */
#include <ctype.h>
#include <float.h>
#include <math.h>
#include <string.h>
#if defined(RT_KIARA) && defined(HAVE_HDF5)
#include <hdf5.h>
#endif

#ifdef RT_KIARA
/*! Maximal dimensions of the KIARA-RT AGN spectral table (M_BH, Eddington
 * ratio, spin), stored in the properties so that restart files keep it */
#define BH_RT_AGN_MAX_M 32
#define BH_RT_AGN_MAX_L 32
#define BH_RT_AGN_MAX_S 16
#endif

enum BH_states {
  BH_states_adaf = 0, /* < 0.03 Mdot,BH / Mdot,Edd */
  BH_states_quasar,   /* 0.03 < Mdot,BH / Mdot,Edd < 0.3 */
  BH_states_slim_disk /* Mdot,BH/Mdot,Edd > 0.3 */
};

enum BH_merger_thresholds {
  BH_mergers_circular_velocity,        /*< v_circ at separation, as in EAGLE */
  BH_mergers_escape_velocity,          /*< v_esc at separation */
  BH_mergers_dynamical_escape_velocity /*< combined v_esc_dyn at separation */
};

enum BH_loading_types {
  BH_jet_momentum_loaded, /* Momentum loaded jet, with subgrid energy loading */
  BH_jet_energy_loaded,   /* Energy loaded jet, no subgrid */
  BH_jet_mixed_loaded     /* A mix between momentum and energy loading */
};

enum thin_disc_regions {
  TD_region_B, /*< Region B from Shakura & Sunyaev (1973) */
  TD_region_C  /*< Region C from Shakura & Sunyaev (1973) */
};

/**
 * @brief Properties of black holes and AGN feedback in the EAGEL model.
 */
struct black_holes_props {

  /* ----- Basic neighbour search properties ------ */

  /*! Resolution parameter */
  float eta_neighbours;

  /*! Target weightd number of neighbours (for info only)*/
  float target_neighbours;

  /*! Smoothing length tolerance */
  float h_tolerance;

  /*! Maximum smoothing length (co-moving; <= 0 = the hydro h_max) */
  float h_max;

  /*! Maximum smoothing length in units of the current Plummer-equivalent
   * baryon softening ("<x> eps"; 0 = not used, h_max applies) */
  float h_max_eps;

  /*! Minimum smoothing length (co-moving; <= 0 = the hydro h_min) */
  float h_min;

  /*! Minimum smoothing length in units of the current Plummer-equivalent
   * baryon softening ("<x> eps"; 0 = not used, h_min applies) */
  float h_min_eps;

  /*! Tolerance on neighbour number  (for info only)*/
  float delta_neighbours;

  /*! Maximal number of iterations to converge h */
  int max_smoothing_iterations;

  /*! Maximal change of h over one time-step */
  float log_max_h_change;

  /*! Gravitational constant */
  float const_newton_G;

  /* ----- Initialisation properties  ------ */

  /*! Mass of a BH seed at creation time */
  float subgrid_seed_mass;

  /*! Should we use the subgrid mass specified in ICs? */
  int use_subgrid_mass_from_ics;

  /*! Should we enforce positive subgrid masses initially? */
  int with_subgrid_mass_check;

  /* ----- Properties of the accretion model ------ */

  /*! Radiative efficiency of the black holes. */
  float epsilon_r;

  /*! Maximal fraction of the Eddington rate allowed for total accretion. */
  float f_Edd_maximum;

  /*! Maximal fraction of the Eddington rate allowed for Bondi accretion alone.
   */
  float f_Edd_Bondi_maximum;

  /*! Maximum BH mass to use in calculating Bondi rate */
  float bondi_BH_mass_cap;

  /*! Minimum gas particle mass in nibbling mode */
  float min_gas_mass_for_nibbling;

  /*! Switch to calculate the sound speed with a fixed T near the EoS */
  int with_fixed_T_near_EoS;

  /*! Factor above EoS below which fixed T applies for sound speed */
  float fixed_T_above_EoS_factor;

  /*! Where do we distinguish between hot gas for Bondi? */
  float environment_temperature_cut;

  /*! Where do we distinguish between cold gas for torque accretion? */
  float cold_gas_temperature_cut;

  /*! Inverse of number of dynamical times over which gas is accreted from
   * accretion disk */
  float inverse_dynamical_time_factor;

  /*! Max dynamical time over which gas is accreted from accretion disk */
  float dynamical_time_max;

  /*! Method to compute torque accretion rate:
   * 0=Mgas/tdyn on all gas; 1=Mgas/tdyn on disk gas; 2=Simba-style(HQ11) */
  int torque_accretion_method;

  /*! Normalization of the torque accretion rate */
  float torque_accretion_norm;

  /*! Factor in front of M/(dM/dt) for timestepping */
  float dt_accretion_factor;

  /*! Factor for exponentially limiting black hole growth in early stages. */
  float bh_characteristic_suppression_mass;

  /*! SF efficiency in BH kernel for suppression by winds (<0 means compute on
   * the fly). */
  float suppression_sf_eff;

  /*! Gaussian spread in infall times when using SF-based growth suppression. */
  float tdyn_sigma;

  /*! Method to suppress early growth of BH */
  int suppress_growth;

  /*! A from Lupi+17 */
  float A_sd;

  /*! B from Lupi+17 */
  float B_sd;

  /*! C from Lupi+17 */
  float C_sd;

  /*! If > 0, the spin used for the efficiencies of EVERY black hole;
   * otherwise each black hole's evolved spin is used */
  float fixed_spin;

  /* ---- Spin tracking and subgrid accretion disk (NLT) ---- */

  /*! Spin assigned to BHs when they are seeded */
  float seed_spin;

  /*! Viscous alpha of the accretion disk, and various factors and powers
      involving it. Here alpha_factor_x refers to alpha raised to the power of
      x, expressed as e.g. 0549 if x is 0.549 (these are the decimal
      expressions for powers of alpha that appear in accretion disk theory).
      alpha_factor_x_inv refers to the inverse of a similar number, or
      equivalently alpha raised to the power of -x. alpha_factor_x_inv_10 is
      alpha * 10 raised to the power of -x, a combination that also often
      appears in the literature.  */
  float alpha_acc;
  float alpha_acc_2;
  float alpha_factor_02;
  float alpha_factor_08;
  float alpha_factor_08_inv;
  float alpha_factor_08_inv_10;
  float alpha_factor_0549;
  float alpha_factor_06222;

  /*! Epsilon parameter of the ADAF (thick disk), which appears in
      Narayan & Yi (1994, 1995) model */
  float eps_ADAF;

  /*! Numerical coefficient relating radial velocity in ADAF (thick disk) to
   the Keplerian velocity, which appears in Narayan & Yi (1994, 1995) model */
  float v_0_ADAF;

  /*! Numerical coefficient relating angular velocity in ADAF (thick disk) to
      the Keplerian angular velocity, which appears in Narayan & Yi
      (1994, 1995) model */
  float omega_0_ADAF;

  /*! Aspect ratio of the ADAF (thick disk), which appears in Narayan & Yi
      (1994, 1995) model */
  float h_0_ADAF_2;

  /*! The gamma parameter of the slim disk, which appears in the Wang & Zhou
      (1999) model */
  float gamma_SD;
  float gamma_SD_inv;

  /*! The ratio of vertical to horizontal kinematic viscosity of the thin disk.
      Note that we use the definition xi = nu_2 / nu_1, whereas xi =
      (nu_2 / nu_1) * 2 * alpha^2 is often used, e.g. Fiacconi et al. (2018) */
  float xi_TD;

  /*! Which region of the thin disc (Shakura & Sunyaev) we are assuming the
      subgrid accretion disk is represented as:
       B - region b; gas pressure dominates over radiation pressure,
                     electron scattering dominates the opacity
       C - region c; gas pressure dominates over radiation pressure,
                     free-free absorption dominates the opacity */
  enum thin_disc_regions TD_region;

  /*! Method to compute the dynamical time within the kernel */
  int dynamical_time_calculation_method;

  /* ---- Properties of the feedback model ------- */

  /*! The loading for the jet: momentum or energy */
  enum BH_loading_types jet_loading_type;

  /*! What is the physical max. velocity of the jet? (km/s) */
  float jet_velocity;

  /*! How long to decouple black hole winds? */
  float jet_decouple_time_factor;

  /*! The temperature of the jet. Set < 0.f for halo virial temperature */
  float jet_temperature;

  /*! What lower Mdot,BH/Mdot,Edd boundary does the jet activate? */
  float eddington_fraction_lower_boundary;

  /*! What upper Mdot,BH/Mdot,Edd boundary does the slim disk mode activate? */
  float eddington_fraction_upper_boundary;

  /*! How long to decouple black hole winds? */
  float quasar_decouple_time_factor;

  /*! Constrains momentum of outflowing wind to p = F * L / c */
  float quasar_wind_momentum_flux;

  /*! The mass loading of the quasar outflow */
  float quasar_wind_mass_loading;

  /*! The wind speed of the quasar outflow */
  float quasar_wind_speed;

  /*! Direction of quasar winds: 0=random, 1=L_gas, 2=L_BH, 3=outwards */
  int quasar_wind_dir;

  /*! f_acc for the quasar mode */
  float quasar_f_accretion;

  /*! eps_f for the quasar mode */
  float quasar_coupling;

  /*! Launch the quasar/slim-disk wind kicks? 0 skips them (diagnostic) while
   * keeping the wind mass loading in f_accretion, so BH growth is unchanged */
  int quasar_wind_kicks;

  /*! A multiplicative factor for delaying cooling on a particle in quasar mode
   */
  float quasar_cooling_shutoff_factor;

  /*! The disk wind efficiency from Benson & Babul 2009 */
  float adaf_disk_efficiency;

  /*! The wind speed of the ADAF outflow */
  float adaf_wind_speed;

  /*! Minimum ADAF kick speed (internal units) in whole-kernel mode: a share of
   * the energy too small for it gives a kick at this speed with probability
   * E / (m v_min^2 / 2) instead of a smaller kick (0 = off) */
  float adaf_wind_min_speed;

  /*! The mass loading of the ADAF wind */
  float adaf_wind_mass_loading;

  /*! eps_f for the ADAF mode (the high-z value if adaf_z_scaling > 0) */
  float adaf_coupling;

  /*! z=0 eps_f for the ADAF mode when scaling with (1+z) */
  float adaf_coupling_z0;

  /*! Power-law scaling of the ADAF coupling with (1+z) */
  float adaf_z_scaling;

  /*! f_acc for the ADAF mode */
  float adaf_f_accretion;

  /*! The maximum temperature to heat a gas particle */
  float adaf_maximum_temperature;

  /*! Halo virial temperature estimate used for the jet temperature and the
   * ADAF heating cap: 0 = halo mass from M_BH (Zhang+23 fit), 1 = halo mass
   * from the host galaxy stellar mass (inverse Moster+13 SMHM relation),
   * 2 = direct power law in the host galaxy stellar mass, 3 = FoF mass of the
   * host halo (on-the-fly halo finder) */
  int virial_temperature_model;

  /*! Model 2: log10 T_vir [K] = logT0 + z_slope log10(1+z)
   * + mstar_slope (log10 M*[Msun] - 11) */
  float virial_temperature_logT0;
  float virial_temperature_z_slope;
  float virial_temperature_mstar_slope;

  /*! Upper limit on T_vir in all models (internal units; <= 0: none) */
  float virial_temperature_max;

  /*! Above this density we should shut off cooling for heated particles */
  double adaf_heating_n_H_threshold_cgs;

  /*! Below this temperature we should shut off cooling for particles */
  double adaf_heating_T_threshold_cgs;

  /*! Lower mass limit (internal units) for BH to enter ADAF mode */
  float adaf_mass_limit;

  /*! Sets upper mass range (internal units) for BH to enter ADAF mode */
  float adaf_mass_limit_spread;

  /*! Sets power-law of expansion factor dependence of ADAF mass limit */
  float adaf_mass_limit_a_scaling;

  /*! Sets maximum expansion factor for evolving ADAF mass limit */
  float adaf_mass_limit_a_min;

  /*! Width (in units of the ADAF mass limit) over which the ADAF feedback
   * energy ramps up from 0 at the limit to full strength; 0 = no ramp */
  float adaf_energy_ramp_width;

  /*! A multiplicative factor for delaying cooling on a particle in ADAF mode */
  float adaf_cooling_shutoff_factor;

  /*! A multiplicative factor 0. < f < 1. to multiply E_inject in the ADAF mode
   */
  float adaf_kick_factor;

  /*! ADAF (whole-kernel mode): 0 = kick ISM gas, heat the rest; 1 = kick all
   * eligible gas (decoupled winds are never eligible), and heat each kicked
   * particle with the energy left above the kick speed cap */
  int adaf_kick_all_gas;

  /*! ADAF (whole-kernel mode): 1 = decoupled winds in the kernel (not jets,
   * not gas with cooling off) also get their share of the ADAF energy, as
   * for the other gas, but keep their decoupling (they are not relaunched) */
  int adaf_heat_decoupled_gas;

  /*! Feedback selection weight W(r/h) r0^2 / (r^2 + r0^2), with r0 this many
   * (Plummer-equivalent) baryon softening lengths, normalised over the
   * eligible gas only (0: plain W(r/h) over all kernel gas) */
  float feedback_weight_r0_softening;

  /*! 1 = the whole-kernel ADAF energy is shared with the same weight */
  int feedback_weight_adaf;

  /*! 1 = decoupled (non-jet) winds in a BH kernel that cannot climb out of
   * it (kinetic energy relative to the BH below the potential difference to
   * the kernel edge) recouple */
  int recouple_bound_kernel_winds;

  /*! ADAF (whole-kernel mode): 0 = jet particles get no ADAF energy; 1 = jet
   * particles get their share, which first pays for the jet heating (the
   * jet heating itself is unchanged), then adds to the jet kick in energy up
   * to the ADAF kick speed cap, then heats up to the ADAF temperature cap;
   * 2 = as 1 but all the rest adds to the jet kick, with no speed cap */
  int adaf_energy_to_jet_particles;

  /*! ADAF (whole-kernel mode): 1 = each particle's share first heats it up to
   * the ADAF temperature cap, and only the rest kicks it (up to the ADAF
   * kick speed cap); 0 = kick first, then heat with what is above the cap */
  int adaf_heat_first;

  /*! Decay of the jet mass reservoir (the decayed mass is not launched):
   * 0 = none, 1 = on the accretion time-scale (the time-scale on which the
   * accretion disk drains, tdyn / dynamical_time_factor), 2 = on the
   * feedback time-scale (feedback_time_factor x the accretion time-scale) */
  int jet_reservoir_decay;

  /*! If 1, ADAF energy the kernel gas cannot take up (above the kick speed
   * and temperature caps) is kept for later steps instead of discarded; the
   * reservoir decays on the feedback time-scale */
  int adaf_energy_reservoir;

  /*! Feedback time-scale in units of the accretion time-scale */
  float feedback_time_factor;

  /*! If > 0, the feedback time-scale is instead this many halo free-fall
   * times at 200 x the critical density, pi / (sqrt(800) H(z)) */
  float feedback_time_halo_factor;

  /*! Magnetic flux of the torque-fed ADAF inflow relative to a magnetically
   * arrested disk; sets its jet efficiency and jet spin-down (the Bondi
   * share is always a MAD) */
  float adaf_torque_phi_factor;

  /*! If 1, ADAF jets have the full MAD efficiency for all inflow, while the
   * spin-down of the torque-fed share still uses adaf_torque_phi_factor.
   * Model assumption: the angular momentum brought in by torque-fed (disk)
   * accretion balances the jet spin-down of that share, whereas Bondi
   * inflow brings none and spins the BH down as a MAD. The jet energy of the
   * torque-fed share is then not drawn from the BH spin, so the ADAF jet
   * efficiency is effectively a tuned parameter (~eps_MAD(a ~ 1)) and spins
   * stay high; needed for quenching (with 0 and a self-consistent flux the
   * spins fall to ~0.1 and the jets are 1-2 dex weaker) */
  int adaf_jet_free_energy;

  /*! If > 0, the ADAF f_accretion (set by the subgrid jet loading) uses the
   * MAD jet efficiency at this spin instead of each BH's jet efficiency */
  float adaf_f_accretion_reference_spin;

  /*! If 1, the spin magnitude is not evolved by accretion in the ADAF (its
   * direction, sign and merger changes still are) */
  int adaf_freeze_spin;

  /*! The MAD jet efficiency at adaf_f_accretion_reference_spin */
  float adaf_f_accretion_reference_jet_efficiency;

  /*! Upper limit to the ADAF f_accretion (1 = none): low-spin BHs have weak
   * subgrid jets and so keep most of the inflow */
  float adaf_f_accretion_max;

  /*! Only cold gas within this many (Plummer-equivalent) baryon softening
   * lengths of the BH feeds the torque accretion (0: whole kernel) */
  float torque_accretion_max_radius_softening;

  /*! Direction of ADAF winds: 0=random, 1=L_gas, 2=L_BH, 3=outwards,
   * 4=BH spin axis */
  int adaf_wind_dir;

  /*! How long to decouple black hole winds? */
  float adaf_decouple_time_factor;

  /*! Should we use nibbling */
  int use_nibbling;

  /*! Use all of the gas in the kernel to compute Bondi */
  int bondi_use_all_gas;

  /*! Multiplicative factor in front of Bondi rate */
  float bondi_alpha;

  /*! Minimum BH mass for unresolved feedback (internal units) */
  float minimum_black_hole_mass_unresolved;

  /*! Minimum BH mass for the v_kick formula (internal units) */
  float minimum_black_hole_mass_v_kick;

  /*! Minimum kick velocity for variable v_kick (internal units) */
  float minimum_v_kick;

  /*! The phi term for the slim disk mode (Eq. 9 from Rennehan+24) */
  float slim_disk_phi;

  /*! eps_f for the slim disk mode */
  float slim_disk_coupling;

  /*! wind speed in the slim disk mode */
  float slim_disk_wind_speed;

  /*! How long to decouple black hole winds? */
  float slim_disk_decouple_time_factor;

  /*! Direction of slim disk winds: 0=random, 1=L_gas, 2=L_BH, 3=outwards */
  int slim_disk_wind_dir;

  /*! Is the slim disk jet model active? */
  int slim_disk_jet_active;

  /*! The efficiency of the jet */
  float jet_efficiency;

  /*! The fraction of energy loading when using a mixed jet */
  float jet_frac_energy;

  /*! The mass loading in the jet */
  float jet_mass_loading;

  /*! The subgrid jet speed to set the accretion fraction */
  float jet_subgrid_velocity;

  /*! power-law scaling of jet vel with (MBH/1.e8 Mo) */
  float jet_velocity_scaling_with_BH_mass;

  /*! power-law scaling of jet vel with (LBH/1.e45 erg/s) */
  float jet_velocity_scaling_with_BH_lum;

  /*! Jet speed for a host galaxy gas fraction of 1 (0 = off). The jet speed
   * is interpolated in log between |jet_velocity| (f_gas=0) and this */
  float jet_velocity_cold;

  /*! Direction of jet launch: 0=random, 1=L_gas, 2=L_BH, 3=outwards,
   * 4=BH spin axis */
  int jet_launch_dir;

  /*! The minimum mass required before the jet will launch */
  float jet_minimum_reservoir_mass;

  /*! Above this luminosity in erg/s always launch a jet */
  double lum_thresh_always_jet;

  /* ---- Properties of the repositioning model --- */

  /*! Maximal mass of BH to reposition */
  float max_reposition_mass;

  /*! Maximal distance to reposition, in units of softening length */
  float max_reposition_distance_ratio;

  /*! If no gas within the repositioning distance is a target, reposition
   * onto the lowest-potential target gas in the rest of the kernel (still
   * only if its potential is below the BH's) */
  int reposition_kernel_fallback;

  /*! 1: the repositioning distance is in units of the baryon softening (as
   * in EAGLE); 0: in units of h_BH / (Plummer-equivalent factor) */
  int reposition_radius_from_softening;

  /*! Minimum number of eligible star-forming gas neighbours for the BH to
   * reposition onto star-forming gas only; with fewer, any gas is a target */
  int reposition_min_sf_ngbs;

  /*! Switch to enable a relative velocity limit for particles to which the
   * black holes can reposition */
  int with_reposition_velocity_threshold;

  /*! Maximal velocity offset of particles to which the black hole can
   * reposition, in units of the ambient sound speed of the black hole */
  float max_reposition_velocity_ratio;

  /*! Minimum value of the velocity repositioning threshold */
  float min_reposition_velocity_threshold;

  /*! Switch to enable repositioning at fixed (maximum) speed */
  int set_reposition_speed;

  /*! Normalisation factor for repositioning velocity */
  float reposition_coefficient_upsilon;

  /*! Reference black hole mass for repositioning scaling */
  float reposition_reference_mass;

  /*! Repositioning velocity scaling with black hole mass */
  float reposition_exponent_mass;

  /*! Reference gas density for repositioning scaling */
  float reposition_reference_n_H;

  /*! Repositioning velocity scaling with gas density */
  float reposition_exponent_n_H;

  /*! Correct potential of BH? */
  int correct_bh_potential_for_repositioning;

  /* ---- Properties of the gas dynamical-friction model ---------- */

  /*! 0: off (repositioning only); 1: subgrid gas dynamical friction
   * (Dubois et al. 2013 / DARWIN-1) in dense gas, repositioning elsewhere */
  int dynamical_friction_model;

  /*! Use the dynamical (particle) mass instead of the subgrid mass */
  int df_use_dynamical_mass;

  /*! Coulomb logarithm ln(V t / r_min) of the supersonic Ostriker term */
  float df_coulomb_log;

  /*! Exponent beta of the boost alpha = max[(rho / rho_crit)^beta, 1] */
  float df_boost_exponent;

  /*! Physical gas density above which the boost applies (internal units) */
  float df_boost_rho_crit;

  /*! Maximal boost alpha (<= 0: no cap, as in DARWIN) */
  float df_boost_max;

  /*! Physical kernel gas density below which the BH is repositioned instead
   * of feeling dynamical friction (internal units) */
  float df_min_rho;

  /* ---- Properties of the merger model ---------- */

  /*! Mass ratio above which a merger is considered 'minor' */
  float minor_merger_threshold;

  /*! Mass ratio above which a merger is considered 'major' */
  float major_merger_threshold;

  /*! Type of merger threshold */
  enum BH_merger_thresholds merger_threshold_type;

  /*! Maximal distance over which BHs merge, in units of softening length */
  float max_merging_distance_ratio;

  /*! 1: the merging distance is in units of the Plummer baryon softening (as
   * in EAGLE); 0: in units of h_BH / (Plummer-equivalent factor) */
  int merger_radius_from_softening;

  /*! Multiplier of the dynamical-friction time after which a secondary BH in
   * a FoF galaxy is sunk onto the galaxy's most massive BH (<= 0: off) */
  float df_merger_time_factor;

  /*! Fraction of the separation from (and relative velocity to) the primary
   * removed each time the dynamical-friction time elapses (<= 0: off) */
  float df_sink_fraction;

  /* ---- Black hole time-step properties ---------- */

  /*! Minimum allowed time-step of BH (internal units) */
  float time_step_min;

  /* ---- Common conversion factors --------------- */

  /*! Conversion factor from temperature to internal energy */
  double temp_to_u_factor;

  /*! Conversion factor from physical density to n_H [cgs] */
  double rho_to_n_cgs;

  /*! Conversion factor from internal mass to solar masses */
  double mass_to_solar_mass;

  /*! Conversion factor from km/s to internal velocity units (without a-factor)
   */
  double kms_to_internal;

  /*! Conversion factor from internal length to parsec */
  double length_to_parsec;

  /*! Conversion factor from internal time to yr */
  double time_to_yr;

  /*! Conversion factor from internal time to Myr */
  double time_to_Myr;

  /*! Conversion factor from density to cgs */
  double conv_factor_density_to_cgs;

  /*! Conversion factor from luminosity to cgs */
  double conv_factor_energy_rate_to_cgs;

  /*! Conversion factor from length to cgs */
  double conv_factor_length_to_cgs;

  /*! Conversion factor from mass to cgs */
  double conv_factor_mass_to_cgs;

  /*! Conversion factor from time to cgs */
  double conv_factor_time_to_cgs;

  /*! Conversion factor from specific energy to cgs */
  double conv_factor_specific_energy_to_cgs;

  /*! Proton mass */
  double proton_mass_cgs_inv;

  /*! Convert Kelvin to internal temperature */
  double T_K_to_int;

  /* ------------ Stellar feedback properties for eta computation
   * --------------- */

  /*! Normalization for the mass loading curve */
  float FIRE_eta_normalization;

  /*! The location (in internal mass units) where the break in the
   * mass loading curve occurs */
  float FIRE_eta_break;

  /*! The power-law slope of eta below FIRE_eta_break */
  float FIRE_eta_lower_slope;

  /*! The power-law slope of eta below FIRE_eta_break at z > 6, pivoting at
   * minimum_galaxy_stellar_mass (default: FIRE_eta_lower_slope) */
  float FIRE_eta_lower_slope_EOR;

  /*! The power-law slope of eta above FIRE_eta_break */
  float FIRE_eta_upper_slope;

  /*! The minimum galaxy stellar mass in internal units */
  float minimum_galaxy_stellar_mass;

  /*! The mass loading factor of stellar feedback suppressed above this z */
  float wind_eta_suppression_redshift;

  /*! KIARAFeedback:recouple_escape_length for BH winds: 0 = launch kernel,
   * 1 = initial firehose stream radius */
  int recouple_escape_length;

#ifdef RT_KIARA
  /* ----- AGN radiation in KIARA-RT ------ */

  /*! Do black holes emit RT photons? */
  int rt_agn_emission;

  /*! Fraction of the AGN photons that leave the unresolved nuclear region
   * (model 0), or a factor applied to the Ricci+17 escape fraction (1) */
  float rt_agn_escape_fraction;

  /*! Escape fraction model: 0 constant; 1 one minus the covering factor of
   * the obscuring material as a function of the Eddington ratio (Ricci et
   * al. 2017, Nature 549, 488) */
  int rt_agn_escape_fraction_model;

  /*! Cap of the RT luminosity in units of the Eddington luminosity */
  float rt_agn_max_eddington_ratio;

  /*! Luminosity floor of every black hole (internal units; tests only) */
  double rt_agn_luminosity_floor;

  /*! The AGN spectral table: axes and shares of the bolometric luminosity
   * in each RT photon group */
  char rt_agn_table_path[200];
  int rt_agn_nM, rt_agn_nL, rt_agn_nS;
  float rt_agn_logM[BH_RT_AGN_MAX_M];
  float rt_agn_logL[BH_RT_AGN_MAX_L];
  float rt_agn_spin[BH_RT_AGN_MAX_S];
  float rt_agn_frac[BH_RT_AGN_MAX_M][BH_RT_AGN_MAX_L][BH_RT_AGN_MAX_S]
                   [RT_NGROUPS];
#endif
};

/**
 * @brief Slim-disk coefficients A, B, C of the Madau et al. (2014) fit to the
 * radiative efficiency, as used by Lupi et al.
 *
 * @param a Black hole spin, -1 < a < 1 (negative for retrograde accretion).
 * @param A_sd, B_sd, C_sd The coefficients (output).
 */
__attribute__((always_inline)) INLINE static void
black_hole_slim_disk_coefficients(const float a, float *A_sd, float *B_sd,
                                  float *C_sd) {
  *A_sd = powf(0.9663f - 0.9292f * a, -0.5639f);
  *B_sd = powf(4.627f - 4.445f * a, -0.5524f);
  *C_sd = powf(827.3f - 718.1f * a, -0.7060f);
}

/**
 * @brief Slim-disk radiative efficiency (Madau et al. 2014; Lupi et al.) at
 * R = M_dot,Edd / M_dot,BH for the given coefficients.
 */
__attribute__((always_inline)) INLINE static double
black_hole_slim_disk_efficiency_from_coefficients(const double R,
                                                  const double A_sd,
                                                  const double B_sd,
                                                  const double C_sd) {
  return (R / 16.) * A_sd *
         (0.985 / (R + (5. / 8.) * B_sd) + 0.015 / (R + (5. / 8.) * C_sd));
}

/**
 * @brief Jet efficiency of a magnetically arrested disk: eqn. 9 of
 * Tchekhovskoy et al. (2010) with the magnetic flux phi(a) of Narayan et al.
 * (2022), eqn. 15.
 *
 * @param a Black hole spin, -1 < a < 1 (negative for retrograde accretion).
 * @param phi_factor Suppression of the magnetic flux (1 for a MAD).
 */
__attribute__((always_inline)) INLINE static float black_hole_MAD_jet_efficiency(
    const float a, const float phi_factor) {
  const float phi_bh =
      (-20.2f * a * a * a - 14.9f * a * a + 34.f * a + 52.6f) * phi_factor;
  /* Angular velocity of the horizon, in units of c / r_g */
  const float big_J = a / (2.f * (1.f + sqrtf(1.f - a * a)));
  const float J2 = big_J * big_J;
  const float f_j = J2 + 1.38f * J2 * J2 - 9.2f * J2 * J2 * J2;

  return (1.f / (24.f * M_PI * M_PI)) * phi_bh * phi_bh * f_j;
}

#ifdef RT_KIARA
/**
 * @brief Read the KIARA-RT AGN spectral table (made by
 * tools/make_kiara_rt_agn_table.py): the shares of the bolometric
 * luminosity in each RT photon group as a function of log10(M_BH/Msun),
 * log10(L/L_Edd) and spin.
 *
 * With an AGN hard photon group (the last edge of KIARART:photon_groups_Hz
 * repeated, see rt_props.agn_hard_group) the table has one group fewer than
 * the run, and the share of its last band (above the HeII edge) goes to the
 * hard group instead of the HeII group.
 *
 * @param bp The black hole properties.
 * @param params The parsed parameters (for the RT photon groups).
 * @return The index of the AGN hard group, or -1 if there is none.
 */
INLINE static int black_holes_rt_agn_read_table(struct black_holes_props *bp,
                                                struct swift_params *params) {
#ifdef HAVE_HDF5
  hid_t file = H5Fopen(bp->rt_agn_table_path, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file < 0)
    error("Could not open the AGN RT table %s", bp->rt_agn_table_path);

  /* The table must have been made for the RT photon groups of the run
   * (without the AGN hard group) */
  double groups_run[RT_NGROUPS], groups_table[RT_NGROUPS];
  parser_get_param_double_array(params, "KIARART:photon_groups_Hz",
                                RT_NGROUPS, groups_run);
  const int hard_group =
      (RT_NGROUPS >= 2 &&
       (float)groups_run[RT_NGROUPS - 1] == (float)groups_run[RT_NGROUPS - 2])
          ? RT_NGROUPS - 1
          : -1;
  const int n_table = (hard_group >= 0) ? RT_NGROUPS - 1 : RT_NGROUPS;
  hid_t attr = H5Aopen(file, "photon_groups_Hz", H5P_DEFAULT);
  if (attr < 0) error("No photon_groups_Hz in %s", bp->rt_agn_table_path);
  hid_t aspace = H5Aget_space(attr);
  if (H5Sget_simple_extent_npoints(aspace) != n_table)
    error(
        "The AGN RT table %s has %d photon groups, the run %d (%s an AGN "
        "hard group)",
        bp->rt_agn_table_path, (int)H5Sget_simple_extent_npoints(aspace),
        RT_NGROUPS, (hard_group >= 0) ? "with" : "without");
  H5Aread(attr, H5T_NATIVE_DOUBLE, groups_table);
  H5Sclose(aspace);
  H5Aclose(attr);
  for (int g = 0; g < n_table; g++)
    if (fabs(groups_table[g] / groups_run[g] - 1.) > 1e-3)
      error("AGN RT table %s: photon group %d starts at %g Hz, the run's at %g",
            bp->rt_agn_table_path, g, groups_table[g], groups_run[g]);

  /* Axes */
  const char *axis_names[3] = {"log10_M_BH_Msun", "log10_eddington_ratio",
                               "spin"};
  float *axes[3] = {bp->rt_agn_logM, bp->rt_agn_logL, bp->rt_agn_spin};
  int *ns[3] = {&bp->rt_agn_nM, &bp->rt_agn_nL, &bp->rt_agn_nS};
  const int nmax[3] = {BH_RT_AGN_MAX_M, BH_RT_AGN_MAX_L, BH_RT_AGN_MAX_S};
  for (int a = 0; a < 3; a++) {
    hid_t d = H5Dopen2(file, axis_names[a], H5P_DEFAULT);
    if (d < 0) error("No %s in %s", axis_names[a], bp->rt_agn_table_path);
    hid_t sp = H5Dget_space(d);
    const int n = (int)H5Sget_simple_extent_npoints(sp);
    if (n < 2 || n > nmax[a])
      error("AGN RT table axis %s has %d points (2-%d allowed)",
            axis_names[a], n, nmax[a]);
    *ns[a] = n;
    H5Dread(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, axes[a]);
    for (int i = 1; i < n; i++)
      if (!(axes[a][i] > axes[a][i - 1]))
        error("AGN RT table axis %s is not increasing", axis_names[a]);
    H5Sclose(sp);
    H5Dclose(d);
  }

  /* Shares [M][L][S][group] */
  hid_t d = H5Dopen2(file, "luminosity_fraction", H5P_DEFAULT);
  if (d < 0) error("No luminosity_fraction in %s", bp->rt_agn_table_path);
  hid_t sp = H5Dget_space(d);
  hsize_t dims[4];
  if (H5Sget_simple_extent_ndims(sp) != 4)
    error("luminosity_fraction in %s is not 4D", bp->rt_agn_table_path);
  H5Sget_simple_extent_dims(sp, dims, NULL);
  if ((int)dims[0] != bp->rt_agn_nM || (int)dims[1] != bp->rt_agn_nL ||
      (int)dims[2] != bp->rt_agn_nS || (int)dims[3] != n_table)
    error("luminosity_fraction in %s does not match the axes",
          bp->rt_agn_table_path);
  const size_t ntot = dims[0] * dims[1] * dims[2] * dims[3];
  float *buf = (float *)malloc(ntot * sizeof(float));
  H5Dread(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
  for (int i = 0; i < bp->rt_agn_nM; i++)
    for (int j = 0; j < bp->rt_agn_nL; j++)
      for (int k = 0; k < bp->rt_agn_nS; k++) {
        for (int g = 0; g < n_table; g++) {
          const float x =
              buf[(((size_t)i * dims[1] + j) * dims[2] + k) * dims[3] + g];
          if (!(x >= 0.f && x <= 1.f))
            error("AGN RT table share out of range: %g", x);
          bp->rt_agn_frac[i][j][k][g] = x;
        }
        /* The hard band goes to the AGN hard group */
        if (hard_group >= 0) {
          bp->rt_agn_frac[i][j][k][hard_group] =
              bp->rt_agn_frac[i][j][k][n_table - 1];
          bp->rt_agn_frac[i][j][k][n_table - 1] = 0.f;
        }
      }
  free(buf);
  H5Sclose(sp);
  H5Dclose(d);
  H5Fclose(file);
  return hard_group;
#else
  error("The AGN RT table needs HDF5");
  return -1;
#endif
}
#endif

#ifdef RT_KIARA
/**
 * @brief KIARA-RT: the shares of the bolometric AGN luminosity in the RT
 * photon groups, interpolated (trilinearly, clamped at the edges) in the
 * spectral table read by black_holes_rt_agn_read_table().
 *
 * @param props The black hole properties.
 * @param logM log10 of the black hole mass in Msun.
 * @param logL log10 of the Eddington ratio L / L_Edd.
 * @param spin The dimensionless spin.
 * @param frac (return) The shares in each photon group.
 */
__attribute__((always_inline)) INLINE static void
black_holes_rt_agn_band_fractions(const struct black_holes_props *props,
                                  const float logM, const float logL,
                                  const float spin, float frac[RT_NGROUPS]) {
  const float x[3] = {logM, logL, spin};
  const float *axes[3] = {props->rt_agn_logM, props->rt_agn_logL,
                          props->rt_agn_spin};
  const int n[3] = {props->rt_agn_nM, props->rt_agn_nL, props->rt_agn_nS};
  int i0[3];
  float w[3];
  for (int a = 0; a < 3; a++) {
    const float xc = fminf(fmaxf(x[a], axes[a][0]), axes[a][n[a] - 1]);
    int i = 0;
    while (i < n[a] - 2 && xc > axes[a][i + 1]) i++;
    i0[a] = i;
    w[a] = (xc - axes[a][i]) / (axes[a][i + 1] - axes[a][i]);
  }
  for (int g = 0; g < RT_NGROUPS; g++) {
    float f = 0.f;
    for (int c = 0; c < 8; c++) {
      const int di = c & 1, dj = (c >> 1) & 1, dk = (c >> 2) & 1;
      const float wc = (di ? w[0] : 1.f - w[0]) * (dj ? w[1] : 1.f - w[1]) *
                       (dk ? w[2] : 1.f - w[2]);
      f += wc * props->rt_agn_frac[i0[0] + di][i0[1] + dj][i0[2] + dk][g];
    }
    frac[g] = f;
  }
}

/**
 * @brief KIARA-RT: the fraction of the AGN's ionizing photons that escape
 * the unresolved nuclear region.
 *
 * Model 1 is one minus the covering factor of the obscuring material
 * (Compton-thin and Compton-thick, which both block the ionizing photons)
 * of Ricci et al. 2017 (Nature 549, 488; Swift/BAT AGN): ~85% (64% Compton
 * thin, 23% Compton thick) below lambda = L/L_Edd = 10^-1.5, and ~40% (19% +
 * 22%) at 10^-1.5 <= lambda < 1, where radiation pressure on dusty gas
 * clears the material; the Compton-thin obscured fraction drops over
 * lambda = 0.02-0.05. A smooth step in log10(lambda) centred at -1.5 with
 * a width of 0.1 dex: f_esc = 0.15 well below the transition, 0.60 above.
 * It is multiplied by BlackHoles:rt_agn_escape_fraction (default 1).
 *
 * @param props The black hole properties.
 * @param lambda The Eddington ratio of the RT luminosity.
 */
__attribute__((always_inline)) INLINE static float
black_holes_rt_agn_escape_fraction(const struct black_holes_props *props,
                                   const float lambda) {
  if (props->rt_agn_escape_fraction_model == 0)
    return props->rt_agn_escape_fraction;

  const float f_cov_low = 0.85f;  /* lambda < 10^-1.5 */
  const float f_cov_high = 0.40f; /* 10^-1.5 <= lambda < 1 */
  const float x = (log10f(fmaxf(lambda, FLT_MIN)) + 1.5f) / 0.1f;
  const float step = 1.f / (1.f + expf(fminf(x, 50.f)));
  const float f_cov = f_cov_high + (f_cov_low - f_cov_high) * step;
  return props->rt_agn_escape_fraction * (1.f - f_cov);
}
#endif /* RT_KIARA */

/**
 * @brief Initialise the black hole properties from the parameter file.
 *
 * For the basic black holes neighbour finding properties we use the
 * defaults from the hydro scheme if the users did not provide specific
 * values.
 *
 * @param bp The #black_holes_props.
 * @param phys_const The physical constants in the internal unit system.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param hydro_props The already read-in properties of the hydro scheme.
 * @param cosmo The cosmological model.
 */
/**
 * @brief Read an optional length parameter given either as a co-moving
 * length or as a multiple of the softening ("<x> eps", also "<x>eps" and
 * "<x>*eps").
 *
 * @param params The parsed parameter file.
 * @param name The parameter name.
 * @param length Set to the length (-1 if unset or given in eps).
 * @param eps_multiple Set to the multiple of the softening (0 if not).
 */
INLINE static void black_holes_parse_length_or_eps(
    struct swift_params *params, const char *name, float *length,
    float *eps_multiple) {

  *length = -1.f;
  *eps_multiple = 0.f;
  if (!parser_does_param_exist(params, name)) return;

  char str[PARSER_MAX_LINE_SIZE];
  parser_get_param_string(params, name, str);
  char *end = NULL;
  const double x = strtod(str, &end);
  if (end == str) error("%s: cannot read a length from '%s'.", name, str);
  while (*end != '\0' && (isspace((unsigned char)*end) || *end == '*')) end++;
  if (*end == '\0') {
    *length = x;
    return;
  }
  char suffix[16] = {0};
  int n = 0;
  while (*end != '\0' && !isspace((unsigned char)*end) && n < 15)
    suffix[n++] = tolower((unsigned char)*end++);
  while (*end != '\0' && isspace((unsigned char)*end)) end++;
  if (*end != '\0' || strcmp(suffix, "eps") != 0 || x <= 0.)
    error(
        "%s: '%s' is neither a co-moving length nor a positive multiple of "
        "the softening ('<x> eps').",
        name, str);
  *eps_multiple = x;
}

INLINE static void black_holes_props_init(struct black_holes_props *bp,
                                          const struct phys_const *phys_const,
                                          const struct unit_system *us,
                                          struct swift_params *params,
                                          const struct hydro_props *hydro_props,
                                          const struct cosmology *cosmo) {

  /* Calculate conversion factors (all internal units) */
  const double k_B = phys_const->const_boltzmann_k;
  const double m_p = phys_const->const_proton_mass;
  const double mu = hydro_props->mu_ionised;
  bp->temp_to_u_factor = k_B / (mu * hydro_gamma_minus_one * m_p);

  const double Myr_in_cgs = 1e6 * 365.25 * 24. * 60. * 60.;
  bp->time_to_Myr =
      units_cgs_conversion_factor(us, UNIT_CONV_TIME) / Myr_in_cgs;

  /* Store constant of gravity */
  bp->const_newton_G = phys_const->const_newton_G;

  /* Read in the basic neighbour search properties or default to the hydro
     ones if the user did not provide any different values */

  /* Kernel properties: BlackHoles:resolution_eta or
   * BlackHoles:target_neighbours (at most one), else the hydro value */
  const float bh_eta =
      parser_get_opt_param_float(params, "BlackHoles:resolution_eta", 0.f);
  const float bh_ngb =
      parser_get_opt_param_float(params, "BlackHoles:target_neighbours", 0.f);
  if (bh_eta > 0.f && bh_ngb > 0.f)
    error(
        "Set at most one of BlackHoles:resolution_eta and "
        "BlackHoles:target_neighbours");
  if (bh_ngb > 0.f)
    bp->eta_neighbours = powf(bh_ngb / kernel_norm, hydro_dimension_inv);
  else if (bh_eta > 0.f)
    bp->eta_neighbours = bh_eta;
  else
    bp->eta_neighbours = hydro_props->eta_neighbours;

  /* Tolerance for the smoothing length Newton-Raphson scheme */
  bp->h_tolerance = parser_get_opt_param_float(params, "BlackHoles:h_tolerance",
                                               hydro_props->h_tolerance);

#ifdef RT_KIARA
  /* AGN radiation in KIARA-RT: the shares of the bolometric luminosity in
   * the RT photon groups come from a spectral table (qsosed) */
  bp->rt_agn_emission =
      parser_get_opt_param_int(params, "BlackHoles:rt_agn_emission", 0);
  bp->rt_agn_escape_fraction = parser_get_opt_param_float(
      params, "BlackHoles:rt_agn_escape_fraction", 1.f);
  if (bp->rt_agn_escape_fraction < 0.f || bp->rt_agn_escape_fraction > 1.f)
    error("BlackHoles:rt_agn_escape_fraction must be in [0, 1]");
  bp->rt_agn_escape_fraction_model = parser_get_opt_param_int(
      params, "BlackHoles:rt_agn_escape_fraction_model", 0);
  if (bp->rt_agn_escape_fraction_model < 0 ||
      bp->rt_agn_escape_fraction_model > 1)
    error("BlackHoles:rt_agn_escape_fraction_model must be 0 or 1");
  bp->rt_agn_max_eddington_ratio = parser_get_opt_param_float(
      params, "BlackHoles:rt_agn_max_eddington_ratio", 1.f);
  if (bp->rt_agn_max_eddington_ratio <= 0.f)
    error("BlackHoles:rt_agn_max_eddington_ratio must be > 0");
  bp->rt_agn_luminosity_floor =
      parser_get_opt_param_double(
          params, "BlackHoles:rt_agn_luminosity_floor_erg_s", 0.) /
      units_cgs_conversion_factor(us, UNIT_CONV_POWER);
  bp->rt_agn_nM = bp->rt_agn_nL = bp->rt_agn_nS = 0;
  if (bp->rt_agn_emission) {
    parser_get_param_string(params, "BlackHoles:rt_agn_table_path",
                            bp->rt_agn_table_path);
    const int hard_group = black_holes_rt_agn_read_table(bp, params);
    if (engine_rank == 0) {
      message(
          "AGN RT photons on: table %s (%d x %d x %d: log10 M_BH %.2f-%.2f, "
          "log10 L/L_Edd %.2f-%.2f, spin %.3f-%.3f; clamped outside), "
          "luminosity capped at %.2f L_Edd, none in the ADAF state",
          bp->rt_agn_table_path, bp->rt_agn_nM, bp->rt_agn_nL, bp->rt_agn_nS,
          bp->rt_agn_logM[0], bp->rt_agn_logM[bp->rt_agn_nM - 1],
          bp->rt_agn_logL[0], bp->rt_agn_logL[bp->rt_agn_nL - 1],
          bp->rt_agn_spin[0], bp->rt_agn_spin[bp->rt_agn_nS - 1],
          bp->rt_agn_max_eddington_ratio);
      if (bp->rt_agn_escape_fraction_model == 1)
        message(
            "AGN RT escape fraction: Ricci et al. 2017 (0.15 below L/L_Edd = "
            "10^-1.5, 0.60 above) x %.3f",
            bp->rt_agn_escape_fraction);
      else
        message("AGN RT escape fraction: %.3f", bp->rt_agn_escape_fraction);
      if (hard_group >= 0)
        message(
            "AGN RT photons above the HeII edge go to the AGN hard group "
            "(photon group %d)",
            hard_group);
      if (bp->rt_agn_luminosity_floor > 0.)
        message("AGN RT luminosity floor (test): %g erg/s",
                bp->rt_agn_luminosity_floor *
                    units_cgs_conversion_factor(us, UNIT_CONV_POWER));
    }
  }
#endif

  /* Get derived properties */
  bp->target_neighbours = pow_dimension(bp->eta_neighbours) * kernel_norm;
  const float delta_eta = bp->eta_neighbours * (1.f + bp->h_tolerance);
  bp->delta_neighbours =
      (pow_dimension(delta_eta) - pow_dimension(bp->eta_neighbours)) *
      kernel_norm;

  /* Number of iterations to converge h */
  bp->max_smoothing_iterations =
      parser_get_opt_param_int(params, "BlackHoles:max_ghost_iterations",
                               hydro_props->max_smoothing_iterations);

  /* Smoothing length limits: co-moving lengths, or "<x> eps" = x times the
   * current Plummer-equivalent baryon softening (follows the softening's
   * switch from co-moving to physical), so they scale with the resolution */
  black_holes_parse_length_or_eps(params, "BlackHoles:h_max", &bp->h_max,
                                  &bp->h_max_eps);
  black_holes_parse_length_or_eps(params, "BlackHoles:h_min", &bp->h_min,
                                  &bp->h_min_eps);

  /* Time integration properties */
  const float max_volume_change =
      parser_get_opt_param_float(params, "BlackHoles:max_volume_change", -1);
  if (max_volume_change == -1)
    bp->log_max_h_change = hydro_props->log_max_h_change;
  else
    bp->log_max_h_change = logf(powf(max_volume_change, hydro_dimension_inv));

  /* Initialisation properties  ---------------------------- */

  bp->subgrid_seed_mass =
      parser_get_param_float(params, "ObsidianAGN:subgrid_seed_mass_Msun");

  /* Convert to internal units */
  bp->subgrid_seed_mass *= phys_const->const_solar_mass;

  bp->use_subgrid_mass_from_ics = parser_get_opt_param_int(
      params, "ObsidianAGN:use_subgrid_mass_from_ics", 1);
  if (bp->use_subgrid_mass_from_ics) {
    bp->with_subgrid_mass_check = parser_get_opt_param_int(
        params, "ObsidianAGN:with_subgrid_mass_check", 1);
  }

  /* Accretion parameters ---------------------------------- */

  /* Conversion factor for internal mass to M_solar */
  bp->mass_to_solar_mass = 1.f / phys_const->const_solar_mass;

  /* Msun or a multiple of the gas particle mass ("<x> mgas") */
  bp->min_gas_mass_for_nibbling = parser_get_param_mass(
      params, "ObsidianAGN:min_gas_mass_for_nibbling_Msun",
      phys_const->const_solar_mass);

  const double T_K_to_int =
      1. / units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  bp->environment_temperature_cut = parser_get_opt_param_float(
      params, "ObsidianAGN:environment_temperature_cut_K", 1.0e5f);

  bp->cold_gas_temperature_cut = parser_get_opt_param_float(
      params, "ObsidianAGN:cold_gas_temperature_cut_K",
      bp->environment_temperature_cut);

  bp->environment_temperature_cut *= T_K_to_int;
  bp->cold_gas_temperature_cut *= T_K_to_int;

  bp->inverse_dynamical_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:dynamical_time_factor", 0.f);
  if (bp->inverse_dynamical_time_factor > 0.f) {
    bp->inverse_dynamical_time_factor = 1.f / bp->inverse_dynamical_time_factor;
  } else {
    bp->inverse_dynamical_time_factor = -1.f;
  }

  bp->dynamical_time_max = parser_get_opt_param_float(
      params, "ObsidianAGN:dynamical_time_max_in_Myr", 0.f);
  bp->dynamical_time_max /= bp->time_to_Myr;

  bp->torque_accretion_method = parser_get_opt_param_int(
      params, "ObsidianAGN:torque_accretion_method", 0);

  bp->torque_accretion_norm =
      parser_get_param_float(params, "ObsidianAGN:torque_accretion_norm");

  bp->suppress_growth =
      parser_get_opt_param_int(params, "ObsidianAGN:suppress_growth", 0);

  if (bp->suppress_growth == 5 && bp->torque_accretion_method == 2) {
    error(
        "SF-based suppression of BH mass will not work correctly with "
        "Simba-style torque-limited BH growth -- use tdyn method");
  }

  bp->dt_accretion_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:dt_accretion_factor", 1.f);
  if (bp->dt_accretion_factor > 1.f || bp->dt_accretion_factor < 0.f) {
    error("ObsidianAGN:dt_accretion_factor must be between 0 and 1");
  }

  bp->bh_characteristic_suppression_mass = parser_get_opt_param_float(
      params, "ObsidianAGN:bh_characteristic_suppression_mass", 0.f);

  bp->suppression_sf_eff =
      parser_get_opt_param_float(params, "ObsidianAGN:suppression_sf_eff", 0.f);

  bp->tdyn_sigma =
      parser_get_opt_param_float(params, "ObsidianAGN:tdyn_sigma", 0.f);

  /* Floor on the galaxy stellar mass (also used for the firehose stream
   * radius of BH-driven winds); compulsory below if needed for suppression */
  bp->minimum_galaxy_stellar_mass = parser_get_opt_param_mass(
      params, "KIARAFeedback:minimum_galaxy_stellar_mass_Msun", 0.,
      phys_const->const_solar_mass);

  if (bp->suppress_growth == 4 || bp->suppress_growth == 5) {
    /* Mass loading used for the suppression; defaults to the stellar wind
     * normalisation, but can be set separately so the winds can be varied
     * at fixed BH suppression */
    bp->FIRE_eta_normalization = parser_get_opt_param_float(
        params, "ObsidianAGN:suppression_eta_normalization",
        parser_get_param_float(params,
                               "KIARAFeedback:FIRE_eta_normalization"));
    bp->FIRE_eta_break =
        parser_get_param_float(params, "KIARAFeedback:FIRE_eta_break_Msun");
    bp->FIRE_eta_break /= bp->mass_to_solar_mass;
    bp->FIRE_eta_lower_slope =
        parser_get_param_float(params, "KIARAFeedback:FIRE_eta_lower_slope");
    bp->FIRE_eta_lower_slope_EOR = parser_get_opt_param_float(
        params, "KIARAFeedback:FIRE_eta_lower_slope_EOR",
        bp->FIRE_eta_lower_slope);
    bp->FIRE_eta_upper_slope =
        parser_get_param_float(params, "KIARAFeedback:FIRE_eta_upper_slope");
    bp->minimum_galaxy_stellar_mass = parser_get_param_mass(
        params, "KIARAFeedback:minimum_galaxy_stellar_mass_Msun",
        phys_const->const_solar_mass);
    bp->wind_eta_suppression_redshift = parser_get_opt_param_float(
        params, "KIARAFeedback:wind_eta_suppression_redshift", 0.f);
  }

  /* Same escape length as for the stellar winds */
  bp->recouple_escape_length = parser_get_opt_param_int(
      params, "KIARAFeedback:recouple_escape_length", 0);

  bp->f_Edd_maximum =
      parser_get_param_float(params, "ObsidianAGN:max_eddington_fraction");

  bp->f_Edd_Bondi_maximum = parser_get_opt_param_float(
      params, "ObsidianAGN:max_bondi_eddington_fraction", 1.f);

  bp->bondi_BH_mass_cap = parser_get_opt_param_float(
      params, "ObsidianAGN:bondi_BH_mass_cap_Msun", FLT_MAX);
  bp->bondi_BH_mass_cap /= bp->mass_to_solar_mass;

  bp->fixed_T_above_EoS_factor = exp10(
      parser_get_param_float(params, "ObsidianAGN:fixed_T_above_EoS_dex"));

  bp->dynamical_time_calculation_method = parser_get_opt_param_int(
      params, "ObsidianAGN:dynamical_time_calculation_method", 1);

  /* Spin and subgrid accretion disk parameters (NLT) -------- */

  /* The viscosity parameter of the subgrid accretion disks. */
  bp->alpha_acc =
      parser_get_opt_param_float(params, "ObsidianAGN:alpha_acc", 0.2f);
  if ((bp->alpha_acc <= 0.) || (bp->alpha_acc > 1.)) {
    error(
        "The alpha viscosity parameter of accretion disks must be between 0. "
        " and 1., not %f",
        bp->alpha_acc);
  }

  /* Various factors and powers of alpha, the subgrid accretion disc
     viscosity, that appear in subgrid accretion disk equations. We
     precompute them here. */
  bp->alpha_acc_2 = bp->alpha_acc * bp->alpha_acc;
  bp->alpha_factor_02 = pow(bp->alpha_acc, 0.2);
  bp->alpha_factor_08 = pow(bp->alpha_acc, 0.8);
  bp->alpha_factor_08_inv = 1. / bp->alpha_factor_08;
  bp->alpha_factor_08_inv_10 = pow(bp->alpha_acc * 10., -0.8);
  bp->alpha_factor_0549 = pow(bp->alpha_acc, 0.549);
  bp->alpha_factor_06222 = pow(bp->alpha_acc * 10., 0.6222);

  /* The BH seed spin */
  bp->seed_spin =
      parser_get_opt_param_float(params, "ObsidianAGN:subgrid_seed_spin", 0.01f);
  if ((bp->seed_spin <= 0.) || (bp->seed_spin > 1.)) {
    error(
        "The BH seed spin parameter must be strictly between 0 and 1, "
        "not %f",
        bp->seed_spin);
  }

  /* Gas-to-total pressure ratio of the accretion disk, based on simulations
     (see Yuan & Narayan 2014) */
  const float beta_acc = 1. / (1. + 2. * bp->alpha_acc);

  /* Calculate the adiabatic index based on how strong the magnetic fields are
    (see Esin 1997) */
  const float gamma_acc = (8. - 3. * beta_acc) / (6. - 3. * beta_acc);

  /* Calculate numerical factors of the ADAF (thick disk) as in
     Narayan & Yi (1995) */
  bp->eps_ADAF = (1.6667 - gamma_acc) / (gamma_acc - 1.);
  bp->v_0_ADAF = 3. / (5. + 2. * bp->eps_ADAF);
  bp->omega_0_ADAF = sqrtf(2. * bp->eps_ADAF / (5. + 2. * bp->eps_ADAF));

  /* Instead of using the Narayan & Yi value, we set to 0.3 based on numerous
     GRMHD simulations (see e.g. Narayan et al. 2021) */
  bp->h_0_ADAF_2 = 0.09;

  bp->gamma_SD = sqrtf(5.);
  bp->gamma_SD_inv = 1. / bp->gamma_SD;

  /* Formula taken from Lodato et al. (2010) */
  bp->xi_TD = 2. * (1. + 7. * bp->alpha_acc_2) / (4. + bp->alpha_acc_2) /
              bp->alpha_acc_2;

  char TD_region_name[PARSER_MAX_LINE_SIZE];
  parser_get_opt_param_string(params, "ObsidianAGN:TD_region", TD_region_name,
                              "B");
  if (strcmp(TD_region_name, "B") == 0)
    bp->TD_region = TD_region_B;
  else if (strcmp(TD_region_name, "C") == 0)
    bp->TD_region = TD_region_C;
  else
    error("The choice of thin disc region must be B or C, not %s",
          TD_region_name);

  /* Feedback parameters ---------------------------------- */

  bp->kms_to_internal =
      1.0e5f / units_cgs_conversion_factor(us, UNIT_CONV_SPEED);

  char temp3[40];
  parser_get_param_string(params, "ObsidianAGN:jet_loading_type", temp3);
  if (strcmp(temp3, "EnergyLoaded") == 0) {
    bp->jet_loading_type = BH_jet_energy_loaded;
  } else if (strcmp(temp3, "MomentumLoaded") == 0) {
    bp->jet_loading_type = BH_jet_momentum_loaded;
  } else if (strcmp(temp3, "MixedLoaded") == 0) {
    bp->jet_loading_type = BH_jet_mixed_loaded;
  } else {
    error(
        "The BH jet loading must be either EnergyLoaded or "
        "MomentumLoaded or MixedLoaded, not %s",
        temp3);
  }

  bp->jet_velocity =
      parser_get_param_float(params, "ObsidianAGN:jet_velocity_km_s");
  bp->jet_velocity *= bp->kms_to_internal;
  if (bp->jet_velocity == 0.f) {
    error("jet_velocity must be >0.f (or <0.f if scaling with z).");
  }

  /* Use this in all of the physical calculations */
  const float jet_velocity = fabs(bp->jet_velocity);

  bp->jet_temperature =
      parser_get_param_float(params, "ObsidianAGN:jet_temperature_K");
  bp->jet_temperature *= T_K_to_int;

  bp->eddington_fraction_lower_boundary = parser_get_param_float(
      params, "ObsidianAGN:eddington_fraction_lower_boundary");

  bp->eddington_fraction_upper_boundary = parser_get_param_float(
      params, "ObsidianAGN:eddington_fraction_upper_boundary");

  if (bp->eddington_fraction_lower_boundary <= 0.f ||
      bp->eddington_fraction_upper_boundary <=
          bp->eddington_fraction_lower_boundary) {
    error(
        "Need 0 < eddington_fraction_lower_boundary (%g) < "
        "eddington_fraction_upper_boundary (%g).",
        bp->eddington_fraction_lower_boundary,
        bp->eddington_fraction_upper_boundary);
  }

  const double kpc_per_km = 3.24078e-17;
  const double age_s = 13800. * Myr_in_cgs; /* Approximate age at z = 0 */
  const double jet_velocity_kpc_s =
      (jet_velocity / bp->kms_to_internal) * kpc_per_km;
  const double recouple_distance_kpc = 10.;
  const double f_jet_recouple =
      recouple_distance_kpc / (jet_velocity_kpc_s * age_s);

  bp->jet_decouple_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:jet_decouple_time_factor", f_jet_recouple);

  /* If fixed_spin is given, every BH uses it for its radiative and jet
   * efficiencies (the spin is still evolved, as a diagnostic). Otherwise the
   * efficiencies follow each BH's evolved spin. */
  bp->fixed_spin =
      parser_get_opt_param_float(params, "ObsidianAGN:fixed_spin", -1.f);
  if (bp->fixed_spin != -1.f &&
      (bp->fixed_spin >= 1.f || bp->fixed_spin <= 0.f)) {
    error(
        "fixed_spin must be > 0.0 and < 1.0 (or omitted to use the evolved "
        "spin)");
  }

  /* The values below are per-BH at run time; here they are evaluated at a
   * reference spin for the setup checks and the log (the seed spin when
   * the spin is evolved) */
  const float spin_ref =
      (bp->fixed_spin > 0.f) ? bp->fixed_spin : bp->seed_spin;
  black_hole_slim_disk_coefficients(spin_ref, &bp->A_sd, &bp->B_sd, &bp->C_sd);
  bp->jet_efficiency = black_hole_MAD_jet_efficiency(spin_ref, 1.f);

  /* Useful when computing the mass loadings below */
  const double c_over_v = phys_const->const_speed_light_c / jet_velocity;

  /* How are we loading the jet? Momentum, mixed, or energy? */
  if (bp->jet_loading_type == BH_jet_momentum_loaded) {
    bp->jet_mass_loading = bp->jet_efficiency * c_over_v;
  } else if (bp->jet_loading_type == BH_jet_mixed_loaded) {
    bp->jet_frac_energy =
        parser_get_param_float(params, "ObsidianAGN:jet_frac_energy_loaded");
    if (bp->jet_frac_energy <= 0.f || bp->jet_frac_energy >= 1.f) {
      error("jet_frac_energy_loaded must be >0 and <1.");
    }

    const double energy_loading = 2. * bp->jet_efficiency * pow(c_over_v, 2.);
    const double momentum_loading = bp->jet_efficiency * c_over_v;
    const double energy_term = bp->jet_frac_energy * energy_loading;
    const double momentum_term = (1. - bp->jet_frac_energy) * momentum_loading;
    bp->jet_mass_loading = energy_term + momentum_term;
  } else {
    bp->jet_mass_loading = 2. * bp->jet_efficiency * pow(c_over_v, 2.);
  }

  bp->jet_subgrid_velocity =
      parser_get_param_float(params, "ObsidianAGN:jet_subgrid_velocity_km_s");
  bp->jet_subgrid_velocity *= bp->kms_to_internal;

  const float R = 1.f / bp->eddington_fraction_upper_boundary;
  const float eta_at_slim_disk_boundary =
      black_hole_slim_disk_efficiency_from_coefficients(R, bp->A_sd, bp->B_sd,
                                                        bp->C_sd);

  /* If we scale BH v_jet, choose power law scaling with MBH/1.e8 or LBH/1.e45.
   * The minimum v_jet is always given by jet_subgrid_velocity */
  bp->jet_velocity_scaling_with_BH_mass = parser_get_opt_param_float(
      params, "ObsidianAGN:jet_velocity_scaling_with_BH_mass", 0.f);

  bp->jet_velocity_scaling_with_BH_lum = parser_get_opt_param_float(
      params, "ObsidianAGN:jet_velocity_scaling_with_BH_lum", 0.f);

  /* Jet speed for a gas-rich host: log-interpolated in the host galaxy's
   * gas fraction between |jet_velocity| (f_gas=0) and this (f_gas=1), so
   * jets are heavier (more subgrid entrainment) in gas-rich galaxies */
  bp->jet_velocity_cold = parser_get_opt_param_float(
      params, "ObsidianAGN:jet_velocity_cold_km_s", 0.f);
  if (bp->jet_velocity_cold < 0.f) {
    error("jet_velocity_cold_km_s must be >= 0 (0 = off).");
  }
  bp->jet_velocity_cold *= bp->kms_to_internal;

  /* Default: along the BH spin axis */
  bp->jet_launch_dir =
      parser_get_opt_param_int(params, "ObsidianAGN:jet_launch_dir", 4);
  if (bp->jet_launch_dir < 0 || bp->jet_launch_dir > 4) {
    error("jet_launch_dir=%d but must be 0, 1, 2, 3 or 4", bp->jet_launch_dir);
  }

  /* Msun or a multiple of the gas particle mass ("<x> mgas") */
  bp->jet_minimum_reservoir_mass = parser_get_param_mass(
      params, "ObsidianAGN:jet_minimum_reservoir_mass_Msun",
      phys_const->const_solar_mass);

  bp->lum_thresh_always_jet = parser_get_opt_param_float(
      params, "ObsidianAGN:lum_thresh_always_jet_1e45_erg_s", 0.f);
  if (bp->lum_thresh_always_jet == 0.f) {
    bp->lum_thresh_always_jet = FLT_MAX;
  } else {
    bp->lum_thresh_always_jet *=
        1.e45 * units_cgs_conversion_factor(us, UNIT_CONV_TIME) /
        units_cgs_conversion_factor(us, UNIT_CONV_ENERGY);
  }

  /* We need to keep epsilon_r continuous over all M_dot,BH/M_dot,Edd */
  bp->epsilon_r = eta_at_slim_disk_boundary;
  if (bp->epsilon_r > 1.f) error("Somehow epsilon_r is greater than 1.0.");

  bp->adaf_coupling =
      parser_get_param_float(params, "ObsidianAGN:adaf_coupling");
  bp->adaf_z_scaling =
      parser_get_opt_param_float(params, "ObsidianAGN:adaf_z_scaling", 0.f);
  bp->adaf_coupling_z0 = fabs(bp->adaf_coupling);
  if (bp->adaf_z_scaling > 0.f) {
    /* adaf_coupling used to be the z=0 value, scaled up to adaf_max_coupling;
     * it is now the high-z value, falling to adaf_coupling_z0 at z=0 */
    if (parser_get_opt_param_float(params, "ObsidianAGN:adaf_max_coupling",
                                   -1.f) >= 0.f)
      error(
          "ObsidianAGN:adaf_max_coupling has been removed. With "
          "adaf_z_scaling > 0, adaf_coupling is now the high-z (maximum) "
          "coupling and adaf_coupling_z0 the z=0 value.");
    bp->adaf_coupling_z0 =
        parser_get_param_float(params, "ObsidianAGN:adaf_coupling_z0");
    if (bp->adaf_coupling_z0 <= 0.f ||
        bp->adaf_coupling_z0 >= fabs(bp->adaf_coupling))
      error(
          "ObsidianAGN:adaf_coupling_z0 (%g) must be > 0 and < adaf_coupling "
          "(%g) when adaf_z_scaling > 0.",
          bp->adaf_coupling_z0, fabs(bp->adaf_coupling));
    if (engine_rank == 0)
      message(
          "ADAF coupling (and jet efficiency) falls from %g at z >= %.2f to "
          "%g at z=0 as (1+z)^%g.",
          fabs(bp->adaf_coupling),
          pow(fabs(bp->adaf_coupling) / bp->adaf_coupling_z0,
              1. / bp->adaf_z_scaling) - 1.,
          bp->adaf_coupling_z0, bp->adaf_z_scaling);
  }
  bp->quasar_coupling =
      parser_get_param_float(params, "ObsidianAGN:quasar_coupling");
  bp->quasar_wind_kicks =
      parser_get_opt_param_int(params, "ObsidianAGN:quasar_wind_kicks", 1);
  if (engine_rank == 0 && !bp->quasar_wind_kicks)
    message("Quasar/slim-disk wind kicks are OFF (f_accretion unchanged)");
  bp->slim_disk_coupling = parser_get_opt_param_float(
      params, "ObsidianAGN:slim_disk_coupling", bp->quasar_coupling);

  /* These are for momentum constrained winds */
  bp->quasar_wind_momentum_flux = parser_get_opt_param_float(
      params, "ObsidianAGN:quasar_wind_momentum_flux", 20.f);
  bp->quasar_wind_speed =
      parser_get_param_float(params, "ObsidianAGN:quasar_wind_speed_km_s");
  bp->quasar_wind_speed *= bp->kms_to_internal;

  const double recouple_distance_non_jet_kpc = 1.5;
  const double quasar_velocity_kpc_s =
      (fabs(bp->quasar_wind_speed) / bp->kms_to_internal) * kpc_per_km;
  const double f_quasar_recouple =
      recouple_distance_non_jet_kpc / (quasar_velocity_kpc_s * age_s);

  bp->quasar_decouple_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:quasar_decouple_time_factor", f_quasar_recouple);

  bp->quasar_wind_dir =
      parser_get_param_int(params, "ObsidianAGN:quasar_wind_dir");

  bp->quasar_wind_mass_loading =
      bp->quasar_wind_momentum_flux * fabs(bp->quasar_coupling) *
      bp->epsilon_r *
      (phys_const->const_speed_light_c / fabs(bp->quasar_wind_speed));
  bp->quasar_f_accretion = 1.f / (1.f + bp->quasar_wind_mass_loading);

  const double slim_disk_wind_momentum_flux = parser_get_opt_param_float(
      params, "ObsidianAGN:slim_disk_wind_momentum_flux",
      bp->quasar_wind_momentum_flux);

  bp->slim_disk_wind_speed = parser_get_opt_param_float(
      params, "ObsidianAGN:slim_disk_wind_speed_km_s",
      bp->quasar_wind_speed / bp->kms_to_internal);
  bp->slim_disk_wind_speed *= bp->kms_to_internal;

  bp->slim_disk_wind_dir =
      parser_get_param_int(params, "ObsidianAGN:slim_disk_wind_dir");

  const double slim_disk_velocity_kpc_s =
      (fabs(bp->slim_disk_wind_speed) / bp->kms_to_internal) * kpc_per_km;
  const double f_slim_disk_recouple =
      recouple_distance_non_jet_kpc / (slim_disk_velocity_kpc_s * age_s);

  bp->slim_disk_decouple_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:slim_disk_decouple_time_factor",
      f_slim_disk_recouple);

  /* Set the slim disk mass loading to be continuous at the
   * eta upper boundary. Compute the phi term to solve for the
   * accretion fraction */
  bp->slim_disk_phi =
      slim_disk_wind_momentum_flux * fabs(bp->slim_disk_coupling) *
      (phys_const->const_speed_light_c / fabs(bp->slim_disk_wind_speed));
  const double slim_disk_wind_mass_loading = bp->slim_disk_phi * bp->epsilon_r;

  bp->slim_disk_jet_active =
      parser_get_param_int(params, "ObsidianAGN:slim_disk_jet_active");

  bp->adaf_disk_efficiency =
      parser_get_param_float(params, "ObsidianAGN:adaf_disk_efficiency");

  bp->adaf_torque_phi_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_torque_phi_factor", 1.f);
  if (bp->adaf_torque_phi_factor < 0.f || bp->adaf_torque_phi_factor > 1.f) {
    error("adaf_torque_phi_factor must be >= 0 and <= 1.");
  }

  bp->adaf_jet_free_energy =
      parser_get_opt_param_int(params, "ObsidianAGN:adaf_jet_free_energy", 0);

  bp->adaf_freeze_spin =
      parser_get_opt_param_int(params, "ObsidianAGN:adaf_freeze_spin", 0);

  bp->adaf_f_accretion_reference_spin = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_f_accretion_reference_spin", -1.f);
  if (bp->adaf_f_accretion_reference_spin >= 1.f) {
    error("adaf_f_accretion_reference_spin must be < 1 (<= 0 to disable).");
  }
  bp->adaf_f_accretion_reference_jet_efficiency =
      (bp->adaf_f_accretion_reference_spin > 0.f)
          ? black_hole_MAD_jet_efficiency(bp->adaf_f_accretion_reference_spin,
                                          1.f)
          : 0.f;
  bp->adaf_f_accretion_max = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_f_accretion_max", 1.f);
  if (bp->adaf_f_accretion_max <= 0.f || bp->adaf_f_accretion_max > 1.f) {
    error("adaf_f_accretion_max must be in (0, 1].");
  }

  bp->torque_accretion_max_radius_softening = parser_get_opt_param_float(
      params, "ObsidianAGN:torque_accretion_max_radius_softening", 0.f);
  if (bp->torque_accretion_max_radius_softening < 0.f) {
    error("torque_accretion_max_radius_softening must be >= 0.");
  }

  bp->adaf_kick_factor =
      parser_get_opt_param_float(params, "ObsidianAGN:adaf_kick_factor", 0.5f);
  if (bp->adaf_kick_factor < 0.f || bp->adaf_kick_factor > 1.f) {
    error("adaf_kick_factor must be >= 0 and <= 1.");
  }

  bp->adaf_kick_all_gas =
      parser_get_opt_param_int(params, "ObsidianAGN:adaf_kick_all_gas", 0);

  bp->adaf_heat_decoupled_gas = parser_get_opt_param_int(
      params, "ObsidianAGN:adaf_heat_decoupled_gas", 0);

  bp->feedback_weight_r0_softening = parser_get_opt_param_float(
      params, "ObsidianAGN:feedback_weight_r0_softening", 0.f);
  if (bp->feedback_weight_r0_softening < 0.f) {
    error("feedback_weight_r0_softening must be >= 0.");
  }
  bp->feedback_weight_adaf =
      parser_get_opt_param_int(params, "ObsidianAGN:feedback_weight_adaf", 0);
  if (bp->feedback_weight_adaf && bp->feedback_weight_r0_softening <= 0.f) {
    error("feedback_weight_adaf needs feedback_weight_r0_softening > 0.");
  }

  bp->recouple_bound_kernel_winds = parser_get_opt_param_int(
      params, "ObsidianAGN:recouple_bound_kernel_winds", 0);

  bp->adaf_energy_to_jet_particles = parser_get_opt_param_int(
      params, "ObsidianAGN:adaf_energy_to_jet_particles", 0);
  if (bp->adaf_energy_to_jet_particles < 0 ||
      bp->adaf_energy_to_jet_particles > 2)
    error("adaf_energy_to_jet_particles must be 0, 1 or 2.");

  bp->adaf_heat_first =
      parser_get_opt_param_int(params, "ObsidianAGN:adaf_heat_first", 0);
  bp->jet_reservoir_decay =
      parser_get_opt_param_int(params, "ObsidianAGN:jet_reservoir_decay", 0);
  if (bp->jet_reservoir_decay < 0 || bp->jet_reservoir_decay > 2)
    error("ObsidianAGN:jet_reservoir_decay must be 0, 1 or 2.");
  bp->adaf_energy_reservoir =
      parser_get_opt_param_int(params, "ObsidianAGN:adaf_energy_reservoir", 0);
  bp->feedback_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:feedback_time_factor", 10.f);
  if (bp->feedback_time_factor <= 0.f)
    error("ObsidianAGN:feedback_time_factor must be > 0.");
  bp->feedback_time_halo_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:feedback_time_halo_factor", 0.f);
  if (bp->feedback_time_halo_factor < 0.f)
    error("ObsidianAGN:feedback_time_halo_factor must be >= 0.");
  char fb_time_str[100];
  if (bp->feedback_time_halo_factor > 0.f)
    snprintf(fb_time_str, sizeof(fb_time_str),
             "%g x the halo free-fall time pi/(sqrt(800) H(z))",
             bp->feedback_time_halo_factor);
  else
    snprintf(fb_time_str, sizeof(fb_time_str),
             "%g x the accretion time-scale", bp->feedback_time_factor);
  if (engine_rank == 0 && bp->jet_reservoir_decay == 1)
    message(
        "The jet mass reservoir decays on the accretion time-scale "
        "(tdyn / dynamical_time_factor)");
  if (engine_rank == 0 && bp->jet_reservoir_decay == 2)
    message("The jet mass reservoir decays on the feedback time-scale (%s)",
            fb_time_str);
  if (engine_rank == 0 && bp->adaf_energy_reservoir)
    message(
        "ADAF energy the gas cannot take up is kept, decaying on the feedback "
        "time-scale (%s)",
        fb_time_str);

  bp->adaf_wind_speed = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_wind_speed_km_s", 0.f);
  bp->adaf_wind_speed *= bp->kms_to_internal;
  if (bp->adaf_heat_first && bp->adaf_wind_speed >= 0.f)
    error(
        "adaf_heat_first needs adaf_wind_speed_km_s < 0 (kick speed from the "
        "energy left after heating, with |value| as the cap).");

  bp->adaf_wind_min_speed = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_wind_min_speed_km_s", 0.f);
  bp->adaf_wind_min_speed *= bp->kms_to_internal;
  if (bp->adaf_wind_min_speed < 0.f)
    error("ObsidianAGN:adaf_wind_min_speed_km_s must be >= 0");
  if (bp->adaf_wind_min_speed > 0.f && bp->adaf_wind_speed < 0.f &&
      bp->adaf_wind_min_speed > fabs(bp->adaf_wind_speed))
    error("ObsidianAGN:adaf_wind_min_speed_km_s exceeds |adaf_wind_speed_km_s|");
  if (engine_rank == 0 && bp->adaf_wind_min_speed > 0.f)
    message("ADAF kicks below %g km/s are made stochastic at that speed",
            bp->adaf_wind_min_speed / bp->kms_to_internal);

  const float f_psi =
      parser_get_opt_param_float(params, "ObsidianAGN:adaf_f_quasar_psi", -1.f);
  if (f_psi > 1.f) {
    error("adaf_f_quasar_psi must be <= 1.");
  }

  bp->adaf_wind_dir = parser_get_param_int(params, "ObsidianAGN:adaf_wind_dir");

  bp->adaf_decouple_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_decouple_time_factor", 0.f);

  float jet_subgrid_mass_loading =
      2.f * bp->jet_efficiency *
      (phys_const->const_speed_light_c / bp->jet_subgrid_velocity) *
      (phys_const->const_speed_light_c / bp->jet_subgrid_velocity);

  /* f_acc = 1 / (1 + psi_jet,sub + psi_adaf) must still be true, but f_acc
   * is fixed at quasar_f_accretion if f_psi > 0
   */
  if (f_psi > 0.f) {

    /* The sub-grid jet velocity and ADAF wind speed are fixed here from the
     * spin-dependent efficiencies */
    if (bp->fixed_spin <= 0.f) {
      error("adaf_f_quasar_psi > 0 needs a fixed_spin.");
    }

    /* This is always true in the negative case */
    bp->adaf_f_accretion = bp->quasar_f_accretion;

    const double jet_eff_psi_quasar =
        2. * bp->jet_efficiency / bp->quasar_wind_mass_loading;
    if (jet_eff_psi_quasar > 1.) {
      error(
          "The jet efficiency is too high or the quasar wind mass loading"
          " is too low for your choice of how to distribute energy in"
          " the ADAF mode.");
    }

    const double psi_jet_subgrid = bp->quasar_wind_mass_loading * (1. - f_psi);
    const double c_frac = sqrt(2. * bp->jet_efficiency / psi_jet_subgrid);

    /* Do not exceed the speed-of-light */
    if (c_frac >= 1.) {
      const double f_max = 1. - jet_eff_psi_quasar;
      error(
          "Cannot request more than f = %g of the quasar wind mass "
          "loading as the ADAF mass loading since it violates the "
          "speed-of-light in the sub-grid jet velocity.",
          f_max);
    }

    bp->jet_subgrid_velocity = c_frac * phys_const->const_speed_light_c;

    /* Reset the sub-grid mass loading with the new velocity */
    jet_subgrid_mass_loading =
        2.f * bp->jet_efficiency *
        (phys_const->const_speed_light_c / bp->jet_subgrid_velocity) *
        (phys_const->const_speed_light_c / bp->jet_subgrid_velocity);

    bp->adaf_wind_mass_loading = f_psi * bp->quasar_wind_mass_loading;

    const double adaf_eps = bp->adaf_coupling * bp->adaf_disk_efficiency;
    bp->adaf_wind_speed = sqrt(2. * adaf_eps / bp->adaf_wind_mass_loading);
    bp->adaf_wind_speed *= phys_const->const_speed_light_c;
    if (bp->adaf_wind_speed > bp->jet_subgrid_velocity) {
      error(
          "The ADAF wind speed is above the sub-grid jet velocity. Are "
          "you sure this is right?");
    }
  } else {
    if (f_psi < 0.f) {
      /* Heat everything in the kernel in this case */
      bp->adaf_wind_mass_loading = 0.f;

      /* This is always true in the negative case */
      bp->adaf_f_accretion = 1.f / (1.f + jet_subgrid_mass_loading);
    } else {
      if (bp->adaf_wind_speed > 0.f) {
        bp->adaf_wind_mass_loading =
            2.f * bp->adaf_coupling * bp->adaf_disk_efficiency;
        bp->adaf_wind_mass_loading *=
            pow(phys_const->const_speed_light_c / bp->adaf_wind_speed, 2.f);
        bp->adaf_f_accretion =
            1.f / (1.f + jet_subgrid_mass_loading + bp->adaf_wind_mass_loading);
      } else {
        error("adaf_wind_speed_km_s must be non-zero in this case!");
      }
    }
  }

  if (bp->adaf_energy_reservoir) {
    if (bp->adaf_wind_mass_loading != 0.f)
      error(
          "ObsidianAGN:adaf_energy_reservoir needs the whole-kernel ADAF mode "
          "(adaf_f_quasar_psi < 0).");
    if (bp->adaf_energy_to_jet_particles == 2)
      error(
          "ObsidianAGN:adaf_energy_reservoir does not work with "
          "adaf_energy_to_jet_particles 2 (uncapped jet particles).");
  }

  /* Do not decouple the ADAF winds */
  bp->adaf_maximum_temperature = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_maximum_temperature_K", 5.e7f);
  bp->adaf_maximum_temperature *= T_K_to_int;

  bp->virial_temperature_model = parser_get_opt_param_int(
      params, "ObsidianAGN:virial_temperature_model", 0);
  if (bp->virial_temperature_model < 0 || bp->virial_temperature_model > 3)
    error("ObsidianAGN:virial_temperature_model must be 0 (M_BH, Zhang+23), "
          "1 (host galaxy M*, Moster+13), 2 (host galaxy M*, power law) or 3 "
          "(FoF host halo mass)");

  /* Model 2 defaults: fit to the central galaxies of a KIARA s50n512 run
   * (z = 0-3, M* > 10^10.5 Msun, 0.12 dex scatter), with T_vir from their
   * M200c by the same formula as models 0 and 1 */
  bp->virial_temperature_logT0 = parser_get_opt_param_float(
      params, "ObsidianAGN:virial_temperature_logT0", 6.19f);
  bp->virial_temperature_z_slope = parser_get_opt_param_float(
      params, "ObsidianAGN:virial_temperature_z_slope", 1.25f);
  bp->virial_temperature_mstar_slope = parser_get_opt_param_float(
      params, "ObsidianAGN:virial_temperature_mstar_slope", 0.70f);
  bp->virial_temperature_max = parser_get_opt_param_float(
      params, "ObsidianAGN:virial_temperature_max_K", 0.f);
  bp->virial_temperature_max *= T_K_to_int;

  bp->adaf_heating_n_H_threshold_cgs = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_heating_n_H_threshold_cgs", 0.13f);

  bp->adaf_heating_T_threshold_cgs = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_heating_T_threshold_cgs", 5.0e5f);

  bp->adaf_mass_limit =
      parser_get_param_float(params, "ObsidianAGN:adaf_mass_limit_Msun");
  bp->adaf_mass_limit /= bp->mass_to_solar_mass;

  bp->adaf_mass_limit_spread = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_mass_limit_spread_Msun", 0.f);
  bp->adaf_mass_limit_spread /= bp->mass_to_solar_mass;

  bp->adaf_mass_limit_a_scaling = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_mass_limit_a_scaling", 0.f);

  bp->adaf_mass_limit_a_min = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_mass_limit_a_min", 0.f);

  bp->adaf_energy_ramp_width = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_energy_ramp_width", 0.f);
  if (bp->adaf_energy_ramp_width < 0.f)
    error("ObsidianAGN:adaf_energy_ramp_width must be >= 0");

  bp->adaf_cooling_shutoff_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:adaf_cooling_shutoff_factor", 0.f);

  bp->quasar_cooling_shutoff_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:quasar_cooling_shutoff_factor",
      bp->adaf_cooling_shutoff_factor);

  /* Always use nibbling in Obsidian */
  bp->use_nibbling = 1;

  bp->bondi_use_all_gas =
      parser_get_opt_param_int(params, "ObsidianAGN:bondi_use_all_gas", 0);

  bp->bondi_alpha =
      parser_get_opt_param_float(params, "ObsidianAGN:bondi_alpha", 1.f);

  /* Msun or a multiple of the gas particle mass ("<x> mgas") */
  bp->minimum_black_hole_mass_unresolved = parser_get_param_mass(
      params, "ObsidianAGN:minimum_black_hole_mass_unresolved_Msun",
      phys_const->const_solar_mass);

  bp->minimum_black_hole_mass_v_kick = parser_get_param_float(
      params, "ObsidianAGN:minimum_black_hole_mass_v_kick_Msun");
  bp->minimum_black_hole_mass_v_kick /= bp->mass_to_solar_mass;

  bp->minimum_v_kick = parser_get_opt_param_float(
      params, "ObsidianAGN:minimum_v_kick_km_s", 100.f);
  bp->minimum_v_kick *= bp->kms_to_internal;

  /* Reposition parameters --------------------------------- */

  bp->max_reposition_mass =
      parser_get_param_float(params, "ObsidianAGN:max_reposition_mass") *
      phys_const->const_solar_mass;
  bp->max_reposition_distance_ratio = parser_get_param_float(
      params, "ObsidianAGN:max_reposition_distance_ratio");
  bp->reposition_radius_from_softening = parser_get_opt_param_int(
      params, "ObsidianAGN:reposition_radius_from_softening", 1);
  bp->reposition_min_sf_ngbs = parser_get_opt_param_int(
      params, "ObsidianAGN:reposition_min_sf_ngbs", 1);
  bp->reposition_kernel_fallback = parser_get_opt_param_int(
      params, "ObsidianAGN:reposition_kernel_fallback", 0);

  bp->with_reposition_velocity_threshold = parser_get_param_int(
      params, "ObsidianAGN:with_reposition_velocity_threshold");

  if (bp->with_reposition_velocity_threshold) {
    bp->max_reposition_velocity_ratio = parser_get_param_float(
        params, "ObsidianAGN:max_reposition_velocity_ratio");

    /* Prevent nonsensical input */
    if (bp->max_reposition_velocity_ratio <= 0)
      error("max_reposition_velocity_ratio must be positive, not %f.",
            bp->max_reposition_velocity_ratio);

    bp->min_reposition_velocity_threshold = parser_get_param_float(
        params, "ObsidianAGN:min_reposition_velocity_threshold");
    /* Convert from km/s to internal units */
    bp->min_reposition_velocity_threshold *=
        (1e5 / (us->UnitLength_in_cgs / us->UnitTime_in_cgs));
  }

  bp->set_reposition_speed =
      parser_get_param_int(params, "ObsidianAGN:set_reposition_speed");

  if (bp->set_reposition_speed) {
    bp->reposition_coefficient_upsilon = parser_get_param_float(
        params, "ObsidianAGN:reposition_coefficient_upsilon");

    /* Prevent the user from making silly wishes */
    if (bp->reposition_coefficient_upsilon <= 0)
      error(
          "reposition_coefficient_upsilon must be positive, not %f "
          "km/s/M_sun.",
          bp->reposition_coefficient_upsilon);

    /* Convert from km/s to internal units */
    bp->reposition_coefficient_upsilon *=
        (1e5 / (us->UnitLength_in_cgs / us->UnitTime_in_cgs));

    /* Scaling parameters with BH mass and gas density */
    bp->reposition_reference_mass =
        parser_get_param_float(params,
                               "ObsidianAGN:reposition_reference_mass") *
        phys_const->const_solar_mass;
    bp->reposition_exponent_mass = parser_get_opt_param_float(
        params, "ObsidianAGN:reposition_exponent_mass", 2.0);
    bp->reposition_reference_n_H =
        parser_get_param_float(params, "ObsidianAGN:reposition_reference_n_H");
    bp->reposition_exponent_n_H = parser_get_opt_param_float(
        params, "ObsidianAGN:reposition_exponent_n_H", 1.0);
  }

  bp->correct_bh_potential_for_repositioning =
      parser_get_param_int(params, "ObsidianAGN:with_potential_correction");

  /* Merger parameters ------------------------------------- */

  bp->minor_merger_threshold =
      parser_get_param_float(params, "ObsidianAGN:threshold_minor_merger");

  bp->major_merger_threshold =
      parser_get_param_float(params, "ObsidianAGN:threshold_major_merger");

  char temp2[40];
  parser_get_param_string(params, "ObsidianAGN:merger_threshold_type", temp2);
  if (strcmp(temp2, "CircularVelocity") == 0)
    bp->merger_threshold_type = BH_mergers_circular_velocity;
  else if (strcmp(temp2, "EscapeVelocity") == 0)
    bp->merger_threshold_type = BH_mergers_escape_velocity;
  else if (strcmp(temp2, "DynamicalEscapeVelocity") == 0)
    bp->merger_threshold_type = BH_mergers_dynamical_escape_velocity;
  else
    error(
        "The BH merger model must be either CircularVelocity, EscapeVelocity, "
        "or DynamicalEscapeVelocity, not %s",
        temp2);

  bp->max_merging_distance_ratio =
      parser_get_param_float(params, "ObsidianAGN:merger_max_distance_ratio");
  bp->merger_radius_from_softening = parser_get_opt_param_int(
      params, "ObsidianAGN:merger_radius_from_softening", 1);

  bp->df_merger_time_factor = parser_get_opt_param_float(
      params, "ObsidianAGN:bh_df_merger_time_factor", 1.f);
  bp->df_sink_fraction = parser_get_opt_param_float(
      params, "ObsidianAGN:bh_df_sink_fraction", 1.f);
  if (bp->df_sink_fraction > 1.f)
    error("ObsidianAGN:bh_df_sink_fraction must be <= 1");

  /* ---- Black hole time-step properties ------------------ */

  const double time_step_min_Myr = parser_get_opt_param_float(
      params, "ObsidianAGN:minimum_timestep_Myr", FLT_MAX);

  bp->time_step_min = time_step_min_Myr * Myr_in_cgs /
                      units_cgs_conversion_factor(us, UNIT_CONV_TIME);

  /* Common conversion factors ----------------------------- */

  /* Calculate conversion factor from rho to n_H.
   * Note this assumes primoridal abundance */
  const double X_H = hydro_props->hydrogen_mass_fraction;
  bp->rho_to_n_cgs =
      (X_H / m_p) * units_cgs_conversion_factor(us, UNIT_CONV_NUMBER_DENSITY);

  bp->length_to_parsec = 1.f / phys_const->const_parsec;

  bp->time_to_yr = 1.f / phys_const->const_year;

  /* Some useful conversion values */
  bp->conv_factor_density_to_cgs =
      units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
  bp->conv_factor_energy_rate_to_cgs =
      units_cgs_conversion_factor(us, UNIT_CONV_ENERGY) /
      units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  bp->conv_factor_length_to_cgs =
      units_cgs_conversion_factor(us, UNIT_CONV_LENGTH);
  bp->conv_factor_mass_to_cgs = units_cgs_conversion_factor(us, UNIT_CONV_MASS);
  bp->conv_factor_time_to_cgs = units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  bp->conv_factor_specific_energy_to_cgs =
      units_cgs_conversion_factor(us, UNIT_CONV_ENERGY_PER_UNIT_MASS);

  /* Useful constants */
  bp->proton_mass_cgs_inv =
      1. / (phys_const->const_proton_mass *
            units_cgs_conversion_factor(us, UNIT_CONV_MASS));

  bp->T_K_to_int = T_K_to_int;

  /* Gas dynamical-friction model ------------------------- */

  bp->dynamical_friction_model = parser_get_opt_param_int(
      params, "ObsidianAGN:dynamical_friction_model", 0);
  if (bp->dynamical_friction_model < 0 || bp->dynamical_friction_model > 1)
    error("ObsidianAGN:dynamical_friction_model must be 0 or 1, not %d",
          bp->dynamical_friction_model);
  bp->df_use_dynamical_mass =
      parser_get_opt_param_int(params, "ObsidianAGN:df_use_dynamical_mass", 0);
  bp->df_coulomb_log =
      parser_get_opt_param_float(params, "ObsidianAGN:df_coulomb_log", 3.2f);
  bp->df_boost_exponent =
      parser_get_opt_param_float(params, "ObsidianAGN:df_boost_exponent", 2.f);
  const double df_boost_nH_cgs =
      parser_get_opt_param_double(params, "ObsidianAGN:df_boost_nH_cgs", 0.1);
  const double df_min_nH_cgs =
      parser_get_opt_param_double(params, "ObsidianAGN:df_min_nH_cgs", 0.1);
  if (df_boost_nH_cgs <= 0.)
    error("ObsidianAGN:df_boost_nH_cgs must be positive");
  bp->df_boost_rho_crit = df_boost_nH_cgs / bp->rho_to_n_cgs;
  bp->df_boost_max =
      parser_get_opt_param_float(params, "ObsidianAGN:df_boost_max", 0.f);
  bp->df_min_rho = df_min_nH_cgs / bp->rho_to_n_cgs;

  if (engine_rank == 0 && bp->dynamical_friction_model)
    message(
        "Black hole gas dynamical friction on above nH=%g cm^-3 (repositioning "
        "below); boost (nH/%g)^%g (max %g, 0: none), ln Lambda=%g, %s mass",
        df_min_nH_cgs, df_boost_nH_cgs, bp->df_boost_exponent, bp->df_boost_max,
        bp->df_coulomb_log,
        bp->df_use_dynamical_mass ? "dynamical" : "subgrid");

  if (engine_rank == 0) {
    message("Black holes kernel: %s with eta=%f (%.2f neighbours).",
            kernel_name, bp->eta_neighbours, bp->target_neighbours);

    message("Black holes relative tolerance in h: %.5f (+/- %.4f neighbours).",
            bp->h_tolerance, bp->delta_neighbours);

    message(
        "Black hole model is Obsidian (Rennehan+24, with modifications for "
        "KIARA)");
    message("Black hole torque accretion efficiency is %g",
            bp->torque_accretion_norm);
    message("Black hole Bondi accretion alpha is %g", bp->bondi_alpha);
    message("Black hole Bondi accretion BH mass cap is %g Msun",
            bp->bondi_BH_mass_cap * bp->mass_to_solar_mass);
    message("Black hole jet velocity is %g km/s",
            bp->jet_velocity / bp->kms_to_internal);
    if (bp->jet_velocity_cold > 0.f) {
      message(
          "Black hole jet velocity varies with host f_gas, from %g km/s "
          "(f_gas=0) to %g km/s (f_gas=1)",
          fabs(bp->jet_velocity) / bp->kms_to_internal,
          bp->jet_velocity_cold / bp->kms_to_internal);
    }
    if (bp->jet_loading_type == BH_jet_momentum_loaded) {
      message("Black hole jet loading (momentum) is %g", bp->jet_mass_loading);
    } else if (bp->jet_loading_type == BH_jet_mixed_loaded) {
      message("Black hole jet loading (mixed) is %g", bp->jet_mass_loading);
    } else {
      message("Black hole jet loading (energy) is %g", bp->jet_mass_loading);
    }
    message("Black hole subgrid jet velocity is %g km/s",
            bp->jet_subgrid_velocity / bp->kms_to_internal);
    message("Black hole subgrid jet loading (energy) is %g",
            jet_subgrid_mass_loading);
    if (bp->fixed_spin > 0.f) {
      message("Black hole efficiencies use fixed_spin=%g", bp->fixed_spin);
    } else {
      message(
          "Black hole efficiencies use the evolved spin; values below are "
          "at the seed spin %g",
          bp->seed_spin);
    }
    message("Black hole jet efficiency is %g", bp->jet_efficiency);
    message(
        "Black hole ADAF torque-fed inflow has %g of the MAD magnetic flux "
        "(jet efficiency x %g)",
        bp->adaf_torque_phi_factor,
        bp->adaf_torque_phi_factor * bp->adaf_torque_phi_factor);
    if (bp->adaf_f_accretion_max < 1.f) {
      message("Black hole ADAF f_accretion is at most %g",
              bp->adaf_f_accretion_max);
    }
    if (bp->adaf_f_accretion_reference_spin > 0.f) {
      message(
          "Black hole ADAF f_accretion uses the jet efficiency %g of a MAD "
          "at spin %g",
          bp->adaf_f_accretion_reference_jet_efficiency,
          bp->adaf_f_accretion_reference_spin);
    }
    if (bp->adaf_freeze_spin) {
      message(
          "Black hole spin magnitudes are not evolved by accretion in the "
          "ADAF");
    }
    if (bp->adaf_jet_free_energy) {
      message(
          "Black hole ADAF jets use the full MAD efficiency (jet energy not "
          "all taken from the spin)");
    }
    if (bp->h_min_eps > 0.f || bp->h_max_eps > 0.f)
      message("Black hole smoothing length limits in units of the current "
              "Plummer baryon softening (0: not used): h_min %g, h_max %g",
              bp->h_min_eps, bp->h_max_eps);
    if (bp->h_max > 0.f || bp->h_min > 0.f)
      message("Black hole smoothing length limits (co-moving): h_min %g, "
              "h_max %g (<= 0: the hydro limit)",
              bp->h_min, bp->h_max);
    if (bp->torque_accretion_max_radius_softening > 0.f) {
      message("Black hole torque accretion uses cold gas within %g softening "
              "lengths",
              bp->torque_accretion_max_radius_softening);
    }
    if (bp->feedback_weight_r0_softening > 0.f) {
      message("Black hole feedback selection weight W r0^2/(r^2+r0^2), r0 = "
              "%g softening lengths, over eligible gas%s",
              bp->feedback_weight_r0_softening,
              bp->feedback_weight_adaf ? " (also the ADAF energy)" : "");
    }
    message("Black hole jet recouple factor is %g", f_jet_recouple);
    message("Black hole quasar radiative efficiency is %g", bp->epsilon_r);
    message(
        "Black hole spin tracking: seed spin %g, disk alpha %g, "
        "thin disk region %s",
        bp->seed_spin, bp->alpha_acc,
        bp->TD_region == TD_region_B ? "B" : "C");
    if (bp->lum_thresh_always_jet > 0.f) {
      message("Black hole jet mode always on above Lbol>%g erg/s",
              bp->lum_thresh_always_jet * bp->conv_factor_energy_rate_to_cgs);
    }
    message("Black hole quasar wind speed is %g km/s",
            bp->quasar_wind_speed / bp->kms_to_internal);
    message("Black hole quasar mass loading (momentum) is %g",
            bp->quasar_wind_mass_loading);
    message("Black hole quasar f_accretion is %g", bp->quasar_f_accretion);
    message("Black hole quasar recouple factor is %g", f_quasar_recouple);
    message("Black hole slim disk wind speed is %g km/s",
            bp->slim_disk_wind_speed / bp->kms_to_internal);
    message(
        "Black hole slim disk mass loading (momentum) is %g "
        "(at the eta=%g boundary)",
        slim_disk_wind_mass_loading, bp->epsilon_r);
    message("Black hole slim disk recouple factor is %g", f_slim_disk_recouple);
    message("Black hole ADAF mass loading (energy) is %g",
            bp->adaf_wind_mass_loading);
    message("Black hole ADAF f_accretion is %g (at z=0)", bp->adaf_f_accretion);
    message("Black hole ADAF v_wind is %g km/s (thermally dumped)",
            bp->adaf_wind_speed / bp->kms_to_internal);
    if (bp->adaf_energy_ramp_width > 0.f)
      message(
          "Black hole ADAF energy ramps up from the ADAF mass limit to %g "
          "times it",
          1.f + bp->adaf_energy_ramp_width);
  }
}

/**
 * @brief Computes the mass limit above which ADAF mode is allowed.
 *
 * @param bp The black hole particle.
 * @param props The properties of the black hole scheme.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static double
get_black_hole_adaf_mass_limit(const struct bpart *const bp,
                               const struct black_holes_props *props,
                               const struct cosmology *cosmo) {
  double mass_min = fabs(props->adaf_mass_limit);
  if (props->adaf_mass_limit_a_scaling > 0.)
    mass_min *= pow(fmax(cosmo->a, props->adaf_mass_limit_a_min),
                    props->adaf_mass_limit_a_scaling);
  mass_min += 0.01f * (float)(bp->id % 100) * props->adaf_mass_limit_spread;
  return mass_min;
}

/**
 * @brief Compute velocity of jet.
 *
 * @param bi Black hole particle.
 * @param cosmo The current cosmological model.
 * @param props The properties of the black hole scheme.
 */
__attribute__((always_inline)) INLINE static float
black_hole_compute_jet_velocity(const struct bpart *bi,
                                const struct cosmology *cosmo,
                                const struct black_holes_props *props) {

  float jet_velocity = fabs(props->jet_velocity);

  /* Heavier, slower jets in gas-rich hosts: interpolate log(v_jet) linearly
   * in the host galaxy gas fraction (FOF galaxy ISM gas and stars) */
  if (props->jet_velocity_cold > 0.f) {
    const float m_gas = bi->galaxy_data.gas_mass;
    const float m_star = bi->galaxy_data.stellar_mass;
    float f_gas = 0.f;
    if (m_gas > 0.f) f_gas = m_gas / (m_gas + fmaxf(m_star, 0.f));
    f_gas = fminf(fmaxf(f_gas, 0.f), 1.f);
    jet_velocity *= powf(props->jet_velocity_cold / jet_velocity, f_gas);
  }

  /* If the user supplied a variable jet velocity we must recalculate the
   * mass loading based on the variable jet velocity */
  if (props->jet_velocity < 0.f ||
      props->jet_velocity_scaling_with_BH_mass > 0.f ||
      props->jet_velocity_scaling_with_BH_lum > 0.f) {
    if (props->jet_velocity < 0.f) {
      jet_velocity *= powf(cosmo->H / cosmo->H0, 1.f / 3.f);
    }
    if (props->jet_velocity_scaling_with_BH_mass > 0.f) {
      float BH_mass_scaled =
          bi->subgrid_mass * props->mass_to_solar_mass * 1.0e-9;
      BH_mass_scaled = fmax(BH_mass_scaled, 1.f);
      jet_velocity *=
          powf(BH_mass_scaled, props->jet_velocity_scaling_with_BH_mass);
    }
    if (props->jet_velocity_scaling_with_BH_lum > 0.f) {
      float BH_lum_scaled = bi->radiative_luminosity *
                            props->conv_factor_energy_rate_to_cgs * 1.e-45;
      BH_lum_scaled = fmax(BH_lum_scaled, 1.f);
      jet_velocity *=
          powf(BH_lum_scaled, props->jet_velocity_scaling_with_BH_lum);
    }
  }
  return jet_velocity;
}

/**
 * @brief Compute ramp-up of jet energy above mass limit
 *
 * @param bi Black hole particle.
 * @param cosmo The current cosmological model.
 * @param props The properties of the black hole scheme.
 */
__attribute__((always_inline)) INLINE static float
black_hole_compute_jet_energy_ramp(const struct bpart *bi,
                                   const struct cosmology *cosmo,
                                   const struct black_holes_props *props) {

  /* Only do jet if above ADAF mass limit */
  const float my_adaf_mass_limit =
      get_black_hole_adaf_mass_limit(bi, props, cosmo);

  /* Compute ramp-up of jet feedback energy */
  float jet_ramp = 0.f;
  /* Ramp-up above ADAF min mass */
  if (bi->subgrid_mass > my_adaf_mass_limit) {
    jet_ramp = fmin(bi->subgrid_mass / my_adaf_mass_limit - 1.f, 1.f);
  }
  return jet_ramp;
}

/**
 * @brief Compute ramp-up of ADAF feedback energy above the ADAF mass limit.
 *
 * Rises linearly from 0 at the limit to 1 at (1 + adaf_energy_ramp_width)
 * times the limit, so that a BH entering ADAF mode does not immediately
 * deposit its full ADAF energy. Always 1 if adaf_energy_ramp_width = 0.
 *
 * @param bi Black hole particle.
 * @param cosmo The current cosmological model.
 * @param props The properties of the black hole scheme.
 */
__attribute__((always_inline)) INLINE static float
black_hole_compute_adaf_energy_ramp(const struct bpart *bi,
                                    const struct cosmology *cosmo,
                                    const struct black_holes_props *props) {

  if (props->adaf_energy_ramp_width <= 0.f) return 1.f;

  const float my_adaf_mass_limit =
      get_black_hole_adaf_mass_limit(bi, props, cosmo);
  if (bi->subgrid_mass <= my_adaf_mass_limit) return 0.f;

  return fminf((bi->subgrid_mass / my_adaf_mass_limit - 1.f) /
                   props->adaf_energy_ramp_width,
               1.f);
}

/**
 * @brief Write a black_holes_props struct to the given FILE as a stream of
 * bytes.
 *
 * @param props the black hole properties struct
 * @param stream the file stream
 */
INLINE static void black_holes_struct_dump(
    const struct black_holes_props *props, FILE *stream) {
  restart_write_blocks((void *)props, sizeof(struct black_holes_props), 1,
                       stream, "black_holes props", "black holes props");
}

/**
 * @brief Restore a black_holes_props struct from the given FILE as a stream of
 * bytes.
 *
 * @param props the black hole properties struct
 * @param stream the file stream
 */
INLINE static void black_holes_struct_restore(
    const struct black_holes_props *props, FILE *stream) {
  restart_read_blocks((void *)props, sizeof(struct black_holes_props), 1,
                      stream, NULL, "black holes props");
}

/**
 * @brief The maximum black hole smoothing length at the current time
 * (co-moving).
 *
 * @param bp The #black_holes_props.
 * @param hydro_h_max The hydro maximum smoothing length (the default).
 * @param epsilon_baryon_cur The current co-moving baryon softening (kernel
 * support, gravity_props->epsilon_baryon_cur).
 */
INLINE static float black_holes_props_get_h_max(
    const struct black_holes_props *bp, const float hydro_h_max,
    const float epsilon_baryon_cur) {
  if (bp->h_max_eps > 0.f)
    return bp->h_max_eps * epsilon_baryon_cur *
           kernel_gravity_softening_plummer_equivalent_inv;
  return (bp->h_max > 0.f) ? bp->h_max : hydro_h_max;
}

/**
 * @brief The minimum black hole smoothing length at the current time
 * (co-moving).
 *
 * @param bp The #black_holes_props.
 * @param hydro_h_min The hydro minimum smoothing length (the default).
 * @param epsilon_baryon_cur The current co-moving baryon softening (kernel
 * support, gravity_props->epsilon_baryon_cur).
 */
INLINE static float black_holes_props_get_h_min(
    const struct black_holes_props *bp, const float hydro_h_min,
    const float epsilon_baryon_cur) {
  if (bp->h_min_eps > 0.f)
    return bp->h_min_eps * epsilon_baryon_cur *
           kernel_gravity_softening_plummer_equivalent_inv;
  return (bp->h_min > 0.f) ? bp->h_min : hydro_h_min;
}

/**
 * @brief Convert the mass parameters given as multiples of the gas particle
 * mass ("<x> mgas") to internal units, once the initial conditions are read.
 *
 * @param bp The #black_holes_props.
 * @param m_gas The mean initial gas particle mass (internal units).
 */
INLINE static void black_holes_props_resolve_gas_mass(
    struct black_holes_props *bp, const double m_gas) {
  parser_mass_resolve(&bp->min_gas_mass_for_nibbling, m_gas,
                      "ObsidianAGN:min_gas_mass_for_nibbling_Msun");
  parser_mass_resolve(&bp->jet_minimum_reservoir_mass, m_gas,
                      "ObsidianAGN:jet_minimum_reservoir_mass_Msun");
  parser_mass_resolve(&bp->minimum_black_hole_mass_unresolved, m_gas,
                      "ObsidianAGN:minimum_black_hole_mass_unresolved_Msun");
  parser_mass_resolve(&bp->minimum_galaxy_stellar_mass, m_gas,
                      "KIARAFeedback:minimum_galaxy_stellar_mass_Msun");
}

#endif /* SWIFT_OBSIDIAN_BLACK_HOLES_PROPERTIES_H */
