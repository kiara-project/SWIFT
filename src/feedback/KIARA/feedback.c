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

/* This file's header */
#include "parser_mass.h"
#include "feedback.h"

#include "chemistry/KIARA/dust_parameters.h"

/* Local includes. */
#include "hydro_properties.h"
#include "inline.h"
#include "random.h"
#include "timers.h"
#include "timestep_sync_part.h"

#if COOLING_GRACKLE_MODE >= 2

/**
 * @brief Return log10 of the Habing band luminosity for a given star
 *        based on its age and metallicity, in erg/s
 *
 * @param sp The #spart outputting the radiation
 * @param age The age of the star in internal units
 * @param fb_props The feedback properties.
 * @return log10 of the Habing-band luminosity (erg/s), from fits to
 * STARBURST99 models interpolated in metallicity; -20 for ages above 1 Gyr.
 */
double feedback_get_lum_from_star_particle(
    const struct spart *sp, double age, const struct feedback_props *fb_props) {

  /* Get age, convert to Myr */
  age *= fb_props->time_to_Myr;
  if (age < 1.) age = 1.; /* lum is roughly constant prior to 1 Myr */
  /* Stars past 1000 Myr have negligible Habing flux; return very small log10 */
  if (age > 1000.) return -20.f;

  age = log10(age);

  /* Get mass in units of 10^6 Mo, which is the units of the STARBURST99 models
   */
  double logmass6 = log10(sp->mass * fb_props->mass_to_solar_mass * 1.e-6);

  /* set up metallicity interpolation */
  double z = sp->chemistry_data.metal_mass_fraction_total;
  double z_bins[5] = {0.04, 0.02, 0.008, 0.004, 0.001};
  double lum1, lum2, fhi = 0., flo = 1.;

  /* Interpolate luminosity in Habing band based on fits to STARBURST99 models
   * (cf. G0_polyfit.py), for various metallicities
   */
  if (age > 0.8) { /* Do older star case, well fit by power law */
    if (z > z_bins[0]) {
      lum1 = 42.9568 - 1.66469 * age;
      lum2 = lum1;
    } else if (z > z_bins[1]) {
      lum1 = 42.9568 - 1.66469 * age;
      lum2 = 42.9754 - 1.57329 * age;
      fhi = LOG_INTERPOLATION(z, z_bins[0], z_bins[1]);
    } else if (z > z_bins[2]) {
      lum1 = 42.9754 - 1.57329 * age;
      lum2 = 43.003 - 1.49815 * age;
      fhi = LOG_INTERPOLATION(z, z_bins[1], z_bins[2]);
    } else if (z > z_bins[3]) {
      lum1 = 43.003 - 1.49815 * age;
      lum2 = 43.0151 - 1.46258 * age;
      fhi = LOG_INTERPOLATION(z, z_bins[2], z_bins[3]);
    } else if (z > z_bins[4]) {
      lum1 = 43.0151 - 1.46258 * age;
      lum2 = 43.0254 - 1.40997 * age;
      fhi = LOG_INTERPOLATION(z, z_bins[3], z_bins[4]);
    } else {
      lum1 = 43.0254 - 1.40997 * age;
      lum2 = lum1;
    }
  } else { /* Otherwise the star is very young and bright, so use more accurate
              6th order polynomial fit */
    if (z > z_bins[0]) {
      lum1 = 41.8537 + 6.40018 * pow(age, 1) - 46.6675 * pow(age, 2) +
             180.784 * pow(age, 3) - 373.188 * pow(age, 4) +
             374.251 * pow(age, 5) - 144.345 * pow(age, 6);
      lum2 = lum1;
    } else if (z > z_bins[1]) {
      lum1 = 41.8537 + 6.40018 * pow(age, 1) - 46.6675 * pow(age, 2) +
             180.784 * pow(age, 3) - 373.188 * pow(age, 4) +
             374.251 * pow(age, 5) - 144.345 * pow(age, 6);
      lum2 = 41.3428 + 17.0277 * pow(age, 1) - 132.565 * pow(age, 2) +
             508.436 * pow(age, 3) - 998.223 * pow(age, 4) +
             954.621 * pow(age, 5) - 353.419 * pow(age, 6);
      fhi = LOG_INTERPOLATION(z, z_bins[0], z_bins[1]);
    } else if (z > z_bins[2]) {
      lum1 = 41.3428 + 17.0277 * pow(age, 1) - 132.565 * pow(age, 2) +
             508.436 * pow(age, 3) - 998.223 * pow(age, 4) +
             954.621 * pow(age, 5) - 353.419 * pow(age, 6);
      lum2 = 41.0623 + 22.0205 * pow(age, 1) - 172.018 * pow(age, 2) +
             655.587 * pow(age, 3) - 1270.91 * pow(age, 4) +
             1201.92 * pow(age, 5) - 441.57 * pow(age, 6);
      fhi = LOG_INTERPOLATION(z, z_bins[1], z_bins[2]);
    } else if (z > z_bins[3]) {
      lum1 = 41.0623 + 22.0205 * pow(age, 1) - 172.018 * pow(age, 2) +
             655.587 * pow(age, 3) - 1270.91 * pow(age, 4) +
             1201.92 * pow(age, 5) - 441.57 * pow(age, 6);
      lum2 = 41.3442 + 16.0189 * pow(age, 1) - 126.891 * pow(age, 2) +
             488.303 * pow(age, 3) - 945.774 * pow(age, 4) +
             887.47 * pow(age, 5) - 322.584 * pow(age, 6);
      fhi = LOG_INTERPOLATION(z, z_bins[2], z_bins[3]);
    } else if (z > z_bins[4]) {
      lum1 = 41.3442 + 16.0189 * pow(age, 1) - 126.891 * pow(age, 2) +
             488.303 * pow(age, 3) - 945.774 * pow(age, 4) +
             887.47 * pow(age, 5) - 322.584 * pow(age, 6);
      lum2 = 40.738 + 25.8218 * pow(age, 1) - 185.778 * pow(age, 2) +
             641.036 * pow(age, 3) - 1113.61 * pow(age, 4) +
             937.23 * pow(age, 5) - 304.342 * pow(age, 6);
      fhi = LOG_INTERPOLATION(z, z_bins[3], z_bins[4]);
    } else {
      lum1 = 40.738 + 25.8218 * pow(age, 1) - 185.778 * pow(age, 2) +
             641.036 * pow(age, 3) - 1113.61 * pow(age, 4) +
             937.23 * pow(age, 5) - 304.342 * pow(age, 6);
      lum2 = lum1;
    }
  }

  flo = 1. - fhi;

  /* return the interpolated Habing luminosity for this star in log10 erg/s */
  return lum1 * fhi + lum2 * flo + logmass6;
}

/**
 * @brief Condense part of a star particle's ejected metals into dust.
 *
 * Uses the condensation efficiencies of the Simba/Li+2019 dust model: for
 * stars older than 100 Myr with C/O > 1 by number, C condenses into
 * graphite with the AGB C-rich efficiency; otherwise the SNII (age < 100
 * Myr) or AGB O-rich efficiencies are used for each element, with O locked
 * in silicates and oxides of Mg, Si, S, Ca and Fe. The efficiencies are set
 * by KIARAFeedback:dust_{SNII,AGB}_{carbon,silicate}_efficiency. The ejecta
 * include the unprocessed mass with the star's own metals, so the C/O test
 * is on the composition of the envelope. The dust formed in each
 * element is capped at max_dust_fraction of that element's ejected mass and
 * removed from the ejected gas-phase metals.
 *
 * @param sp The #spart whose ejecta are processed.
 * @param star_age The stellar age (internal units).
 * @param fb_props The feedback properties.
 */
void feedback_dust_production_condensation(
    struct spart *sp, double star_age, const struct feedback_props *fb_props) {

  const double *delta_table;
  int k;

  /* Get age of star to separate AGB from SNII */
  star_age *= fb_props->time_to_Myr;
#if KIARA_DUST_N_BINS > 0
  /* The size spectrum of this dust */
  sp->feedback_data.dust_source_agb = (star_age > 100.);
#endif

  /* Dust mass formed in each chemistry element */
  double dust[chemistry_element_count];
  for (k = 0; k < chemistry_element_count; k++) {
    dust[k] = 0.f;
  }

  /* Carbon-rich AGB ejecta (C/O > 1 by number, i.e. by mass C > 0.75 O)
   * condense their excess carbon, C - 0.75 O, into graphite */
  const double C_excess =
      sp->feedback_data.metal_mass[chemistry_element_C] -
      0.75 * sp->feedback_data.metal_mass[chemistry_element_O];
  if (star_age > 100. && C_excess > 0.) {
    /* Compute dust mass created in high-C/O AGB stars
     * (atomic C forms graphite)
     */
    dust[chemistry_element_C] =
        fb_props->delta_AGBCOG1[dust_element_C] *
        (sp->feedback_data.metal_mass[chemistry_element_C] -
         0.75 * sp->feedback_data.metal_mass[chemistry_element_O]);
    const double max_dust_C = fb_props->max_dust_fraction *
                              sp->feedback_data.metal_mass[chemistry_element_C];
    /* Cap the new dust mass formed to some fraction of total ejecta
     * metals in that element
     */
    if (dust[chemistry_element_C] > max_dust_C) {
      dust[chemistry_element_C] = max_dust_C;
    }

    /* Subtract this from ejecta metals */
    sp->feedback_data.metal_mass[chemistry_element_C] -=
        dust[chemistry_element_C];
    sp->feedback_data.total_metal_mass -= dust[chemistry_element_C];
  } else {
    /* Choose dust table: If age > 100 Myr, assume ejecta is from AGB,
     * otherwise SNII
     */
    if (star_age > 100.) {
      delta_table = fb_props->delta_AGBCOL1;
    } else {
      delta_table = fb_props->delta_SNII;
    }

    /* Compute dust mass created in either SNII or low-C/O AGB stars
     * (same type of dust, just different coefficients)
     */
    for (int d = 0; d < dust_element_count; d++) {
      k = chemistry_element_of_dust(d);
      if (d == dust_element_O) { /* O in oxide of Mg, Si, S, Ca, (Ti), Fe */
        dust[k] =
            16.0 *
            (delta_table[dust_element_Mg] *
                 sp->feedback_data.metal_mass[chemistry_element_Mg] / 24.305 +
             delta_table[dust_element_Si] *
                 sp->feedback_data.metal_mass[chemistry_element_Si] / 28.0855 +
             delta_table[dust_element_S] *
                 sp->feedback_data.metal_mass[chemistry_element_S] / 32.065 +
             delta_table[dust_element_Ca] *
                 sp->feedback_data.metal_mass[chemistry_element_Ca] / 40.078 +
             delta_table[dust_element_Fe] *
                 sp->feedback_data.metal_mass[chemistry_element_Fe] / 55.845);
      } else {
        dust[k] = delta_table[d] * sp->feedback_data.metal_mass[k];
      }

      const double max_dust =
          fb_props->max_dust_fraction * sp->feedback_data.metal_mass[k];
      if (dust[k] > max_dust) {
        dust[k] = max_dust;
      }

      /* Remove dust from gas-phase metals to be distributed from star */
      sp->feedback_data.metal_mass[k] -= dust[k];
      sp->feedback_data.total_metal_mass -= dust[k];
    }
  }

  /* Store by dust element */
  for (int d = 0; d < dust_element_count; d++) {
    sp->feedback_data.delta_dust_mass[d] = dust[chemistry_element_of_dust(d)];
  }
}
#endif

/**
 * @brief Run the Chem5 module that interpolates the yield tables and returns
 *        the ejected mass, metals, and unprocessed materials.
 *
 * @param sp The #spart to consider.
 * @param age The stellar age at the end of the enrichment step, in code units
 * (the ejecta are those of the stars that die over [age - dt, age]).
 * @param fb_props The feedback properties.
 * @param dt The current timestep.
 * @param N_SNe Number of SNe (SNII and SNIa) in this step; accumulated, so
 * must be zeroed by the caller.
 * @param ejecta_energy The total ejected energy in code units.
 * @param SN_energy The SN energy in this step from chem5's own tables (SNII,
 * including hypernovae, plus SNIa), regardless of the use_*_energy_from_chem5
 * flags; in code units. Used for the wind energy budget.
 * @param SN_energy_thermal The part of the SN energy included in
 * ejecta_energy (per the use_*_energy_from_chem5 flags), in code units.
 * @param ejecta_mass The total ejected mass in code units.
 * @param ejecta_unprocessed The unprocessed mass in code units.
 * @param ejecta_metal_mass The metal masses for each element in
 * chem5_element_count in code units.
 */
void feedback_get_ejecta_from_star_particle(
    const struct spart *sp, double age, const struct feedback_props *fb_props,
    double dt, double *N_SNe, double *ejecta_energy, double *SN_energy,
    double *SN_energy_thermal, double *ejecta_mass, double *ejecta_unprocessed,
    double ejecta_metal_mass[chem5_element_count]) {
  int j, k, j1, j2, l, l1 = 0, l2 = 0, ll1 = 0, ll2 = 0, lll1 = 0, lll2 = 0;
  double SW_R, SNII_R, SNII_U, SNII_E, SNII_Z[chem5_element_count];
  double SNII_ENE, SNIa_R, SNIa_E = 0., SNIa_Z[chem5_element_count];
  double SNn = 0., SWn = 0., ejecta_mass_Ia = 0.;
  double SNIIa, SNIIb, z, lz;

  /* Convert to yr for code below */
  age *= fb_props->time_to_yr;
  dt *= fb_props->time_to_yr;

  *ejecta_energy = 0.;
  *SN_energy = 0.;
  *SN_energy_thermal = 0.;
  *ejecta_mass = 0.;
  *ejecta_unprocessed = 0.;
  for (k = 0; k < chem5_element_count; k++) ejecta_metal_mass[k] = 0.;

  /* @TODO What does "fb" mean? fb stage? */
  int fb = 0;
  int fb_first = 0 + fb;

  if (sp->mass_init == sp->mass) fb_first = 1;

  z = sp->chemistry_data.metal_mass_fraction_total;

  /* [Fe/H] */
  double feh = -10.;
  if (z < 1.e-10) {
    lz = -10.;
  } else {
    lz = log10(z);
    feh = sp->chemistry_data.metal_mass_fraction[chemistry_element_Fe] /
          sp->chemistry_data.metal_mass_fraction[chemistry_element_H];
    if (feh > 0.) feh = log10((feh / fb_props->Fe_mf) * fb_props->H_mf);
    if (feh > fb_props->tables.SNLZ1R[NZSN1R - 1]) {
      feh = fb_props->tables.SNLZ1R[NZSN1R - 1];
    }
  }

  double tm1 = feedback_get_turnover_mass(fb_props, age, z);

  if (tm1 >= fb_props->M_u3) return;

  double ltm = log10(tm1 * fb_props->solar_mass_to_mass);

  for (j = 1; j < NM; j++) {
    j1 = j - 1;
    j2 = j;
    if (fb_props->tables.SNLM[j] < ltm) break;
  }

  /* This is only true if we do PopIII stars */
  if (z <= fb_props->zmax3) {
    SNII_U = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(1, 0, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(1, 0, j2)],
        ltm);
    SNII_E = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(2, 0, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(2, 0, j2)],
        ltm);
    SNII_ENE = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(0, 0, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(0, 0, j2)],
        ltm);

    for (k = 0; k < chem5_element_count; k++) {
      SNII_Z[k] = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1],
          fb_props->tables.SN2E[SN2E_idx((k + 3), 0, j1)],
          fb_props->tables.SNLM[j2],
          fb_props->tables.SN2E[SN2E_idx((k + 3), 0, j2)], ltm);
    }

    SNII_R = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2R[SN2R_idx(0, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2R[SN2R_idx(0, j2)], ltm);
    SW_R = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SWR[SWR_idx(0, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SWR[SWR_idx(0, j2)], ltm);
    SNIa_R = 0.0;
  } else {
    for (l = 2; l < NZSN; l++) {
      l1 = l - 1;
      l2 = l;
      if (fb_props->tables.SNLZ[l] > lz) break;
    }
    for (l = 1; l < NZSN1R; l++) {
      ll1 = l - 1;
      ll2 = l;
      if (fb_props->tables.SNLZ1R[l] > feh) break;
    }
    for (l = 1; l < NZSN1Y; l++) {
      lll1 = l - 1;
      lll2 = l;
      if (fb_props->tables.SNLZ1Y[l] > lz) break;
    }

    SNIIa = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(1, l1, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(1, l1, j2)],
        ltm);
    SNIIb = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(1, l2, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(1, l2, j2)],
        ltm);
    SNII_U = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                  fb_props->tables.SNLZ[l2], SNIIb, lz);
    SNIIa = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(2, l1, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(2, l1, j2)],
        ltm);
    SNIIb = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(2, l2, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(2, l2, j2)],
        ltm);
    SNII_E = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                  fb_props->tables.SNLZ[l2], SNIIb, lz);

    if (l2 == NZSN - 1) {
      SNII_ENE = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(0, l2, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(0, l2, j2)],
          ltm);
    } else {
      SNIIa = LINEAR_INTERPOLATION(
          fb_props->tables.SNLZ[l1], fb_props->tables.SN2E[SN2E_idx(0, l1, j1)],
          fb_props->tables.SNLZ[l2], fb_props->tables.SN2E[SN2E_idx(0, l2, j1)],
          lz);
      SNIIb = LINEAR_INTERPOLATION(
          fb_props->tables.SNLZ[l1], fb_props->tables.SN2E[SN2E_idx(0, l1, j2)],
          fb_props->tables.SNLZ[l2], fb_props->tables.SN2E[SN2E_idx(0, l2, j2)],
          lz);
      SNII_ENE = LINEAR_INTERPOLATION(fb_props->tables.SNLM[j1], SNIIa,
                                      fb_props->tables.SNLM[j2], SNIIb, ltm);
    }

    for (k = 0; k < chem5_element_count; k++) {
      SNIIa = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1],
          fb_props->tables.SN2E[SN2E_idx((k + 3), l1, j1)],
          fb_props->tables.SNLM[j2],
          fb_props->tables.SN2E[SN2E_idx((k + 3), l1, j2)], ltm);
      SNIIb = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1],
          fb_props->tables.SN2E[SN2E_idx((k + 3), l2, j1)],
          fb_props->tables.SNLM[j2],
          fb_props->tables.SN2E[SN2E_idx((k + 3), l2, j2)], ltm);
      SNII_Z[k] = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                       fb_props->tables.SNLZ[l2], SNIIb, lz);
    }

    SNIIa = LINEAR_INTERPOLATION(fb_props->tables.SNLM[j1],
                                 fb_props->tables.SN2R[SN2R_idx(l1, j1)],
                                 fb_props->tables.SNLM[j2],
                                 fb_props->tables.SN2R[SN2R_idx(l1, j2)], ltm);
    SNIIb = LINEAR_INTERPOLATION(fb_props->tables.SNLM[j1],
                                 fb_props->tables.SN2R[SN2R_idx(l2, j1)],
                                 fb_props->tables.SNLM[j2],
                                 fb_props->tables.SN2R[SN2R_idx(l2, j2)], ltm);
    SNII_R = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                  fb_props->tables.SNLZ[l2], SNIIb, lz);
    SNIIa = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SWR[SWR_idx(l1, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SWR[SWR_idx(l1, j2)], ltm);
    SNIIb = LINEAR_INTERPOLATION(
        fb_props->tables.SNLM[j1], fb_props->tables.SWR[SWR_idx(l2, j1)],
        fb_props->tables.SNLM[j2], fb_props->tables.SWR[SWR_idx(l2, j2)], ltm);
    SW_R = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                fb_props->tables.SNLZ[l2], SNIIb, lz);

    if (feh < fb_props->tables.SNLZ1R[0]) {
      SNIa_R = 0.;
    } else {
      SNIa_E =
          LINEAR_INTERPOLATION(fb_props->tables.SNLZ1Y[lll1],
                               fb_props->tables.SN1E[SN1E_idx(2, lll1)],
                               fb_props->tables.SNLZ1Y[lll2],
                               fb_props->tables.SN1E[SN1E_idx(2, lll2)], lz);

      for (k = 0; k < chem5_element_count; k++) {
        SNIa_Z[k] = LINEAR_INTERPOLATION(
            fb_props->tables.SNLZ1Y[lll1],
            fb_props->tables.SN1E[SN1E_idx((k + 3), lll1)],
            fb_props->tables.SNLZ1Y[lll2],
            fb_props->tables.SN1E[SN1E_idx((k + 3), lll2)], lz);
      }

      SNIIa = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN1R[SN1R_idx(ll1, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN1R[SN1R_idx(ll1, j2)],
          ltm);
      SNIIb = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN1R[SN1R_idx(ll2, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN1R[SN1R_idx(ll2, j2)],
          ltm);
      SNIa_R = LINEAR_INTERPOLATION(fb_props->tables.SNLZ1R[ll1], SNIIa,
                                    fb_props->tables.SNLZ1R[ll2], SNIIb, feh);
    }
  }

  double tm2 = 1.e-10;

  if (age > dt) {
    tm2 = feedback_get_turnover_mass(fb_props, age - dt, z);

    ltm = log10(tm2 * fb_props->solar_mass_to_mass);
    for (j = 1; j < NM; j++) {
      j1 = j - 1;
      j2 = j;
      if (fb_props->tables.SNLM[j] < ltm) break;
    }

    if (z <= fb_props->zmax3) {
      SNII_U -= LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(1, 0, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(1, 0, j2)],
          ltm);
      SNII_E -= LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(2, 0, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(2, 0, j2)],
          ltm);
      SNII_ENE -= LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(0, 0, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(0, 0, j2)],
          ltm);

      for (k = 0; k < chem5_element_count; k++) {
        SNII_Z[k] -= LINEAR_INTERPOLATION(
            fb_props->tables.SNLM[j1],
            fb_props->tables.SN2E[SN2E_idx((k + 3), 0, j1)],
            fb_props->tables.SNLM[j2],
            fb_props->tables.SN2E[SN2E_idx((k + 3), 0, j2)], ltm);
      }

      SNII_R -= LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2R[SN2R_idx(0, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2R[SN2R_idx(0, j2)],
          ltm);
      SW_R -= LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SWR[SWR_idx(0, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SWR[SWR_idx(0, j2)], ltm);
    } else {
      SNIIa = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(1, l1, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(1, l1, j2)],
          ltm);
      SNIIb = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(1, l2, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(1, l2, j2)],
          ltm);
      SNII_U -= LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                     fb_props->tables.SNLZ[l2], SNIIb, lz);
      SNIIa = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(2, l1, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(2, l1, j2)],
          ltm);
      SNIIb = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2E[SN2E_idx(2, l2, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2E[SN2E_idx(2, l2, j2)],
          ltm);
      SNII_E -= LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                     fb_props->tables.SNLZ[l2], SNIIb, lz);

      if (l2 == NZSN - 1) {
        SNII_ENE -= LINEAR_INTERPOLATION(
            fb_props->tables.SNLM[j1],
            fb_props->tables.SN2E[SN2E_idx(0, l2, j1)],
            fb_props->tables.SNLM[j2],
            fb_props->tables.SN2E[SN2E_idx(0, l2, j2)], ltm);
      } else {
        SNIIa = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1],
                                     fb_props->tables.SN2E[SN2E_idx(0, l1, j1)],
                                     fb_props->tables.SNLZ[l2],
                                     fb_props->tables.SN2E[SN2E_idx(0, l2, j1)],
                                     lz);
        SNIIb = LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1],
                                     fb_props->tables.SN2E[SN2E_idx(0, l1, j2)],
                                     fb_props->tables.SNLZ[l2],
                                     fb_props->tables.SN2E[SN2E_idx(0, l2, j2)],
                                     lz);
        SNII_ENE -= LINEAR_INTERPOLATION(fb_props->tables.SNLM[j1], SNIIa,
                                         fb_props->tables.SNLM[j2], SNIIb, ltm);
      }

      for (k = 0; k < chem5_element_count; k++) {
        SNIIa = LINEAR_INTERPOLATION(
            fb_props->tables.SNLM[j1],
            fb_props->tables.SN2E[SN2E_idx((k + 3), l1, j1)],
            fb_props->tables.SNLM[j2],
            fb_props->tables.SN2E[SN2E_idx((k + 3), l1, j2)], ltm);
        SNIIb = LINEAR_INTERPOLATION(
            fb_props->tables.SNLM[j1],
            fb_props->tables.SN2E[SN2E_idx((k + 3), l2, j1)],
            fb_props->tables.SNLM[j2],
            fb_props->tables.SN2E[SN2E_idx((k + 3), l2, j2)], ltm);
        SNII_Z[k] -= LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                          fb_props->tables.SNLZ[l2], SNIIb, lz);
      }

      SNIIa = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2R[SN2R_idx(l1, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2R[SN2R_idx(l1, j2)],
          ltm);
      SNIIb = LINEAR_INTERPOLATION(
          fb_props->tables.SNLM[j1], fb_props->tables.SN2R[SN2R_idx(l2, j1)],
          fb_props->tables.SNLM[j2], fb_props->tables.SN2R[SN2R_idx(l2, j2)],
          ltm);
      SNII_R -= LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                     fb_props->tables.SNLZ[l2], SNIIb, lz);
      SNIIa = LINEAR_INTERPOLATION(fb_props->tables.SNLM[j1],
                                   fb_props->tables.SWR[SWR_idx(l1, j1)],
                                   fb_props->tables.SNLM[j2],
                                   fb_props->tables.SWR[SWR_idx(l1, j2)], ltm);
      SNIIb = LINEAR_INTERPOLATION(fb_props->tables.SNLM[j1],
                                   fb_props->tables.SWR[SWR_idx(l2, j1)],
                                   fb_props->tables.SNLM[j2],
                                   fb_props->tables.SWR[SWR_idx(l2, j2)], ltm);
      SW_R -= LINEAR_INTERPOLATION(fb_props->tables.SNLZ[l1], SNIIa,
                                   fb_props->tables.SNLZ[l2], SNIIb, lz);

      if (feh < fb_props->tables.SNLZ1R[0]) {
        SNIa_R = 0.;
      } else {
        SNIIa = LINEAR_INTERPOLATION(
            fb_props->tables.SNLM[j1], fb_props->tables.SN1R[SN1R_idx(ll1, j1)],
            fb_props->tables.SNLM[j2], fb_props->tables.SN1R[SN1R_idx(ll1, j2)],
            ltm);
        SNIIb = LINEAR_INTERPOLATION(
            fb_props->tables.SNLM[j1], fb_props->tables.SN1R[SN1R_idx(ll2, j1)],
            fb_props->tables.SNLM[j2], fb_props->tables.SN1R[SN1R_idx(ll2, j2)],
            ltm);
        SNIa_R -=
            LINEAR_INTERPOLATION(fb_props->tables.SNLZ1R[ll1], SNIIa,
                                 fb_props->tables.SNLZ1R[ll2], SNIIb, feh);
      }
    }
  }

  *ejecta_unprocessed = max(0., sp->mass_init * SNII_U);
  *ejecta_mass = max(0., sp->mass_init * SNII_E);

  /* For some reason at the first step this might happen */
  if (!feedback_double_is_finite(SNII_U) ||
      !feedback_double_is_finite(SNII_E)) {
    warning("SNII_U or SNII_E is NaN, j1=%d l1=%d z=%g mturn=%g %g age=%g", j1,
            l1, z, tm1, tm2, age);
    *ejecta_unprocessed = *ejecta_mass = 0.;
    return;
  }

  if (tm1 > fb_props->M_u2) {
    fb = 3;
    if (z == 0.) {
      *ejecta_energy = 0.;
    } else {
      SWn = sp->mass_init * SW_R;
      if (fb_props->with_HN_energy_from_chem5) {
        /* E_sw converts to code units */
        *ejecta_energy = SWn * fb_props->E_sw * pow(z / fb_props->Z_mf, 0.8);
      }

      /* Only stars above M_u2 die here; they collapse directly to black
       * holes, so they are not counted as SNe */
    }
  } else {
    if (tm2 > fb_props->M_l2 || fb_first == 1) {
      fb = 2;

      SWn = sp->mass_init * SW_R;
      SNn = sp->mass_init * SNII_R;
      if (fb_props->with_SNII_energy_from_chem5) {
        *ejecta_energy = SWn * fb_props->E_sw;
        *ejecta_energy += sp->mass_init * SNII_ENE;
        *SN_energy_thermal += sp->mass_init * SNII_ENE;
      }
      /* SNII (and hypernova) energy from the chem5 tables */
      *SN_energy = max(0., sp->mass_init * SNII_ENE);
      /* Number of SNII (stars of M_l2-M_u2; SW_R counts all stars above
       * M_l2, which would count these twice). Used for the wind energy and
       * the dust model within Grackle. */
      *N_SNe = SNn;
    }

    for (k = 0; k < chem5_element_count; k++) {
      ejecta_metal_mass[k] = sp->mass_init * SNII_Z[k];
    }

    if (tm1 <= fb_props->M_l2) {
      if (feh < fb_props->tables.SNLZ1R[0]) {
        SNIa_R = 0.;
      } else {
        fb = 1;
        SNn = sp->mass_init * SNIa_R;
        *SN_energy += max(0., SNn) * fb_props->E_sn1;
        /* SNIa always contribute */
        if (fb_props->with_SNIa_energy_from_chem5 == 1) {
          *ejecta_energy += SNn * fb_props->E_sn1;
          *SN_energy_thermal += SNn * fb_props->E_sn1;
        }
        /* SNIa contribute if age < with_SNIa_energy_from_chem5 */
        else if (fb_props->with_SNIa_energy_from_chem5 > 10.) {
          const double age_in_Myr =
              (age / fb_props->time_to_yr) * fb_props->time_to_Myr;
          if (age_in_Myr < fb_props->with_SNIa_energy_from_chem5) {
            *ejecta_energy += SNn * fb_props->E_sn1;
            *SN_energy_thermal += SNn * fb_props->E_sn1;
          }
        }

        ejecta_mass_Ia += SNn * SNIa_E;
        *ejecta_mass += SNn * SNIa_E;
        for (k = 0; k < chem5_element_count; k++) {
          ejecta_metal_mass[k] += SNn * SNIa_Z[k];
        }

        // Add in the TypeIa's too
        *N_SNe += SNn;
      }
    }
  }

  if (*ejecta_energy < 0.) {
    warning(
        "Star %lld energy<0! m=%g (frac=%g), age=%g Myr, Z=%g "
        "is ejecting %g Msun (fIa=%g, Zej=%g) and %g erg (%g in SNe) "
        "in %g Myr.",
        sp->id, sp->mass * fb_props->mass_to_solar_mass,
        sp->mass / sp->mass_init,
        (age / fb_props->time_to_yr) * fb_props->time_to_Myr, log10(z + 1.e-6),
        *ejecta_mass * fb_props->mass_to_solar_mass,
        ejecta_mass_Ia / *ejecta_mass,
        log10(ejecta_metal_mass[0] / *ejecta_mass + 1.e-6),
        *ejecta_energy * fb_props->energy_to_cgs, *N_SNe * 1.e51,
        (dt / fb_props->time_to_yr) * fb_props->time_to_Myr);
  }
}

/**
 * @brief Lifetime of a star of a given mass and metallicity.
 *
 * Bilinear interpolation in log10(mass) and log10(Z) of the Kobayashi et al.
 * (2000) lifetime table.
 *
 * @param fb_props The feedback properties (holding the tables).
 * @param m The stellar mass (Msun).
 * @param z The metal mass fraction.
 * @return The lifetime (yr).
 */
double feedback_life_time(const struct feedback_props *fb_props, const double m,
                          const double z) {
  int j, j1, j2, l, l1, l2;
  double lm, lz, ta, tb, t;

  lm = log10(m);
  j1 = 0;
  j2 = 1;
  for (j = 1; j < NMLF; j++) {
    j1 = j - 1;
    j2 = j;
    if (fb_props->tables.LFLM[j] > lm) break;
  }

  if (z == 0.) {
    lz = -990.;
  } else {
    lz = log10(z);
  }

  if (lz <= fb_props->tables.LFLZ[0]) {
    t = LINEAR_INTERPOLATION(
        fb_props->tables.LFLM[j1], fb_props->tables.LFLT[LFLT_idx(0, j1)],
        fb_props->tables.LFLM[j2], fb_props->tables.LFLT[LFLT_idx(0, j2)], lm);
  } else {
    l1 = 0;
    l2 = 1;
    for (l = 1; l < NZLF; l++) {
      l1 = l - 1;
      l2 = l;
      if (fb_props->tables.LFLZ[l] > lz) break;
    }
    ta = LINEAR_INTERPOLATION(
        fb_props->tables.LFLZ[l1], fb_props->tables.LFLT[LFLT_idx(l1, j1)],
        fb_props->tables.LFLZ[l2], fb_props->tables.LFLT[LFLT_idx(l2, j1)], lz);
    tb = LINEAR_INTERPOLATION(
        fb_props->tables.LFLZ[l1], fb_props->tables.LFLT[LFLT_idx(l1, j2)],
        fb_props->tables.LFLZ[l2], fb_props->tables.LFLT[LFLT_idx(l2, j2)], lz);
    t = LINEAR_INTERPOLATION(fb_props->tables.LFLM[j1], ta,
                             fb_props->tables.LFLM[j2], tb, lm);
  }

  return pow(10., t);
}

/**
 * @brief The (unnormalised) IMF per logarithmic mass interval.
 *
 * Kroupa (imf=0), Chabrier (imf=1) or a single power law of slope ximf.
 *
 * @param fb_props The feedback properties.
 * @param m The stellar mass (Msun).
 * @return The IMF value at m.
 */
double feedback_imf(const struct feedback_props *fb_props, const double m) {
  if (fb_props->imf == 0) { /* Kroupa */
    if (m >= 0.5) {
      return pow(m, -fb_props->ximf) * 0.5;
    } else if (m >= 0.08) {
      return pow(m, -0.3);
    } else {
      return pow(m, 0.7) / 0.08;
    }
  } else if (fb_props->imf == 1) { /* Chabrier */
    if (m <= 1.0 && m > 0.01) {
      const double dm = log10(m) - log10(0.079);
      return 0.7895218 * exp((-1. * pow(dm, 2.)) / (2. * pow(0.69, 2.)));
    } else {
      return 0.2203457 * pow(m, -fb_props->ximf);
    }
  } else {
    return pow(m, -fb_props->ximf);
  }
}

/**
 * @brief Interpolate the lifetime table to a given metallicity.
 *
 * @param fb_props The feedback properties (holding the tables).
 * @param z The metal mass fraction (floored at log10 Z = -4.1).
 * @param LFLT2 (return) log10 lifetimes (yr) on the table mass grid (NMLF
 * values).
 */
void feedback_set_turnover_mass(const struct feedback_props *fb_props,
                                const double z, double *LFLT2) {
  double lz;
  int j, l, l1, l2;

  if (z == 0.) {
    lz = -4.1;
  } else {
    lz = log10f(z);
  }

  if (lz < -4.1) lz = -4.1;

  l1 = 0;
  l2 = 1;
  for (l = 1; l < NZLF; l++) {
    l1 = l - 1;
    l2 = l;
    if (fb_props->tables.LFLZ[l] > lz) break;
  }

  for (j = 0; j < NMLF; j++) {
    LFLT2[j] = LINEAR_INTERPOLATION(
        fb_props->tables.LFLZ[l1], fb_props->tables.LFLT[LFLT_idx(l1, j)],
        fb_props->tables.LFLZ[l2], fb_props->tables.LFLT[LFLT_idx(l2, j)], lz);
  }
  return;
}

/**
 * @brief Turnover mass: the mass of the stars that die at a given age.
 *
 * Inverts the lifetime table at the star's metallicity.
 *
 * @param fb_props The feedback properties (holding the tables).
 * @param t The stellar age (yr).
 * @param z The metal mass fraction.
 * @return The turnover mass (Msun), limited to [M_l, M_u3] (M_u3 at t = 0).
 */
double feedback_get_turnover_mass(const struct feedback_props *fb_props,
                                  const double t, const double z) {
  if (t == 0.) return fb_props->M_u3;

  double result, m, lt;
  int j, j1, j2;
  double LFLT2[NMLF];

  feedback_set_turnover_mass(fb_props, z, LFLT2);

  lt = log10(t);
  j1 = 0;
  j2 = 1;
  for (j = 1; j < NMLF; j++) {
    j1 = j - 1;
    j2 = j;
    if (LFLT2[j] < lt) break;
  }

  m = LINEAR_INTERPOLATION(LFLT2[j1], fb_props->tables.LFLM[j1], LFLT2[j2],
                           fb_props->tables.LFLM[j2], lt);
  result = pow(10., m);

  if (result < fb_props->M_l) return fb_props->M_l;
  if (result > fb_props->M_u3) return fb_props->M_u3;

  return result;
}

/**
 * @brief Read the chem5 tables and build the IMF-integrated yield tables.
 *
 * Reads the SNIa rate, SNIa yield and stellar lifetime tables from
 * tables_path, combines them with the built-in SNII/HN yields (Kobayashi et
 * al.) and the IMF, and fills fb_props->tables: cumulative numbers of SNII
 * (SN2R), SNIa (SN1R) and wind-losing stars (SWR) per unit initial mass, and
 * cumulative SNII/HN energy, unprocessed, ejected and element masses (SN2E),
 * all as functions of the turnover mass and metallicity.
 *
 * @param fb_props The feedback properties (tables are filled in place).
 */
void feedback_prepare_interpolation_tables(
    const struct feedback_props *fb_props) {
  int i, j, k, j1, j2, l;
  double sni[NXSNall][NZSN1Y], sn[NXSNall][NZSN][NMSN - 2],
      hn[NXSNall][NZSN][4];
  double sniilm[NMSN], snii[chem5_NXSN][NZSN][NMSN];
  double SN1wd[NZSN1R][NM], SN1ms[NZSN1R][NM], SN1rg[NZSN1R][NM];
  double m[NM], imf[NZSN][NM];
  double snii2_hi, snii2_lo;
  double dlm, norm, norm3;
  double m_l;
  FILE *fp;
  char buf[1000], *dummy;
  double a1, a2, a3, a4, a5, a6, a7;
  double a8, a9, a10, a11, a12, a13, a14, a15, a16;
  double a17, a18, a19, a20, a21, a22, a23, a24, a25, a26, a27;
  double a28, a29, a30;
  double effSNz[NZSN], temp, tempz;
  const double lfz[NZLF] = {.0001, .0002, .0005, .0010, .0020,
                            .0040, .0080, .0200, .0500};
  double temp_ms, temp_rg;

  /* Massloss (Kobayashi et al. 2000)
   * sw[2][24]: progenitor mass, He core mass = NSorWD mass
   */
  const double sw[2][NMSN] = {
      {40.,  30., 25., 20.,  18., 15.,  13., 10., 9.,  8.5, 8.,
       7.5,  7.,  6.5, 6.0,  5.5, 5.0,  4.5, 4.,  3.5, 3.,  2.5,
       2.25, 2.,  1.9, 1.75, 1.5, 1.25, 1.0, 0.9, 0.7, 0.05},
      {0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.,    0.,    0.,
       0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.473, 0.459, 0.05}};
  const double sniie[9] = {30, 20, 10, 10, 1, 1, 1, 1, 1};
  const double sniiz[NZSN] = {0., 0., .001, .004, .008, .02, .05};
  const double sniz[NZSN1Y] = {0., .002, .01, .02, .04, .06, .10};
  const double effHNz[NZSN] = {0.5, 0.5, 0.5, 0.4, 0.232036142, 0.01, 0.01};
  // const double effHNz[NZSN] = {1.0, 1.0, 1.0, 0.8, 0.5, 0.2, 0.2};

  /* [Fe/H] */
  const double feh_ia[NZSN1R] = {-1.1, -1.0, -0.69896996, 0., 0.39794001};
  const double M_l1rg[NZSN1R] = {0.9, 0.9, 0.9, 0.9, 0.8};
  const double M_l1ms[NZSN1R] = {1.8, 1.8, 1.8, 1.8, 1.8};
  const double M_u1rg[NZSN1R] = {0.9, 1.5, 2.0, 3.0, 3.5};
  const double M_u1ms[NZSN1R] = {1.8, 2.6, 4.0, 5.5, 6.0};
  const double M_l1wd[NZSN1R] = {2.4, 2.5, 2.80103004, 3.5, 3.89794001};
  const double M_u1wd[NZSN1R] = {6.75, 6.75, 7.05, 7.95, 7.95};

  for (l = 0; l < NZSN1R; l++) fb_props->tables.SNLZ1R[l] = feh_ia[l];

  if (engine_rank == 0) {
    message("set nucleosynthesis yields for %i elements...",
            chem5_element_count);
    message("Z-dependent HN efficiency !!! ");
    message("effHN = %f %f", effHNz[0], effHNz[NZSN - 1]);
    message("Z-dependent SNIa model !!! ");
    message("b=(%.3f %.3f) [Fe/H] > %f", fb_props->b_rg, fb_props->b_ms,
            fb_props->tables.SNLZ1R[0]);
    message("Z-dependent SAGB!!!");
    if (fb_props->AGB_carbon_reference_Z > 0.)
      message("AGB carbon yields (<= 10 Msun) from the Z = %g table at all Z",
              fb_props->AGB_carbon_reference_Z);
    if (fb_props->SNII_carbon_factor != 1.)
      message(
          "Massive-star carbon yields x %g at Z >= 0.02, falling to x 1 at "
          "Z = 0.008",
          fb_props->SNII_carbon_factor);
  }

  sprintf(buf, "%s/SN2SAGBYIELD.DAT", fb_props->tables_path);
  if ((fp = fopen(buf, "r")) == NULL) {
    fprintf(stderr, "Can not open File %s\n", buf);
    exit(-1);
  }

  for (j = 1; j < NZSN; j++) {
    dummy = fgets(buf, 1000, fp);   /* metallicity */
    dummy = fgets(buf, 1000, fp);   /* mass */
    dummy = fgets(buf, 1000, fp);   /* energy */
    for (k = 0; k < NXSNall; k++) { /* k=0: masscut */
      dummy = fgets(buf, 1000, fp);
      sscanf(buf,
             "%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf"
             "%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf\n",
             &a1, &a2, &a3, &a4, &a5, &a6, &a7, &a8, &a9, &a10, &a11, &a12,
             &a13, &a14, &a15, &a16, &a17, &a18, &a19, &a20, &a21, &a22, &a23,
             &a24, &a25, &a26, &a27, &a28, &a29, &a30);
      sn[k][j][0] = a30;
      sn[k][j][1] = a29;
      sn[k][j][2] = a28;
      sn[k][j][3] = a27;
      sn[k][j][4] = a26;
      sn[k][j][5] = a25;
      sn[k][j][6] = a24;
      sn[k][j][7] = a23;
      sn[k][j][8] = a22;
      sn[k][j][9] = a21;
      sn[k][j][10] = a20;
      sn[k][j][11] = a19;
      sn[k][j][12] = a18;
      sn[k][j][13] = a17;
      sn[k][j][14] = a16;
      sn[k][j][15] = a15;
      sn[k][j][16] = a14;
      sn[k][j][17] = a13;
      sn[k][j][18] = a12;
      sn[k][j][19] = a11;
      sn[k][j][20] = a10;
      sn[k][j][21] = a9;
      sn[k][j][22] = a8;
      sn[k][j][23] = a7;
      sn[k][j][24] = a6;
      sn[k][j][25] = a5;
      sn[k][j][26] = a4;
      sn[k][j][27] = a3;
      sn[k][j][28] = a2;
      sn[k][j][29] = a1;
    }
  }

  for (j = 1; j < NZSN; j++) {
    dummy = fgets(buf, 200, fp);
    dummy = fgets(buf, 200, fp);
    dummy = fgets(buf, 200, fp);
    for (k = 0; k < NXSNall; k++) {
      dummy = fgets(buf, 200, fp);
      sscanf(buf, "%lf%lf%lf%lf\n", &a1, &a2, &a3, &a4);
      hn[k][j][0] = a4;
      hn[k][j][1] = a3;
      hn[k][j][2] = a2;
      hn[k][j][3] = a1;
    }
  }

  fclose(fp);

  for (i = 0; i < NMSN - 2; i++) {
    for (k = 0; k < NXSNall; k++) sn[k][0][i] = sn[k][1][i]; /* pop3 */
  }

  for (i = 0; i < 4; i++) {
    for (k = 0; k < NXSNall; k++) hn[k][0][i] = hn[k][1][i]; /* pop3 */
  }

  for (j = 0; j < NZSN; j++) effSNz[j] = 1. - effHNz[j];

  for (i = 0; i < 4; i++) {
    for (j = 0; j < NZSN; j++) {
      for (k = 0; k < NXSNall; k++) {
        sn[k][j][i] = effSNz[j] * sn[k][j][i] + effHNz[j] * hn[k][j][i];
      }
    }
  }

  /* Set up SNII yield tables */
  for (i = 0; i < NMSN - 2; i++) {
    sniilm[i] = log10(sw[0][i]);
    for (j = 0; j < NZSN; j++) {
      temp = tempz = 0.;
      for (k = 0; k < NXSNall; k++) {
        sn[k][j][i] /= sw[0][i];
        if (k > 0) temp += sn[k][j][i];
        if (k > 9) tempz += sn[k][j][i];
      }

      snii[2][j][i] = 1. - sn[0][j][i];     /* ejected mass */
      snii[1][j][i] = snii[2][j][i] - temp; /* unprocessed mass */
      if (snii[1][j][i] < 0.) {
        snii[2][j][i] = temp;
        snii[1][j][i] = 0.;
      }
      snii[3][j][i] = tempz;                                       /* Z */
      snii[4][j][i] = sn[1][j][i] + sn[2][j][i];                   /* H */
      snii[5][j][i] = sn[3][j][i] + sn[4][j][i];                   /* He */
      snii[6][j][i] = sn[5][j][i] + sn[6][j][i];                   /* Li */
      snii[7][j][i] = sn[7][j][i];                                 /* Be */
      snii[8][j][i] = sn[8][j][i] + sn[9][j][i];                   /* B */
      snii[9][j][i] = sn[10][j][i] + sn[11][j][i];                 /* C */
      snii[10][j][i] = sn[12][j][i] + sn[13][j][i];                /* N */
      snii[11][j][i] = sn[14][j][i] + sn[15][j][i] + sn[16][j][i]; /* O */
      snii[12][j][i] = sn[17][j][i];                               /* F */
      snii[13][j][i] = sn[18][j][i] + sn[19][j][i] + sn[20][j][i]; /* Ne */
      snii[14][j][i] = sn[21][j][i];                               /* Na */
      snii[15][j][i] = sn[22][j][i] + sn[23][j][i] + sn[24][j][i]; /* Mg */
      snii[16][j][i] = sn[25][j][i];                               /* Al */
      snii[17][j][i] = sn[26][j][i] + sn[27][j][i] + sn[28][j][i]; /* Si */
      snii[18][j][i] = sn[29][j][i];                               /* P */
      snii[19][j][i] =
          sn[30][j][i] + sn[31][j][i] + sn[32][j][i] + sn[33][j][i]; /* S */
      snii[20][j][i] = sn[34][j][i] + sn[35][j][i];                  /* Cl */
      snii[21][j][i] = sn[36][j][i] + sn[37][j][i] + sn[38][j][i];   /* Ar */
      snii[22][j][i] = sn[39][j][i] + sn[40][j][i] + sn[41][j][i];   /* K */
      snii[23][j][i] = sn[42][j][i] + sn[43][j][i] + sn[44][j][i] +
                       sn[45][j][i] + sn[46][j][i] + sn[47][j][i]; /* Ca */
      snii[24][j][i] = sn[48][j][i];                               /* Sc */
      snii[25][j][i] = sn[49][j][i] + sn[50][j][i] + sn[51][j][i] +
                       sn[52][j][i] + sn[53][j][i]; /* Ti */
      snii[26][j][i] = sn[54][j][i] + sn[55][j][i]; /* V */
      snii[27][j][i] =
          sn[56][j][i] + sn[57][j][i] + sn[58][j][i] + sn[59][j][i]; /* Cr */
      snii[28][j][i] = sn[60][j][i];                                 /* Mn */
      snii[29][j][i] =
          sn[61][j][i] + sn[62][j][i] + sn[63][j][i] + sn[64][j][i]; /* Fe */
      snii[30][j][i] = sn[65][j][i];                                 /* Co */
      snii[31][j][i] = sn[66][j][i] + sn[67][j][i] + sn[68][j][i] +
                       sn[69][j][i] + sn[70][j][i]; /* Ni */
      snii[32][j][i] = sn[71][j][i] + sn[72][j][i]; /* Cu */
      snii[33][j][i] = sn[73][j][i] + sn[74][j][i] + sn[75][j][i] +
                       sn[76][j][i] + sn[77][j][i]; /* Zn */
      snii[34][j][i] = sn[78][j][i] + sn[79][j][i]; /* Ga */
      snii[35][j][i] =
          sn[80][j][i] + sn[81][j][i] + sn[82][j][i] + sn[83][j][i]; /* Ge */
      snii[36][j][i] = 0.;
    }
  }

  for (i = 9; i < NMSN - 2; i++) {
    for (j = 0; j < NZSN; j++) {
      for (k = 29; k < 36; k++) snii[k][j][i] = 0.; /* Fe in AGB 09.10.12 */
    }
  }

  for (i = NMSN - 2; i < NMSN; i++) /* 1 < Msun */ {
    sniilm[i] = log10(sw[0][i]);
    for (j = 0; j < NZSN; j++) {
      snii[1][j][i] = 1. - sw[1][i] / sw[0][i];
      snii[2][j][i] = snii[1][j][i];
      for (k = 3; k < chem5_NXSN; k++) snii[k][j][i] = 0.;
    }
  }

  for (j = 0; j < NZSN; j++) {
    /* Energy, 10-40 Msun */
    for (i = 0; i < 9; i++) {
      snii[0][j][i] = effSNz[j] * 1.0 + effHNz[j] * sniie[i];
    }

    for (i = 9; i < NMSN; i++) {
      snii[0][j][i] = 0.;
    }
  }

  /* Multiply all metal yields by a constant factor if desired: the elements
   * from Li on (rows 6-35) and the total metal yield (row 3), which is the sum
   * of the elements from C on and sets the total metallicity */
  for (i = 0; i < NMSN - 2; i++) {
    for (j = 0; j < NZSN; j++) {
      snii[3][j][i] *= fb_props->metal_yield_multiplier;
      for (k = 6; k < 36; k++)
        snii[k][j][i] *= fb_props->metal_yield_multiplier;
    }
  }

  /* Carbon yields (row 9). The extra (or missing) carbon is taken from (or
   * returned to) the net H yield (row 4) and added to the total metal yield
   * (row 3), so the ejected and unprocessed masses are unchanged.
   * - AGB_carbon_reference_Z: the stars of at most 10 Msun use the carbon
   *   yields of the table at that metallicity at every metallicity. The
   *   low-metallicity AGB yields (Karakas 2010 type, strong third dredge-up)
   *   would otherwise make C/O fall with metallicity, unlike the observed rise
   *   (e.g. Nicholls et al. 2017); the yield sets agree best near Z = 0.008
   *   (Ventura et al. 2013) and disagree by ~3x at low Z.
   * - SNII_carbon_factor: multiplies the carbon yields of the massive stars
   *   (>= 13 Msun) at Z >= 0.02, falling log-linearly to 1 at Z = 0.008, for
   *   the metallicity-dependent carbon of massive-star winds missing from the
   *   non-rotating supernova yields (rotating models of Limongi & Chieffi
   *   2018 imply about x2 at solar metallicity). */
  if (fb_props->AGB_carbon_reference_Z > 0. ||
      fb_props->SNII_carbon_factor != 1.) {
    int j_ref = -1;
    for (j = 2; j < NZSN; j++)
      if (fabs(sniiz[j] - fb_props->AGB_carbon_reference_Z) < 1.e-3 * sniiz[j])
        j_ref = j;
    if (fb_props->AGB_carbon_reference_Z > 0. && j_ref < 0)
      error(
          "KIARAFeedback:AGB_carbon_reference_Z must be one of the chem5 "
          "table metallicities (0.001, 0.004, 0.008, 0.02, 0.05)");
    double carbon_ref[NMSN];
    for (i = 0; i < NMSN - 2; i++)
      carbon_ref[i] = j_ref >= 0 ? snii[9][j_ref][i] : 0.;
    for (j = 0; j < NZSN; j++) {
      double factor = 1.;
      if (sniiz[j] > 0.008) {
        const double x =
            fmin(log10(sniiz[j] / 0.008) / log10(0.02 / 0.008), 1.);
        factor = 1. + (fb_props->SNII_carbon_factor - 1.) * x;
      }
      for (i = 0; i < NMSN - 2; i++) {
        double carbon = snii[9][j][i];
        if (j_ref >= 0 && sw[0][i] <= 10.) carbon = carbon_ref[i];
        if (sw[0][i] >= 13.) carbon *= factor;
        const double d_carbon = carbon - snii[9][j][i];
        snii[9][j][i] = carbon;
        snii[3][j][i] += d_carbon;
        snii[4][j][i] -= d_carbon;
      }
    }
  }

  fb_props->tables.SNLZ[0] = -999.; /* z=0 */
  fb_props->tables.SNLZ[1] = -10.;  /* z=0 */
  for (j = 2; j < NZSN; j++) fb_props->tables.SNLZ[j] = log10(sniiz[j]);

  fb_props->tables.SNLZ1Y[0] = -999.; /* z=0 */
  for (j = 1; j < NZSN1Y; j++) fb_props->tables.SNLZ1Y[j] = log10(sniz[j]);

  /* SNIa yield (Kobayashi et al. 2020a, DDT) */
  sprintf(buf, "%s/SN1YIELD_Z.DAT", fb_props->tables_path);
  if ((fp = fopen(buf, "r")) == NULL) {
    fprintf(stderr, "Can not open File %s %s\n", buf, dummy);
    exit(-1);
  }

  dummy = fgets(buf, 1000, fp);   /* metallicity */
  for (k = 0; k < NXSNall; k++) { /* k=0: ejected mass */
    dummy = fgets(buf, 1000, fp);
    sscanf(buf, "%lf%lf%lf%lf%lf%lf%lf\n", &a1, &a2, &a3, &a4, &a5, &a6, &a7);
    sni[k][0] = a1;
    sni[k][1] = a2;
    sni[k][2] = a3;
    sni[k][3] = a4;
    sni[k][4] = a5;
    sni[k][5] = a6;
    sni[k][6] = a7;
  }
  fclose(fp);

  /* Set up SNIa+AGB yield tables */
  for (j = 0; j < NZSN1Y; j++) {
    temp = tempz = 0.;
    for (k = 0; k < NXSNall; k++) {
      if (k > 0) temp += sni[k][j];
      if (k > 9) tempz += sni[k][j];
    }

    fb_props->tables.SN1E[SN1E_idx(0, j)] = 1.3;   /* energy */
    fb_props->tables.SN1E[SN1E_idx(1, j)] = 0.;    /* unprocessed */
    fb_props->tables.SN1E[SN1E_idx(2, j)] = temp;  /* ejected */
    fb_props->tables.SN1E[SN1E_idx(3, j)] = tempz; /* Z */
    fb_props->tables.SN1E[SN1E_idx(4, j)] = sni[1][j] + sni[2][j];    /* H */
    fb_props->tables.SN1E[SN1E_idx(5, j)] = sni[3][j] + sni[4][j];    /* He */
    fb_props->tables.SN1E[SN1E_idx(6, j)] = sni[5][j] + sni[6][j];    /* Li */
    fb_props->tables.SN1E[SN1E_idx(7, j)] = sni[7][j];                /* Be */
    fb_props->tables.SN1E[SN1E_idx(8, j)] = sni[8][j] + sni[9][j];    /* B */
    fb_props->tables.SN1E[SN1E_idx(9, j)] = sni[10][j] + sni[11][j];  /* C */
    fb_props->tables.SN1E[SN1E_idx(10, j)] = sni[12][j] + sni[13][j]; /* N */
    fb_props->tables.SN1E[SN1E_idx(11, j)] =
        sni[14][j] + sni[15][j] + sni[16][j];            /* O */
    fb_props->tables.SN1E[SN1E_idx(12, j)] = sni[17][j]; /* F */
    fb_props->tables.SN1E[SN1E_idx(13, j)] =
        sni[18][j] + sni[19][j] + sni[20][j];            /* Ne */
    fb_props->tables.SN1E[SN1E_idx(14, j)] = sni[21][j]; /* Na */
    fb_props->tables.SN1E[SN1E_idx(15, j)] =
        sni[22][j] + sni[23][j] + sni[24][j];            /* Mg */
    fb_props->tables.SN1E[SN1E_idx(16, j)] = sni[25][j]; /* Al */
    fb_props->tables.SN1E[SN1E_idx(17, j)] =
        sni[26][j] + sni[27][j] + sni[28][j];            /* Si */
    fb_props->tables.SN1E[SN1E_idx(18, j)] = sni[29][j]; /* P */
    fb_props->tables.SN1E[SN1E_idx(19, j)] =
        sni[30][j] + sni[31][j] + sni[32][j] + sni[33][j];            /* S */
    fb_props->tables.SN1E[SN1E_idx(20, j)] = sni[34][j] + sni[35][j]; /* Cl */
    fb_props->tables.SN1E[SN1E_idx(21, j)] =
        sni[36][j] + sni[37][j] + sni[38][j]; /* Ar */
    fb_props->tables.SN1E[SN1E_idx(22, j)] =
        sni[39][j] + sni[40][j] + sni[41][j]; /* K */
    fb_props->tables.SN1E[SN1E_idx(23, j)] = sni[42][j] + sni[43][j] +
                                             sni[44][j] + sni[45][j] +
                                             sni[46][j] + sni[47][j]; /* Ca */
    fb_props->tables.SN1E[SN1E_idx(24, j)] = sni[48][j];              /* Sc */
    fb_props->tables.SN1E[SN1E_idx(25, j)] =
        sni[49][j] + sni[50][j] + sni[51][j] + sni[52][j] + sni[53][j]; /* Ti */
    fb_props->tables.SN1E[SN1E_idx(26, j)] = sni[54][j] + sni[55][j];   /* V */
    fb_props->tables.SN1E[SN1E_idx(27, j)] =
        sni[56][j] + sni[57][j] + sni[58][j] + sni[59][j]; /* Cr */
    fb_props->tables.SN1E[SN1E_idx(28, j)] = sni[60][j];   /* Mn */
    fb_props->tables.SN1E[SN1E_idx(29, j)] =
        sni[61][j] + sni[62][j] + sni[63][j] + sni[64][j]; /* Fe */
    fb_props->tables.SN1E[SN1E_idx(30, j)] = sni[65][j];   /* Co */
    fb_props->tables.SN1E[SN1E_idx(31, j)] =
        sni[66][j] + sni[67][j] + sni[68][j] + sni[69][j] + sni[70][j]; /* Ni */
    fb_props->tables.SN1E[SN1E_idx(32, j)] = sni[71][j] + sni[72][j];   /* Cu */
    fb_props->tables.SN1E[SN1E_idx(33, j)] =
        sni[73][j] + sni[74][j] + sni[75][j] + sni[76][j] + sni[77][j]; /* Zn */
    fb_props->tables.SN1E[SN1E_idx(34, j)] = sni[78][j] + sni[79][j];   /* Ga */
    fb_props->tables.SN1E[SN1E_idx(35, j)] =
        sni[80][j] + sni[81][j] + sni[82][j] + sni[83][j]; /* Ge */
    fb_props->tables.SN1E[SN1E_idx(36, j)] =
        fb_props->tables.SN1E[SN1E_idx(29, j)];
    for (k = 1; k < chem5_NXSN; k++) {
      fb_props->tables.SN1E[SN1E_idx(k, j)] *= fb_props->solar_mass_to_mass;
    }
  }

  /* lifetime (Kobayashi et al. 2000) */
  sprintf(buf, "%s/LIFETIME.DAT", fb_props->tables_path);
  if ((fp = fopen(buf, "r")) == NULL) {
    fprintf(stderr, "Can not open File %s\n", buf);
    exit(-1);
  }
  dummy = fgets(buf, 1000, fp);

  for (j = 0; j < NZLF; j++) {
    fb_props->tables.LFLZ[j] = log10(lfz[j]);
    dummy = fgets(buf, 1000, fp);
    dummy = fgets(buf, 1000, fp);
    dummy = fgets(buf, 1000, fp);
    for (i = 0; i < NMLF; i++) {
      dummy = fgets(buf, 1000, fp);
      sscanf(buf, "%lf%lf\n", &a1, &a2);
      fb_props->tables.LFLM[i] = log10(a1);              /* sm */
      fb_props->tables.LFLT[LFLT_idx(j, i)] = log10(a2); /* yr */
    }
  }
  fclose(fp);

  if (engine_rank == 0) {
    message("total: %.2f %.1f  %.2e %.2e", fb_props->M_l, fb_props->M_u,
            feedback_life_time(fb_props, fb_props->M_l, 0.02),
            feedback_life_time(fb_props, fb_props->M_u, 0.02));
    message("SN2:   %.2f %.1f  %.2e %.2e  x=%.2f", fb_props->M_l2,
            fb_props->M_u2, feedback_life_time(fb_props, fb_props->M_l2, 0.02),
            feedback_life_time(fb_props, fb_props->M_u2, 0.02), fb_props->ximf);
    if (fb_props->zmax3 >= 0.0f) {
      message(
          "Pop3:  %.2f %.1f  %.2e %.2e  x=%.2f  (stars with Z <= %g)",
          fb_props->M_l3, fb_props->M_u3,
          feedback_life_time(fb_props, fb_props->M_l3, 0.02),
          feedback_life_time(fb_props, fb_props->M_u3, 0.02), fb_props->ximf3,
          fb_props->zmax3);
    }
  }

  /* Set up IMF, normalized to 1 solar mass */
  if (fb_props->imf == 0) { /* Kroupa */
    if (fb_props->ximf == 1.) {
      norm = log10(fb_props->M_u / 0.5) * 0.5 +
             (pow(0.5, 0.7) - pow(0.08, 0.7)) / 0.7 +
             (pow(0.08, 1.7) - pow(fb_props->M_l, 1.7)) / 1.7 / 0.08;
    } else {
      norm = (pow(fb_props->M_u, 1. - fb_props->ximf) -
              pow(0.5, 1. - fb_props->ximf)) /
                 (1. - fb_props->ximf) * 0.5 +
             (pow(0.5, 0.7) - pow(0.08, 0.7)) / 0.7f +
             (pow(0.08, 1.7) - pow(fb_props->M_l, 1.7)) / 1.7 / 0.08;
    }

    norm = 1. / norm;
  } else { /* Chabrier, anything else */
    if (fb_props->ximf == 1.) {
      norm = 1. / log(fb_props->M_u / fb_props->M_l);
    } else {
      norm =
          (1. - fb_props->ximf) / (pow(fb_props->M_u, (1. - fb_props->ximf)) -
                                   pow(fb_props->M_l, (1. - fb_props->ximf)));
    }
  }

  if (fb_props->ximf3 == 1.) {
    norm3 = 1. / log(fb_props->M_u3 / fb_props->M_l3);
  } else {
    norm3 =
        (1. - fb_props->ximf3) / (powf(fb_props->M_u3, (1. - fb_props->ximf3)) -
                                  powf(fb_props->M_l3, (1. - fb_props->ximf3)));
  }

  /* Set up IMF integration */
  dlm = (log10(fb_props->M_u3) - log10(fb_props->M_l)) / NM;
  for (i = 0; i < NM; i++) {
    fb_props->tables.SNLM[i] = log10(fb_props->M_u3) - dlm * i;
    m[i] = pow(10., fb_props->tables.SNLM[i]);

    if (m[i] >= fb_props->M_l3) {
      imf[0][i] = pow(m[i], -fb_props->ximf3) * norm3;
    } else {
      imf[0][i] = 0.;
    }

    if (fb_props->imf == 1) { /* Chabrier */
      if (m[i] <= fb_props->M_u) {
        imf[1][i] = feedback_imf(fb_props, m[i]);
      } else {
        imf[1][i] = 0.;
      }
    } else { /* Kroupa/else */
      if (m[i] <= fb_props->M_u) {
        imf[1][i] = feedback_imf(fb_props, m[i]) * norm;
      } else {
        imf[1][i] = 0.;
      }
    }

    for (l = 2; l < NZSN; l++) {
      imf[l][i] = imf[1][i];
    }
  }

  /* Loop over all NM masses to set up IMF-integrated yield tables */
  for (i = 0; i < NM; i++) {
    for (l = 0; l < NZSN1R; l++) {
      SN1wd[l][i] = 0.;
      SN1ms[l][i] = 0.;
      SN1rg[l][i] = 0.;
      fb_props->tables.SN1R[SN1R_idx(l, i)] = 0.;
    }

    for (l = 0; l < NZSN; l++) {
      fb_props->tables.SN2R[SN2R_idx(l, i)] = 0.;
      fb_props->tables.SWR[SWR_idx(l, i)] = 0.;
      for (k = 0; k < chem5_NXSN; k++) {
        fb_props->tables.SN2E[SN2E_idx(k, l, i)] = 0.;
      }
    }
  }

  for (i = 1; i < NM; i++) {
    /* find indices for interp. from NMSN mass entries to NM mass entries */
    j1 = 0;
    j2 = 1;
    for (j = 1; j < NMSN; j++) {
      j1 = j - 1;
      j2 = j;
      if (sniilm[j] < fb_props->tables.SNLM[i]) break;
    }

    /* Evaluate the yield fractions within the tabulated masses (0.05-40
     * Msun): above the most massive tabulated star, keep its fractional
     * yields rather than extrapolating in log m, which drives the ejected
     * fraction to zero while the unprocessed fraction keeps growing. */
    const double lm_hi =
        fmin(fmax(fb_props->tables.SNLM[i], sniilm[NMSN - 1]), sniilm[0]);
    const double lm_lo =
        fmin(fmax(fb_props->tables.SNLM[i - 1], sniilm[NMSN - 1]), sniilm[0]);

    /* For this mass, loop over metallicity values */
    for (l = 0; l < NZSN; l++) {
      if (l == 0) {
        m_l = max(fb_props->M_l2, fb_props->M_l3);
      } else {
        m_l = fb_props->M_l2;
      }

      if (m[i] > m_l) {
        fb_props->tables.SWR[SWR_idx(l, i)] =
            fb_props->tables.SWR[SWR_idx(l, (i - 1))] +
            sqrt(imf[l][i] * imf[l][i - 1]) * dlm * log(10.);
      } else {
        fb_props->tables.SWR[SWR_idx(l, i)] =
            fb_props->tables.SWR[SWR_idx(l, (i - 1))];
      }

      if (l == 0) {
        m_l = fb_props->M_l3;
      } else {
        m_l = 0.;
      }

      /* This is where we integrate up the IMF */
      /* Unprocessed and total ejected mass. Stars above M_u2 collapse
       * directly to black holes and eject nothing, as for the metals below,
       * so that ejected = unprocessed + sum of the element yields. */
      if (m[i] > m_l && m[i] < fb_props->M_u2) {
        for (k = 1; k < 3; k++) {
          snii2_hi = LINEAR_INTERPOLATION(sniilm[j1], snii[k][l][j1],
                                          sniilm[j2], snii[k][l][j2], lm_hi);
          snii2_lo = LINEAR_INTERPOLATION(sniilm[j1], snii[k][l][j1],
                                          sniilm[j2], snii[k][l][j2], lm_lo);
          if (snii2_hi < 0.) snii2_hi = 0.;
          if (snii2_lo < 0.) snii2_lo = 0.;
          fb_props->tables.SN2E[SN2E_idx(k, l, i)] =
              fb_props->tables.SN2E[SN2E_idx(k, l, (i - 1))] +
              (snii2_hi + snii2_lo) / 2. *
                  sqrt(m[i] * m[i - 1] * imf[l][i] * imf[l][i - 1]) * dlm *
                  log(10.);
        }
      } else { /* low mass stars */
        for (k = 1; k < 3; k++) {
          fb_props->tables.SN2E[SN2E_idx(k, l, i)] =
              fb_props->tables.SN2E[SN2E_idx(k, l, (i - 1))];
        }
      }

      /* Metals from things that don't direct collapse to BH */
      if (m[i] > m_l && m[i] < fb_props->M_u2) {
        for (k = 3; k < chem5_NXSN; k++) {
          snii2_hi = LINEAR_INTERPOLATION(sniilm[j1], snii[k][l][j1],
                                          sniilm[j2], snii[k][l][j2], lm_hi);
          snii2_lo = LINEAR_INTERPOLATION(sniilm[j1], snii[k][l][j1],
                                          sniilm[j2], snii[k][l][j2], lm_lo);
          /* No clipping here: the AGB yields (<= 9 Msun) are net yields,
           * negative for species that are destroyed (e.g. H, and C and O
           * by hot-bottom burning). They are added to the unprocessed
           * ejecta, which carry the star's own composition. */
          fb_props->tables.SN2E[SN2E_idx(k, l, i)] =
              fb_props->tables.SN2E[SN2E_idx(k, l, (i - 1))] +
              (snii2_hi + snii2_lo) / 2. *
                  sqrt(m[i] * m[i - 1] * imf[l][i] * imf[l][i - 1]) * dlm *
                  log(10.);
        }
      } else {  // low-mass stars, no metals from Type II
        for (k = 3; k < chem5_NXSN; k++) {
          fb_props->tables.SN2E[SN2E_idx(k, l, i)] =
              fb_props->tables.SN2E[SN2E_idx(k, l, (i - 1))];
        }
      }

      if (l == 0) {
        m_l = max(fb_props->M_l2, fb_props->M_l3);
      } else {
        m_l = fb_props->M_l2;
      }

      /* IMF integration for total metal mass yield */
      if (m[i] > m_l && m[i] < fb_props->M_u2) {
        snii2_hi = LINEAR_INTERPOLATION(sniilm[j1], snii[0][l][j1], sniilm[j2],
                                        snii[0][l][j2], lm_hi);
        snii2_lo = LINEAR_INTERPOLATION(sniilm[j1], snii[0][l][j1], sniilm[j2],
                                        snii[0][l][j2], lm_lo);
        if (snii2_hi < 0.) snii2_hi = 0.;
        if (snii2_lo < 0.) snii2_lo = 0.;
        fb_props->tables.SN2R[SN2R_idx(l, i)] =
            fb_props->tables.SN2R[SN2R_idx(l, (i - 1))] +
            sqrt(imf[l][i] * imf[l][i - 1]) * dlm * log(10.);
        fb_props->tables.SN2E[SN2E_idx(0, l, i)] =
            fb_props->tables.SN2E[SN2E_idx(0, l, (i - 1))] +
            (snii2_hi + snii2_lo) / 2. * sqrt(imf[l][i] * imf[l][i - 1]) * dlm *
                log(10.);
      } else {
        fb_props->tables.SN2R[SN2R_idx(l, i)] =
            fb_props->tables.SN2R[SN2R_idx(l, (i - 1))];
        fb_props->tables.SN2E[SN2E_idx(0, l, i)] =
            fb_props->tables.SN2E[SN2E_idx(0, l, (i - 1))];
      }
    }
    for (l = 1; l < NZSN1R; l++) {
      if (m[i] > M_l1wd[l] && m[i] < M_u1wd[l]) {
        SN1wd[l][i] =
            SN1wd[l][i - 1] + sqrt(imf[l][i] * imf[l][i - 1]) * dlm * log(10.);
      } else {
        SN1wd[l][i] = SN1wd[l][i - 1];
      }

      if (m[i] > M_l1ms[l] && m[i] < M_u1ms[l]) {
        SN1ms[l][i] = SN1ms[l][i - 1] +
                      pow(sqrt(m[i] * m[i - 1]), -0.35) * dlm * log(10.);
      } else {
        SN1ms[l][i] = SN1ms[l][i - 1];
      }

      if (m[i] > M_l1rg[l] && m[i] < M_u1rg[l]) {
        SN1rg[l][i] = SN1rg[l][i - 1] +
                      pow(sqrt(m[i] * m[i - 1]), -0.35) * dlm * log(10.);
      } else {
        SN1rg[l][i] = SN1rg[l][i - 1];
      }
    }
  }
  temp_ms = SN1ms[2][NM - 1]; /* normalized at Z=0.004 */
  temp_rg = SN1rg[2][NM - 1]; /* normalized at Z=0.004 */

  /* Put everything the code units */
  for (i = 0; i < NM; i++) {
    for (l = 1; l < NZSN1R; l++) {
      SN1ms[l][i] *= fb_props->b_ms / temp_ms;
      SN1rg[l][i] *= fb_props->b_rg / temp_rg;
      fb_props->tables.SN1R[SN1R_idx(l, i)] =
          SN1wd[l][i] * (SN1ms[l][i] + SN1rg[l][i]);
      fb_props->tables.SN1R[SN1R_idx(l, i)] /= fb_props->solar_mass_to_mass;
    }

    for (l = 1; l < NZSN1Y; l++) {
      fb_props->tables.SN1E[SN1E_idx(0, l)] *=
          (1.e51 / fb_props->energy_to_cgs);
    }

    /* convert solar mass to code */
    fb_props->tables.SNLM[i] += log10(fb_props->solar_mass_to_mass);

    for (l = 0; l < NZSN; l++) {
      fb_props->tables.SN2R[SN2R_idx(l, i)] /= fb_props->solar_mass_to_mass;
      fb_props->tables.SWR[SWR_idx(l, i)] /= fb_props->solar_mass_to_mass;
      fb_props->tables.SN2E[SN2E_idx(0, l, i)] *=
          (1.e51 / fb_props->energy_to_cgs / fb_props->solar_mass_to_mass);
    }
  }

  if (engine_rank == 0) {
    message("Done Chem5 setup.");
  }
}

/**
 * @brief allocates space for the yield tables
 *
 * @param feedback_props the #feedback_props data struct to store the tables in
 */
INLINE static void feedback_allocate_feedback_tables(
    struct feedback_props *feedback_props) {

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.LFLT,
                     SWIFT_STRUCT_ALIGNMENT,
                     NZLF * NMLF * sizeof(double)) != 0) {
    error("Failed to allocate LFLT array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.LFLM,
                     SWIFT_STRUCT_ALIGNMENT, NMLF * sizeof(double)) != 0) {
    error("Failed to allocate LFLM array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.LFLZ,
                     SWIFT_STRUCT_ALIGNMENT, NZLF * sizeof(double)) != 0) {
    error("Failed to allocate LFLZ array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SWR,
                     SWIFT_STRUCT_ALIGNMENT, NZSN * NM * sizeof(double)) != 0) {
    error("Failed to allocate SWR array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SN2E,
                     SWIFT_STRUCT_ALIGNMENT,
                     chem5_NXSN * NZSN * NM * sizeof(double)) != 0) {
    error("Failed to allocate SN2E array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SN2R,
                     SWIFT_STRUCT_ALIGNMENT, NZSN * NM * sizeof(double)) != 0) {
    error("Failed to allocate SN2R array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SN1R,
                     SWIFT_STRUCT_ALIGNMENT,
                     NZSN1R * NM * sizeof(double)) != 0) {
    error("Failed to allocate SN1R array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SNLM,
                     SWIFT_STRUCT_ALIGNMENT, NM * sizeof(double)) != 0) {
    error("Failed to allocate SNLM array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SNLZ,
                     SWIFT_STRUCT_ALIGNMENT, NZSN * sizeof(double)) != 0) {
    error("Failed to allocate SNLZ array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SNLZ1R,
                     SWIFT_STRUCT_ALIGNMENT, NZSN1R * sizeof(double)) != 0) {
    error("Failed to allocate SNLZ1R array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SN1E,
                     SWIFT_STRUCT_ALIGNMENT,
                     chem5_NXSN * NZSN1Y * sizeof(double)) != 0) {
    error("Failed to allocate SN1E array");
  }

  if (swift_memalign("feedback-tables", (void **)&feedback_props->tables.SNLZ1Y,
                     SWIFT_STRUCT_ALIGNMENT, NZSN1Y * sizeof(double)) != 0) {
    error("Failed to allocate SNLZ1Y array");
  }
}

/**
 * @brief Initialize the global properties of the feedback scheme.
 *
 * @param fp The #feedback_props.
 * @param phys_const The physical constants in the internal unit system.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param hydro_props The already read-in properties of the hydro scheme.
 * @param cosmo The cosmological model.
 */
void feedback_props_init(struct feedback_props *fp,
                         const struct phys_const *phys_const,
                         const struct unit_system *us,
                         struct swift_params *params,
                         const struct hydro_props *hydro_props,
                         const struct cosmology *cosmo) {

  /* Common conversions ------------------------------------------------- */

  /* Calculate internal mass to solar mass conversion factor */
  const double Msun_cgs = phys_const->const_solar_mass *
                          units_cgs_conversion_factor(us, UNIT_CONV_MASS);
  const double unit_mass_cgs = units_cgs_conversion_factor(us, UNIT_CONV_MASS);
  fp->mass_to_solar_mass = unit_mass_cgs / Msun_cgs;
  fp->solar_mass_in_g = Msun_cgs;
  fp->solar_mass_to_mass = 1. / fp->mass_to_solar_mass;

  /* Calculate temperature to internal energy conversion factor (all internal
   * units) */
  const double k_B = phys_const->const_boltzmann_k;
  const double m_p = phys_const->const_proton_mass;
  const double mu = hydro_props->mu_ionised;
  fp->temp_to_u_factor = k_B / (mu * hydro_gamma_minus_one * m_p);
  fp->temp_to_u_factor_mu1 =
      k_B / (hydro_gamma_minus_one * m_p *
             units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE));

  /* Calculate conversion factor from rho to n_H
   * Note this assumes primoridal abundance */
  const double X_H = hydro_props->hydrogen_mass_fraction;
  fp->rho_to_n_cgs =
      (X_H / m_p) * units_cgs_conversion_factor(us, UNIT_CONV_NUMBER_DENSITY);

  fp->kms_to_internal = 1.e5 / units_cgs_conversion_factor(us, UNIT_CONV_SPEED);

  fp->kms_to_cms = 1.e5;

  fp->time_to_Myr = units_cgs_conversion_factor(us, UNIT_CONV_TIME) /
                    (1.e6 * 365.25 * 24. * 60. * 60.);

  /* Convert to Myr first, then multiply by a factor of 1e6 yr / 1 Myr */
  fp->time_to_yr = fp->time_to_Myr * 1.e6;

  fp->length_to_kpc =
      units_cgs_conversion_factor(us, UNIT_CONV_LENGTH) / 3.08567758e21f;

  fp->energy_to_cgs = units_cgs_conversion_factor(us, UNIT_CONV_ENERGY);

  fp->T_to_internal =
      1. / units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  /* Constant Chem5 parameters ---------------------------------------------- */

  /* Solar values */
  fp->H_mf = 7.35224e-1;
  fp->He_mf = 2.50274e-1;
  fp->Z_mf = 0.0144404378;
  fp->O_mf = 0.675327e-2 + 0.272594e-5 + 0.152311e-4;
  fp->Fe_mf = 0.733849e-4 + 0.119465e-2 + 0.280824e-4 + 0.380282e-5;

  /* supernova energy in foe (D. Rennehan: What does foe mean??) */
  fp->E_sw = 0.2 * (1.e51 / fp->energy_to_cgs);
  fp->E_sn1 = 1.3 * (1.e51 / fp->energy_to_cgs);

  fp->imf = parser_get_param_int(params, "KIARAFeedback:imf");

  /* Kroupa IMF || Chabrier IMF */
  if (fp->imf == 0 || fp->imf == 1) {
    fp->ximf = 1.3;
    fp->M_u = 120.;
    fp->M_l = 0.01;
  } else {
    fp->ximf = 1.35;
    fp->M_u = 120.;
    fp->M_l = 0.07;
  }

  /* PopIII stars: star particles with total metal mass fraction <=
   * popIII_max_metallicity (< 0 = off) get a Salpeter-like IMF of slope
   * popIII_imf_slope (x in phi(m) ~ m^-x, 1.35 = Salpeter) over
   * [popIII_mass_min, popIII_mass_max] Msun, with the Z = 0 SN/HN yields.
   * Stars above M_u2 collapse to black holes without ejecta, and there are
   * no pair-instability SNe. KIARAStarFormation also reads the threshold
   * (star formation of metal-free gas, popIII_H2_fraction). */
  fp->zmax3 = parser_get_opt_param_double(
      params, "KIARAFeedback:popIII_max_metallicity", -999.);
  if (fp->zmax3 < 0.) fp->zmax3 = -999.;
  fp->ximf3 = parser_get_opt_param_double(params, "KIARAFeedback:popIII_imf_slope",
                                          1.35);
  fp->M_u3 = parser_get_opt_param_double(
      params, "KIARAFeedback:popIII_mass_max_Msun", 120.); /* >= M_u */
  fp->M_l3 = parser_get_opt_param_double(
      params, "KIARAFeedback:popIII_mass_min_Msun", 20.); /* >= M_l */
  if (fp->M_u3 < fp->M_u)
    error("KIARAFeedback:popIII_mass_max_Msun (%g) must be >= the IMF upper "
          "mass %g",
          fp->M_u3, fp->M_u);
  if (fp->M_l3 < fp->M_l || fp->M_l3 >= fp->M_u3)
    error("KIARAFeedback:popIII_mass_min_Msun (%g) must be in [%g, %g)",
          fp->M_l3, fp->M_l, fp->M_u3);
  fp->M_u2 = 50.;
  fp->M_l2 = 8.;
  fp->b_rg = 0.02; /* binary parameter for SNIa */
  fp->b_ms = 0.04; /* binary parameter for SNIa */

  /* Chem5 indices to Swift */
#define KIARA_ELEMENT_CONV(e) \
  fp->element_index_conversions[chemistry_element_##e] = chem5_element_##e;
  KIARA_ELEMENTS(KIARA_ELEMENT_CONV)
#undef KIARA_ELEMENT_CONV

  /* Report the tracked and dust elements; their order (KIARA_ELEMENTS,
   * KIARA_DUST_ELEMENTS) is that of the particle arrays and snapshot
   * columns */
  if (engine_rank == 0) {
    char list[400] = "";
    int ordered = 1;
    for (int elem = 0; elem < chemistry_element_count; elem++) {
      sprintf(list + strlen(list), " %s",
              chemistry_get_element_name((enum chemistry_element)elem));
      if (elem > 0 && fp->element_index_conversions[elem] <
                          fp->element_index_conversions[elem - 1])
        ordered = 0;
    }
    message("Tracking %d elements:%s", chemistry_element_count, list);
    if (!ordered)
      warning(
          "The tracked elements (KIARA_ELEMENTS) are not in order of atomic "
          "number; the particle arrays and snapshot columns follow the list");
#if COOLING_GRACKLE_MODE >= 2
    list[0] = '\0';
    ordered = 1;
    for (int d = 0; d < dust_element_count; d++) {
      sprintf(list + strlen(list), " %s",
              chemistry_get_element_name(
                  (enum chemistry_element)chemistry_element_of_dust(d)));
      if (d > 0 && chemistry_element_of_dust(d) < chemistry_element_of_dust(d - 1))
        ordered = 0;
    }
    message("Dust in %d elements:%s", dust_element_count, list);
    if (!ordered)
      warning(
          "The dust elements (KIARA_DUST_ELEMENTS) are not in the order of "
          "KIARA_ELEMENTS; the dust arrays and snapshot columns follow the "
          "dust list");
#endif
  }

#if COOLING_GRACKLE_MODE >= 2
  /* Production tables: AGB for C/O>1, AGB for C/O<1, and SNII (ignore SNIa).
   * C/O>1 AGB stars form graphite only; otherwise all the dust elements
   * condense (O in oxides of Mg, Si, S, Ca and Fe) */

  /* Multiplier of the SNII condensation efficiencies (Poping+17; Simba's
   * dust model used 2) */
  const float dust_boost_factor = parser_get_opt_param_float(
      params, "KIARAFeedback:dust_boost_factor", 1.f);

  /* Condensation efficiencies of each channel and material (defaults: Simba,
   * Li+2019). The carbon efficiency of C-rich AGB stars applies to the excess
   * carbon C - 0.75 O; the others to each element's ejected mass. */
  const double SNII_carbon = parser_get_opt_param_double(
      params, "KIARAFeedback:dust_SNII_carbon_efficiency", 0.15);
  const double SNII_silicate = parser_get_opt_param_double(
      params, "KIARAFeedback:dust_SNII_silicate_efficiency", 0.15);
  const double AGB_carbon = parser_get_opt_param_double(
      params, "KIARAFeedback:dust_AGB_carbon_efficiency", 0.2);
  const double AGB_silicate = parser_get_opt_param_double(
      params, "KIARAFeedback:dust_AGB_silicate_efficiency", 0.2);
  if (SNII_carbon < 0. || SNII_silicate < 0. || AGB_carbon < 0. ||
      AGB_silicate < 0.)
    error("KIARAFeedback: dust condensation efficiencies must be >= 0");

  for (int d = 0; d < dust_element_count; d++) {
    fp->delta_AGBCOG1[d] = 0.0;
    fp->delta_AGBCOL1[d] = AGB_silicate;
    fp->delta_SNII[d] = SNII_silicate * dust_boost_factor;
  }
  fp->delta_AGBCOG1[dust_element_C] = AGB_carbon;
  fp->delta_AGBCOL1[dust_element_C] = 0.0;
  fp->delta_SNII[dust_element_C] = SNII_carbon * dust_boost_factor;
#endif

  /* chem5 operation modes ------------------------------------------------- */

  fp->with_HN_energy_from_chem5 =
      parser_get_param_int(params, "KIARAFeedback:use_HN_energy_from_chem5");

  fp->with_SNII_energy_from_chem5 =
      parser_get_param_int(params, "KIARAFeedback:use_SNII_energy_from_chem5");

  fp->with_SNIa_energy_from_chem5 =
      parser_get_param_int(params, "KIARAFeedback:use_SNIa_energy_from_chem5");

  fp->stellar_enrichment_frequency = parser_get_opt_param_float(
      params, "KIARAFeedback:stellar_enrichment_frequency", 0.f);

  /* Properties of the enrichment down-sampling ----------------------------- */

  fp->stellar_evolution_age_cut =
      parser_get_param_double(params,
                              "KIARAFeedback:stellar_evolution_age_cut_Gyr") *
      phys_const->const_year * 1e9;

  /* Stellar feedback cannot grow a particle bigger than this factor
   * times the particles' current mass */
  fp->max_mass_increase_factor = parser_get_opt_param_float(
      params, "KIARAFeedback:max_mass_increase_factor", 1.5f);

  /* Stellar feedback heating cannot increase a particle's internal
   * energy more than this factor */
  fp->max_energy_increase_factor = parser_get_opt_param_float(
      params, "KIARAFeedback:max_energy_increase_factor", 10.f);

  /* Momentum exchange lower limit from stellar feedback mass injection
  fp->min_energy_decrease_factor =
      parser_get_opt_param_float(params,
                                 "KIARAFeedback:min_energy_decrease_factor",
                                 0.5f);*/

  /* Option to use heat from SNIa to move gas off of the EoS */
  fp->SNIa_add_heat_to_ISM =
      parser_get_opt_param_int(params, "KIARAFeedback:SNIa_add_heat_to_ISM", 0);
  fp->SNIa_add_heat_to_ISM_tolerance = parser_get_opt_param_float(
      params, "KIARAFeedback:SNIa_add_heat_to_ISM_tolerance", 1.e-6f);

  fp->stellar_evolution_sampling_rate = parser_get_param_double(
      params, "KIARAFeedback:stellar_evolution_sampling_rate");

  if (fp->stellar_evolution_sampling_rate < 1 ||
      fp->stellar_evolution_sampling_rate >= (1 << (8 * sizeof(char) - 1)))
    error("Stellar evolution sampling rate too large. Must be >0 and <%d",
          (1 << (8 * sizeof(char) - 1)));

  fp->metal_yield_multiplier = parser_get_opt_param_float(
      params, "KIARAFeedback:metal_yield_multiplier", 1.f);

  /* Carbon yields of the chem5 tables (see
   * feedback_prepare_interpolation_tables) */
  fp->AGB_carbon_reference_Z = parser_get_opt_param_double(
      params, "KIARAFeedback:AGB_carbon_reference_Z", 0.);
  fp->SNII_carbon_factor = parser_get_opt_param_double(
      params, "KIARAFeedback:SNII_carbon_factor", 1.);
  if (fp->AGB_carbon_reference_Z < 0.)
    error("KIARAFeedback:AGB_carbon_reference_Z must be >= 0");
  if (!(fp->SNII_carbon_factor > 0.))
    error("KIARAFeedback:SNII_carbon_factor must be positive");

  /* Properties of Simba kinetic winds -------------------------------------- */

  fp->FIRE_velocity_normalization = parser_get_param_double(
      params, "KIARAFeedback:FIRE_velocity_normalization");
  fp->FIRE_velocity_slope =
      parser_get_param_double(params, "KIARAFeedback:FIRE_velocity_slope");
  fp->FIRE_velocity_Hz_exponent = parser_get_opt_param_float(
      params, "KIARAFeedback:FIRE_velocity_Hz_exponent", 1.f / 3.f);
  fp->FIRE_velocity_Hz_max_boost = parser_get_opt_param_float(
      params, "KIARAFeedback:FIRE_velocity_Hz_max_boost", 0.f);
  fp->FIRE_eta_normalization =
      parser_get_param_double(params, "KIARAFeedback:FIRE_eta_normalization");
  fp->FIRE_eta_break =
      parser_get_param_double(params, "KIARAFeedback:FIRE_eta_break_Msun");
  fp->FIRE_eta_break *= fp->solar_mass_to_mass;
  fp->FIRE_eta_lower_slope =
      parser_get_param_double(params, "KIARAFeedback:FIRE_eta_lower_slope");
  fp->FIRE_eta_upper_slope =
      parser_get_param_double(params, "KIARAFeedback:FIRE_eta_upper_slope");

  fp->wind_velocity_suppression_redshift = parser_get_opt_param_float(
      params, "KIARAFeedback:wind_velocity_suppression_redshift", 0.f);

  fp->wind_eta_suppression_redshift = parser_get_opt_param_float(
      params, "KIARAFeedback:wind_eta_suppression_redshift", 0.f);

  fp->SNII_energy_multiplier = parser_get_opt_param_float(
      params, "KIARAFeedback:SNII_energy_multiplier", 1.f);

  fp->with_wind_energy_from_chem5 = parser_get_opt_param_int(
      params, "KIARAFeedback:wind_energy_from_chem5", 0);

  fp->kick_radius_over_h = parser_get_opt_param_float(
      params, "KIARAFeedback:kick_radius_over_h", 0.5f);

  fp->max_frac_of_kernel_to_launch = parser_get_opt_param_float(
      params, "KIARAFeedback:max_frac_of_kernel_to_launch", 1.0f);

  fp->use_sfr_weighted_launch = parser_get_opt_param_int(
      params, "KIARAFeedback:use_sfr_weighted_launch", 1);

  fp->metal_dependent_vwind = parser_get_opt_param_int(
      params, "KIARAFeedback:metal_dependent_vwind", 0);

  /* Msun or a multiple of the gas particle mass ("<x> mgas") */
  fp->minimum_galaxy_stellar_mass = parser_get_param_mass(
      params, "KIARAFeedback:minimum_galaxy_stellar_mass_Msun",
      fp->solar_mass_to_mass);

  /* Floor for the wind speed only (the mass loading keeps the floor above);
   * same as minimum_galaxy_stellar_mass_Msun unless given */
  if (parser_does_param_exist(
          params, "KIARAFeedback:minimum_galaxy_stellar_mass_vwind_Msun")) {
    fp->minimum_galaxy_stellar_mass_vwind = parser_get_param_mass(
        params, "KIARAFeedback:minimum_galaxy_stellar_mass_vwind_Msun",
        fp->solar_mass_to_mass);
    if (fp->minimum_galaxy_stellar_mass_vwind == 0.f)
      error(
          "KIARAFeedback:minimum_galaxy_stellar_mass_vwind_Msun must be > 0 "
          "(stars outside galaxies would get no wind speed).");
  } else {
    fp->minimum_galaxy_stellar_mass_vwind = fp->minimum_galaxy_stellar_mass;
  }

  fp->kick_direction_flag = parser_get_opt_param_double(
      params, "KIARAFeedback:kick_direction_flag", 1);

  fp->kick_velocity_scatter =
      parser_get_param_double(params, "KIARAFeedback:kick_velocity_scatter");

  fp->vwind_sigma_sfr_slope = parser_get_opt_param_float(
      params, "KIARAFeedback:vwind_sigma_sfr_slope", 0.f);
  fp->vwind_sigma_sfr_pivot = parser_get_opt_param_float(
      params, "KIARAFeedback:vwind_sigma_sfr_pivot_Msun_yr_kpc2", 0.1f);
  fp->vwind_sigma_sfr_min_factor = parser_get_opt_param_float(
      params, "KIARAFeedback:vwind_sigma_sfr_min_factor", 0.5f);
  fp->vwind_sigma_sfr_max_factor = parser_get_opt_param_float(
      params, "KIARAFeedback:vwind_sigma_sfr_max_factor", 2.f);
  fp->vwind_sigma_sfr_min_radius_kpc = parser_get_opt_param_float(
      params, "KIARAFeedback:vwind_sigma_sfr_min_radius_kpc", 0.25f);
  fp->vwind_sigma_sfr_eta_slope = parser_get_opt_param_float(
      params, "KIARAFeedback:vwind_sigma_sfr_eta_slope", 0.f);
  if (fp->vwind_sigma_sfr_eta_slope != 0.f && fp->vwind_sigma_sfr_slope == 0.f)
    error(
        "KIARAFeedback:vwind_sigma_sfr_eta_slope needs a non-zero "
        "vwind_sigma_sfr_slope");
  if (fp->vwind_sigma_sfr_slope != 0.f &&
      (fp->vwind_sigma_sfr_pivot <= 0.f ||
       fp->vwind_sigma_sfr_min_factor <= 0.f ||
       fp->vwind_sigma_sfr_max_factor < fp->vwind_sigma_sfr_min_factor ||
       fp->vwind_sigma_sfr_min_radius_kpc <= 0.f))
    error("Invalid KIARAFeedback:vwind_sigma_sfr_* parameters");

  fp->wind_decouple_time_factor = parser_get_param_double(
      params, "KIARAFeedback:wind_decouple_time_factor");
  fp->recouple_ism_density_nH_cgs = parser_get_opt_param_double(
      params, "KIARAFeedback:recouple_ism_density_nH_cgs", 0.075);
  fp->recouple_density_factor = parser_get_opt_param_double(
      params, "KIARAFeedback:recouple_density_factor", 0.01);
  fp->recouple_escape_kernels = parser_get_opt_param_double(
      params, "KIARAFeedback:recouple_escape_kernels", 0.);
  if (fp->recouple_escape_kernels < 0.f)
    error("KIARAFeedback:recouple_escape_kernels must be >= 0 (0 = off)");
  fp->recouple_escape_nH_cgs = parser_get_opt_param_double(
      params, "KIARAFeedback:recouple_escape_nH_cgs",
      fp->recouple_ism_density_nH_cgs);
  if (fp->recouple_escape_nH_cgs < 0.f)
    error("KIARAFeedback:recouple_escape_nH_cgs must be >= 0 (0 = anywhere)");
  fp->recouple_escape_length = parser_get_opt_param_int(
      params, "KIARAFeedback:recouple_escape_length", 0);
  if (fp->recouple_escape_length != 0 && fp->recouple_escape_length != 1)
    error(
        "KIARAFeedback:recouple_escape_length must be 0 (launch kernel) or 1 "
        "(initial stream radius)");

  /* Jets recouple only outside the ISM or once they are no longer highly
   * supersonic, so they never recouple at full speed inside dense gas */
  fp->jet_recouple_nH_cgs = parser_get_opt_param_double(
      params, "KIARAFeedback:jet_recouple_nH_cgs", 0.13);
  fp->jet_recouple_mach = parser_get_opt_param_double(
      params, "KIARAFeedback:jet_recouple_mach", 10.);
  fp->bh_recouple_log = parser_get_opt_param_int(
      params, "KIARAFeedback:bh_recouple_log", 0);
  if (engine_rank == 0 && fp->bh_recouple_log)
    message("Logging BH_RECOUPLE lines for BH-launched (jet/wind) particles");
  fp->wind_recouple_log_fraction = parser_get_opt_param_float(
      params, "KIARAFeedback:wind_recouple_log_fraction", 0.f);
  if (engine_rank == 0 && fp->wind_recouple_log_fraction > 0.f)
    message("Logging WIND_RECOUPLE lines for a fraction %g of the winds",
            fp->wind_recouple_log_fraction);
  if (engine_rank == 0)
    message("Jets recouple below nH=%g cm^-3 or below Mach %g",
            fp->jet_recouple_nH_cgs, fp->jet_recouple_mach);

  fp->cold_wind_internal_energy = parser_get_opt_param_double(
      params, "KIARAFeedback:cold_wind_temperature_K", 1.e4);
  if (fp->cold_wind_internal_energy < 0.) {
    error(
        "KIARAFeedback:cold_wind_temperature_K must be >= 0 (0 = winds keep "
        "their own temperature).");
  }
  fp->hot_wind_internal_energy = parser_get_opt_param_double(
      params, "KIARAFeedback:hot_wind_temperature_K", 1.e4);
  if (fp->hot_wind_internal_energy <= 0.) {
    error("KIARAFeedback:hot_wind_temperature_K must be strictly positive.");
  }
  /* Check if we are using Firehose model, if so turn off hot winds */
  int firehose_on = parser_get_opt_param_int(
      params, "KIARAChemistry:use_firehose_wind_model", 0);
  if (firehose_on) {
    if (engine_rank == 0) {
      message(
          "NOTE: Firehose model is on. Setting hot_wind_temperature_K to "
          "cold_wind_temperature_K");
    }

    fp->use_firehose_model = 1;
    fp->hot_wind_internal_energy = fp->cold_wind_internal_energy;
  } else {
    fp->use_firehose_model = 0;
  }

  /* Early stellar feedback model of Keller et al 2022. */
  fp->early_stellar_feedback_alpha = parser_get_opt_param_float(
      params, "KIARAFeedback:early_stellar_feedback_alpha", 0.);
  /* Cloud-scale SF efficiency for early stellar feedback; default from Leroy+25
   */
  const float epssf = parser_get_opt_param_float(
      params, "KIARAFeedback:early_stellar_feedback_epssf", 0.35);
  fp->early_stellar_feedback_epsterm = (1. - epssf) / epssf;
  /* Early stellar feedback timescale in Myr; store inverse for efficiency */
  fp->early_stellar_feedback_tfb = parser_get_opt_param_float(
      params, "KIARAFeedback:early_stellar_feedback_tfb", 3.31);
  fp->early_stellar_feedback_tfb /= fp->time_to_Myr;
  fp->early_stellar_feedback_tfb_inv = 1.f / fp->early_stellar_feedback_tfb;

#if COOLING_GRACKLE_MODE >= 2
  fp->max_dust_fraction = parser_get_opt_param_double(
      params, "KIARAFeedback:max_dust_fraction", 0.9);
#if KIARA_DUST_N_BINS > 0
  /* Size spectra of the stellar dust on the grain-size grid of the cooling */
  {
    double radius[KIARA_DUST_N_BINS];
    kiara_dust_read_grid(params, radius);
    kiara_dust_read_source(params, /*agb=*/0, radius, fp->dust_source_shape[0]);
    kiara_dust_read_source(params, /*agb=*/1, radius, fp->dust_source_shape[1]);
  }
  fp->dust_aromatic_tracking =
      parser_get_opt_param_double(
          params, "KIARACooling:dust_aromatisation_time_Myr", 0.) > 0.;
#endif
#endif

  /* Convert Kelvin to internal energy and internal units. Cold winds are
   * converted at launch with the particle's own mu (temp_to_u_factor_mu1
   * already includes the temperature unit), so keep their temperature in K;
   * cold_wind_internal_energy (fully ionised mu) is only informative. */
  fp->cold_wind_temperature = fp->cold_wind_internal_energy;
  fp->cold_wind_internal_energy *=
      fp->temp_to_u_factor /
      units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);
  fp->hot_wind_internal_energy *=
      fp->temp_to_u_factor /
      units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  /* Read yield table filepath  */
  parser_get_param_string(params, "KIARAFeedback:tables_path", fp->tables_path);

  /* Allocate the memory for all of the feedback tables --------------------- */
  feedback_allocate_feedback_tables(fp);

  /* Initialise the yield/mass tables --------------------------------------- */
  feedback_prepare_interpolation_tables(fp);

  /* Output some information to the people ---------------------------------- */

  if (engine_rank == 0) {
    message("Feedback model is KIARA");
    message("Feedback FIRE velocity normalization: %g",
            fp->FIRE_velocity_normalization);
    message("Feedback FIRE velocity slope: %g", fp->FIRE_velocity_slope);
    message(
        "Feedback wind circular velocity scales as (H/H0)^%g, extra factor "
        "(H/H0)^(%g - 1/3) capped at %g (0 = no cap)",
        fp->FIRE_velocity_Hz_exponent, fp->FIRE_velocity_Hz_exponent,
        fp->FIRE_velocity_Hz_max_boost);
    message("Feedback velocity scatter: %g", fp->kick_velocity_scatter);
    if (fp->vwind_sigma_sfr_slope != 0.f) {
      message(
          "Feedback wind speed scales as (Sigma_SFR / %g Msun/yr/kpc^2)^%g, "
          "within [%g, %g], with R_SF >= %g kpc",
          fp->vwind_sigma_sfr_pivot, fp->vwind_sigma_sfr_slope,
          fp->vwind_sigma_sfr_min_factor, fp->vwind_sigma_sfr_max_factor,
          fp->vwind_sigma_sfr_min_radius_kpc);
      if (fp->vwind_sigma_sfr_eta_slope != 0.f)
        message("Feedback mass loading scales as that factor^-%g",
                fp->vwind_sigma_sfr_eta_slope);
    }
    message("Feedback FIRE eta normalization: %g", fp->FIRE_eta_normalization);
    message("Feedback FIRE eta break: %g", fp->FIRE_eta_break);
    message("Feedback FIRE eta upper slope: %g", fp->FIRE_eta_upper_slope);
    message("Feedback FIRE eta lower slope: %g", fp->FIRE_eta_lower_slope);

    if (fabs(fp->wind_velocity_suppression_redshift) != 0.f) {
      message(
          "Feedback wind speed early suppression enabled "
          "above redshift: %g",
          fp->wind_velocity_suppression_redshift);
    }

    if (fabs(fp->wind_eta_suppression_redshift) != 0.f) {
      message(
          "Feedback mass loading early suppression enabled "
          "above redshift: %g",
          fp->wind_eta_suppression_redshift);
    }

    message("Feedback use Chem5 SNII energy: %d",
            fp->with_SNII_energy_from_chem5);
    message("Feedback use Chem5 SNIa energy: %d",
            fp->with_SNIa_energy_from_chem5);
    message("Feedback wind energy budget: %s",
            fp->with_wind_energy_from_chem5
                ? "chem5 SNII+SNIa energy (no metallicity energy boost)"
                : "1e51 erg per SN x metallicity energy boost");
  }
}

/**
 * @brief Zero pointers in feedback_table structs
 *
 * @param table feedback_tables struct in which pointers to tables
 * set to NULL
 */
void feedback_zero_table_pointers(struct feedback_tables *table) {

  table->LFLT = NULL;
  table->LFLM = NULL;
  table->LFLZ = NULL;
  table->SWR = NULL;
  table->SN2E = NULL;
  table->SN2R = NULL;
  table->SN1R = NULL;
  table->SNLM = NULL;
  table->SNLZ = NULL;
  table->SNLZ1R = NULL;
  table->SN1E = NULL;
  table->SNLZ1Y = NULL;
}

/**
 * @brief Restore feedback tables (if applicable) after
 * restart
 *
 * @param fp the #feedback_props structure
 */
void feedback_restore_tables(struct feedback_props *fp) {

  /* Allocate the memory for all of the feedback tables --------------------- */
  feedback_allocate_feedback_tables(fp);

  /* Initialise the yield/mass tables --------------------------------------- */
  feedback_prepare_interpolation_tables(fp);
}

/**
 * @brief Clean-up the memory allocated for the feedback routines
 *
 * We simply free all the arrays.
 *
 * @param fp the feedback data structure.
 */
void feedback_clean(struct feedback_props *fp) {}

/**
 * @brief Write a feedback struct to the given FILE as a stream of bytes.
 *
 * @param feedback the struct
 * @param stream the file stream
 */
/**
 * @brief Convert the mass parameters given as multiples of the gas particle
 * mass ("<x> mgas") to internal units, once the initial conditions are read.
 *
 * @param fp The #feedback_props.
 * @param m_gas The mean initial gas particle mass (internal units).
 */
void feedback_props_resolve_gas_mass(struct feedback_props *fp,
                                     const double m_gas) {
  parser_mass_resolve(&fp->minimum_galaxy_stellar_mass, m_gas,
                      "KIARAFeedback:minimum_galaxy_stellar_mass_Msun");
  parser_mass_resolve(&fp->minimum_galaxy_stellar_mass_vwind, m_gas,
                      "KIARAFeedback:minimum_galaxy_stellar_mass_vwind_Msun");
  if (engine_rank == 0)
    message(
        "Feedback M* floor: %g Msun for the mass loading, %g Msun for the "
        "wind speed",
        fp->minimum_galaxy_stellar_mass * fp->mass_to_solar_mass,
        fp->minimum_galaxy_stellar_mass_vwind * fp->mass_to_solar_mass);
}

void feedback_struct_dump(const struct feedback_props *feedback, FILE *stream) {
  /* To make sure everything is restored correctly, we zero all the pointers to
     tables. If they are not restored correctly, we would crash after restart on
     the first call to the feedback routines. Helps debugging. */
  struct feedback_props feedback_copy = *feedback;

  feedback_zero_table_pointers(&feedback_copy.tables);

  restart_write_blocks((void *)&feedback_copy, sizeof(struct feedback_props), 1,
                       stream, "feedback", "feedback function");
}

/**
 * @brief Restore a hydro_props struct from the given FILE as a stream of
 * bytes.
 *
 * Read the structure from the stream and restore the feedback tables by
 * re-reading them.
 *
 * @param feedback the struct
 * @param stream the file stream
 */
void feedback_struct_restore(struct feedback_props *feedback, FILE *stream) {
  restart_read_blocks((void *)feedback, sizeof(struct feedback_props), 1,
                      stream, NULL, "feedback function");

  if (strlen(feedback->tables_path) != 0) feedback_restore_tables(feedback);
}
