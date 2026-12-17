/***********************************************************************
/
/ Chemistry data structure
/
/
/ Copyright (c) 2013, Enzo/Grackle Development Team.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this 
/ software.
************************************************************************/
#include "grackle_types.h"

#ifndef __CHEMISTRY_DATA_H__
#define __CHEMISTRY_DATA_H__

/**********************************
 *** Grackle runtime parameters ***
 **********************************/
typedef struct
{

  /* grackle on/off flag
     0) off, 1) on */
  int use_grackle;

  /* include cooling in chemistry solver
     0) no, 1) yes */
  int with_radiative_cooling;

  /* chemistry network
     0) tabulated cooling (no chemistry)
     1) HI, HII, HeI, HeII, HeIII, e
     2) + H2, H2I+, H-
     3) + D, D+, HD */
  int primordial_chemistry;

  /* dust chemistry and cooling
     0) no dust chemistry or cooling
     1) basic dust treatment
        - photo-electric heating
        - recombination cooling
        - with primordial_chemistry > 1:
          - H2 formation on dust grains
          - gas/grain heat transfer */
  int dust_chemistry;

  /* metal cooling on/off
     0) off, 1) on */
  int metal_cooling;

  /* multiplier on the Cloudy metal cooling/heating term (1 = standard; 0 removes
     metal-line cooling while keeping the tables loaded, e.g. for the dust model) */
  double metal_cooling_factor;

  /* add heating from UV background model
     0) off, 1) on */
  int UVbackground;

  /* data file containing cooling and UV background tables */
  const char *grackle_data_file;

  /* Use a CMB temperature floor
     0) no, 1) yes */
  int cmb_temperature_floor;

  /* adiabatic index */
  double Gamma;

  /* Equilibrium solver for H2 formation in the three-body reaction
      0) off, 1) on */
  int H2_threebody_equilibrium;

  /* H2 formation on dust grains and dust cooling
     0) off, 1) on */
  int h2_on_dust;

  /* Flag to supply a dust density field */
  int use_dust_density_field;

  /* Flag for enabling recombination cooling on grains */
  int dust_recombination_cooling;

  /* photo-electric heating from irradiated dust */
  int photoelectric_heating;
  double photoelectric_heating_rate;

  /* Flag to supply a field for the interstellar radiation field */
  int use_isrf_field;

  // local FUV interstellar radiation field in Habing units
  double interstellar_radiation_field;

  /* Flag to allow the subcycle timestep damping*/
  int use_subcycle_timestep_damping;

  /* Flag to exponentially dampen the chemistry and cooling terms that
      constrain the subcycle timestep. Specifically, these are the rate of
      change of the HI density, electron density, and internal energy (i.e.,
      the cooling rate). This prevents the solver from getting stuck in
      situations where the subcycle timestep becomes very short,
      preventing it from integrating for the full global timestep.

         exp((100 - iter)/<my_chemistry.subcycle_timestep_damping_interval>)

      such that after every <my_chemistry.subcycle_timestep_damping_interval>
      number of iterations exceeding 100 the timestep is inflated by an e-folding
      */
   int subcycle_timestep_damping_interval;

  /* flags to signal that arrays of volumetric or
     specific heating rates are being provided */

  int use_volumetric_heating_rate;
  int use_specific_heating_rate;

  /* flag to use a field specifying a temperature floor */

  int use_temperature_floor;

  /* use to specify scalar temperature floor */

  double temperature_floor_scalar;

  /* additional chemistry solver parameters */
  int three_body_rate;
  int cie_cooling;
  int h2_optical_depth_approximation;
  int ih2co; // flag for H2 cooling (0-off/1-on)
  int ipiht; // flag for photoionization cooling
  double HydrogenFractionByMass;
  double DeuteriumToHydrogenRatio;
  double SolarMetalFractionByMass;
  double local_dust_to_gas_ratio;
  int NumberOfTemperatureBins;
  int CaseBRecombination;
  double TemperatureStart;
  double TemperatureEnd;
  int NumberOfDustTemperatureBins;
  double DustTemperatureStart;
  double DustTemperatureEnd;

  /* additional radiation background parameters */
  int Compton_xray_heating;
  int LWbackground_sawtooth_suppression;
  double LWbackground_intensity;   // [in units of 10^21 erg/s/cm^2/Hz/sr]
  double UVbackground_redshift_on;
  double UVbackground_redshift_off;
  double UVbackground_redshift_fullon;
  double UVbackground_redshift_drop;
  double HeII_reionization_redshift;
  double HeII_reionization_width;

  /* Factor to account for extra electrons from metals.
     Only for old-style Cloudy tables.
     f = SUM { A_i * i }, for i = 3 to N.
     N = Atomic number of heaviest element in cooling model.
     For solar abundance patters and N = 30 (Zn), f = 9.153959e-3. */
  double cloudy_electron_fraction_factor;

  /* flags and parameters to signal that RT
     is being used, and appropriate parameters
     for setting RT solvers */
  int use_radiative_transfer;
  int radiative_transfer_coupled_rate_solver;
  int radiative_transfer_intermediate_step;
  int radiative_transfer_hydrogen_only;

  /* flag for approximiate self-shielding as well
     as spectrum averaged photo heating and
     photo ionization shielding factors */
  int self_shielding_method;

  /* flag for Wolcott-Green+ 2011 H2 self-shielding. Can be set to either 0,1,2 or 3.
     These determine the length scale used in the calculation of the H2 column density.
     Please refer to the grackle documentation for specifics. */
  int H2_self_shielding;

  /* flag for custom H2-shielding factor. The factor is provided as an additional field 
     by the user and is multiplied to the rate for radiative H2 dissocitation */
  int H2_custom_shielding;

  /* flag to select which formula for calculating k11 you want to use. 
     Setting to 1 will use Savin 2004, 2 will use Abel et al. 1996  */
  int h2_charge_exchange_rate;

  /* flag to select which formula for calculating h2dust you want to use. 
     Setting to 1 will use Omukai 2000, 2 will use Hollenbach & McKee (1979) */ 
  int h2_dust_rate;

  /* flag to select which formula for calculating low density H2 cooling rate 
     due to H collisions. Setting to 1 will use Lique 2015, 2 will use Glover and Abel 2008 */
  int h2_h_cooling_rate;
  
  /* flags specific to calc_rates_g (1 is on, 0 is off) -- will be set to default values 
     if unspecified  */
  int collisional_excitation_rates; //Collisional excitation
  int collisional_ionisation_rates; //Collisional ionisation
  int recombination_cooling_rates; //Recombination cooling
  int bremsstrahlung_cooling_rates; //Bremsstrahlung cooling

  /* flag and parameters for Li+ 2019 dust growth and destruction */
  int use_dust_evol; // Activates the model
  double dust_destruction_eff;
  int dust_shock_destruction_model; // size bins: 0 = every grain loses the same mass fraction, 1 = Hirashita & Aoyama (2019) eps(a)
  double dust_aromatisation_time_Myr; // size bins: UV aromatisation time of carbon dust at G0 = 1 (Myr); 0 = not tracked
  double dust_aromatic_balance_G0; // size bins: G* of the ISM reversion of aromatic carbon (rate G*/tau); f -> G0/(G0+G*); 0 = none
  double dust_aromatic_Z_threshold; // size bins: Z_c (solar units) of the aromatic suppression S = 1/(1+(Z_c/Z)^4); 0 = none
  double dust_destruction_eff_carbon; // size bins: SN shock destruction efficiency of the carbon dust; 0 = dust_destruction_eff
  double dust_carbon_growth_Z_threshold; // size bins: Z_c (solar units) of the carbon growth suppression 1/(1+(Z_c/Z)^4); 0 = none
  double dust_carbon_growth_Z_width; // size bins: dZ (solar units) of a logistic carbon growth suppression 1/(1+exp((Z_c-Z)/dZ)) in place of 1/(1+(Z_c/Z)^4); 0 = power law
  double dust_carbon_growth_boost; // size bins: factor on the carbon accretion growth rate; 0 (unset) = 1
  double dust_carbon_growth_tau_threshold; // size bins: tau_c of the carbon growth suppression 1/(1+(tau_c/tau_d)^2), tau_d the LW dust optical depth of the H2 shielding; 0 = none
  double sne_coeff;
  double sne_shockspeed;
  double dust_grainsize;
  double dust_growth_densref;
  double dust_growth_tauref;
  int dust_oxygen_stoichiometric_cap; // limit dust O to oxides of the refractory dust elements
  int H2_isrf_dissociation; // H2 photodissociation by the ISRF (isrf_habing), self- and dust-shielded
  double H2_isrf_dissociation_rate; // unshielded rate per Habing unit of G0 (s^-1)
  double H2_dust_shielding_cross_section; // LW dust absorption cross-section per H at local_dust_to_gas_ratio (cm^2)
  int H2_sternberg_limit; // limit the ISM molecular fraction to the Sternberg+14 shielded interior of its column
  double SolarAbundances[NUM_METAL_SPECIES_GRACKLE];
  
  /* crackle: maximum factor by which a quantity can chenge in a given step */
  double accuracy;

  /* maximum number of subcycle iterations for solve_chemistry */
  int max_iterations;

  /* flag to exit if max iterations exceeded */
  int exit_after_iterations_exceeded;

  /* number of OpenMP threads, if supported */
  int omp_nthreads;

} chemistry_data;

/*****************************
 *** Cooling table storage ***
 *****************************/

// this is an implementation detail that may change in the future. Always rely
// upon the grid_rank value stored in cloudy_data
#define GRACKLE_CLOUDY_TABLE_MAX_DIMENSION 5

typedef struct
{

  // Rank of dataset.
  long long grid_rank;

  // Dimension of dataset.
  long long grid_dimension[GRACKLE_CLOUDY_TABLE_MAX_DIMENSION];

  // Dataset parameter values.
  double *grid_parameters[GRACKLE_CLOUDY_TABLE_MAX_DIMENSION];

  // Heating values
  double *heating_data;

  // Cooling values
  double *cooling_data;

  // Mean Molecular Weight values
  double *mmw_data;

  // Length of 1D flattened data
  long long data_size;

} cloudy_data;

/**********************************
 *** UVbackground table storage ***
 **********************************/

typedef struct
{

    long long Nz;

    double zmin, zmax;    
    double *z;

    /* Radiative rates for 6-species. */
    double *k24;
    double *k25;
    double *k26;
    /* Radiative rates for 9-species. */
    double *k27;
    double *k28;
    double *k29;
    double *k30;
    double *k31;

    double *piHI;
    double *piHeI;
    double *piHeII;

    // spectrum averaged absorption cross sections
    double *crsHI;
    double *crsHeI;
    double *crsHeII;

} UVBtable;

/******************************************
 *** Chemistry and cooling data storage ***
 ******************************************/
typedef struct
{

  /**********************************
   * primordial chemistry rate data *
   **********************************/

  /* 6 species rates */
  double *k1;
  double *k2;
  double *k3;
  double *k4;
  double *k5;
  double *k6;

  /* 9 species rates (including H2) */
  double *k7;
  double *k8;
  double *k9;
  double *k10;
  double *k11;
  double *k12;
  double *k13;
  double *k14;
  double *k15;
  double *k16;
  double *k17;
  double *k18;
  double *k19;
  double *k20;  /* currently not used */
  double *k21;  /* currently not used */
  double *k22;  /* 3-body H2 formation */
  double *k23;  /* H2-H2 dissociation */
  double *k13dd;  /* density dependent version of k13 (collisional H2
                    dissociation); actually 7 functions instead of 1. */

  /* Radiative rates for 6-species (for external field). */
  double k24;
  double k25;
  double k26;

  /* Radiative rates for 9-species (for external field). */
  double k27;
  double k28;
  double k29;
  double k30;
  double k31;

  /* 12 species rates (with Deuterium). */
  double *k50;
  double *k51;
  double *k52;
  double *k53;
  double *k54;
  double *k55;
  double *k56;

  /* New H-ionizing reactions, used for 6, 9 & 12 species chemistry */
  double *k57;
  double *k58;

  /* H2 formation on dust grains */
  double *h2dust;

  /* Chemical heating from H2 formation. */
  /* numerator and denominator of Eq 23 of Omukai ea. 2000. */
  double *n_cr_n;
  double *n_cr_d1;
  double *n_cr_d2;

  /********************************
   * primordial cooling rate data *
   ********************************/

  /* 6 species rates */
  double *ceHI;                   // collisional excitation rates
  double *ceHeI;
  double *ceHeII;
  double *ciHI;                   // collisional ionization
  double *ciHeI;
  double *ciHeIS;
  double *ciHeII;
  double *reHII;                  // recombination
  double *reHeII1;
  double *reHeII2;
  double *reHeIII;
  double *brem;                   // free-free (Bremsstrahlung)
  double comp;                    // Compton cooling
  double comp_xray;               // X-ray compton heating coefficient
  double temp_xray;               // X-ray compton heating temperature (K)

  /* radiative rates (external field). */
  double piHI;                    // photo-ionization cooling
  double piHeI;                   //    (no temperature dependance)
  double piHeII;

  // spectrum averaged absorption cross sections
  double crsHI;
  double crsHeI;
  double crsHeII;

  /* 9 species rates (including H2) 
       The first five are for the Lepp & Shull rates.
       The next two are for the (better) Galli & Palla 1999 rates. 
       The selection is controlled by a flag in cool1d_multi_g.F. */
  double *hyd01k;
  double *h2k01;
  double *vibh;
  double *roth;
  double *rotl;
  double *GP99LowDensityLimit;
  double *GP99HighDensityLimit;

  /* Revised H2 cooling rates from Glover & Abel 2008 */
  double *GAHI;
  double *GAH2;
  double *GAHe;
  double *GAHp;
  double *GAel;

  /* Updated H2 LTE rate from Glover (2015, MNRAS, 451, 2082) */
  double *H2LTE;

  /* 12 species rates (including HD) */
  double *HDlte;
  double *HDlow;

  /* CIE cooling */
  double *cieco;

  /*******************************
   * dust chemistry/cooling data *
   *******************************/

  // Photo-electric heating (code units)
  double gammah;

  // Electron recombination onto dust grains
  double *regr;

  // Heating of dust by interstellar radiation field
  double gamma_isrf;

  /* Gas/grain energy transfer. */
  double *gas_grain;

  /* UV background data */
  UVBtable UVbackground_table;

  /* Primordial cooling table */
  cloudy_data cloudy_primordial;

  /* Metal cooling table */
  cloudy_data cloudy_metal;

  /* New/old cloudy data flag */
  int cloudy_data_new;

} chemistry_data_storage;

/**************************
 *** photo-rate storage ***
 **************************/

typedef struct
{

    /* Radiative rates for 6-species. */
    double k24;
    double k25;
    double k26;
    /* Radiative rates for 9-species. */
    double k27;
    double k28;
    double k29;
    double k30;
    double k31;

    double piHI;
    double piHeI;
    double piHeII;

    // spectrum averaged absorption cross sections
    double crsHI;
    double crsHeI;
    double crsHeII;

    // X-ray compton heating coefficient
    double comp_xray;
    // X-ray compton heating temperature (K)
    double temp_xray;

} photo_rate_storage;

#endif
