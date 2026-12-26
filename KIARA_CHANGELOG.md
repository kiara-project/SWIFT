# KIARA changelog

This file records what each KIARA merge into `master` changed: bug fixes, new or changed runtime parameters, behaviour changes, and restart compatibility. It is meant as the record for `master`, so you don't have to read the individual development-branch commits. Commit hashes are given for the details.

Newest first. Normally every change goes through `romeel_dev`. Add a section here with each `romeel_dev` → `master` PR, and list work not yet merged under "Unreleased".

Covered: every `romeel_dev` merge (PRs #32–#59; #59 only added changelog sections), plus `rt_fuv` (#53), which was merged directly, and the direct `romeel_dev` merge of 2026-11-27. Not covered: the `zoom-kiara-merge` merges (#45, #50) and the direct upstream SWIFT merge 9636cc20c (2026-11-12). Pre-KIARA upstream SWIFT history is in the upstream repository.

| PR | date | merge | theme |
|---|---|---|---|
| [—](#unreleased) | — | — | Unreleased changes on `romeel_dev` |
| [direct](#merge-2026-11-27) | 2026-11-27 | a3a4aaf1b | KIARA-RT AGN radiation and hard photon group, vectorised transport, ionizing photon counters, RT photoheating/BH/MPI fixes, upstream sync |
| [#58](#pr-58) | 2026-11-25 | 4d5e4f7f9 | KIARA_25 example synced with the calibration; example parse fix |
| [#57](#pr-57) | 2026-11-25 | 773edb4b9 | Low-metallicity SF options (PopIII, KMT, cosmic rays), HeII reionization switch, stream-radius recoupling, f_gas jet speed, upstream sort fix |
| [#56](#pr-56) | 2026-11-23 | 605dc11f6 | KIARA changelog, configure.ac and parameter clean-up |
| [#55](#pr-55) | 2026-11-23 | ddf619d5c | crackle/feedback/BH bug fixes, wind recoupling, HeII self-shielding, halo T_vir |
| [#54](#pr-54) | 2026-11-18 | 23224c129 | MAGMA2 gradient limiter, direct neighbour counts |
| [#53](#pr-53) | 2026-11-16 | 5abd30c94 | KIARA RT FUV band, G0 from RT and photon conservation |
| [#52](#pr-52) | 2026-11-12 | 7c533e9e1 | Firehose momentum-exchange fixes |
| [#51](#pr-51) | 2026-11-10 | a76aaad84 | Size-resolved dust, WN07 SF-law knobs, AGN-wind diagnostics |
| [#48](#pr-48) | 2026-11-04 | 6a85aa342 | KIARA_25 example, unified SF efficiency, optional photometry |
| [#47](#pr-47) | 2026-11-04 | 72aa91149 | Built-in crackle, H2/ISRF and dust physics, Sigma_SFR winds, BH dynamical friction |
| [#46](#pr-46) | 2026-10-24 | f44218be8 | Jet-recoupling runaway heating fix |
| [#44](#pr-44) | 2026-10-21 | 28d4bdf9a | Obsidian BH spin evolution; H2 across subgrid ISM exit |
| [#43](#pr-43) | 2026-10-18 | f5aebdc4d | RT sub-cycling deadlock and photon-conserving transport |
| [#42](#pr-42) | 2026-10-16 | c2215d710 | KIARA RT transport overhaul and variable reduced speed of light |
| [#41](#pr-41) | 2026-10-12 | e6e4e63bd | KIARA review fixes, formatting and documentation |
| [#40](#pr-40) | 2026-10-12 | dc942619a | Physics audit: cooling, firehose, enrichment, star formation and Obsidian fixes |
| [#38](#pr-38) | 2026-10-08 | af317b618 | Upstream sync with Obsidian accretion/jet rework, FIRE G0 fit and FOFGalaxyIDs |
| [#37](#pr-37) | 2026-07-30 | 6308b70f2 | Startup smoothing-length depth fix |
| [#36](#pr-36) | 2026-07-30 | 2ae14470c | Obsidian AGN wind rework, SF-gas FoF galaxies, new FIRE G0 fit |
| [#35](#pr-35) | 2026-05-13 | c88b100dd | Cooling-shutoff follow-ups and BH repositioning by galaxy mass |
| [#34](#pr-34) | 2026-05-05 | 11056dfb3 | AGN cooling shutoff for all modes |
| [#33](#pr-33) | 2026-05-04 | 5e09e5436 | Upstream SWIFT sync |
| [#32](#pr-32) | 2026-04-26 | 1b3186832 | Initial KIARA model import: MAGMA2, KIARA cooling/chemistry/feedback, Obsidian BHs, KIARA-RT |

---

<a id="unreleased"></a>

## Unreleased (on `romeel_dev`)

### Feedback clean-up and smaller log files (parameter files may have unused lines; no restarts across it)
Options that the final calibration (s100n1024) leaves off are removed, and the per-event log lines that filled the run logs are off by default. Results are unchanged for parameter files that left these options off (checked bitwise on s3n32_det). This supersedes the corresponding entries below.
- **Removed `KIARAFeedback:vwind_sigma_sfr_*`** (`_slope`, `_pivot_Msun_yr_kpc2`, `_min_factor`, `_max_factor`, `_min_radius_kpc`, `_eta_slope`): the wind speed and mass-loading scaling with the host galaxy's SFR surface density (b6cc4391d, 7b399532c) was not adopted. The galaxy SFR radius from the galaxy FoF stays: the G0 estimate in the cooling and the BHs use it.
- **Removed `KIARAFeedback:FIRE_velocity_Hz_exponent` and `FIRE_velocity_Hz_max_boost`** (3c2dfba60): the calibration uses the Dutton+11 (H/H0)^(1/3) scaling, for which the extra factor is 1.
- **Removed `KIARAFeedback:minimum_galaxy_stellar_mass_vwind_Msun`** (232743e78): the wind speed uses `minimum_galaxy_stellar_mass_Msun` again, as all calibrated runs did.
- **Removed `KIARAFeedback:FIRE_eta_lower_slope_EOR`** (bacf8f88b), along with the unused z > 6 slope argument of the mass-loading function: in the s12.5n256_rt test (cal_hiz_2) a slope of −0.7 raised the z = 6 BH mass density 7×.
- **Removed `KIARAFeedback:bh_recouple_log`** (2426b9b36, a diagnostic; `wind_recouple_log_fraction` logs BH winds too) and the `cold_wind_temperature_K: 0` mode (83bc8b279; 0 is an error again).
- **New `KIARAFeedback:wind_log`** (default 0): the `WIND_LOG` line for every wind launch was compiled in unconditionally (`KIARA_WIND_LOG`) and made up about 70% of the run logs (48 GB in the first day of s100n1024). Set it to 1 to get the lines back.
- **The "Negative net ejecta of some elements clamped" warning is only printed with `KIARA_DEBUG_CHECKS`.** It came at most enrichment steps of nearly metal-free stars (about 15% of the log lines; typically 1e-4 of the ejecta, and the clamped mass is always added back to the ejecta).
- Both KIARA examples drop the removed lines, list `wind_log: 0`, and set `wind_recouple_log_fraction` 0.
- The feedback properties and the gas `feedback_xpart_data` changed (`bh_launch_time` removed), so runs cannot restart across this change.

### Dust model clean-up (parameter files may need changes; no restarts across it)
The s12.5n128 dust runs settled on dust_ps_55. This removes the options that were superseded or that failed, and makes the parts of that model that are physically motivated the defaults. It supersedes the corresponding entries under "New options" below.
- **Removed, unused:** `KIARACooling:dust_carbon_growth_tau_threshold` (carbon growth saturates in metal-poor gas, so a suppression this gentle did almost nothing; dust_ps_49/50), `KIARACooling:dust_destruction_eff_carbon` (×3 for carbon made the curves far too steep, with negative bumps; dust_ps_37), the power-law form of the carbon growth threshold (`dust_carbon_growth_Z_width` 0), and `KIARAFeedback:dust_SNII_carbon_efficiency`, `dust_SNII_silicate_efficiency` and `dust_AGB_silicate_efficiency` (back to the hard-coded Simba values 0.15, 0.15 and 0.2; `dust_boost_factor` still scales the SNII ones). `dust_AGB_carbon_efficiency` stays.
- **Removed, superseded:** `KIARACooling:dust_grain_velocity_model` (the grain velocities are always Hirashita & Aoyama 2019; the Li et al. 2021 Larson-law velocities are gone), `KIARACooling:dust_shock_destruction_model` (SN shock destruction of the size bins is always the size-dependent Hirashita & Aoyama 2019 efficiency) and `KIARACooling:dust_growth_tauref` (no longer read, and no longer an error if set). The parser does not reject removed parameters: they are listed in `unused_parameters.yml`, so check it.
- **`KIARACooling:dust_coagulation_boost` now applies only in the molecular clouds** of `dust_collision_phases` 4 (`dust_coagulation_boost_molecular` 1 is now the only behaviour, and the parameter is removed). Coagulation of ice-mantled grains in dense clouds is what the boost stands for (Ormel et al. 2009), and a boost everywhere flattens the curves of all galaxies alike (dust_ps_35/36). Values other than 1 are an error without `dust_collision_phases` 4 and H2 (`COOLING_GRACKLE_MODE` ≥ 2). Runs that set a boost with the default `dust_coagulation_boost_molecular` 0 (e.g. s25n256 from the dust_ps_51 template) change behaviour.
- **New defaults (with size bins):** `dust_carbon_growth_Z_threshold` 0 → 0.3 and `dust_carbon_growth_Z_width` 0 → 0.025 (logistic; must now be > 0), `dust_aromatisation_time_Myr` 0 → 10, `dust_aromatic_balance_G0` 0 → 1, `dust_aromatic_Z_threshold` 0 → 0.15. Set a threshold or the aromatisation time to 0 to switch that part off. `dust_carbon_growth_boost`, `dust_AGB_carbon_efficiency`, `AGB_carbon_reference_Z` and `SNII_carbon_factor` keep their defaults (1, 0.2, 0, 1): they are calibration or yield choices.
- **Both KIARA examples use the dust_ps_55 dust model:** `dust_collision_phases` 1 → 4, `dust_coagulation_boost` 1 → 5, the carbon growth threshold (0.3, 0.025) and `dust_carbon_growth_boost` 3, the aromatic share (10 Myr, G* 1, Z_c 0.15), `dust_AGB_carbon_efficiency` 0.1, `AGB_carbon_reference_Z` 0.008 and `SNII_carbon_factor` 2. `dust_destruction_eff` and `dust_growth_densref` are unchanged (dust_ps_55 used 0.1 and 1.673e-23).
- Snapshot attributes of the removed options are gone. The cooling properties struct changed, so runs cannot restart across this change.

### Examples
- **`examples/KIARA/KIARA_RT` follows the KIARA-RT production run s50n1024_rt**, apart from the box- and resolution-specific settings (ICs, cosmology, gravity mesh and softening, particle splitting, scheduler, file paths). Configure with `--with-rt=KIARA_5`: 5 photon groups, the fifth the AGN hard group (54–1000 eV). AGN radiation on (`rt_agn_emission` 1, `rt_agn_escape_fraction` 0.3); `f_reduce_c` 0.1 → 0.05; wind suppression redshifts −11 → −15; wind temperatures 8000 → 1e4 K; `minimum_galaxy_stellar_mass_Msun` 32 → 16 mgas; BH `h_max`/`h_min` 4/0.5 → 6/1 eps; `dust_destruction_eff` 0.3 → 0.1; `dust_growth_densref` 3.346e-23 → 0.836e-23; `subgrid_threshold_n_H_cgs` 0.13 → 0.01. Obsidian (the cal_rt BH calibration, not the KIARA_25 one): `subgrid_seed_mass_Msun` 1e4 → 1.25e3, `torque_accretion_norm` 2 → 1, `torque_accretion_max_radius_softening` 0 → 2, `adaf_coupling` 1 → 0.5, `adaf_z_scaling` 2 → 0, `jet_velocity_cold_km_s` 2000 → 0, `jet_minimum_reservoir_mass_Msun` 2 → 1 mgas, `jet_reservoir_decay` 0 → 2, `adaf_energy_reservoir` 0 → 1, `feedback_time_factor` 10 → 20, `adaf_wind_speed_km_s` −2000 → −1000, `adaf_wind_min_speed_km_s` 1000 → 500, `adaf_wind_dir` 3 → 4, `adaf_mass_limit_spread_Msun` 1e8 → 2e8, `adaf_cooling_shutoff_factor` 1 → 0, `adaf_energy_to_jet_particles` 2 → 1, ADAF/quasar/slim-disk `*_decouple_time_factor` 0.02 → 0.1. `wind_recouple_log_fraction` stays 0 (the run logs 5%). README updated.
- **Both KIARA examples synced with the current s25n256 calibration (run cal_mta_3).** Obsidian BH: whole-kernel torque accretion (`torque_accretion_max_radius_softening` 1 → 0) with `torque_accretion_norm` 3 → 2; ADAF limit (`adaf_mass_limit_Msun`, `adaf_mass_limit_spread_Msun`) 3e7/7e7 → 1e8/1e8; ADAF coupling falling with redshift, `adaf_coupling` 0.2 → 1 (high z), `adaf_coupling_z0` 0.05, `adaf_z_scaling` 0 → 2 (0.45 at z = 2, full above z = 3.5); `jet_velocity_km_s` 10000 → 5000; `virial_temperature_model` 1 → 3 (FoF host-halo mass); `adaf_energy_to_jet_particles` 0 → 2, `adaf_heat_decoupled_gas` 0 → 1, `recouple_bound_kernel_winds` 0 → 1, `feedback_weight_r0_softening` 0 → 1, `adaf_wind_min_speed_km_s` 1000 (new line); ADAF/quasar/slim-disk `*_decouple_time_factor` 0/0.1/0.1 → 0.02. KIARA feedback: `recouple_escape_kernels` 3 → 8, `recouple_escape_nH_cgs` 0.1 → 0.01, `recouple_density_factor` 1e-3 → 1e-4. KIARA dust: `dust_collision_phases`, `dust_grain_velocity_model` and `dust_shock_destruction_model` 0 → 1, `dust_grain_velocity_mach_warm` 3 → 1. The calibration is not final; the ADAF redshift scaling in particular is a first trial.
- **Example parameter-file fixes** (fa8ddd000, d2f51b7a9): an over-long comment line in both KIARA examples was split, since lines over 256 characters break the parameter parser; the `adaf_cooling_shutoff_factor` comment no longer describes a −1 mode (there is none; gas with cooling off is not eligible for BH feedback).
- **Whole-kernel ADAF kicks all eligible gas** in both KIARA examples: `ObsidianAGN:adaf_kick_all_gas` 1 (`adaf_heat_decoupled_gas` 0 is listed).
- **BH centring by repositioning alone** in both KIARA examples: `ObsidianAGN:dynamical_friction_model` 0 (gas dynamical friction off), `with_reposition_velocity_threshold` 0 (any target gas, whatever its velocity) and `reposition_kernel_fallback` 1. In s25n256 (z = 2–1) gas dynamical friction made the most massive BHs wander: in the dense gas of galaxy centres it locks the BH to the kernel gas and disables repositioning, so 5–8 of the 15 most massive galaxies had their main BH 2–10 kpc off-centre. The velocity threshold blocked repositioning onto the slow-moving central gas for BHs carrying their orbital velocity after a merger. With repositioning alone and the kernel fallback, the median offset of those BHs was 0.3 kpc at z = 2 and 0.5 kpc at z = 1, and satellites kept their own BHs (98–100% of those above 10⁹ M☉).
- **New example `examples/KIARA/KIARA_RT`** (18cb3917d): the KIARA_25 ICs (EAGLE L0025N0188) and calibration with KIARA-RT (4 groups: FUV, HI, HeI, HeII), to z = 6. The RT settings are those of the KIARA-RT production runs (f_reduce_c 0.1, RT CFL 0.6, ionizing escape fraction 0.4, G0 from the RT FUV group, no uniform UV background, no particle splitting); AGN radiation is included but off (`BlackHoles:rt_agn_emission: 0`).
- **`examples/KIARA/KIARA_25/kiara_25.yml` synced with the current calibration** (s50n512, 18cb3917d): `KIARAFeedback:recouple_escape_kernels` 2 → 3 and the wind speed and mass-loading suppression redshifts −12 → −11. The example's `output_list.txt` was never committed (`.gitignore` excludes `examples/*/*/*.txt`), so KIARA_25 could not run as shipped; it is now included.
- **KIARA-RT tables shipped in `examples/KIARA/rt_tables/`** (18cb3917d), as the chem5 tables are: the BPASS stellar photon tables with the FUV group (`BPASS_chab100_fuv.h5`, 23 KB; for `KIARART:stellar_table_path`) and the AGN qsosed table with the hard group (`kiara_rt_agn_qsosed_v2.hdf5`, 300 KB; for `BlackHoles:rt_agn_table_path`). `tools/make_kiara_rt_bpass_tables.py` now records only the file name of the source SED grid, not its full path.

### Performance
Speed review of the non-RT KIARA code (branch `perf_opt`). Only KIARA files change; particle structs are unchanged, so restart files stay compatible. Test box s12.5n128 (16 ranks × 12 threads), ICs to z = 1: 25% fewer time-steps (107,930 against 143,638) for the same number of particle updates. From the same z = 2 restart to a = 0.37, the wall time drops 17%. End to end, the saving was 4.5%, but separate runs on Trillium vary by ±10% in wall time, even with identical code. Galaxy, BH, gas-phase and dust statistics at z = 3, 2 and 1 differ from the reference by no more than two runs of the same code differ from each other.
- **Configure detects AMD Zen 5** (5cdf10ff3, generic configure). On Trillium's EPYC 9655 (family 1Ah), `AX_GCC_ARCHFLAG` did not recognise the CPU and fell back to `-march=amdfam10`. SWIFT's separate AVX-512 flags still applied, but gcc neither tuned for the CPU nor used its other newer instructions. It now picks `znver5`, or `znver4` with gcc 12. Rebuild with a fresh `./configure` to benefit: about 6% faster on its own.
- **MAGMA2: closed-form 3×3 condition number and inverse** (e119b0d5f). These replace the GSL SVD and LU calls, which allocated memory for every particle in every density and gradient loop. Over 3×10⁵ test matrices, the accept/reject decision never changed and the inverses agree to 7×10⁻¹⁵. Each call is 16× faster.
- **MAGMA2: the j-side gradient in the force loop is no longer computed again** (1c3577849). It is the negative of the i-side one. Bitwise identical results.
- **MAGMA2: the van Leer limiter is evaluated once per pair** (e61b243c7). φ(A) = 4A/(1+A)² is the same for A and 1/A, so φ_ij = φ_ji. The result is identical up to floating-point rounding.
- **KIARA diffusion: vectorised element and dust-bin loops** (136cea0c6). The metal, dust-element and dust size-bin diffusion in the force loop now share one helper whose loops compile to AVX-512. Bitwise identical results.
- **KIARA dust collisions: no `rand_r`** (640ad9ee7). The grain velocities for shattering and coagulation came from `rand_r`, which took 1.4% of the run time. They now come from a splitmix64 generator seeded by one SWIFT random draw. Both Box–Muller outputs are used.

### Behaviour changes
These change the random realisation or the wind time-stepping, so results are not bit-identical to earlier builds.
- **Subgrid cold ISM fraction: own density pivot** (2e30a5976). The cold fraction stayed at `cold_ISM_frac` below `KIARACooling:subgrid_threshold_n_H_cgs` and followed the Springel & Hernquist (2003) fit above it, so lowering the warm-ISM threshold to 0.01 (as in the current calibration) also raised the cold fraction, and the star formation rate, from n_H = 0.01 upwards (0.84 instead of 0.5 at n_H = 0.13; 0.9 instead of 0.79 at n_H = 1). New parameter `KIARACooling:cold_ISM_threshold_n_H_cgs` (default 0.13, the default star formation threshold) sets the pivot of the fit. Runs with `subgrid_threshold_n_H_cgs` 0.13 are unchanged; runs with 0.01 get less star formation at a given density between n_H = 0.13 and ~5, so the calibration needs checking. Both examples set it to 0.13. The cooling properties struct changed, so runs cannot restart across this change.
- **BH accretion ignores gas of other galaxies.** Swallowing and feedback were restricted to gas in the BH's own FoF galaxy, but the hot and cold gas behind the Bondi and torque accretion rates also counted the gas of other galaxies (a satellite's ISM passing through the kernel, which grows to `h_max` in gas-poor hosts). Such gas now counts as neither hot nor cold, so the BH only accretes gas it could also swallow and give feedback to. Gas in no galaxy (most hot and diffuse gas, which the galaxy FoF does not link) is still accreted. Small effect in s25n256 (cal_bh_1).
- **Obsidian BH: repositioning onto gas of the BH's own galaxy only.** Target gas had to be in a galaxy of the same or greater stellar mass, so a BH near a more massive neighbour (a satellite BH, or a central during a merger) could be moved onto the neighbour's gas, taking it out of its own galaxy without a BH merger. Now the gas must be in the same galaxy (same FoF galaxy stellar mass), for the targets and for the count of star-forming targets (`reposition_min_sf_ngbs`). A BH outside any galaxy only targets gas outside galaxies. BH–BH repositioning and merging still go onto BHs in the same or a more massive galaxy.
- **Firehose: the stream-to-ambient contrast chi is at least 1.** The growth (entrainment) rate goes as 1/chi, with chi = u_ambient/u_stream the stream's density contrast. The rate (Mandelker et al.) is for streams denser than their surroundings; a stream hotter than the ambient gas (chi < 1) grew up to 1/chi times faster than one in balance with it. This mostly affects hot BH winds (in s25n256 at z ≈ 2, chi < 0.1 for 29% of the decoupled winds faster than 800 km/s, but for 3% of the slower ones; the median chi of the slower ones is 0.85).
- **Obsidian BH: ADAF energy and jets in steps without inflow.** The swallow loop returned at once when `f_accretion` was 0, which happens in every step without Bondi or torque inflow, while the BH keeps accreting from its subgrid disk. The ADAF weights and the jet selection come later in that loop, so the whole-kernel ADAF energy of such a step went to no particle, and no jet particles were drawn (the jet mass reservoir carried over, building a backlog of many kernel masses). In s25n256 these steps held 41% of the ADAF energy. Now the loop only skips the nibbling: it nibbles if `f_accretion` > 0 and the subgrid mass is ahead of the dynamical mass, otherwise it kicks from the unresolved mass reservoir if that is non-empty (before, only with `f_accretion` > 0), and particles too small to nibble are no longer skipped for the ADAF weights and jets.
- **Wind recoupling no longer waits in tiny time-steps** (9067802e8). A wind particle was put into the "about to recouple" state (`decoupled = 2`, hydro time-step from its neighbours) as soon as its remaining delay looked shorter than its time-step. The time-step then shrank, so the delay often outlived it, and fast BH winds and jets (1,000–5,000 km/s) could sit in that state for 30+ steps (up to ~1 Myr), forcing their neighbourhood onto the smallest time-bins. Now the state is entered only when the particle actually recouples, by timer or by leaving its stream, and a particle that does not recouple returns to `decoupled = 1`. This change is most of the 25% fewer time-steps above.
- **Stellar wind selection is order-independent and uncorrelated** (bb0b00f9e). A gas particle already picked by one star was skipped by all later stars, so which star kicked it depended on task order. Now every star draws for every neighbour, and the star with the largest ID among those whose draw succeeds wins, whatever the order. The draw now hashes both the star and gas IDs (`random_unit_interval_two_IDs`) instead of using one ID, so draws for different star–gas pairs are uncorrelated. The fallback kick direction uses per-component draws.
- **Obsidian BH kick direction and draws** (f135c1cc6). Kicks along the angular-momentum (or spin/jet) axis now go along the axis on the side of the gas particle, away from the BH, instead of with a random sign; a random sign is used only if the particle lies exactly in the plane. The radial kick option uses the periodic separation. The swallow, jet, ADAF-kick and repositioning draws all hash both the BH and gas IDs with separate streams, so they are uncorrelated with each other and with the stellar draws.
- **KIARA dust: grain growth by accretion only in a cold subgrid-ISM phase.** Crackle grew dust wherever a particle is in the subgrid ISM, at its cold-phase density and temperature, including particles whose "cold" phase is still at the warm-ISM temperature (just entered, or unable to cool). In MW-like galaxies of a z = 0 test (s12.5n128) this warm gas (n ~ 1 cm⁻³, T ~ 10⁴ K, no H2) held ~60% of the dust and did about half of the growth, with little coagulation, steepening the extinction curves (growth adds the same da to every grain). Dust now grows only in the cold phase, for the cold fraction f_c of each step, and only when it is colder than `KIARAStarFormation:threshold_temperature_K`. This also slows growth in star-forming gas, so `dust_growth_densref` needs recalibrating (in the s12.5n128 test, z = 0 dust fell 0.15 dex and MW-like A1500/A_V from 6.0 to 4.9). Growth in the molecular gas only (f_c f_H2) was also tried and dropped: it left half the dust, and the H2-dust loop starved the dwarfs (a single densref could not restore both). No parameters. Restart-incompatible (`cooling_function_data` gained a field).
- **KIARA dust: grains coagulate whenever they are slower than 2 km/s (size bins).** In the cold phase, the Hirashita & Aoyama (2019) grain velocities (0.03–0.3 km/s for M = 1) are far above the Hirashita & Yan (2009) sticking threshold (0.003–0.03 km/s) used so far, so almost no grains coagulated, and nothing built large grains at high metallicity (MW-mass galaxies: ≥ 0.2 µm grains ≈ 9% of the silicate mass, against about a third for MRN). Grains now stick whenever they are slower than the 2 km/s shattering threshold, as Hirashita & Aoyama (2019) assume for dense clouds; the Hirashita & Yan threshold is removed. No parameters.

### FoF: halo and galaxy finders in the same run (parameter files must change)
- **The `FOF` section is now the halo finder, as in the rest of SWIFT, and the galaxy finder moves to a new `FOFGalaxies` section** (KIARA builds only, `WITH_FOF_GALAXIES`). Both run on the fly, each with its own parameters and schedule (`scale_factor_first`/`time_first`, `delta_time`). The galaxy finder keeps everything it did: BH seeding by galaxy stellar mass, BH sinking, and the host-galaxy properties carried by the particles. The halo finder (typically linking 0.2 of the DM separation on the dark matter, with gas, stars and BHs attached) gives gas, stars and BHs their host-halo FoF mass (`galaxy_data.halo_mass`, new snapshot field `FOFHaloMasses`, 4 bytes per baryonic particle; nothing extra in builds without `WITH_FOF_GALAXIES`).
- **New `periodic_calls` option** (both sections, default = `seed_black_holes_enabled`): run a finder periodically without seeding BHs, e.g. `FOF:periodic_calls: 1` for the halo masses. Before, periodic FoF calls happened only for BH seeding.
- **Group IDs only for snapshots.** The IDs are not carried through the run. With `Snapshots:invoke_fof: 1`, which is now required in KIARA builds, both finders run at every snapshot: `FOFGroupIDs` (halo, all particle types) and `FOFGalaxyIDs` (galaxy, gas/stars/BHs), plus both catalogues (`FOF:basename` and `FOFGalaxies:basename`, which must differ). Before, KIARA snapshots carried the `FOFGalaxyIDs` of the last periodic galaxy call.
- **`ObsidianAGN:virial_temperature_model: 3`** uses the FoF host-halo mass for T_vir (falling back to model 0 for BHs not in a halo). The FoF mass (b = 0.2) is about 1.1–1.3× M200c.
- **Migrating a parameter file:** rename `FOF:` to `FOFGalaxies:`, add a halo `FOF:` section (see `examples/KIARA/KIARA_25/kiara_25.yml`: DM linking, gas/stars/BHs attached, linking 0.2, `min_group_size` 32, `seed_black_holes_enabled: 0`, `periodic_calls: 1`, `delta_time` 1.05), and set `Snapshots:invoke_fof: 1`. An old-style `FOF` section with galaxy settings is refused with an error. Restart files from earlier builds are not compatible.
- Tests: on the deterministic s3n32 box, galaxy physics is bitwise identical to the previous build with the halo finder running periodically (see below).

### Mass parameters that scale with the resolution
- **Mass parameters tied to the resolution can be given as multiples of the initial gas particle mass**, e.g. `jet_minimum_reservoir_mass_Msun: 2 mgas` (also `2mgas`, `2*mgas`, `2 m_gas`); a plain number is still in Msun. The multiple is taken of the mean initial gas particle mass (after any gas generation; printed at start-up), so the same parameter file works at any resolution. Applies to `FOFGalaxies:black_hole_seed_halo_mass_Msun` (and `FOF:`), `KIARAFeedback:minimum_galaxy_stellar_mass_Msun`, `ObsidianAGN:min_gas_mass_for_nibbling_Msun`, `ObsidianAGN:jet_minimum_reservoir_mass_Msun` and `ObsidianAGN:minimum_black_hole_mass_unresolved_Msun`. The KIARA examples now use 32, 32, 0.05, 2 and 1 mgas, the calibrated values (5.8e8, 5.8e8, 1e6, 3.6e7 and 1.8e7 Msun) rounded at the s25n256/s50n512 resolution (1.824e7 Msun), so they change by at most 9% (nibbling) there. Physical masses (ADAF limit, suppression mass, seed mass, FIRE break, v_kick pivot, Pop III IMF) stay in Msun.

### New options
- **`KIARAFeedback:FIRE_eta_lower_slope_EOR` (default `FIRE_eta_lower_slope`, unchanged).** The mass-loading slope below `FIRE_eta_break_Msun` at z > 6. The code already switched to a separate EoR slope at z > 6, but read it from `FIRE_eta_lower_slope`, so it could not be set, and it pivoted at the break (5.2×10⁹ Msun), far above the z ≈ 7 galaxies, so a different slope would have changed the faintest galaxies the most. It now pivots at `minimum_galaxy_stellar_mass_Msun`: η(M*) = η(M_floor) (M*/M_floor)^slope, so η at the floor is unchanged and a steeper slope lowers η only for the larger galaxies (above the break the lower of this and the usual η is used). Motivation: s25n512_rt rt_1 has a z = 7 GSMF ~1 dex below Weibel+24 at 10^8.5 Msun with a correct halo mass function, and only ~0.15% of the halo mass in stars in 10^10.5–10^11 Msun halos. Also used by the Obsidian BH star-formation suppression (`suppress_growth` 4/5). Restart-incompatible (`feedback_props` and `black_holes_props` gained a field).
- **`ObsidianAGN:feedback_time_halo_factor` (default 0 = off, unchanged).** The ADAF energy reservoir (`adaf_energy_reservoir`) and the jet mass reservoir (`jet_reservoir_decay` 2) decay on the feedback time-scale, `feedback_time_factor` × the BH accretion time-scale. In halos above 10^12.5 Msun nearly all central BHs (s50n512 cal_jet_2: 85–96% at z = 0–2) have the kernel free-fall time capped at `dynamical_time_max_in_Myr` × H0/H, which scales like the halo free-fall time, so their feedback time-scale is ~0.31 halo free-fall times for `feedback_time_factor` 10; but about half of the BHs in 10^12–10^12.5 halos have kernel times of 15–60 Myr and lose their reservoirs much faster. With a value f > 0 the feedback time-scale is f × the free-fall time of a halo at 200 × the critical density, π/(√800 H(z)) (1.6 Gyr at z = 0, 0.54 Gyr at z = 2), for every BH; `feedback_time_factor` is then unused. The accretion time-scale (torque accretion, disk draining) is unchanged. Restart-incompatible (`black_holes_props` gained a field).
- **Logistic carbon growth threshold: `KIARACooling:dust_carbon_growth_Z_width` (ΔZ in solar units, default 0, off).** With ΔZ > 0 the carbon accretion rate is multiplied by S = 1/(1 + exp((Z_c − Z)/ΔZ)) instead of 1/(1 + (Z_c/Z)⁴). The power law is a logistic in ln Z of width 1/4: in s12.5n128 Z_c 0.5 (dust_ps_47) keeps the SMC-mass curves steep but leaves the LMC-mass ones too steep (z = 0 A1500/A_V 3.81, observed 2.8), and Z_c 0.3 (dust_ps_48) flattens both (3.33, 3.92; SMC observed 4.77), as their SFR-weighted metallicities (0.33 and 0.21 Z☉) differ by only 1.6. The τ_d suppression (dust_ps_49/50) is gentler still: carbon growth in metal-poor gas saturates, so cutting its rate by a few leaves the dust carbon share unchanged, and only factors of 10–100 matter. A logistic in Z switches growth on over a set width, as accretion runs away once its time scale falls below the ISM cycling time (the critical metallicity of Asano et al. 2013); Z_c 0.3 and ΔZ 0.025 give S 0.8 at 0.33 Z☉ and 0.03 at 0.21 Z☉. Size-bin dust model only. Restart-incompatible (`cooling_function_data` and crackle's `chemistry_data` gained a field).
- **Carbon growth suppression by shielding: `KIARACooling:dust_carbon_growth_tau_threshold` (default 0, off).** The metallicity threshold `dust_carbon_growth_Z_threshold` stands in for the poor shielding of metal-poor clouds, in which accreted carbon mantles are photo-processed rather than kept. This option ties the suppression to the shielding itself: carbon accretion is slowed by S = 1/(1 + (τ_c/τ_d)²), with τ_d the Lyman-Werner dust optical depth of the H2 shielding column (`H2_dust_shielding_cross_section_cgs` × N_H × the dust-to-gas ratio relative to `local_dust_to_gas_ratio`, the same τ_d that attenuates the ISRF photodissociation of H2). In star-forming galaxy gas of s12.5n128 dust_ps_47 a dust optical depth across the particles rises as about Z^2.2 (metals times a rising dust-to-metals ratio), so S falls with metallicity about as steeply as the Z^4 threshold, while dense, dusty gas still grows carbon. Both suppressions multiply if both are set. Size-bin dust model only.
- **Carbon yields: `KIARAFeedback:AGB_carbon_reference_Z` (default 0, off) and `KIARAFeedback:SNII_carbon_factor` (default 1).** The chem5 yields make C/O fall with metallicity (single-population net log C/O −0.43, −0.52, −0.50, −0.51 at Z = 0.001–0.02), against the observed rise from ≈ −0.75 to ≈ −0.3; the galaxies of s12.5n128 dust_ps_38 have total (gas + dust) C/O 0.4 dex above the observed relation at 12+log(O/H) < 8. Low-metallicity AGB stars of 1.25–3 M☉ give most of the carbon (78% at Z = 0.001), and they also make the low-metallicity dust carbon-rich, which inverts the trend of extinction-curve steepness with galaxy mass. `AGB_carbon_reference_Z` gives the stars of at most 10 M☉ the carbon yields of one table metallicity at every metallicity (0.008: C/O −0.74, −0.60, −0.50, −0.35); `SNII_carbon_factor` multiplies the massive-star carbon at Z ≥ 0.02, tapering to 1 at Z = 0.008 (rotating Limongi & Chieffi 2018 models: ≈ ×2 at solar). The extra carbon comes from the net hydrogen yield, so ejected masses are unchanged. Restart-incompatible (`feedback_props` gained fields).
- **Stellar dust condensation efficiencies: `KIARAFeedback:dust_SNII_carbon_efficiency` (0.15), `dust_SNII_silicate_efficiency` (0.15), `dust_AGB_carbon_efficiency` (0.2), `dust_AGB_silicate_efficiency` (0.2) (defaults unchanged).** They were hard-coded. In s12.5n128 the carbon share of the dust in SMC-mass galaxies (0.3–0.45) follows the stellar production, which falls from 0.47 at Z = 0.001 to 0.23 at Z = 0.02 (chem5, IMF-integrated) because carbon-rich AGB stars, about 80% of the stellar carbon dust at Z = 0.001, are rarer at high Z. `dust_boost_factor` still multiplies both SNII efficiencies. (Added, reverted after dust_ps_19 showed that ISM growth set the carbon share, and restored: with `dust_carbon_growth_Z_threshold` the metal-poor dust is again mostly stellar, and the offline carbon-share test of dust_ps_38/40 wants a carbon share of ~0.1 below 0.3 Z☉.)
- **Carbon dust growth factor: `KIARACooling:dust_carbon_growth_boost` (default 1, unchanged).** With the carbon growth threshold and coagulation factors (s12.5n128 dust_ps_38, dust_ps_40) the carbon share of the ISM dust stays flat at 0.20–0.24 with metallicity. Resetting it offline in the extinction curves of those runs (each particle keeping its dust mass and size distributions) showed that a share rising from ~0.1 below 0.3 Z☉ to 0.4–0.5 above 0.5 Z☉ flattens the MW-mass curves at almost fixed R_V (z = 0 A1500/A_V 3.4 → 2.5) and steepens the SMC-mass ones (3.7 → 4.5), giving the observed ordering. The factor multiplies the carbon accretion growth rate on top of the low-metallicity suppression S = 1/(1+(Z_c/Z)^4), so carbon grows that many times faster well above Z_c. The RT path leaves the crackle field unset, which counts as 1. Restart-incompatible (`cooling_function_data` gained a field).
- **Coagulation factor in the molecular clouds only: `KIARACooling:dust_coagulation_boost_molecular` (default 0, unchanged).** With the carbon growth threshold at Z_c 0.5, a coagulation factor of 3 in every phase (s12.5n128 dust_ps_38) flattens the MW-mass extinction curves (z = 0 A1500/A_V 4.5 → 3.4) but flattens the dwarfs too and raises R_V to 3.7–4.6, so the SMC-mass curves stay flatter than the LMC-mass ones (3.7 against 3.9; observed 4.8 and 2.8). With 1 the factor applies only in the molecular clouds of `dust_collision_phases` 4, so faster coagulation follows the molecular fraction, which is low in metal-poor dwarfs. Needs `dust_collision_phases` 4 and H2 (`COOLING_GRACKLE_MODE` ≥ 2). Restart-incompatible (`cooling_function_data` gained a field).
- **Separate SN shock destruction efficiency for the carbon dust: `KIARACooling:dust_destruction_eff_carbon` (default `dust_destruction_eff`, unchanged).** With size bins, both materials lost the same fraction of their mass in SN shocks. With amorphous carbon instead of graphite, Bocchio et al. (2014) find carbon grains destroyed about three times more efficiently than silicates in 100 km/s shocks (ε ≈ 0.89 against 0.30) and lifetimes of 62 Myr against 310 Myr. Where growth is slow (metal-poor gas) the dust composition is set by stellar injection and destruction, so a higher carbon efficiency lowers the carbon share there, where `dust_carbon_growth_Z_threshold` imposes it. Restart-incompatible (`cooling_function_data` and crackle's `chemistry_data` gained a field).
- **Coagulation rate factor: `KIARACooling:dust_coagulation_boost` (default 1, unchanged).** With the carbon growth threshold (Z_c 0.3, s12.5n128 dust_ps_33) the extinction curves no longer steepen towards low mass, but the MW-mass galaxies stay too steep (z = 0 A1500/A_V ≈ 4.4 against 2.6 observed). Coagulation in this scheme is between grains of one material and of different size bins only, so it leaves out carbon-silicate and same-size collisions; the factor multiplies the coagulation rate in every phase (lognormal cold phase, molecular clouds, warm phase) to test faster coagulation, which saturates first in dusty, metal-rich gas. Restart-incompatible (`cooling_function_data` gained a field).
- **Carbon dust growth slowed at low metallicity: `KIARACooling:dust_carbon_growth_Z_threshold` (Z_c in solar units, default 0, none).** With size bins the extinction curves steepen with galaxy mass, the reverse of the observed MW–LMC–SMC sequence: at z = 0 in s12.5n128 (dust_ps_26) A1500/A_V ≈ 4.9, 4.3 and 2.8 in MW-, LMC- and SMC-mass galaxies. The trend follows the carbon share of the dust (0.23, 0.35 and 0.51), which rises at low metallicity because carbon grains, being smaller, grow faster; at a fixed carbon share it disappears, so the collision settings, whose rates all scale with the dust-to-gas ratio, cannot reverse it. Z_c > 0 multiplies the carbon accretion rate by S = 1/(1 + (Z_c/Z)^4), with Z the gas and dust metallicity (carbon mantles photo-processed and eroded in metal-poor clouds, e.g. Jones et al. 2013; the carbon-poor SMC dust, Weingartner & Draine 2001); silicate growth is unchanged. Restart-incompatible (`cooling_function_data` and crackle's `chemistry_data` gained a field).
- **Molecular clouds in the grain collisions: `KIARACooling:dust_collision_phases` 4.** As 3, and the molecular fraction of the cold phase (the particle's H2 mass over its hydrogen mass, at most f_c) is spent in clouds at `KIARAStarFormation:lognormal_critical_density`, in pressure balance with the cold phase (at least `SPH:minimal_temperature` and the CMB), with `dust_grain_velocity_mach_cold`. In the s12.5n128 tests the z = 0 extinction curves of MW-like galaxies are too steep (ps_26: A1500/A_V ≈ 4.9 against 2.6) while those of SMC-like galaxies are too flat (2.8 against 4.8). Post-processing ps_26 showed that the trend comes from the dust composition (carbon share 0.23 in MW-like and 0.5 in SMC-like galaxies; carbon gives A1500/A_V ≈ 1.8, silicate ≈ 8–9.5) and that larger silicate grains in metal-rich gas would flatten the MW-like curves. Coagulation is thought to happen mostly in dense molecular clouds (Hirashita & Aoyama 2019), and the H2 fraction and the coagulation rate (∝ dust-to-gas ratio) both rise with metallicity. No new parameters. Restart-compatible (the lognormal table is rebuilt as for 3).
- **`KIARAFeedback:cold_wind_temperature_K: 0`** launches stellar winds at their own temperature instead of setting it (star-forming gas has a hydro temperature of ~1000–7000 K, median 2800 K, in s25n256); positive values are unchanged. The hot-wind branch (without the firehose) still adds to the particle's own energy. Ported from the `fof_halos` branch (a9a74539c), where it was only run together with the abandoned `firehose_dense_growth_only`, so it is untested on its own.
- **`ObsidianAGN:adaf_f_accretion_max` (default 1 = none, unchanged).** In the ADAF state f_accretion = 1/(1 + 2 eps_jet (c/v_sub)^2) follows the spin, so low-spin BHs have weak subgrid jets and keep much of their inflow (f_acc 0.1-0.9, against ~0.005 in the quasar state). In s25n256 (cal_bh_1) the BHs that reach MBH/M* > 0.03 gain ~2/3 of their mass after crossing it, in quenched hosts and mostly in the ADAF state, at a mass-weighted f_acc of 0.20 (spin 0.55) against 0.06 (spin 0.80) for other BHs above 1e8 Msun; this is how a handful reach MBH/M* ~ 0.1-0.6. The cap only affects such low-spin ADAF BHs (static estimate for 0.1: -24% of that late growth, -1% for other BHs). It also applies to the predicted Eddington ratio for the state changes.
- **ADAF redshift scaling now falls from `adaf_coupling` to the new `ObsidianAGN:adaf_coupling_z0` (replaces `adaf_max_coupling`; no change with `adaf_z_scaling` 0, the default).** With `adaf_z_scaling` s > 0 the ADAF coupling was min(`adaf_coupling` (1+z)^s, `adaf_max_coupling`), and the jet efficiency (jet energy and mass loading, and the subgrid jet loading in the ADAF `f_accretion`) was multiplied by the same factor, coupling/`adaf_coupling` ≥ 1, so the jets were boosted above their nominal power at high z instead of being at full power there and weaker at low z. Now `adaf_coupling` is the full (high-z) coupling and the coupling is min(`adaf_coupling_z0` (1+z)^s, `adaf_coupling`), so the factor on the jet efficiency is ≤ 1: 1 at high z, falling to `adaf_coupling_z0`/`adaf_coupling` at z = 0. The subgrid jet loading in the ADAF `f_accretion` is no longer scaled: with ψ_jet,sub = 2η_jet(c/v_sub)² ≫ 1 (18η_jet for v_sub = 10⁵ km/s), f_acc ≈ 1/(ψ_jet,sub × factor), so the accretion rate went as 1/factor and the jet power and ADAF energy for a given inflow did not change with the factor; the old scaling mostly slowed the BH growth at high z. `adaf_coupling_z0` is required, and must be below `adaf_coupling`, when s > 0; `adaf_max_coupling` is refused when s > 0 and ignored otherwise. Restart files keep the same layout, but a run restarted with s > 0 reads the old `adaf_max_coupling` as `adaf_coupling_z0`.
- **Aromatic share of the carbon dust: `KIARACooling:dust_aromatisation_time_Myr` (default 0, not tracked).** The 2175 Å bump comes from aromatic (graphitic) carbon, but with all carbon dust treated as graphite the bump was strongest in the lowest-mass galaxies, whose dust is carbon-rich (z = 0, s25n256: bump/E(B−V) ≈ 3.5, 7.5 and 10 in MW-, LMC- and SMC-mass galaxies against observed ≈ 3.2, 3.1 and 1). With bins and a time > 0, each gas particle tracks the aromatic share f of its carbon dust (new snapshot field `DustAromaticFractions`): carbon from AGB stars and carbon accreted in the ISM arrive non-aromatic, and UV converts them at df/dt = (1 − f) G0/τ, with G0 the particle's radiation field (Habing units) and τ the parameter (e.g. Jones et al. 2013; Hirashita & Murga 2020). New carbon dilutes f; destruction, sputtering and collisions leave it unchanged; diffusion and wind mixing carry it with the carbon dust. G0 rises with metallicity (median 0.2 at 0.1–0.3 Z☉ and 4 above Z☉ in star-forming gas), so f should follow. With 0, f stays 1 (all carbon aromatic, as before). Restart-incompatible (`cooling_part_data`, `chemistry_part_data`, `feedback_props` and crackle's `chemistry_data` gained a field).
- **Dust in the star-formation lognormal: `KIARACooling:dust_collision_phases` 3.** The cold phase of the subgrid ISM has the lognormal density distribution of the lognormal star formation (Wada & Norman 2007), but the dust was evolved at its volume-weighted mean density; weighted by mass, as the dust is, the distribution is centred σ² higher (z = 0 MW-like gas: mean n_H ≈ 20, mass-weighted median ≈ 300 cm⁻³). With 3, the grain collisions in the cold phase are averaged over the mass-weighted lognormal, each density in pressure balance with the cold phase (T between `SPH:minimal_temperature` and the warm-ISM temperature); the mass above `KIARAStarFormation:lognormal_critical_density` is put at that density and the mass below the density where T would reach the warm phase at that density (needs `subgrid_warm_ism_EOS` 0). The operator averaged over the distribution and over the Maxwellian relative speeds of each pair of bins, tabulated at start-up (28 × 24 cold-phase densities and temperatures, ~3 s) and interpolated; no random velocities or velocity cap in the cold phase. Tested against Monte Carlo sampling with the existing operators (tests/testKIARADustLognormal). Offline, the MW-like z = 0 size distribution reaches the MRN large-grain fraction in ~100 Myr, against ~300 Myr at the mean density. Grain growth stays at the mean density: averaged over the distribution it would be ×4 at z = 0 MW-like conditions, but the dense clouds' gas-phase metals deplete within a few Myr, which one depletion per particle cannot follow, and in a test run (s12.5n128) the averaged growth added 0.1 dex of dust and steepened the curves of low-mass galaxies (growth adds mass to the small grains). No new parameters. A variant that put the dense-gas fraction of the cold phase in clouds at the critical density (no averaging) was tried and removed: it coagulated no faster. Restart-incompatible (`cooling_function_data` gained fields; the table is rebuilt on restart).
- **Aromatic share suppressed at low metallicity: `KIARACooling:dust_aromatic_Z_threshold` (Z_c in solar units, default 0, none).** With G* alone the bump does not weaken with metallicity: at z = 1 in s12.5n128 (dust_ps_18) bump/E(B−V) ≈ 2.6, 3.2 and 3.0 in MW-, LMC- and SMC-mass galaxies. Z_c > 0 turns a fraction 1 − S(Z) of the UV processing into reversion, S = 1/(1 + (Z_c/Z)^4) with Z the gas and dust metallicity, so that f relaxes to S(Z) G0/(G0 + G*) on an unchanged time, like the PAH deficit of metal-poor galaxies (Draine et al. 2007; Rémy-Ruyer et al. 2015). Applied offline to dust_ps_18 at z = 1, Z_c = 0.15 gave bump/E(B−V) ≈ 2.6, 2.7 and 1.0 (Z_c = 0.2: 2.4, 2.2 and 0.55). The aromatic share only sets the optics, so the rest of the run is unchanged. Restart-incompatible (`cooling_function_data` and crackle's `chemistry_data` gained a field).
- **Equilibrium aromatic share: `KIARACooling:dust_aromatic_balance_G0` (G*, default 0, none).** With UV aromatisation alone, f saturates near 1 at all metallicities (s12.5n128, z = 0, τ = 10–100 Myr: f ≈ 0.9, 0.7 in all galaxy classes), because τ is short compared with the lifetime of the carbon dust, and the bump trend stays reversed. G* > 0 adds a reversion of aromatic carbon in the subgrid ISM at the rate G*/τ (hydrogenation and aliphatic mantles in the dense ISM, Jones et al. 2013), so that f relaxes to G0/(G0 + G*) on the time τ/(G0 + G*). An offline test on the z = 0 snapshot of the τ = 30 Myr run gave, for G* = 3, f ≈ 0.6, 0.45 and 0.25 and bump/E(B−V) ≈ 0.7, 1.6 and 1.2 in MW-, LMC- and SMC-mass galaxies (with f fixed at 1: 1.6, 6.3 and 9.8). Restart-incompatible (`cooling_function_data` and crackle's `chemistry_data` gained a field).
- **Size-dependent SN shock destruction of the grain bins: `KIARACooling:dust_shock_destruction_model` (default 0, unchanged).** With size bins, a SN shock made every grain lose the same fraction of its mass, shrinking all radii by the same factor. Accretion growth adds the same da to every grain, so the mass lost by the large grains came back on the small ones: in each destroy-and-regrow cycle the large grains got smaller. In s12.5n128 the ISM dust grew 3–8× by accretion from z = 1 to 0 and the grains ≥ 0.2 µm fell from 25% to 9% of the ISM dust (to 5% in Milky Way-mass galaxies, against 33% for an MRN distribution), giving z = 0 extinction curves far steeper than the Milky Way's (A₁₅₀₀/A_V ≈ 7, R_V ≈ 2.1); repeating that cycle with this code's bin operators gives the same distribution. With 1, the same total mass is destroyed, but the grains of radius a lose a mass fraction proportional to the efficiency of Hirashita & Aoyama (2019, Eq. 10), ε(a) = 1 − exp(−0.1 × 0.1 µm / a) (capped at all of the bin), so mostly the small grains; as in their model the grains are sputtered, keeping their number. Without shattering this drives the grains to large sizes, so it is meant with the warm-phase collisions above. Restart-incompatible (`cooling_function_data` and crackle's `chemistry_data` gained a field).
- **Grain collisions in the warm phase: `KIARACooling:dust_collision_phases` and `dust_grain_velocity_model` (defaults 0, unchanged).** In the subgrid ISM the grain collisions happened only at cold-phase conditions (median n_H ≈ 10³ cm⁻³, T ≈ 100 K in a KIARA-RT z = 6 snapshot), where Li et al.'s grain velocities are ~10⁻³ km/s for 0.1 µm grains, so shattering (above 2 km/s) almost never happened: the grains only coagulated and the extinction curves stayed grey (R_V ≈ 4.6). With `dust_collision_phases` 1, the dust spends the cold mass fraction f_c of each step at cold-phase conditions and the rest at warm-phase conditions, on the warm-ISM equation of state in pressure balance with the clouds (ρ_w u_w = ρ u), as grains cycling between the phases would. With `dust_grain_velocity_model` 1, the grain velocities follow Hirashita & Aoyama (2019, Eq. 18: a Kolmogorov cascade, v ∝ M^{3/2} a^{1/2} T^{1/4} n_H^{-1/4}) instead of Li et al. (2021, Eq. 15: Larson's law, v ∝ a), with Mach numbers `dust_grain_velocity_mach_cold` (default 1, theirs for dense clouds) and `dust_grain_velocity_mach_warm` (default 3, theirs for shattering in the diffuse ISM; also used for ISM gas without a cold phase). The velocity cap (`dust_collision_velocity_cap`) applies in both phases. In an offline test with this code's collision operator on 20,000 cold-phase particles of that snapshot, 100 Myr of collisions with both options moved the small-grain (< 0.05 µm) dust fraction from 0.13 to 0.35 and A₁₅₀₀/A_V from 2.1 to 3.7 (R_V 4.6 → 3.6); the phase split alone, or M = 1 in the warm phase, changed nothing, as large grains then stay below 2 km/s. Restart-incompatible (`cooling_function_data` gained fields).
- **`KIARAFeedback:minimum_galaxy_stellar_mass_vwind_Msun` (default `minimum_galaxy_stellar_mass_Msun`, unchanged).** The M* floor of the FIRE wind formula applied to both the mass loading and the wind speed, so stars in galaxies below it (6.4×10⁸ M☉ = 32 m_gas in s25n256) all launched winds at the floor galaxy's speed. With this, the wind speed uses its own floor (Msun or `<x> mgas`, must be > 0), so a lower value gives slower winds in the smallest galaxies while the mass loading keeps `minimum_galaxy_stellar_mass_Msun`. For the low-mass end of the GSMF, 0.2–0.5 dex below Driver+22 at 10^8.25–10⁹ M☉ in s25n256 at z = 0. Restart-incompatible (`feedback_props` gained a field).
- **`ObsidianAGN:feedback_weight_r0_softening` (default 0, unchanged) and `ObsidianAGN:feedback_weight_adaf` (default 0).** Jets, nibbling and quasar/slim-disk wind kicks pick gas with probability ∝ W(r/h) / Σ m W, the sum over *all* kernel gas, while only eligible gas (not decoupled, cooling on, in the BH's galaxy) can be picked. When most of the kernel is ineligible only that fraction of the reservoir is used each step: the most massive BH of s25n256 at z = 1 had 12–17% of its kernel eligible and a jet reservoir of up to 34 times its kernel gas mass. With r0 > 0, the selection weight is W(r/h) r0²/(r² + r0²), r0 in (Plummer-equivalent) baryon softenings, and it is normalised over the eligible gas only, so feedback goes to the eligible gas nearest the BH and reaches out to the rest of the kernel only when there is little near it; a very large r0 gives the kernel weight with the eligible normalisation alone. With `feedback_weight_adaf` 1 (needs r0 > 0) the whole-kernel ADAF energy is shared with the same weight instead of m W (this concentrates it, so more is lost at the kick speed and temperature caps). Meant for larger kernels (`BlackHoles:target_neighbours`). Restart-incompatible (`bpart` and `black_holes_props` gained fields).
- **`ObsidianAGN:recouple_bound_kernel_winds` (default 0, unchanged).** In s25n256 at z = 1 decoupled winds are about 40% of the kernel gas of the most massive BHs, two thirds of them falling in or loitering, invisible to the hydrodynamics until their timer or another criterion recouples them. With 1, the BH feedback loop flags every decoupled non-jet wind in its kernel that cannot climb out of it, i.e. whose kinetic energy relative to the BH, ½|Δv|², is below the potential difference to the kernel edge (taken as the highest gravitational potential of the kernel gas, from the potentials the repositioning uses). The wind then recouples through the usual two-step path (new recoupling reason 16 in BH_RECOUPLE/WIND_RECOUPLE). Restart-incompatible (`bpart` and `black_holes_props` gained fields).
- **`KIARAFeedback:wind_recouple_log_fraction` (default 0 = off).** Logs, for that fraction of the wind particles (chosen by an ID hash), every recoupling of any wind type when it is decided: `WIND_RECOUPLE: z id type reason fexch t_dec dist v_rel nH nHamb T m` with type 1 = jet, 2 = other BH wind, 3 = stellar wind, reason bits 1 timer, 2 firehose (subsonic or mixed: `fexch` > `firehose_recoupling_fmix` tells which), 4 low ambient density, 8 escape time, 16 bound in a BH kernel; `t_dec` is the time decoupled, `dist` the distance from the launch point, `v_rel` the speed relative to the ambient gas. With it on, stellar winds also record their launch point and time (in the fields the BH winds use), and `bh_recouple_log` lists BH-launched winds only.
- **`KIARAFeedback:recouple_escape_nH_cgs` (default `recouple_ism_density_nH_cgs`, unchanged).** The escape-time recoupling (`recouple_escape_kernels` crossing times over the launch kernel or initial stream radius) only applied while the wind was in ISM-density ambient gas. A wind that stalls or falls back through the CGM or a cleared galaxy centre (10⁻⁴ < n_H < 0.1 cm⁻³) met no criterion but the timer and stayed decoupled for up to `wind_decouple_time_factor` (0.1) of the age of the universe, 300–600 Myr at z = 2–1. In s25n256 at z = 1 such winds were ~40% of the gas mass in the kernels of the most massive BHs, two thirds of it falling in or loitering, so it was invisible to the hydrodynamics and to BH feedback. With 0, every non-jet wind (stellar or BH) recouples after `recouple_escape_kernels` crossing times wherever it is. BH winds (ADAF, quasar, slim disk) get the same escape crossing time, so with 0 their `*_decouple_time_factor` only acts as a maximum.
- **`ObsidianAGN:adaf_energy_to_jet_particles` (default 0, unchanged).** In the whole-kernel ADAF mode the ADAF energy is shared over all eligible kernel gas, but jet particles got none of it, so their share was lost. In s25n256 down to z ≈ 2.5 the jet mass reservoir of the most massive BHs was 3–80 times the kernel gas mass, so every eligible particle was drawn as a jet particle each step and about 90% of the ADAF energy was never given to the gas. With 1, a jet particle's share first pays for its jet heating (to |`jet_temperature_K`|, unchanged, so jets are still heated when the ADAF energy is small), then raises the jet kick in energy, v = sqrt(v_jet² + v_add²) with v_add up to |`adaf_wind_speed_km_s`|, then heats the particle up to the ADAF temperature cap. The total stays within the jet energy plus the ADAF energy set by `adaf_coupling` × `adaf_disk_efficiency`. Restart-incompatible (`black_holes_props` gained a field). With 2, all of the share left after the jet heating goes into the jet kick, with no speed cap, so none of it is lost. In s25n256 to z = 1 with 1, jet particles (already at the jet temperature, |`jet_temperature_K`| × T_vir, equal to the ADAF cap |`adaf_maximum_temperature_K`| × T_vir) had no room to be heated, so 69% of the ADAF energy was lost at the temperature cap and only 23% was given as kicks. Option 2 gives all of it, but to fewer particles at higher speed than the ADAF kicks of the other gas.
- **`ObsidianAGN:adaf_heat_first` (default 0, unchanged).** In the whole-kernel ADAF mode (`adaf_kick_all_gas` 1, `adaf_wind_speed_km_s` < 0) each particle's ADAF share was used for the kick first (up to |`adaf_wind_speed_km_s`|), and only what was above the kick cap heated it. With 1 the share first heats the particle up to the ADAF temperature cap, and only the rest kicks it, v = sqrt(2 E_rest / m) up to the cap (with the `adaf_wind_min_speed_km_s` stochastic rule on E_rest); what is above the kick cap, or the rest of a particle that is not kicked, is not used. Requires `adaf_wind_speed_km_s` < 0. Restart-incompatible (`black_holes_props` gained a field).
- **`BlackHoles:h_min` and `h_max` can be given in units of the softening**, e.g. `h_min: 1 eps` (also `1eps`, `1*eps`): x times the current Plummer-equivalent baryon softening (co-moving, following its switch to the physical maximum), so they scale with the resolution. A plain number is still a co-moving length. The examples now use `h_min: 0.5 eps` (the same 1.25 ckpc at the calibration resolution) and `h_max: 4 eps` (10 ckpc, was 5 ckpc; the larger kernel of the cal_h runs). A BH whose h is below `h_min` (e.g. just seeded with the h of its gas particle) is now moved up to it and its density recomputed; before, it stayed below the floor while its kernel was over-full. Restart-incompatible (`black_holes_props` gained fields).
- **`ObsidianAGN:jet_reservoir_decay` (default 0, unchanged).** The jet mass reservoir (ψ_jet Ṁ dt per step) was emptied only by jet launches, so at low z reservoirs of 10^12-10^13 Msun built up and the jets were limited only by the kernel gas, not by the current accretion (the jet kinetic energy given at z=1→0 was ~2x the jet power). With 1 the reservoir also decays every step by exp(-dt/t_dyn × `dynamical_time_factor`), the time-scale on which the accretion disk drains, so jets are launched close to when the mass was accreted; the decayed mass is never launched. With 2 the reservoir decays on the feedback time-scale instead (see `feedback_time_factor` below). Restart-incompatible (`black_holes_props` gained a field).
- **`ObsidianAGN:adaf_energy_reservoir` (default 0, unchanged) and `feedback_time_factor` (default 10).** In the whole-kernel ADAF mode the energy each particle cannot take up (above the kick speed cap and the temperature cap) was discarded: 80-90% of the ADAF energy at z<1 in s25n256, mostly in a few steps where the energy per unit eligible gas mass is equivalent to kicks of >10^4 km/s. With 1 that energy stays with the BH and is offered again in later steps, so bursts are delivered to the ISM over time at the capped rate. The reservoir decays on a feedback time-scale, `feedback_time_factor` times the accretion time-scale (t_dyn / `dynamical_time_factor`, on which the accretion disk drains), so the accretion and feedback time-scales are distinct. Each step the gas takes up at most its capacity, summed in the swallow loop with the feedback loop's caps (kick up to |`adaf_wind_speed_km_s`| plus heating up to the ADAF temperature cap; jet particles pay their jet heating first); the reservoir loses min(offered, capacity), which never creates energy. BH_DETAILS gains `EadafRes` (reservoir) and `EadafDecay` (cumulative energy decayed away); with the reservoir `EadafAvail` counts the new ADAF energy and `EadafLostV/T` only the energy that left the reservoir but did not reach the gas (the part of each offer kept in the reservoir is not counted as lost), so new energy = kick + heat + lost + decayed + change in the reservoir. In BH mergers the swallowed BH's last-step new energy is now carried into `EadafAvail`. Needs `adaf_f_quasar_psi` < 0 and `adaf_energy_to_jet_particles` 0 or 1. Restart-incompatible (`bpart` and `black_holes_props` gained fields).
- **`ObsidianAGN:adaf_heat_decoupled_gas` (default 0, unchanged).** In the whole-kernel ADAF mode decoupled winds get none of the ADAF energy, but in s25n256 at z = 1 they are about 40% of the kernel gas of the most massive BHs, mostly stalled or falling back. With 1, decoupled winds in the kernel (not jets, not gas with cooling off; winds are not in FoF galaxies, so only the BH has to be in one) get their kernel-weighted share like the other gas: heated, and with `adaf_kick_all_gas` also kicked. They keep their decoupling timer, stream and launch record (they are not relaunched as ADAF winds, which would recouple them in one step) and are never swallowed or made jets, so ADAF and jet feedback stay either-or. `felig` in BH_DETAILS then includes them. Restart-incompatible (`black_holes_props` gained a field).
- **BH_DETAILS feedback accounting.** Cumulative since formation (summed in mergers): `felig` (eligible fraction of the kernel gas mass, this step), `EadafAvail`, `EadafKick`, `EadafHeat`, `EadafLostV`, `EadafLostT` (the ADAF energy and how it was given or lost at the kick speed and temperature caps; the remainder was not given, e.g. on jet particles), `Ejet` (jet power × dt), `EjetKick`, `EjetHeat`, `MjetKick` (jet energy actually given as kicks at the jet speed, as jet heating not paid by the ADAF energy, and the jet mass kicked); energies in erg, masses in M☉. The split is evaluated in the swallow loop, which runs before the step's ADAF energy is computed, so it uses the previous step's ADAF energy. Restart-incompatible (`bpart` gained fields).
- **`ObsidianAGN:adaf_kick_all_gas` (default 0, unchanged).** In the whole-kernel ADAF mode (`adaf_f_quasar_psi` < 0), each eligible kernel particle gets its kernel-weighted share of the ADAF energy. Decoupled winds and gas with cooling switched off are never eligible. With 0, ISM gas is kicked, at sqrt(2E/m) up to |`adaf_wind_speed_km_s`|, and the energy above that cap is discarded; all other gas is heated, up to the ADAF temperature cap. With 1, every eligible particle is kicked, whatever its phase, and the energy above the kick cap heats the same particle, so it gets both a kick and heating. In s25n256 at z = 1, the kernels of the most massive BHs are about 40% decoupled winds and 15% gas with cooling off, about 10% ISM and about 8% other gas, so with 0 a large part of the energy went into heating warm (~10⁴ K) non-ISM gas. Restart-incompatible (`black_holes_props` gained a field).
- **`ObsidianAGN:reposition_kernel_fallback` (default 0, unchanged).** Repositioning only targets gas within `max_reposition_distance_ratio` softenings (1.0–1.75 kpc at z = 2.5–1 in s25n256) that is not decoupled and has cooling on. Massive BHs clear that region with their own feedback: in s25n256 the median BH above 10⁸ M☉ has 1–3 gas particles there and 25–70% (rising to lower z) have no target at all. A BH displaced in a galaxy merger therefore cannot come back; at z = 1, 10 of the 14 BHs above 10⁸ M☉ that are > 2 kpc off-centre had no target, and the most massive galaxy of one run lost its central BH from z = 2.5 (its BH orbiting at 8–10 kpc). With 1, a BH with no target within that distance uses the lowest-potential target gas in the rest of its kernel instead, with the same check that it only moves to a lower potential than its own. New BH output `NumberOfKernelFallbackRepositionAttempts`. Restart-incompatible (`bpart` gained fields).
- **`ObsidianAGN:virial_temperature_model: 2`, a direct stellar mass → T_vir relation.** T_vir sets the jet temperature and the ADAF heating cap. Model 1 inverts the Moster+13 stellar-to-halo relation, which is very flat at the high-mass end at high redshift (M* ∝ M_h^0.17 at z = 2). Galaxies above that relation therefore map onto enormous haloes. In s50n512 at z = 2, centrals of 10^11.0–11.5 M☉ got haloes 0.9 dex too massive, and those above 10^11.5 hit the 10^16 M☉ limit of the inversion, giving T_vir ≈ 10⁹ K for haloes of about 2×10¹³ M☉. Model 2 uses log₁₀ T_vir = `virial_temperature_logT0` + `virial_temperature_z_slope` log₁₀(1+z) + `virial_temperature_mstar_slope` (log₁₀ M* − 11). The defaults, 6.19, 1.25 and 0.70, are a fit to the central galaxies (M* > 10^10.5 M☉, z = 0–3) of a KIARA s50n512 run, with T_vir from their M200c by the same formula as models 0 and 1; the scatter is 0.12 dex. The same halo-mass floor (6.3×10¹¹ M☉) applies. Like model 1, model 2 falls back to model 0 for BHs without a host galaxy. The fit was made on runs that do not quench their most massive galaxies, so it should be refit once the calibration changes the stellar-to-halo relation. The new `ObsidianAGN:virial_temperature_max_K` (default 0 = none) caps T_vir in all models. Restart files from earlier builds are not compatible (`black_holes_props` gained fields).

### Upstream
- **Upstream SWIFT master merged (2026-12-12, 78757dcca; and 206b6138b): METIS volume-based partition constraints and dry-run exit over MPI** (upstream bf86ae5e0, 5e385c053). New optional METIS/ParMETIS constraint that also balances the volume of the top-level cells per rank (`DomainDecomposition:volume_weights` 1, with `volume_imbalance` the largest domain volume as a multiple of the mean, default 2); off by default. A fresh initial partition after a regrid now uses the repartitioning METIS settings (seed, volume weights); in our zoom-era `space_partition_cells()`. The verbose partition output reports the top-level cells per rank. `--dry-run` with MPI now exits cleanly (it used to abort after MPI_Finalize). Conflicts only with the zoom partitioning (void cells kept). Checked with a 2-rank s3n32 run. Restart compatible.
- **Upstream SWIFT master merged (2026-12-08, 51400fb19): neighbour-loop fix for the symmetric loops** (upstream 8093159e8). The symmetric (type 2) neighbour loops, such as the MAGMA2 force loop, handled a pair of particles at the tree depth of the particle with the smaller smoothing length. At that depth the cells holding the two particles may not touch, so pairs where only the particle with the larger kernel has the other in its kernel could be missed. Pairs are now handled at the depth of the larger smoothing length. This changes results where neighbouring smoothing lengths differ a lot, such as at the edges of dense gas and around winds. The debugging checks now fail with an error when the neighbour counts of the force loop disagree with the exact ones. New test `testNeighbourRecursion`. Restart compatible.
- **Upstream SWIFT master merged again (2026-12-05).** New hydro scheme Fuse-SPH (`--with-hydro=fuse`, upstream's streamlined MAGMA2; our `src/hydro/MAGMA2` is kept and is still the KIARA scheme), new symmetric-matrix and dimension helpers, and the gravity unskip flags are now cleared from a list of flagged cells at the end of the unskip instead of by recursive tree walks in the gravity tasks (our zoom guard in the old `runner_clear_grav_flags()` is no longer needed; upstream's zoom branch does the same). Configure: hand-written vectorisation is now off by default (it only affects Gadget2 hydro), and the CPU flags are chosen by a new table that knows Zen 5/6 (replaces our local Zen 5 patch). On Trillium with gcc 12 this gives `-march=native`, which is `znver4`, as before. Restart compatible for KIARA.
- **Upstream SWIFT master merged** (a546f32c9): force checks use the maximal softening, lossy Nbit compression keeps the sign of the data (new `testCompression`), and minor BH fixes for EAGLE, GEAR and SPIN_JET.

### Bug fixes
- **Zoom runs: gas, star and BH positions in snapshots ignored a mid-run zoom-region shift** (cf45bb7c0). When the zoom region is re-centred during a run, every particle is moved and the snapshot writers undo the shift with `zoom_unshift_pos`; the MAGMA2 gas, KIARA star and Obsidian BH position converters never had that call, so after a shift those types were written in the shifted frame while the dark matter was written in the original one. Output only, the simulation is unaffected. Cluster_320 run_3k re-centred by 16.14 cMpc in y between z = 1.1 and 0.8, so in its later snapshots the gas, stars and BHs are 16.14 cMpc from their dark matter (subtract `ZoomRegion/Shift` from their coordinates to correct); run_7k never re-centred. The FoF catalogue centres are in the shifted frame in all schemes (upstream behaviour; the shift is stored in `ZoomRegion/Shift`).
- **`KIARAFeedback:metal_yield_multiplier` now also scales the total metal yield.** It multiplied the chem5 SNII/AGB yields of the individual elements but not the total metal yield, which is tabulated separately (row 3, the sum of the elements from C on). So the tracked elements grew with the multiplier but the total metallicity (`MetalMassFractions`, used by the cooling, star formation and the metallicity of new stars) did not: in s12.5n128 at z = 0 the gas masses of the tracked elements beyond He summed to 1.47× (multiplier 1.5) and 1.99× (multiplier 2) the total metal mass. Changes results whenever the multiplier is not 1 (the KIARA examples use 1.5): the total metallicity rises by about the multiplier.
- **`BlackHoles:h_max`/`h_min` were never applied** (Obsidian has had them since 632fe0287; the BH ghost in `runner_ghost.c` used the hydro `SPH:h_max`/`h_min`). Now the Obsidian values limit the BH smoothing length; unset (or ≤ 0) falls back to the hydro limits, with the hydro `h_min` following the softening as before. Changes results whenever they are set: in s25n256 (j2, `h_max` 5 ckpc, `h_min` 1.25 ckpc) 13/105 (z = 2), 37/181 (z = 1) and 50/286 (z = 0) BHs above 1e7 Msun had h above `h_max` (up to 88 ckpc), and dense-centre BHs at high z were below `h_min`. Generic file touched (`runner_ghost.c`, under `BLACK_HOLES_OBSIDIAN` only).
- **Obsidian BH merger velocity threshold used comoving distances** (ported from upstream ffd00b355). The escape (or circular) velocity was computed at the comoving separation (or smoothing length) but compared with the physical peculiar velocity, so v² was too small by a factor a: BH pairs had to be 3× slower in v² at z = 2 to merge. It now uses physical distances; this makes mergers easier at high redshift. The remnant velocity is now explicitly the pre-merger centre-of-mass velocity (no change in Obsidian, where the summed mass was already used).

### Outputs
- **Dust size-bin metadata** (8f04bbfe0). The `DustCarbonaceousBinMasses`/`DustSilicateBinMasses` descriptions said the bin radii are in the CoolingScheme group; they are in `SubgridScheme` (`KIARA dust grain-size bin radii [micron]`). A new `SubgridScheme` attribute, `KIARA dust grain-size bin representation`, states that each bin holds grains of a single radius (a pivot, not a range), with grains of other radii split between the two neighbouring pivots conserving mass and number.
- **`SubgridDensities` is now co-moving**, like `Densities`. It was stored physical with a-scale exponent −3, so tools that apply "Conversion factor to physical CGS (including cosmological corrections)" (and ignore "Value stored as physical") got (1+z)³ too high a density at z > 0. Snapshots before this change: divide such values by (1+z)³ (z = 0 is unaffected).

---

<a id="merge-2026-11-27"></a>

## Direct merge — KIARA-RT AGN radiation and hard photon group, vectorised transport, ionizing photon counters, RT fixes, upstream sync (2026-11-27, merge a3a4aaf1b)

Obsidian black holes can now emit KIARA-RT photons, optionally into a dedicated AGN hard group (merge of `rt_agn`, b70a9c5e5); this is off by default. KIARA-RT runs about 1.2× faster: the radiation transport interaction is vectorised. Gas and stars now count the ionizing photons they receive and absorb, so escape fractions can be measured from snapshots (merge of `rt_photcons`, 913ef222e). Fixes: RT photoheating in the uncoupled thermochemistry, radiation lost when gas turns into or is swallowed by a black hole, and radiation energy conservation across MPI ranks. `KIARART:rt_with_galaxy_subgrid` now defaults to 1. Also merges upstream SWIFT master. This merge went directly into `master` rather than through a PR.

> ⚠️ Restart files from earlier builds are not compatible. Fields were added to the RT particle data (`rt_part_data.area_scale` and `flux_ti_begin`, the ionizing photon counters and, in debug builds, the ionizing budget), which change the layout of `struct part` and `struct spart`; `rt_props` gained a field, and with KIARA-RT the Obsidian `struct bpart` gained the radiation it takes over from gas.

### Performance
- **Vectorised M1 face flux in the RT transport** (15f00ab20). The face states of both particles in all photon groups are corrected and their fluxes computed in one AVX operation (`rt_face_state_fluxes()`), the export limit is computed once per pair instead of once per group, and the transport area scale is cached per particle instead of recomputed (with `cbrtf`) for both particles of every pair. On s12.5n256 at z=7.8 the whole run is 1.21× faster from the same restart, with identical particle updates. Energy conservation in the transport is unchanged (debug budget, L6.25 box to z=9: −6×10⁻⁶ of the injected energy). The new closure is also free of the float underflow the old one had at very small radiation energies.

### Changed defaults
- **`KIARART:rt_with_galaxy_subgrid` now defaults to 1** (7834dd2a7). The RT thermochemistry coupled to the KIARA subgrid ISM model is the KIARA standard, and every production parameter file already sets it.

### Bug fixes
- **No RT photoheating with `KIARART:rt_with_galaxy_subgrid: 0`** (7834dd2a7). The uncoupled thermochemistry, `rt_do_thermochemistry()`, computed the photoionization and photoheating rates with zero species densities. The photoionization rates are per atom and were unaffected, but the photoheating rate is a sum over the absorbing species, so it was always zero: gas was ionized but stayed cold, recombined too fast, and ionization fronts stalled (found with the Iliev Test 2 Strömgren sphere). It now uses the particle's species densities, as the subgrid path does. The same applied to the thermochemistry time of `rt_tchem_get_tchem_time()` (used only by the optional cooling-time step limit, which is off). Runs with `rt_with_galaxy_subgrid: 1`, which includes all KIARA production runs, were not affected.
- **Photons lost when gas turns into or is swallowed by a black hole** (744be2c85). A gas particle that seeded a black hole, or was swallowed whole by one, was removed with its radiation (including the energy it had received but not yet applied and its pending stellar emission), and with its energy-budget entries. With KIARA-RT the Obsidian black hole now takes them over, as a new star does from its gas, and hands the radiation to its gas neighbours in its next feedback loop (as pending emission over its time step; a new dependency `black_holes_out` → `rt_in` orders this before the RT step). Black holes that merge pass theirs on. Black holes now also write `IonizingPhotonsInjected`/`IonizingPhotonsAbsorbed` and, in debug builds, `RTDebugEnergyBudget` and `RTDebugEmissionCarry`. Found with the debug energy budget: with 5 seeded black holes the transport column was off by +5×10⁻³ of the injected energy; with the fix it is −1.3×10⁻⁵ (−6×10⁻⁶ without black holes).
- **Radiation energy not conserved across MPI ranks** (072058e40). The copy of a particle on another rank is only refreshed when its cell is sent, so after the particle's RT step ended it still looked active there. The two ranks then disagreed on whether a neighbour took part in an exchange, and so on the exchange time step and on which side applied the flux. Particles now record the start of the RT step their time step is for, and a neighbour counts as active only if its step started with the active particle's. Debug energy budget, L6.25 box without black holes to z=9, 2 ranks: the transport term goes from +3.7×10⁻⁴ to +1.3×10⁻⁴ of the injected energy at 32 threads per rank, and from +6.5×10⁻⁴ to +8.8×10⁻⁵ at 48. A residual ~10⁻⁴ remains with MPI: copies on the other rank don't see the transport update of particles whose step ended inside their neighbours' step. Single-rank runs are unaffected (−3×10⁻⁵, within the run-to-run scatter).

### New options
- **AGN radiation in KIARA-RT** (0d53d7cb6). With `BlackHoles:rt_agn_emission: 1`, Obsidian black holes emit RT photons: their radiative luminosity, capped at `BlackHoles:rt_agn_max_eddington_ratio` (default 1) times the Eddington luminosity, is split into the photon groups with a spectral table (`BlackHoles:rt_agn_table_path`, made with `tools/make_kiara_rt_agn_table.py` from qsosed, cut at 1 keV) and handed to the neighbouring gas each BH step. The ADAF state emits nothing. `BlackHoles:rt_agn_escape_fraction_model`: 0 (default) a constant `rt_agn_escape_fraction` (default 1); 1 the Eddington-ratio-dependent unobscured fraction of Ricci et al. 2017 (f_esc 0.15 below L/L_Edd = 10^-1.5, 0.60 above). Black holes write the cumulative `RTAGNEnergyEmitted`. Off by default. Without the AGN hard group (below) the AGN photons get the cross sections and mean photon energies of the stellar spectrum. A startup message reports the AGN RT settings (c89bf3370). The AGN code first sat partly outside `#ifdef RT_KIARA`, which broke KIARA builds without RT; fixed before this merge (cc5ebda8f).
- **AGN hard photon group** (76d91fcc5). In a build with one group more (`--with-rt=KIARA_5` with the FUV group), repeating the last edge of `KIARART:photon_groups_Hz` (`[1.451e15, 3.288e15, 5.945e15, 13.157e15, 13.157e15]`) adds a group for the AGN photons between 54.4 eV and 1 keV. Only black holes emit into it, and it uses the cross sections and mean photon energy of the AGN spectrum: 121 eV and σ_HI = 2.5×10⁻²⁰ cm², against 55 eV and 1.2×10⁻¹⁹ cm² for the stellar spectrum. With the stellar values, AGN photons in that band were about 2× too many, were absorbed 4–5× too close to the source, and heated too little per photon. The values come from the AGN table (`kiara_rt_agn_qsosed_v2.hdf5`; add them to an existing table with `tools/make_kiara_rt_agn_table.py --add-hard-group`). Builds with 4 groups are unchanged: the transport compiles to the same instructions and the particles are no larger. In the L6.25 debug box with 5 black holes, energy is conserved as with 4 groups (transport −1.8×10⁻⁵ of the injected energy). With 5 groups the last two face states go through the scalar remainder of the vectorised flux kernel, whose closure could produce NaN under `-ffast-math` for a tiny radiation energy and a large flux (F/E overflowing while the limiter factor flushed to zero); this crashed the first s25n256 5-group runs at z = 12.4 and is fixed (f4e2293e0). The vectorised path and 4-group builds are unchanged.

### New outputs
- **Ionizing photon counters** (d6d659b71). Every gas particle carries cumulative counters (in units of 1e50 photons, all groups but the FUV group) of the ionizing photons the stars inject into its radiation and of those absorbed by its gas species and subgrid ISM clouds, written as `IonizingPhotonsInjected` and `IonizingPhotonsAbsorbed`. A star takes over the counters of the gas it forms from, less the radiation it injects again. Differences between snapshots give the escape fraction on any scale, f_esc(<r) = 1 − ΔAbsorbed/ΔInjected (the snapshot flux cannot be used for this). Costs 16 bytes per particle.

### Diagnostics (debug builds only)
- **Ionizing photon budget and optical depth** (e261e716e). With `--enable-rt-debug`, `RTDebugIonizingBudget` accumulates per particle the ionizing photons absorbed by the gas species and by the ISM clouds, the photoionizations asked of crackle, and the net change of HII + HeII + 2 HeIII; `RTDebugMaxTau` is the largest optical depth of an ionizing group over one thermochemistry step. Ionizations (net change plus recombinations) match the absorbed photons to about 10–20%.

### Tests (s25n256, 1 node, to z = 5.5)
- Three runs from the non-RT calibration cal_sl_0: AGN off (4 groups), AGN on with the Ricci escape fraction (5 groups), and AGN f_esc = 1 (5 groups). The first black holes form at z ≈ 7.7. AGN barely change HI reionization (volume-weighted x_HI at z = 7: 0.493, 0.492, 0.486) or the Thomson optical depth (τ_e = 0.0519, 0.0520, 0.0522). They heat the low-density IGM by about 1000–1700 K at z = 5.5 and doubly ionize 18–32% of the helium, against 2.6% from stars alone. The two AGN runs took 6–7% longer than the 4-group run, mostly for the fifth group.

### Upstream SWIFT
- Merged upstream master twice. b821deb6f brings forced double precision in SPHENIX `P_over_rho2` (7a97913ba; SPHENIX only, not used by KIARA). a18a6fd3e brings two speedups in `engine_unskip` (850708d4b: the top-level star formation task is activated once instead of per cell, and black hole unskipping skips cells without active black holes) and per-thread cell buffers in `space_recycle_list()` (4f02c1f4e). The parallel splitting of large top-level cells in that commit conflicts with the zoom-region version of `space_split.c` and was not taken: we keep the serial (zoom) split. Checked in a 2×94³ KIARA run: identical time-steps and energies over 43 steps, all with rebuilds, at the same speed. Restart compatible.

---

<a id="pr-58"></a>

## PR #58 — KIARA_25 example synced with the calibration; example parse fix (2026-11-25, merge 4d5e4f7f9)

The KIARA_25 example now runs the current calibration, and it parses again. There are no code changes, so restart files are unaffected.

### Examples
- **`examples/KIARA/KIARA_25/kiara_25.yml` synced with the current calibration** (8dd91eb42). It now has the s25n256 baseline subgrid parameters, including the newer options (HeII reionization redshift, WN07 t_ff exponent, FIRE (H/H0) wind speed, escape recoupling, cold-jet speed, 64 neighbours for stars and BHs). This also fixes the example's parse failure: a 461-character comment added in 5d93fa0b9 exceeded the parser's 256-character line limit.

---

<a id="pr-57"></a>

## PR #57 — Low-metallicity SF options (PopIII, KMT, cosmic rays), HeII reionization switch, stream-radius recoupling, f_gas jet speed, upstream sort fix (2026-11-25, merge 773edb4b9)

New runtime options from the s12.5n128 / s25n256 GSMF-slope calibration. Every option defaults to off and leaves runs unchanged unless it is set. Of these, the s25n256 baseline (cal_sl_0) uses `HeII_reionization_redshift` 3.5, `recouple_escape_length` 1 and `jet_velocity_cold_km_s` 2000. The cosmic-ray, PopIII and low-Z KMT options were tested and not adopted. Also merges upstream SWIFT master.

> ⚠️ Restart files from earlier builds are not compatible. New fields were added to `cooling_function_data`, `feedback_props`, `star_formation` and `black_holes_props`, which are dumped whole into restart files.

### New options
- **New option `ObsidianAGN:jet_velocity_cold_km_s`** (9efb4cf66), default 0 (off). The resolved jet speed is interpolated in log from `jet_velocity_km_s` at host gas fraction 0 to this value at gas fraction 1, with f_gas = M_gas/(M_gas+M*) from the FOF galaxy. Jet power is unchanged; gas-rich hosts get heavier, slower jets (more subgrid entrainment). Not restart compatible with earlier builds (new field in the dumped `black_holes_props`).
- **New option `KIARAFeedback:recouple_escape_length`** (3cc710659), default 0 (launch kernel, as before). With 1, the escape-time recoupling (`recouple_escape_kernels`) measures crossing times over the initial firehose stream radius, which scales with the galaxy size, for both stellar and BH winds. Recalibrate N when switching. Not restart compatible with earlier builds (new fields in the dumped `feedback_props` and `black_holes_props`).
- **New option: cosmic rays in the subgrid ISM** (a89ed967f), `KIARACooling:cosmic_ray_ionization_rate_MW`, default 0 (off). This is the ionization rate per H atom (s⁻¹) at the Milky Way sSFR (`cosmic_ray_ssfr_MW_per_Gyr`, default 0.027); it scales linearly with the host galaxy sSFR, with an optional cap `cosmic_ray_max_factor` (in MW units). In crackle it ionizes HI and HeI (1.1× per He atom) and heats the neutral gas by `cosmic_ray_heating_eV` (default 10) per ionization. Before this, nothing heated the cold phase of metal-free gas, so the self-enrichment metals cooled it to T_CMB, x_e fell to ~1e-7 and H⁻ (the only primordial H2 route) shut off. Not restart compatible with earlier builds (new fields in the dumped `cooling_function_data`).
- **New option: PopIII stars** (fd00ff8a6), `KIARAFeedback:popIII_max_metallicity`, default −1 (off). This exposes chem5's existing PopIII channel (`zmax3`, previously hardcoded off) together with its IMF: `popIII_imf_slope` 1.35 (Salpeter), `popIII_mass_min_Msun` 20, `popIII_mass_max_Msun` 120, with the Z = 0 SN/HN yields. Stars above 50 M☉ collapse without ejecta, and there are no pair-instability SNe. Below the same threshold (gas + dust metallicity), the WadaNorman and lognormal SF laws use an H2 fraction of at least `KIARAStarFormation:popIII_H2_fraction` (default 1), so metal-free gas can form stars without self-enrichment; the stars it forms get the PopIII IMF. Not restart compatible with earlier builds (new fields in the dumped `feedback_props` and `star_formation`). (fd00ff8a6 aborted at startup any run whose parameter file did not set `popIII_max_metallicity`, because the SF and chem5 code read it with different defaults; fixed in e35585d09.)
- **New option `KIARAStarFormation:lowZ_KMT_metallicity`** (e37ea1e27), solar units, default 0 (off). With the WadaNorman and lognormal SF laws, gas below this metallicity uses at least the Krumholz & Gnedin (2011) H2 fraction evaluated at it (surface density ρ²/|∇ρ|, `clumping_factor_scaling`), as Simba's KMT does with Z′ floored at 0.01. Below ~1% solar, stars form in cold atomic gas (Krumholz 2012), so the crackle H2 fraction no longer gates their formation. Metal-free gas then forms stars above Σ ≈ 70 M☉/pc² (Z′ = 0.01, clumping 30) instead of needing a high self-enrichment floor. The KMT calculation is now a shared helper; SchmidtLaw + `H2_model: KMT` is unchanged. Not restart compatible with earlier builds (new field in the dumped `star_formation`).
- **New option `KIARACooling:HeII_reionization_redshift`** (5ff4deac5), default −1 (off), with `HeII_reionization_width` 0.5. The UVB HeII photoionization and photoheating rates are multiplied by ½[1 − tanh((z − z_HeII)/width)]. An optically thin uniform UVB (FG2011) otherwise ionizes and heats the IGM HeII by z ≈ 4.5 under `self_shielding_method: 4`, well before the observed HeII reionization (z ≈ 3–3.5). Not restart compatible with earlier builds (new fields in the dumped `cooling_function_data` and chemistry data).

### Other
- An optional atomic (non-H2) star formation channel, `KIARAStarFormation:atomic_SF_efficiency`, was added (a62fe6ba3) and then reverted (2d33065d6) within this PR, so there is no net change. In s25n256 it did not raise the sSFR of 10^8.5–9 M☉ dwarfs, which are self-regulated. Instead it boosted the smallest galaxies and lowered the GSMF faint end.
- Corrected the restart-compatibility notes for the options above (b401f087f).

### Upstream SWIFT
- Merged upstream master in 9cb92007f. A tighter upper bound on `dx_max_sort` stays valid when cells are re-sorted in only some directions (7c94f9ab1, with the new unit test `testSortShiftBound`). The multipole check of a single-particle cell skips higher-order terms (f3049a168). Restart compatible: the new fields are in `struct cell`, which is rebuilt on restart.

---

<a id="pr-56"></a>

## PR #56 — KIARA changelog, configure.ac and parameter clean-up (2026-11-23, merge 605dc11f6)

Housekeeping: this changelog, plus two leftovers from earlier merges.

> ⚠️ Restart files from earlier builds are not compatible: a field was removed from the dumped `black_holes_props`.

- **Added `KIARA_CHANGELOG.md`** (667d0bd9e, 3620e7d4f).
- **Resolved leftover merge-conflict markers in `configure.ac`** (b897bf792). They sat in the `--with-subgrid` help string, from PR #38. The help text now lists the options the `case` statement actually accepts.
- **Removed `ObsidianAGN:reposition_central_only`** (b897bf792). It has had no effect since PR #34, and a parameter file that still sets it now gets it reported as unused.

---

<a id="pr-55"></a>

## PR #55 — crackle/feedback/BH bug fixes, wind recoupling, HeII self-shielding, halo T_vir (2026-11-23, merge ddf619d5c)

These are bug fixes from the Nov 2026 KIARA calibration (s12.5n128 / s25n256) in crackle, KIARA feedback/firehose, Obsidian BHs and MAGMA2. The merge also adds options for wind recoupling, HeII self-shielding and the halo T_vir used by the BH feedback.

> ⚠️ Restart files from earlier builds are not compatible. New spart fields come from 796164d66 and new part fields from 08a8b7bdc.

### Bug fixes
- **Photoelectric heating was ~12× too weak** (af2f9179b). KIARA set `photoelectric_heating = 0`, so crackle used a rate that already includes ε·G0 inside the Wolfire+95 form, which applies them again. KIARA now uses mode 2 (γ_h = 1e-24 erg/s).
- **Negative hydro du/dt was dropped by crackle** (e8a725f9b). Adiabatic/PdV cooling of non-ISM gas was lost. The term is now added with no sign test, as Grackle does.
- **The H2 self-shielding column was 2× too large** (cf984b2ab). It counted H nuclei in H2, not H2 molecules (inherited from Grackle). The Sternberg+14 cap now subtracts an atomic layer on both sides.
- **SN dust destruction compounded on every crackle iteration** (d9f17e2f9). It is now applied once per step.
- **Non-ISM dust was sputtered twice** (808375582), once in crackle and again in `cooling_sputter_dust()`.
- **Decoupled and cooling-shutoff gas kept frozen ISM ionization states** (0f60b8d0b).
  - Heated to 1e5–1e6 K while still neutral, this gas held 37% of the box HI in s25n256 at z=0. On recoupling it radiated ~90% of u within ~2 Myr.
  - Its species now evolve at fixed internal energy, via a new crackle `fixed_energy` mode.
- **Existing winds could be re-kicked by nearby stars** (3c97387e4). A re-kick reset their decoupling timer and took launch mass away from star-forming gas.
- **The SFR-weighted launch weight depended on the unit system** (796164d66). It was m(W + SFR). Winds now launch from star-forming gas with weight mW·SFR, as in Simba, or from all eligible gas with mW if no neighbour forms stars.
- **The cold-wind temperature was converted with μ = 0.59** (92493e1f4). It now uses the particle's own μ, so winds no longer start at ≥2× the intended T.
- **The firehose energy caps were not energy-conserving** (6ac579a8d). Capped energy was lost after the partner had already exchanged its share. The caps are removed, since the exchange is already bounded.
- **The MAGMA2 velocity Hessian was contracted with the wrong index** (b580df959). The velocity gradient tensor was also stored gradient-first.
  - The Hessian fix changes the second-order reconstruction term.
  - KH growth (N=64) changes from 3.03 to 2.86. Gresho, Noh and Sod are unchanged.
- **BH repositioning could target past star-forming gas** (560c1d9f8). KIARA marks such gas with SFR < 0, and it may now be hot or diffuse. Repositioning now requires SFR > 0, with a fallback for quenched galaxies.
- **The BH merger radius was in units of h_BH/2.8 (~0.5 h_BH)** instead of the softening (1e14e4c91).

### New features / options
| parameter | default | what it does |
|---|---|---|
| `KIARAFeedback:recouple_escape_kernels` | 0 (off) | Recouples a non-jet wind still (or again) in ISM-density ambient gas after N launch kernel-crossing times (08a8b7bdc). |
| `KIARACooling:self_shielding_method` | 3 | New value 4: HI/HeI as in method 3, plus Rahmati-style HeII self-shielding, so the IGM reionizes HeII (e536c635d). |
| `ObsidianAGN:virial_temperature_model` | 0 | 1 = halo T_vir from host M* via inverse Moster+13, instead of the M_BH fit (0c0528e8c). Output as `VirialTemperatures`. |
| `ObsidianAGN:merger_radius_from_softening` | 1 | Merger radius in softening units; 0 restores h_BH (1e14e4c91). |
| `ObsidianAGN:reposition_min_sf_ngbs` | 1 | Below this many star-forming neighbours, any gas is a repositioning target (560c1d9f8). |
| `KIARAChemistry:firehose_log_energy` | 0 | Diagnostic log of large firehose energy exchanges (c7aa4e10c). |

- **Wind recoupling** (08a8b7bdc). The low-density recoupling test now uses the ambient density of coupled neighbours, not the SPH density, which stuck winds inflated for each other. With N=4 in s12.5n128, decoupled gas at ISM density drops ~10×.
- **RT** (e536c635d). With method 3, HeII no longer absorbs RT photons in the subgrid path. Before, it destroyed them without ionizing or heating anything.
- **SPHENIX with KIARA** (6f6ef7205). The KIARA hooks were ported from MAGMA2, so SPHENIX builds and runs with KIARA.

### Behaviour changes
- **BH mergers use the softening as their radius by default** (`merger_radius_from_softening: 1`).
- **BH repositioning targets only currently star-forming gas.**
- **FOF skips foreign cells whose particles were not received**, with a warning instead of an abort (a1fadfe53). This is a temporary workaround: s25n256 hits it at z≈0.1–1.1.
- **The firehose energy caps are gone**, so results change wherever they used to act.

### Other
- Documented the `adaf_jet_free_energy` assumption; comments only (5d93fa0b9).
- Recommended template settings: `self_shielding_method: 4`, `self_enrichment_metallicity: 1.e-4`, `recouple_escape_kernels: 4.`, `virial_temperature_model: 1`. `thermostat_factor`, `lowz_energy_ramp_*` and `sigma_crit_Msun_pc2` are not read by this code.

---

<a id="pr-54"></a>

## PR #54 — MAGMA2 gradient limiter, direct neighbour counts (2026-11-18, merge 23224c129)

One commit (88184ed4b) that adds an optional MAGMA2 limiter on oversized matrix gradients, lets stars and BHs set their neighbour number directly, and adds two calibration knobs (metal-line cooling factor, separate BH-suppression mass loading).

> ⚠️ Restart files from earlier builds are not compatible. (New `part` fields `force_interaction_count` and `gradient_limited_count`.)

### New features / options
| parameter | default | what it does |
|---|---|---|
| `SPH:max_gradient_ratio` | 0 (no limit) | MAGMA2: a pair falls back to the SPH kernel gradient when \|G_ij\| exceeds this many times the pair's mean SPH kernel gradient. Must be >= 0 |
| `Stars:target_neighbours` | 0 (unset) | Sets the stellar kernel from a neighbour number instead of `Stars:resolution_eta`. Set at most one; if neither is set, the hydro value is used |
| `BlackHoles:target_neighbours` | 0 (unset) | The same for BHs, as an alternative to `BlackHoles:resolution_eta` |
| `KIARACooling:metal_line_cooling_factor` | 1 | Multiplies the Cloudy metal cooling/heating term in crackle. 0 removes metal-line cooling while keeping the tables loaded |
| `ObsidianAGN:suppression_eta_normalization` | `KIARAFeedback:FIRE_eta_normalization` | Mass loading used by BH growth suppression (`suppress_growth` 4 or 5), so the winds can be varied at fixed BH suppression |

- New MAGMA2 snapshot fields `ForceInteractionCounts` and `GradientLimitedCounts`: cumulative counts of coupled force interactions and of those that hit the gradient limiter.

### Other
- `kiara_25.yml`: drops `dust_growth_tauref` and sets `dust_growth_densref` to 2.0e-24 (was 5.0e-24).

---

<a id="pr-53"></a>

## PR #53 — KIARA RT FUV band, G0 from RT and photon conservation (2026-11-16, merge 5abd30c94)

Adds a non-ionizing FUV (Habing-band) photon group to KIARA RT, uses it to set G0 and LW H2 dissociation in crackle, and makes the RT transport, stellar emission and subgrid-ISM absorption conserve photons. This came from the rt_fuv branch, merged straight into master rather than through romeel_dev, and also brought in a batch of upstream SWIFT commits.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **Transport was not conservative** (15d41b9a3). An inactive neighbour got the interface area of every step of a smaller-step active particle; each interface is now counted once per own step. Flux was converted to energy with the scale factor at the time it was applied rather than at the exchange, so inactive receivers got Δa/a less than the sender lost (about 3% of injected energy by z = 9).
- **Radiation was lost or stuck in ineligible particles** (08e13c44b, f76bae273). Decoupled winds and cooling-off particles now hand their radiation to eligible neighbours over their next RT step, conservatively. Stars inject into all neighbours, and a star with no neighbours keeps its emission for the next step. A gas particle turning into a star passes its radiation (including pending transport) to the star. The fraction handed over per RT step is capped at 1, which stops the negative-energy clamp creating energy (a runaway in the FUV runs).
- **RT gradient loop dropped neighbours of large-h particles** (d5e4729be). The RT loop cut-offs used `hydro.h_max_active`, which misses RT-active particles on RT sub-cycles (e.g. decoupled winds). The RT loops now use `hydro.h_max`; the hydro loops are unchanged.
- **Stellar emission injected all at once** (4b8cfc91c). A star's whole-step emission went into its neighbours in one go and left the dense gas within ~kyr, so star-forming gas had G0 10^3–10^4 below the stellar field. Neighbours now hold it as `emission_pending` and add rate·dt of it each RT step. In a 6.25 Mpc/h test to z = 9, G0 summed over star-forming gas went from 2e-4 to 0.3–0.6 of the unattenuated stellar field, with 16% more run time.
- **Untransported emission in the final snapshot** (c0259d37d). The final step has no RT sub-cycles, so its emission sat next to young stars (FUV G0 1e3–1e4 too high). The star time step is now set to zero on the final step.
- **RT crackle instance ignored KIARACooling** (455c00997). ISRF H2 photodissociation and the Sternberg limit were off, `H2_self_shielding` was 4 instead of 3, and dust parameters were hard-coded. The new `cooling_set_crackle_dust_parameters()` is applied to the RT instance after `cooling_init()` and on restart. This changes the results of existing KIARA-RT runs.
- **Huge interface areas at the smoothing-length floor** (c11f72e4a). Areas reached ~1000× those of a sphere, so particles exported most of their radiation every step. Areas are now capped in the exchange too, conservatively, using min(s_i, s_j).

### New features / options
| parameter | default | what it does |
|---|---|---|
| `KIARART:photon_escape_fraction_FUV` | required if a FUV group exists | Escape fraction for the FUV group (72e67739d) |
| `KIARART:dust_opacity_FUV_cm2_per_g` | 9.1e4 | Dust opacity per unit dust mass for the FUV group (9925f6e8b) |
| `KIARART:G0_nH_min_cgs` | 1e-3 | G0 from RT is zero below this n_H, so the IGM gets none (31855229b) |
| `KIARART:FUV_LW_photon_fraction` | 0.208 | LW photon fraction of the FUV band (BPASS, Z = 0.014); scales crackle's Draine-based ISRF H2 rate by 1.84 by default, for RT-derived G0 only (455c00997, 12c66e57e) |
| `KIARART:transport_length_floor_softening` | 1 | Floor the RT transport length at the gravitational softening (15d41b9a3) |
| `KIARART:local_cfl_reduced_c` | 1 | Scale c_red by length_courant/length (floor 1e-3) for softening-floored particles; removes G0 knots in sub-softening particles (15d41b9a3) |
| `KIARART:transport_area_ratio_max` | 10 | Cap on sum\|A\|R/V (sphere = 3) in the exchange, time step and c_scale; replaces the compile-time `rt_area_ratio_max` (c11f72e4a) |
| `KIARACooling:G0_computation_method` | — | New value 8: G0 = E_FUV (c_red/c)/u_Habing from the RT FUV group, inside and outside the subgrid ISM. Stops with an error without KIARA RT or a FUV group (31855229b) |

- BPASS tables are read per band name, one per group. A group 0 entirely below 13.6 eV is the FUV group and uses `Table_FUV` (mean energy 9.18 eV, no cross section). `tools/make_kiara_rt_bpass_tables.py` builds the tables from the BPASS SED grid (72e67739d). With three groups the behaviour is unchanged.
- FUV absorption is dust-only. There is a warm-phase path with (1 − f_cold) of the dust, and a cloud path with covering fraction C and chords of 4R/3 (9925f6e8b, 3b37a9109).
- The effective speed of light c_red·max(1, min(ratio, cap)/3) is used for every energy-density↔flux conversion (G0, absorption, photoionization rates); transport, time step and the flux limiter keep c_red. New snapshot field `RTEffectiveLightspeed` (c11f72e4a).
- Outside the ISM, cooling passes −1 − G0 as crackle's `isrf_habing` (decoded by crackle). With other G0 methods this is still exactly −1 (31855229b).

### Behaviour changes
- `KIARART:ism_cold_cloud_temperature_K` is removed (3b37a9109, e9515cc9a). Subgrid clouds no longer go transparent above 300 K. For FUV, only dust absorbs, independent of subgrid temperature; before, FUV heating could make the ISM transparent (G0 ~ 1e7 in dense gas by z = 6). For ionizing groups, clouds absorb at any temperature over 4R/3 chords, up to their case-B recombination rate α_B n_H,cl² φ V dt. The warm phase stays transparent to ionizing photons.
- The LW factor applies only to RT-derived G0 (method 8). Recipe G0 keeps the assumed Draine rate (12c66e57e).
- The KIARA-RT crackle instance now follows the `KIARACooling` dust/H2/ISRF settings (455c00997, see above).

### Other
- Debug outputs (`--enable-rt-debug` / `SWIFT_KIARA_RT_DEBUG`) for checking photon conservation: `RTDebugPendingTransport`, `RTDebugOneSidedTransport`, `RTDebugTransportAccumulated`, `RTDebugEnergyBudget`, `RTDebugEmissionCarry`, `RTDebugEmissionPending`, plus a rate-limited over-export report (15d41b9a3, 08e13c44b, 4b8cfc91c, f76bae273).

### Upstream SWIFT
- FOF speed-ups (b3d5e935d). `FOF:group_id_offset` is removed (an error if set to anything other than 1). `FOF:min_group_size` must be ≥ 2, and the linking-length and `group_id_default` checks are stricter. Restarting at the end of a run now does a full `engine_rebuild` so FOF works over MPI.
- Mesh potential no longer includes each particle's own smoothed mass; the exact-gravity check adds the self periodic-image term (0fd5a1089).
- Stars ghost-loop and self-recursion improvements, with a debug field `N_density_exact_edge` in EAGLE sparts (4d85fd802).
- Small fixes (d659e0a8a): sign of the spart `x_diff` displacement update in `runner_others.c`, default values of optional I/O fields written at the correct type width, GEAR sink fixes, and configure checks for GEAR sink and star-formation dependencies.
- Distributed mesh send-count loops stop at the first empty bucket (4b3b4ddd6). CI python jobs run in a venv (6547ac217).

---

<a id="pr-52"></a>

## PR #52 — Firehose momentum-exchange fixes (2026-11-12, merge 7c533e9e1)

Three fixes to the firehose wind model: the momentum exchange was being thrown away each step, the ambient sums were used unnormalised with the model off, and streams mixed with dense ISM gas. Also makes the MAGMA2 conductivity alpha a runtime parameter.

### Bug fixes
- **Firehose momentum exchange was discarded every step while its dissipated energy was kept** (a937619c4). Since 781844de5 the velocity change went only into `p->v`, which kick2 resets to `xp->v_full`. Streams therefore never slowed down or recoupled on the Mach criterion, and kept reheating their ambient neighbours: an unbounded energy source that pushed CGM gas out of haloes. The change is now applied to `xp->v_full` and the gpart's `v_full` too.
- **With `use_firehose_wind_model` off, the ambient sums grew without bound and were still used** (f88902d7f). The jet recoupling Mach test used the unnormalised `v_ambient`/`u_ambient`, and decoupled winds got a mixing-layer cooling solve every step, skipped dust sputtering, and reported the mixing-layer time as `CoolingTimes`. The sums are now always reset in `chemistry_init_part` and zeroed after the density loop when the model is off. No change with the model on.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `SPH:conductivity_alpha` | 0.075 | MAGMA2 artificial conductivity alpha, previously the compile-time `const_conductivity_alpha`. Printed at start-up and in snapshots (d8a38d963) |

### Behaviour changes
- **No firehose mixing with ambient gas denser than `firehose_nh_ambient_max_cgs`** (9655d03b6). Before, this parameter only capped the density used for the mixing-layer cooling time, not the exchanged mass. Once the momentum fix was in, ISM-launched streams mixed with dense ISM gas, stalled and recoupled inside the galaxy, which roughly doubled the stellar mass. A stream now crosses the ISM as a plain decoupled wind and mixes only with more diffuse gas. The cap on the cooling density is unchanged.

---

<a id="pr-51"></a>

## PR #51 — Size-resolved dust, WN07 SF-law knobs, AGN-wind diagnostics (2026-11-10, merge a76aaad84)

Brings in the grain-size-resolved dust model from PR #49 (Balu Sreedhar): crackle evolves the size distribution, grains collide in the ISM, and dust moves between particles with its sizes. Also adds redshift/density knobs for the Wada-Norman SF law, wind-speed H(z) options, ADAF/quasar-wind options, and a recoupling log.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **SNe deposited on gas were not conserved** (0a7346cc7, 4107a054f). Gas multiplied a summed SN rate by its own step, so SN dust destruction and SN-based G0 were undercounted or overcounted depending on the step ratio. Split particles also each kept all the SNe. Stars now deposit SN numbers, gas uses them at a constant rate over its step (RT sub-cycles included), and splits share them.
- **Dust in gas that skips the cooling solve was never sputtered** (a562b7ee6). Decoupled non-stream gas and AGN-heated gas with cooling shut off are now sputtered in `firehose_cooling_and_dust()`.
- **Carbon-rich AGB test used C > O by mass** (ddce1c474). It is now C > 0.75 O, i.e. C/O > 1 by number. This changes AGB dust with or without bins.
- **BHs did not accrete dust** (9f7072d4b). Nibbling raised the gas D/G and lost the dust's metals. BHs now take the nibbled fraction of the dust, all of it when swallowing, and include it when seeded from gas.
- **MAGMA2 h could drift towards zero and overflow rho to inf** (803931087). The drift exponent is bounded so that h stays at or above `h_min`, and rho is scaled to conserve rho h^3.
- **WN07 epsc redshift scaling leaked into the BH fuel** (e4446f70c). `dense_gas_fraction` now uses epsc without the a^k factor. In a k=1 test this had made BHs 0.5-0.9 dex smaller at z>=2.
- Sputtering time-scale now uses T in K, so it is correct for any unit system; no change for KIARA runs (aacd841e1).

### New features / options
| parameter | default | what it does |
|---|---|---|
| `--with-kiara-dust-size-bins=N` (configure) | 10 | Grain-size bins per dust material (carbonaceous, silicate). 0 builds without size-resolved dust (90e48ef88, c565e2d1d) |
| `KIARACooling:dust_grain_size_min_micron` / `_max_micron` | 0.001 / 1 | Logarithmic grain-size grid |
| `KIARACooling:dust_grain_sizes_micron` | — | Explicit grid of exactly N radii |
| `KIARACooling:dust_initial_source` | SNII | Size spectrum for dust without a size history (SNII or AGB) |
| `KIARAFeedback:dust_{SNII,AGB}_a0_micron`, `_sigma`, `_p` | 0.1; 0.6/0.47; 0/4 | Li+21 stellar dust source spectra |
| `KIARACooling:dust_coagulation` / `dust_shattering` | 1 / 1 | Grain-grain collisions in the ISM (Li+21; Hirashita & Yan 2009) (397c76b0a) |
| `KIARACooling:dust_grain_density` | 2.4 | Grain material density, g cm^-3 |
| `KIARACooling:dust_collision_velocity_cap` | 1 | Caps grain velocities at this many times the gas velocity dispersion across the kernel |
| `KIARAStarFormation:wn07_tff_exponent` | 1 | SFR per dense gas ∝ 1/(t_ff^q t_ref^(1-q)), q in [0, 1] (c836c921f) |
| `KIARAStarFormation:wn07_tff_ref_density_cm3` | 500 | Reference density for t_ref (rho/m_H) |
| `KIARAStarFormation:wn07_epsc_redshift_exponent` | 0 | WadaNorman epsc × a^k before the [0.001, 0.1] clip (571e7c401) |
| `KIARAFeedback:FIRE_velocity_Hz_exponent` | 1/3 | Power of H/H0 in the wind circular velocity (3c2dfba60) |
| `KIARAFeedback:FIRE_velocity_Hz_max_boost` | 0 (no cap) | Caps the extra factor (H/H0)^(exponent − 1/3) |
| `KIARAFeedback:bh_recouple_log` | 0 | Writes a `BH_RECOUPLE` line per recoupling of a BH-launched particle: type, reason, flight time and distance, speed, n_H, T (2426b9b36) |
| `ObsidianAGN:adaf_wind_min_speed_km_s` | 0 | Whole-kernel ADAF: shares too small for this speed are kicked at exactly this speed stochastically, conserving expected energy (d524f1029) |
| `ObsidianAGN:quasar_wind_kicks` | 1 | 0 skips quasar/slim-disk wind kicks but keeps their mass loading in f_accretion (diagnostic) (47f0f0295) |

- **Size-resolved dust** (3074b15be, 5c6cd4ef6, c5f488b68, 0f573e947, 397c76b0a): each gas particle carries a material × size-bin distribution. crackle grows, shocks and sputters grains by size, and scales the surface processes by the grain-area factor. Dust moves with its sizes through stellar injection, diffusion and firehose mixing. Bins are always rescaled to the element dust masses. New snapshot fields `DustCarbonaceousBinMasses` and `DustSilicateBinMasses`. With 10 bins the gas particle is 1184 B (1024 B without bins). `--enable-crackle-validate` is refused when bins are on.

### Behaviour changes
- Size-resolved dust is on by default (10 bins); build with `--with-kiara-dust-size-bins=0` for the previous single-size model (c565e2d1d).
- The AGB C/O fix changes results with default parameters.

### Other
- Dust unit tests (`testKIARADustGrid`, `testKIARADustSources`, `testKIARADustEvolution`, `testKIARADustCooling`) run in `make check`, plus a sanitizer runner `tests/testKIARADustGrid.py`. KIARA dust documentation added under `doc/RTD` (90e48ef88, d99c7dcea).

### Upstream SWIFT
- Analysis scripts updated for the latest swiftsimio; README/script updates; UNIX line endings enforced (22feb14e4, bdf71da05, 172ccbd71).

---

<a id="pr-48"></a>

## PR #48 — KIARA_25 example, unified SF efficiency, optional photometry (2026-11-04, merge 6a85aa342)

Adds a ready-to-run KIARA example in the EAGLE 25 Mpc low-resolution volume, merges the star-formation normalisation parameters into one, and makes the stellar photometry tables optional.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `Stars:luminosity_filename` | none (now optional) | If missing or `none`, no photometry tables are read and the stars' `Luminosities` field is not written (KIARA stars only). If set, nothing changes (15a067b05) |

- **`examples/KIARA/KIARA_25`** (50bd0f5e9): runs the current KIARA calibration (MAGMA2, KIARA cooling/chemistry/stars/feedback, Obsidian BHs) from the DM-only EAGLE L0025N0188 ICs. Their gas particle mass (1.45e7 Msun) is close to the KIARA calibration resolution. `run.sh` fetches the ICs and the Cloudy table; the chem5 tables are in `examples/KIARA/chem5`. `kiara_25.yml` is meant to follow the calibration.

### Behaviour changes
- **`KIARAStarFormation:star_formation_efficiency` now applies to all SF models** (0409ad91f). It is the efficiency per free-fall time for SchmidtLaw and a multiplier of the model SFR for WadaNorman and lognormal. It is now optional with default 1.
- **`KIARAStarFormation:lognormal_epsilon` removed** (0409ad91f). A parameter file that still has it stops at start-up with a message to rename it, so that an old, unused `star_formation_efficiency: 0.5` is not silently picked up. The WadaNorman start-up message now prints the efficiency.

---

<a id="pr-47"></a>

## PR #47 — Built-in crackle, H2/ISRF and dust physics, Sigma_SFR winds, BH dynamical friction (2026-11-04, merge 72aa91149)

A large merge. crackle is now compiled into SWIFT instead of linking Grackle, and runs directly on the particles. It also adds H2 photodissociation/shielding options, a new G0 method, dust-model corrections, chem5-based wind energy, Sigma_SFR-dependent winds, BH dynamical friction, runtime MAGMA2 neighbour numbers, and a large trim of the particle structs.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **Total metallicity dropped chem5's untracked metals** (3f4511ec4, 9e89a7fdc). Z was recomputed as the sum of the tracked elements after feedback, diffusion, mixing, sputtering, jets and SF, so metals in untracked elements (Na, Al, Ar, ...) were lost from Z and from metal cooling. Z is now tracked on its own: feedback adds chem5's total metal ejecta, it diffuses as its own scalar, firehose exchanges it (`dm_Z_total`), and returned dust adds its whole mass. Self-enrichment also keeps these metals in Z.
- **chem5 SN energy counted twice with `wind_energy_from_chem5`** (905fed8d7). Energy fed to the wind reservoir was also deposited thermally when `use_SNII/SNIa_energy_from_chem5` was set. It now goes to the wind while the star is launching, and is deposited thermally only once the wind is complete.
- **SN dust destruction depended on galaxy-scale density** (3375b25a8). The destroyed dust was 22 Msun/Myr times 1/sqrt(G rho), clearing about 40-200 Msun of gas per SN, roughly 10x below standard estimates, and `dust_destruction_eff` cancelled out. Now uses the McKee (1989) Sedov-Taylor shocked mass, 6800 `dust_sne_coeff` (100 km/s / v_s)^2 Msun, with `dust_destruction_eff` again the destroyed fraction.
- **N and Ne dust grew from self-enrichment seeds** (4c9aacadc). Both are dropped from the dust elements; dust arrays now hold C, O, Mg, Si, S, Ca, Fe.
- **Denormal dust mass overflowed to inf** (4c5102e2d). Dust diffusion, firehose mixing and stellar dust injection now test against `FLT_MIN` instead of 0.
- **Crash at step 0 from foreign `stars_sort` tasks sorting uninitialised sparts** (d94c4ed81). They are now skipped in `engine_skip_force_and_kick()`, and stale foreign stars-sort requests are cleared.
- **MAGMA2 neighbour-number check never ran** (f3c1177fb). It was guarded by an undefined macro. Superseded by 8d935ebc6.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `KIARACooling:H2_isrf_dissociation` | 0 | G0-driven Lyman-Werner H2 photodissociation, self- and dust-shielded (dd7723591) |
| `KIARACooling:H2_isrf_dissociation_rate_cgs` | 3.4e-11 | Photodissociation rate per Habing unit, s^-1 |
| `KIARACooling:H2_dust_shielding_cross_section_cgs` | 1.9e-21 | Dust LW shielding cross-section per H at local D/G (Sternberg+14), scaled by the particle's D/G |
| `KIARACooling:H2_shield_mean_density` | 0 | H2 shielding column at the particle's mean, not cold-cloud, density |
| `KIARACooling:H2_sternberg_limit` | 0 | Limits the cold-phase f_H2 to the column behind the Sternberg+14 atomic layer, returning excess H2 to HI (985b3ce88) |
| `KIARACooling:G0_computation_method` = 7 | — | New G0 mode: f_loc × local SFR-density G0 + (1 − f_loc) × a galaxy-scale field from the host SFR, MW-normalised (9c5ed9f01) |
| `KIARACooling:G0_local_fraction` | 0.5 | f_loc for method 7 |
| `KIARACooling:min_subgrid_number_density_cm3` | 0 (off) | Floor on the subgrid cold-cloud density, rho/m_H in cm^-3; seen by every user of that density (826099c1c) |
| `KIARACooling:dust_oxygen_stoichiometric_cap` | 0 | Caps dust O at the oxides of dust Mg, Si, Ca, Fe; excess back to gas (56383a390) |
| `KIARAFeedback:wind_energy_from_chem5` | 0 | Wind energy budget = chem5 SNII (incl. hypernova) energy + 1.3e51 erg per SNIa, without the metallicity energy boost (a7bdae778) |
| `KIARAFeedback:vwind_sigma_sfr_slope` | 0 (off) | Wind speed × clip((Sigma_SFR/pivot)^slope, min, max), Sigma_SFR from the host galaxy's SFR and SF radius (b6cc4391d) |
| `KIARAFeedback:vwind_sigma_sfr_pivot_Msun_yr_kpc2` | 0.1 | Pivot Sigma_SFR |
| `KIARAFeedback:vwind_sigma_sfr_min_factor` / `_max_factor` | 0.5 / 2 | Clip range of the boost |
| `KIARAFeedback:vwind_sigma_sfr_min_radius_kpc` | 0.25 | Floor on the projected SF radius |
| `KIARAFeedback:vwind_sigma_sfr_eta_slope` | 0 | Mass loading × boost^-eta_slope (2 keeps eta v^2 fixed); needs a non-zero slope (7b399532c) |
| `FOF:galaxy_min_sf_particles` | 10 | Galaxies with fewer SF particles get SF radius 0 |
| `ObsidianAGN:dynamical_friction_model` | 0 | 1: Dubois+13 gas dynamical friction on BHs (as in DARWIN-1) where kernel gas is denser than `df_min_nH_cgs`; repositioning below it (caf7d9547) |
| `ObsidianAGN:df_min_nH_cgs` | 0.1 | Density above which friction replaces repositioning |
| `ObsidianAGN:df_boost_exponent` / `df_boost_nH_cgs` / `df_boost_max` | 2 / 0.1 / 0 (no cap) | Boost alpha = max[(rho/rho_crit)^beta, 1] |
| `ObsidianAGN:df_coulomb_log` | 3.2 | Coulomb logarithm |
| `ObsidianAGN:df_use_dynamical_mass` | 0 | Use the dynamical rather than subgrid BH mass |
| `ObsidianAGN:reposition_radius_from_softening` | 1 | Maximum reposition distance = `max_reposition_distance_ratio` × baryon softening (EAGLE); 0 keeps the h_BH-based radius (6ec21a73e) |

- New snapshot fields: `GalaxySFRRadii` (gas, stars), `GalaxyCentreDistances` (gas), `DynamicalFrictionAccelerations` (BHs); named per-element columns for `DustMassFractions`.
- **Built-in crackle** (fd3b14b17, 1a022f808, a92af28d4, 680ee2641, 8bfbb8751, 5f2bc046b): crackle and the Grackle C it needs are imported into `src/cooling/KIARA/crackle`, with symbols in a `crk_` namespace, and built as `libcrackle`. No external Grackle is linked (`--with-grackle` is ignored for KIARA, and KIARA-RT now requires KIARA cooling). crackle now fills its state straight from part/xpart. UVB rates and units are computed once per step, not per particle.
- **`--enable-crackle-validate[=direct]`** (124f71f7a, b7d2a34e7, 544456cc0): bit-for-bit comparison of the built-in crackle against an external Grackle library, or of the direct path against the field-array path.
- **Compile-time element lists** (e917e2403, 40f3ee9cf): `KIARA_ELEMENTS` and `KIARA_DUST_ELEMENTS` in `chemistry_struct.h` set the tracked and dust elements (any of chem5's 32). Initial abundances of unlisted metals default to zero.

### Behaviour changes
- **MAGMA2 neighbour number is runtime-only** (596f4eef9, 8d935ebc6). The default moved from 114 to 64 neighbours in 3D, and then the compile-time `const_kernel_target_neighbours` was removed. `SPH:target_neighbours` (or `SPH:resolution_eta`) is now the only setting. The slope limiter's eta_crit, the low-neighbour fallback threshold and KIARA's self-shielding length floor (0.516 mean interparticle spacings) are derived from it at run time. Parameter files should use `SPH:target_neighbours: 64`.
- **`KIARACooling:dust_growth_tauref` no longer read** (dd963aa82). The growth time at `dust_growth_densref` is fixed at 1 Gyr. A value of 1 is accepted; any other value stops the run and prints the equivalent densref.
- **BH repositioning radius is again in softening units by default** (6ec21a73e). In an s12.5n128 test to z=2 this gave about 5x more repositions.
- Star per-step dust yield is now stored as float, so results are not bitwise identical (a3f1c1dee).

### Other
- Struct trimming, no physics change (a16cb0a11, 3a0c24157, ab643081c, a3f1c1dee): removed write-only cooling/feedback fields and EAGLE tracking fields; the shear tensor and dZ_dt now share a union; stars get a 48-byte birth-composition chemistry struct. KIARA part goes from 1120 to 992 B, xpart from 160 to 128 B, spart from 800 to 416 B.
- `config.h` is included as `<config.h>` so out-of-tree builds work (9556819bf).

### Upstream SWIFT
- Parallel I/O: fixed pointer advance for non-gas fields with conversion functions (e1a963fa6).
- Tree rebuild condition from the stars' neighbour search altered; more compact `pcell_step` layout (7c7a1bacf, 7a1c598ff).
- More accurate SPH kernels (less premature rounding); driven turbulence terms (`TurbulenceDriving:*`) (c56ca8895, 589892dee).
- Cosmology table-difference operators guarded against negative rounding (707af2e81).
- GEAR chemistry: fractional SN counts passed to the yield setter; GasFreeSinkCells example (d93de34e2, 3a17823da).
- Docs: IsolatedGalaxy README, LaTeX onboarding guide (d2dba1ec2, dc9060572, c71451f8a).

---

<a id="pr-46"></a>

## PR #46 — Jet-recoupling runaway heating fix (2026-10-24, merge f44218be8)

Fixes the energy non-conservation that produced T > 1e10 K gas and dt_min crashes in the s25n256 jet/spin calibration runs, plus build fix-ups after the zoom merge.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **MAGMA2 SPH fallback left ill-conditioned pairs without any force** (888025d1c). `G_ij` and `G_rad_ij` started at 0 and were set in only one branch, so those pairs had no pressure, viscosity, PdV or dh/dt. They now start at `dx`. The fallback is also forced for particles at h_max with fewer than half the target neighbour number (new debug field `LowNeighbourFallbackCounts`).
- **MAGMA2 viscosity could reverse a pair's approach and create energy** (888025d1c). Over one step, viscosity may now remove at most half of a pair's radial relative velocity (`const_viscosity_max_dv_fraction`). The viscous acceleration and heating are scaled together, so pairs stay conservative. The step length comes from a new `dt_kick_therm` field set in kick_extra. The cap binds on about 1e-4 of force pairs.
- **Jet particles recoupled inside dense gas at ~5000 km/s** (888025d1c). After its timer expires, a decoupled jet particle now recouples only below a density or Mach threshold (see below). A z=0.5 to 0 restart test had no runaway: final gas thermal energy 2.9e9, against 1.0e10 without the fixes.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `KIARAFeedback:jet_recouple_nH_cgs` | 0.13 | Expired-timer jet particles recouple only below this n_H (or below the Mach threshold) |
| `KIARAFeedback:jet_recouple_mach` | 10 | Expired-timer jet particles recouple only below this Mach number relative to the ambient gas (or below the density threshold) |

### Other
- Removed the unused "top 10 hottest particles" debug block in `engine_step`, which looped over all gas particles every step (888025d1c).
- Zoom-merge fix-ups: gcc 12 `-Werror` fixes in `serial_io.c` and `zoom_init.c`, whitespace after backslashes in `Makefile.am`, and removal of the dead `src/engine_marktasks.c` (fce860ae7).

### Upstream SWIFT
- Sinks: Boss & Bodenheimer and turbulent collapsing-cloud examples; tracer structs added to the other sink modules (411ef6a00, 4b81bf714).
- Hydro vector interaction functions: argument qualifiers updated (7bc846327).
- Clearer description of the progenitor particle IDs (5b87eb066).

---

<a id="pr-44"></a>

## PR #44 — Obsidian BH spin evolution; H2 across subgrid ISM exit (2026-10-21, merge 28d4bdf9a)

Adds black-hole spin evolution to Obsidian (accretion, warps, mergers, jets along the spin axis, spin-dependent efficiencies) with a set of ADAF spin/jet options, keeps H2 consistent when gas leaves or re-enters the subgrid ISM, outputs crackle's own dust temperature, and fixes the post-snapshot `runner_do_stars_sort` segfaults.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **Segfaults in `runner_do_stars_sort()` after a snapshot** (94a8d2c99). Dumping a snapshot, STF output or restart (with `free_foreign_during_restart`) re-links foreign particles and resets each foreign cell's `parts_rebuild`, but other ranks keep sending counts relative to their own last rebuild, so stars formed since then were counted twice and foreign progeny pointed at the wrong sparts. This could also silently pair the wrong foreign stars with local gas. The engine now forces a rebuild right after the re-linking.
- **DustTemperatures were 2.18x too high** (25b38957d). They came from Grackle's `calculate_dust_temperature()`, whose opacity is per gram of gas while crackle's is per gram of dust. Crackle now returns its own Tdust via the new `grackle_field_data` `dust_temperature` field (also in the RT path). Requires crackle b401986.
- **AtomicHydrogenMasses ignored the cold fraction in the subgrid ISM** (25b38957d). In the ISM the species fractions are cold-phase values, so HI mass is now multiplied by `subgrid_fcold`, as for H2; single-phase gas is unchanged.
- **BH spin-evolution bugs** (0945b1ab0, a5f01ff76). The gas angular momentum accumulation was commented out, so the spin direction never followed the accreting gas and the King et al. (2005) test never triggered. The merger remnant spin now uses Barausse & Rezzolla (2009) Eq. 6 (equal-mass non-spinning merger gives a_fin = 0.69, was 0.009). The merger orbital plane uses the periodically wrapped separation. Spin-up uses the Novikov-Thorne efficiency (thin disks reach 0.998, not ~0.97). The thick/slim-disk warp angular momentum was 2x too large. The redirection time-step is guarded against sine = 0.
- **Spin evolved with reservoir inflow instead of mass reaching the BH** (baa1404cc). With the accretion-disk reservoir the spin did not change while the reservoir drained (35-47% of ADAF growth in tests). It is now evolved after the reservoir step, and the reservoir tracks its Bondi-fed mass (`accretion_disk_bondi_mass`) so `bondi_fraction` refers to the draining mass.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `ObsidianAGN:subgrid_seed_spin` | 0.01 | Spin assigned to BHs at seeding |
| `ObsidianAGN:alpha_acc` | 0.2 | Viscous alpha of the subgrid accretion disk |
| `ObsidianAGN:TD_region` | `B` | Shakura & Sunyaev (1973) thin-disk region (`B` or `C`) |
| `ObsidianAGN:fixed_spin` | -1 (now optional) | If set, all BHs use this spin for radiative and jet efficiencies (spin still evolved as a diagnostic); if omitted, efficiencies follow each BH's evolved spin |
| `ObsidianAGN:jet_launch_dir` | 4 (now optional) | New option 4: bipolar jets along the BH spin axis |
| `ObsidianAGN:adaf_torque_phi_factor` | 1 | Magnetic flux of the torque-fed ADAF inflow relative to a MAD; sets its jet efficiency and spin-down (Bondi share is always MAD) |
| `ObsidianAGN:adaf_jet_free_energy` | 0 | If 1, ADAF jets use the full MAD efficiency for all inflow while spin-down still uses `adaf_torque_phi_factor` |
| `ObsidianAGN:adaf_freeze_spin` | 0 | If 1, ADAF accretion does not change the spin magnitude (direction, sign and merger spins still evolve) |
| `ObsidianAGN:adaf_f_accretion_reference_spin` | -1 (off) | If > 0, the ADAF f_accretion uses the MAD jet efficiency at this spin instead of each BH's; 0.9 reproduces the old `fixed_spin` f_acc |
| `ObsidianAGN:torque_accretion_max_radius_softening` | 0 (whole kernel) | Only cold gas within this many Plummer-equivalent baryon softenings feeds torque accretion and sets the disk direction |

- BH spin evolution (nicolethom: 0e7dc58d4 ... 92d6c09d1; Romeel Dave: bb56a0bb2, a349bd8c1 and above): new `black_holes_spin.h` with thin/slim/thick-disk spin-up, disk warps, King et al. alignment, merger remnant spins, slim-disk jet spin-down (Ricarte+23) and Narayan+22 MAD spin-down for the Bondi share of ADAF inflow; torque-fed ADAF share treated as a thick disk (0.45 L_ISCO). Spin integrated in sub-steps (|da| <= 0.01, dlnM <= 0.05); a retrograde spin spun through 0 flips. Radiative efficiency (Madau+14/Lupi slim-disk fit) and MAD jet efficiency (Tchekhovskoy+10 with Narayan+22 phi(a)) are per-BH. `adaf_f_quasar_psi > 0` requires `fixed_spin`.
- Disk direction follows `torque_accretion_method` gas selection (`angular_momentum_accreting_gas`).
- New BH outputs: `Spins`, `AngularMomentumDirections` (also optional ICs inputs), `RadiativeEfficiencies`, `JetEfficiencies`; spin, jet efficiency and `fbondi=` in BH_DETAILS; spins in BH_MERGER.

### Behaviour changes
- `jet_launch_dir` default is 4 (spin axis) when omitted; `fixed_spin` is no longer required, and omitting it makes efficiencies spin-dependent.
- H2 kept across subgrid ISM exit/re-entry (1e1c3b8f3, 0dbcde685): on exit (cooling, wind launch, BH feedback, full evaporation) only the cold phase's share of H2 and H2+ is kept, the rest returning to HI (+HII for H2+); on entry the carried H2 is assigned to the cold phase (`H2_cold = min(H2/fcold, X_H)`) instead of reset to 0. MolecularHydrogenMasses outside the ISM is now `m x H2` (single-phase). Requires crackle "Evolve H2 outside the ISM".
- `cooling_subgrid_exit()` now performs all ISM-exit resets (`subgrid_temp`, `subgrid_dens` to the physical density, `subgrid_fcold`, `G0`) at all nine exit points; `feedback_recouple_set_flags` takes the xpart (0dbcde685).

### Other
- Removed unused Obsidian disk properties (`mdot_crit_ADAF`, `edd_crit_thick`, `cs_0_ADAF`, `h_0_ADAF`, `beta_acc`, `gamma_acc`, etc.) and `delta_ADAF`; `spec_angular_momentum_gas` replaced (a5f01ff76).

### Upstream SWIFT
- Limit MPI tags to the MPI standard upper bound (ca6ea3d4b).
- Fix gpart bug when a star is inhibited (3be300fb4).
- Documentation of the timeline and time-stepping scheme with figure scripts (bf00bb5ee).

---

<a id="pr-43"></a>

## PR #43 — RT sub-cycling deadlock and photon-conserving transport (2026-10-18, merge f5aebdc4d)

Three KIARA RT fixes: an MPI deadlock in RT sub-cycling, asymmetric pair exchange in the RT transport sub-cell loops, and a positivity limiter that no longer creates photons.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **MPI deadlock in RT sub-cycles from stale RT times on foreign cells** (9b3ba420e). Foreign cells' RT times are only updated from the super level down, so a foreign top-level cell could look RT-inactive while some of its progeny were active. `engine_unskip` and `engine_unskip_rt_sub_cycle` pruned on the top cell, so a send was never activated while the other rank posted the matching recv. This hung s25n256 on 32 ranks around step 1200. The unskip now walks below foreign cells above their super level regardless of RT time (`engine_rt_cell_time_is_stale`). The run that hung at steps 1249/1302/1319 passed step 1890 with the fix.
- **RT transport lost one side of some pairs in the sub-cell recursion** (b42251829). With depth-limited recursion, a pair whose particles live at different levels was exchanged in two non-symmetric calls, and the smaller particle's side was lost when the larger one was not in an adjacent cell (~1.6% of such calls; 5-10% of injected energy created by z=8.5). For `TASK_LOOP_RT_TRANSPORT`, `DOSUB_PAIR2` and `DOSUB_SELF2` now interact all particles at the level where some particle no longer fits the daughter cells and stop recursing there. Pair-level energy exchange is exact to round-off, and a single-rank s12.5n128 run to z=8.5 is 8% faster. The hydro force loop has the same structure (~0.06% momentum loss in such pairs, MAGMA2, z=9) and is left unchanged.
- **RT positivity limiter could still create photons** (efd0eb719). The per-interface cap used stale or incomplete information, so particles exported more than they held and the clamp to zero created energy (up to 4.5x the injected energy in the c05 tests). The cap is now `E V (A_ij / sum A) dt_frac`, where `sum A` is the larger of the last transport step's and this step's gradient-loop interface areas (new `rt_interface_area` helper and `rt_part_data.area_sum_grad` field), `dt_frac = 2^(bin_min - bin_exp)` limits exporters with longer steps, and a particle with no transport-step area yet (e.g. a recoupled wind particle) exports nothing. Clamped energy drops from 0.25-0.74 to <= 0.003 of the injected energy (s12.5n128, `f_reduce_c` 0.05, to z=5).

---

<a id="pr-42"></a>

## PR #42 — KIARA RT transport overhaul and variable reduced speed of light (2026-10-16, merge c2215d710)

Merges the `rt_fix` RT development line and a series of fixes that make KIARA RT conserve photon energy (correct comoving light speed, BPASS metallicities, volume-change and drift corrections, positivity) plus a variable reduced speed of light and a cold-cloud absorption model for the subgrid ISM. Also carries the wind energy-reservoir deficit, a stars-sort check, and debug instrumentation from the `rt_fix` branch.

> ⚠️ Restart files from earlier builds are not compatible.

### Bug fixes
- **Radiation moved a factor a too slowly in comoving coordinates** (0ce1e17a2). The transport updated comoving quantities over a physical step, i.e. light moved at c_red comoving (7-10x too slow at z=6-9). The update is now scaled by 1/a, and the Courant step becomes `a * psize / c_red` with psize the particle volume radius (as GEAR), which is stable at all redshifts and allows ~3-4x longer RT steps at z >= 6.
- **Wrong BPASS metallicity grid** (6d30ac9bb). From the third entry the grid read 0.01, 0.02, ..., 0.4 instead of 0.001, 0.002, ..., 0.040, so stars got the photon yields of a population up to 10x more metal-poor.
- **Radiation exchanged with only part of the kernel** (685c81e84). `rt_check_ineligible` dropped pairs with r > h although the geometry uses the full kernel (kernel_gamma h), removing ~54% of the transport moment: radiation propagated at ~0.46-0.49 c_red (beam test: 7300 km/s for c_red = 15000 km/s; 15100 km/s after the fix). Pairs with decoupled or cooling-shut-off particles remain excluded.
- **Radiation energy created by volume changes, drift and clamping** (7f5e08273, 251f6e449, dcb9e5f3a). The h-based `(h_old/h)^3` rescaling in `rt_init_part` is replaced by `rt_update_volume`, which rescales energy density and flux by `V_old/V_new` right after the new volume is computed in the ghost (no-op for other RT schemes). The non-conservative radiation drift correction in `rt_predict_extra` is removed (it created ~700x the emitted energy by z=8.5 in s12.5n128). RT rates are now zeroed only in the subgrid ISM rather than for all gas with n_H > 0.13, and each face energy density is capped at twice the particle's own; the old behaviour created ~1000x the emitted energy by z=9.
- **Unstable RT time-step and runaway sub-cycling in dense gas** (6edc9ef9f, 73e83c49e, 4d75f58cf). The RT step now uses the particle's accumulated interface areas, `c_red dt sum|A_ij| / (a V) <= CFL`, with 1/10 of the volume-radius crossing time before the first transport step. The area ratio used in the step is capped at 10 and a conservative flux limiter (each interface exports at most `|A_ij| / sum|A|` of the held energy) keeps those particles positive. The transport length is floored at the baryonic softening (s12.5n128 went from ~480 to ~12 RT sub-cycles per hydro step).
- **Wind kicks could overdraw the SN energy reservoir without charge** (f57ea35ec). The reservoir was reset to zero after the last whole-particle kick overdrew it. The deficit is now kept, and the star launches nothing until later SN energy pays it back.
- **Grackle set u directly for all runs after the rt_fix merge** (ee7a77376). `cooling_do_grackle_cooling` gains a `set_u_directly` argument: the RT thermochemistry passes 1 (set u, zero du/dt), `cooling_cool_part` passes 0 (du/dt from the Grackle energy change, as before). The dt_min error message now lists the time-step limits in label order.
- **Stars-sort merge could segfault on missing or stale progeny sorts** (b5e192d00). `runner_do_stars_sort` now checks that every progeny with stars has an allocated, flagged sort and that counts add up, and otherwise stops with an error giving cell, counts, flags, step and time.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `KIARART:f_reduce_c_max` | `f_reduce_c` | Upper limit of a spatially varying reduced speed of light; equal to `f_reduce_c` means uniform c |
| `KIARART:varc_h_ref` | required if `f_reduce_c_max > f_reduce_c` | Comoving smoothing length in `c = c_min (h / varc_h_ref)^varc_alpha` |
| `KIARART:varc_alpha` | 1 | Power of `h / varc_h_ref` (1 gives equal RT time steps for all particles) |
| `KIARART:ism_cold_cloud_temperature_K` | 300 | Subgrid ISM colder than this absorbs radiation through the cold-cloud covering fraction; warmer subgrid ISM is transparent |
| `KIARART:ism_clouds_per_particle` | 1 | Number of cold clouds N per particle; covering fraction `C = N^(1/3) phi^(2/3)` |
| `KIARART:debug_grackle_heat` | 0 | (only with `--enable-rt-debug`) Second Grackle solve without RT heating to compare delivered vs intended heat |
| `KIARACooling:with_radiative_transfer` | 0 | Passes RT rates to Grackle (`use_radiative_transfer`); forces `with_UV_background` to 0 with a warning |

- Variable reduced speed of light (b61f3b29b): the transport now evolves W = (c E, F) so radiation is not reflected where c changes; the GLF solver works at unit signal speed and each particle scales its F flux by its own c. Uniform c reproduces the old scheme to 4-5 digits. The HLL solver is not converted and now errors. New snapshot field `RTReducedLightspeed`.
- Subgrid ISM absorbs only through the covering fraction of cold clouds, over path `L = c_red dt`: absorbed fraction `1 - (1 - C)^(L / 2 R_p)` (7095d6c70).
- New configure option `--enable-rt-debug` (`SWIFT_KIARA_RT_DEBUG`) compiles the per-particle photon energy budget (`RTDebugEnergyBudget`), `RTDebugInterfaceAreaRatio` and `RTDebugGrackleHeat` outputs (7104cfe3c, 43ab9799f, ae4d8b8df, ce7d951ec, 18f6c00a8, 1f4cc528a, 3b724432b).

### Behaviour changes
- KIARA RT results change substantially with default parameters (light speed, BPASS grid, kernel neighbours, time-step, absorption in the ISM, no drift correction).
- KIARA winds: the SN energy reservoir can now go negative, delaying further launches (f57ea35ec).
- `DOPAIR1_BRANCH_STARS` now warns instead of erroring on interacting unsorted hydro cells (from the `rt_fix` line).
- The per-step `[rt-sc]` RT sub-cycle printout is disabled (the guard was changed to `nodeID == -1`).

### Other
- `rt_fix` branch commits (Zhen Xiang, boson112358; 88d8844d1, 6b1771f47, 0f6738901, 32f03db7f, 387f5e7e7, 703a6a419) and 581b728de, 8946c00f6 add debug instrumentation, still present after the merge. MAGMA2 `struct part` gains ~11 kick/drift internal-energy debug fields, `cooling_part_data` gains ~11 debug u/du fields (wind, SN, cooling, chemistry) and `ncool_this_step` (new output `NumberOfTimesCoolingThisStep`), and `engine_step` runs a "top 10 hottest particles" scan of all local gas every step (the print is commented out). `cooling_copy_to_grackle` also overwrites the x-velocity slot passed to Grackle with the particle ID. The RT timestep now also takes the gravity properties (for the softening floor).
  - *Status today:* the "hottest particles" scan was removed in 888025d1c (PR #46). The MAGMA2 debug fields are now behind `MAGMA2_DEBUG_CHECKS`, which is off by default, and the cooling debug fields are gone. The x-velocity slot still carries the particle ID; crackle uses it only as an ID. The stars loop still warns, rather than erroring, on unsorted hydro cells.

### Upstream SWIFT
- Activate hydro drifts with the rt_gradient loop (575193685, 260272c1b).
- Fix missing vertex weight for pairs with a foreign ci in partitioning (7b65164c2).
- Fix typo in `task_overlap` for sink tasks (b538a89e9).
- AGORA feedback reads the old time bin for the feedback time (a73676a6a); GEAR stellar-wind lookup uses absolute Z, updated feedback table names (4d7a5e2ba).
- REMIX base hydro example changes (5f1eb10c3); FLAMINGO/IdealisedCluster example fixes, EAGLE-XL subgrid (be281ba2a, d97d0280e).

---

<a id="pr-41"></a>

## PR #41 — KIARA review fixes, formatting and documentation (2026-10-12, merge e6e4e63bd)

A small clean-up merge: three correctness fixes in KIARA cooling, feedback and RT, plus clang-format and complete doxygen comments across the KIARA, Obsidian and MAGMA2 modules.

### Bug fixes
- **G0 methods 4 and 5 used one step's SN count instead of the SN rate** (f2ab216cd). `SNe_ThisTimeStep` already holds a rate, but G0 multiplied it by the time-step. G0 now uses the rate directly, with `G0_factorSNe` normalised to the MW rate of 0.015 SN/yr in internal units (as `G0_factor2` is for the sSFR). `cooling_compute_G0` no longer takes the time-step.
- **Oxide oxygen used AGB condensation efficiencies for S, Ca and Fe** (fb7d6e52d). Oxygen locked in oxides took the selected (SNII or AGB) efficiencies for Mg and Si but always the AGB ones for S, Ca and Fe. All five now use the selected table.
- **KIARA RT negative-photon check never fired** (4dd5fe7a0). The BPASS table check tested `fabs(x) < 0`, which is never true; it now works. The 2D stellar-emission interpolation called `exit(1)` (or returned 0 for a NULL table), which could leave other MPI ranks hanging; it now calls `error()` with the same diagnostics.

### Behaviour changes
- `KIARAFeedback:dust_boost_factor` default changed from 2 (Simba value) to 1 (fb7d6e52d).
- With `KIARACooling:G0_computation_method` 4 or 5, G0 from SNe now scales with the SN rate rather than the per-step SN count (f2ab216cd).

### Other
- clang-format 20.1.8 (repository style) applied to chemistry, cooling, feedback, rt, star_formation and stars/KIARA, and to Obsidian, MAGMA2 and the `WITH_FOF_GALAXIES` sections of `fof.c`; whitespace only (2c40e4f04, 445819704).
- Complete doxygen documentation (`@brief`, `@param`, `@return`, struct-member comments) for every function and struct in the KIARA modules, with stale or wrong comments corrected; comments only (8d98ce0dc).

---

<a id="pr-40"></a>

## PR #40 — Physics audit: cooling, firehose, enrichment, star formation and Obsidian fixes (2026-10-12, merge dc942619a)

A large set of correctness fixes across KIARA cooling, firehose winds, chemistry diffusion, stellar feedback, star formation, MAGMA2 handling of decoupled winds and Obsidian BHs. It also adds dynamical-friction BH mergers and an ADAF energy ramp. Many fixes change results with default parameters.

> ⚠️ Restart files from earlier builds are not compatible. (New bpart fields `jet_power` and `df_sat_mass`; new `chemistry_part_data` fields `dZ_dust_dt` and `v_ambient[3]`.)

### Bug fixes
- **Cooling: wrong mu and species conventions** (b1b811d24, 2a34765f0, 3b4d41110, 8015de29b). `cooling_convert_temp_to_u` divided by 1/mu, so a T→u→T round trip inflated T by mu² (~1.5 neutral, ~5 molecular). The electron fraction's He terms were 4x too large. The Ca density pointed at the S slot. Si solar abundance was 10x too high. The warm subgrid phase is now assumed neutral atomic (it no longer takes the cold phase's molecular mu). Subgrid pressure balance now includes both phases' mu (up to ~1.9x higher density for fully molecular cold gas).
- **Cooling: subgrid density bugs** (2a34765f0, f6c988b67). `subgrid_threshold_n_H_inv` was applied twice, so the density-dependent cold fraction never activated. The subgrid density is now the cold-cloud density rho u / u_c, used directly by grackle, RT, SF, G0 and birth density. Before, grackle evolved the cold phase at ~(1−f) of it. The grackle density rises 2–10x. SF/G0 densities are unchanged at f = 0.5 and up to 9x higher at f = 0.9.
- **Dust counted as hydrogen** (96a88a1c5). X was recomputed as 1 − Y − Z_gas in five places, ignoring dust. Dust is now subtracted (X + Y + Z + D = 1).
- **Dust sputtering and self-enrichment** (2a34765f0). Sputtering returned M_d(1−r²) instead of M_d(1−r). Self-enrichment dust fractions now sum to 1.
- **Non-finite checks removed by `-ffast-math`** (b32c18f5c, 548624a92). `fpclassify`/`isnan` checks are now exponent-bit tests. Runs that were silently passing NaN/inf to grackle will now stop with an error.
- **Grackle field struct and fixed redshift** (d9db6b388). The field struct is zeroed, `provide_volumetric_heating_rates` defaults to 0, and a user-fixed redshift is no longer overwritten. New-particle cooling fields are initialised.
- **Metal diffusion off by a⁵ and not conservative** (1b02158b7, aecd04962). The kernel term was comoving: ~250x too slow at z=2. The pair term is now symmetric. The fractional-change limiter, which destroyed metals, is replaced by a cap on D. Dust diffuses per element. `max_fractional_Z_transfer` is still read but unused.
- **`local_sfr_density` was comoving** (e72f5994b). It was used as physical in G0 methods 1, 3 and −3, making G0 too low by (1+z)³. It is now physical and includes the particle's own SFR (521855ef0).
- **Firehose mass exchange used Δln(a) as time** (90a40ba0a). Exchange compared Δln(a) with physical timescales, so the growth term usually won and dm was zeroed. It now uses physical time over the longer step of the pair.
- **Firehose exchange physics** (6078d821b, c0ecbcf28, 4140868ad, 8138dbf97). Fixes:
  - Dust was never exchanged.
  - Dissipated KE used delta_m instead of the reduced mass.
  - The recoupling Mach used the step's dv instead of |v − v_ambient|.
  - Evaporation accounting was wrong.

  Mixing is now capped at `max_fmix` of each particle's mass per step on both sides. This replaces the frame-dependent KE limiter. Ambient gas is also entrained in the growth regime (dm > 0), so streams decelerate.
- **Firehose recoupling and time-steps** (23353397a, e55a5e3b2, e55a634e2, 14d3deeb3). Recoupling is now tested every step, not only after an exchange. Decoupled winds get a Courant limit 2 CFL h / (|v − v_amb| + c_s). The `firehose_nh_ambient_max_cgs` cap now applies to the stream density in the mixing layer too. Expiry of the cooling shutoff no longer recouples winds, which had cut Obsidian BH winds short.
- **MAGMA2 coupled to decoupled winds** (9b8e1cafc, d1f27ab1f). Coupled gas no longer includes decoupled neighbours in its velocity/u gradients and limiter bounds. Approaching winds no longer cut its time-step to h / v_wind.
- **Stellar ejecta over the wrong interval and mass budget** (666770a2e, 57b9dbeac, 574569a8d, 85919d30f). Ejecta were computed for the previous step: overlapping intervals re-ejected mass. With that fixed, the 0.5 ejecta fudge factor is removed (an SSP now returns 0.40 by 13 Gyr). There is no yield extrapolation above 40 Msun and no ejecta above M_u2 (0.390 by 13 Gyr). Net AGB yields may be negative. Negative totals are clamped quietly and conservatively (abf72553a).
- **SNII counted twice in N_SNe** (29e576ce4). The count was 0.021 instead of 0.0103 per Msun for Chabrier. SN wind energy and the grackle SN dust rate halve.
- **SN rate on gas accumulated forever** (5e39fd1c5, 3b4340419). `SNe_ThisTimeStep` is now decayed after each cooling step, including KIARA_RT runs.
- **Feedback mass conservation and kicks** (548624a92, 82cd8fdba, 6a2049cb6, 6012b5115, 4a2bbecc0, 9296d1112). Fixes:
  - Ejecta capped by `max_mass_increase_factor` now stay in the star instead of being lost.
  - Kick directions are seeded per gas particle (all kicks from a star went the same way), and the periodic direction is fixed.
  - `hot_wind_internal_energy` was u(1 K), so hot winds never launched (non-firehose runs only).
  - The stream-radius observational cap was compared in mismatched units.
  - The metallicity eta boost now applies to the wind mass.
  - SNIa evaporation energy accounting is fixed.
- **Star formation** (3fb9bb7e4, 34f42c5b9, 1839f867a, b2f9f7f74, 812ef58e3, 85096e57d, 12e7d3c87, af7d91b0e). Fixes:
  - WN07 used a rate 3.4x too low per t_ff (retune `lognormal_epsilon` 0.2 → ~0.06).
  - The lognormal width and t_ff density now follow WN07.
  - The KMT clumping factor was 30 × parameter (900 by default).
  - KMT f_H2 is set to 0 for s ≥ 2 (it was negative before).
  - The last-SF record is kept when eligible gas has zero SFR.
  - New-star displacements were biased toward −x.
  - New stars now include dust-locked metals.
  - The star time-step floor no longer overrides the maximal step.
- **Obsidian accretion, feedback and RNG** (572f2483c). Fixes:
  - Torque accretion methods 0–2 always gave zero.
  - The ADAF redshift scaling now also applies to the jet efficiency and the loadings.
  - Wind speeds had a double km/s conversion.
  - Dynamical-time method 1 used the wrong a exponent.
  - Correlated random numbers are now independent.
  - The Eddington cap is always applied.
  - Mergers now carry the reservoirs.
  - Jets are kicked at v_jet only, with no jet below the ADAF mass limit.
  - The ADAF radiative efficiency is now continuous with quasar mode.
  - Stellar eta suppression used the velocity suppression redshift instead of `wind_eta_suppression_redshift`.
- **FoF galaxy data** (7b8e51da4). Stale galaxy data on ungrouped particles and a stale `specific_sfr` are now zeroed.
- **Output and debug builds** (f31ac2b43, 2a34765f0, 41d82f650, d9db6b388). BH `MetalMasses` wrote garbage components. `HeIMasses` wrote HeII. Several unit flags and descriptions were wrong. The `FIREHOSE_DEBUG_CHECKS`, `OBSIDIAN_DEBUG_CHECKS` and mode-1 builds now compile.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `ObsidianAGN:bh_df_merger_time_factor` | 1 | Factor f on the Chandrasekhar dynamical-friction time for a secondary BH sharing a FoF galaxy with a more massive BH. After t_df the secondary is moved toward the primary and merged by normal swallowing. ≤ 0 disables (3fb2c3c3e). |
| `ObsidianAGN:bh_df_sink_fraction` | 1 | Fraction by which separation and relative velocity shrink each time t_df elapses; the clock then restarts. ≤ 0 disables (0d96c4f48). |
| `ObsidianAGN:adaf_energy_ramp_width` | 0 (no ramp) | Multiplies the ADAF heating/kick energy by min((M_BH/M_limit − 1)/width, 1). 1 matches the jet ramp (239af5df4). |
| `ObsidianAGN:adaf_max_coupling` | `adaf_coupling` | Upper limit on adaf_coupling·(1+z)^adaf_z_scaling (572f2483c). |
| `SPH:initial_temperature` = −1 | — | New value: start gas at T_CMB(z_begin) (cosmological runs only) (816baadfd). |
| `FOF:cold_gas_temperature_threshold`, `FOF:cold_gas_n_H_threshold_cgs` | 1e5 K, 0.13 | Now used: galaxy gas mass is cold dense ISM gas, excluding winds, instead of star-forming gas (7b8e51da4). |

- BH-driven winds now get a firehose stream radius, so mixing and entrainment apply to them (521ad5470).
- Obsidian reports the kinetic jet power (new bpart field `jet_power`).

### Behaviour changes
- Nearly all fixes above change results with default parameters. The largest effects come from subgrid/grackle densities, the halved N_SNe, the removed 0.5 ejecta factor, the 3.4x WN07 rate, the KMT clumping (900 → 30), physical metal diffusion and G0, and working firehose exchange/recoupling.
- `KIARAFeedback:SNe_smoothing_time_in_Myr` is now used (read by cooling). The default 0 drops the rate after one step.
- `KIARAFeedback:minimum_galaxy_stellar_mass_Msun` is read by the BH model regardless of `suppress_growth`.
- Removed: `KIARAFeedback:eta_suppression_factor_floor` and `KIARAFeedback:galaxy_particle_resolution_count` (never used) (5aeab63e4).

### Other
- Performance: the run-time grackle cooling time is computed only for firehose streams. `CoolingTimes` is computed at snapshot time (88a5e8379). Ambient sums are cheaper, and D = 0 in the IGM skips diffusion (bb79afff5). The Smagorinsky |v| cap is dropped (521855ef0). Heap allocation is removed from the grackle driver.
- An unused KMT calculation is added to cooling (f9b5ee6e5). A call signature is synced with the main repo (1082dd638). The stale `black_holes.h.rad` copy is removed.

### Upstream SWIFT
- Tracer properties are updated when splitting particles (a7fe7ab7b). The gravity epsilon check and its docs are updated (db37e9806).

---

<a id="pr-38"></a>

## PR #38 — Upstream sync with Obsidian accretion/jet rework, FIRE G0 fit and FOFGalaxyIDs (2026-10-08, merge af317b618)

Mostly a sync with upstream SWIFT master (TREECOOL cooling, GEAR BH model, FOF overflow and MPI fixes). The KIARA changes are mainly in Romeel Dave's merge commits 0d2fc2f00 ("Fix merge conflict … GEAR BH model") and 980c791c3 ("… TREECOOL cooling module"), not in standalone commits: Obsidian accretion/jet logic, the KIARA G0 and dense-gas-fraction handling, and dust bookkeeping. The merge message says the PR includes a segfault fix but does not name the commit.

> ⚠️ Restart files from earlier builds are not compatible. `bpart` loses `gravitational_ngb_mass` and `num_gravitational_ngbs`, and the KIARA `cooling_part_data` loses `SNe_ThisTimeStep` (0d2fc2f00).

### Bug fixes
- **ADAF coupling redshift scaling was never applied** (980c791c3). The `min(pow(1+z, adaf_z_scaling), 1)` result was thrown away. The scaling now applies when `ObsidianAGN:adaf_z_scaling` > 0 and is capped at 0.2.
- **Dust mass was not divided when a gas particle was split** (0d2fc2f00). `cooling_split_part` now divides `dust_mass` by n, like `radiated_energy`.
- **Dust condensation did not reduce the star's total ejecta metal mass** (0d2fc2f00). `feedback_dust_production_condensation` now works on `sp->feedback_data.metal_mass` directly, subtracts the condensed dust from `total_metal_mass`, and stores the total new dust in `delta_dust_mass[0]`.
- **Fatal errors turned into warnings in KIARA feedback** (0d2fc2f00). An invalid enrichment weight `Omega_frac` now gives a warning and no feedback to that particle, instead of an error. Negative stellar ejecta and negative ejecta metal masses are now warned about and set to 0. "DUST EXCEEDS MASS" is now a warning, triggered at a dust mass above 0.2 m_gas, instead of an error at a dust mass above m_gas.
- **`FOF:seed_black_holes_enabled` was required even in builds without black holes** (ee1b064f8). It is now forced to 0 under `BLACK_HOLES_NONE`.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `ObsidianAGN:lum_thresh_always_jet_1e45_erg_s` | 0 (off) | Existing option with new meaning. 0 now means off (threshold FLT_MAX). A negative value gives a threshold of \|value\|·10^max(2−z,0), so the threshold rises at low z. Above the threshold a slim-disk BH also launches jets (980c791c3). |
| `ObsidianAGN:dynamical_time_factor` | 0 (off) | Default changed from 1. Stored internally as its inverse. The accretion-disk reservoir (mass fed to the BH over this many dynamical times) is now used only when the value is > 0; before, it was always on (0d2fc2f00). |

- **FOFGalaxyIDs**: builds with `WITH_FOF_GALAXIES` write the snapshot field `FOFGalaxyIDs` ("ID of the baryonic galaxy") instead of `FOFGroupIDs`, for gas, gpart, sink and star particles (46283e8d4).
- **New FIRE-based G0 fit**: `G0_computation_method` 6 uses the D. Salim 5 Aug 2026 fit. It depends on t_ff from the subgrid density, T_warm and the electron fraction, and blends linearly between low-z and high-z forms for 4<z<5. G0 methods 4 and 5 (SN-rate based) are enabled again and read `feedback_data.SNe_ThisTimeStep` (0d2fc2f00).

### Behaviour changes
- **Obsidian gas eligibility** (980c791c3). A new `black_hole_gas_is_eligible()` is used in both swallow and feedback. It skips decoupled or cooling-shutoff gas, BHs with no galaxy or no neighbour gas, and gas in a different galaxy. The boundness cut (u_kin > u_pot) is gone, and feedback now also requires the gas to be in the same galaxy.
- **Obsidian accretion** (0d2fc2f00, 980c791c3):
  - `ngb_mass`/`num_ngbs` now count every neighbour in the density loop, replacing the separate gravitational counters.
  - Torque method 3 now tests `cold_gas_mass > 0` instead of `galaxy_mgas > 0`.
  - Hot/cold gas classification ignores decoupled and cooling-shutoff gas.
  - The ADAF `f_accretion` is now recomputed each call as 1/(1+2ε_jet(c/v_jet)²), using the jet subgrid velocity. The local a-rescaling for negative `jet_subgrid_velocity_km_s` is computed but not used.
- **Obsidian jets and kicks** (0d2fc2f00, 980c791c3). Jet velocity is now added to `v_kick` instead of replacing it. `ObsidianAGN:quasar_lum_thresh_1e45_erg_s` (outward quasar blowout above a luminosity) has been **removed**. Gas kicked or heated by AGN now has `dense_gas_fraction` set to 0.
- **KIARA star formation** (0d2fc2f00). The KMT H2 calculation moved inside the Schmidt-law SFR and no longer requires s<2. KMT now raises an error with any other SF model. The separate Grackle-H2 `dense_gas_fraction` branch is gone, so Schmidt-law SF uses 1 for non-KMT models. WN07 stores `dense_gas_fraction = min(f_c·ε_c/0.01, 1)`.
- **KIARA chemistry**: the diffusion coefficient is set to 1e-10 in gas below the mean baryon density (980c791c3).
- **BH_DETAILS output**: added `MBHold` and removed `mngb`. The torque rate is now printed multiplied by `f_accretion` (0d2fc2f00).

### Other
- Debug output: more detail in the low chemistry-timestep message (later commented out). New MAGMA2 "LOW COURANT/KICK TIMESTEP" warnings when dt_min < 1e-10. Obsidian BH_KICK/BH_HEAT diagnostics moved under `OBSIDIAN_DEBUG_CHECKS` and hard-wired to one BH id (0d2fc2f00, 980c791c3).
- Merge leftovers on master:
  - Unresolved `<<<<<<< HEAD` / `>>>>>>>` conflict markers remain in the `--with-subgrid` help string in `configure.ac`. *Fixed in b897bf792.*
  - `part.h`, `hydro.h`, `hydro_io.h`, `hydro_parameters.h` and `debug.c` gain `MAGMA_SPH` branches for the `src/hydro/MAGMA` scheme. `configure` has no option that selects it.
  - Upstream conflict resolutions in `space.h`, `fof.c` and `configure.ac` (825104867, 7bb15e5a0, b821ca74f).

### Upstream SWIFT
- **New physics/models**:
  - TREECOOL primordial cooling, Katz+96 (3de99061f), with parameters `TREECOOLCooling:TREECOOL_file`, `rapid_cooling_threshold`, `UV_background_start_redshift`, `with_Compton_cooling`, `log10_T_min/max`.
  - GEAR black hole module and `--with-subgrid=GEAR-BH` (9fda2098e).
  - AGAMA external potential, `--with-agama` (7d69828db).
  - AGORA CMB floor, `GrackleCooling:agora_cmb_temperature_floor` (20deec551).
  - GEAR feedback tracers and other GEAR fixes (f5d714cd6, 2ab96996d, 821767233, ccef0f8a1).
- **Correctness/MPI**:
  - FOF overflow fix with custom MPI ops (f4545acaf).
  - Particle-buffer alignment in `proxy.c` (fec059aa7).
  - Hydro sort-array races and limiter locks (aa9c871db).
  - Recompute h_max after limiter unpack (3f08ddded).
  - Star-resort activation depth (dba956ba6).
  - Lock release in stars subset pair (9aa2ff884).
  - Non-periodic gravity interaction counts and faster pair walks (3fb916aee, 098cc9697, d982a70af).
  - Negative time steps removed (f36a024ac).
  - `MPI_BYTE`/`MPI_BOR` in place of `MPI_CHAR`/`MPI_MAX` (e8a174bbf).
  - Spin-hint locks (6f96466a1).
- **Sinks/SF (GEAR)**: e.g. 9e8b7a48c, 124a3cea5, a58ba5000, 50d567668, e730d13e1, 15acd82e7, 6e06c5605.
- **Input validation**: early checks on parameter, file-name and buffer lengths, lightcone/Ewald file errors, CFL/eta/EAGLE parameter checks, and comm-buffer allocation checks (4707b95b0, de319c5ca, 1f40efe76, 449ebbf09, d347cf647, 8221e7469, 931fd6e5f, and others).
- **Docs/tests/build/examples**:
  - `parameter_example.yml` completed (446ab121d).
  - Out-of-source test fixes (ba4b1ff05, aa59c9d12, and others).
  - HBT-HERONS example and DMO-flag removal (f66067764, 9cc766972).
  - Nbit filter for long longs (3aef509bd).
  - AREPO metal-advection and Balsara–Kim examples (e53e77896, 5e5bfba4d).
  - Snapshot-trigger policy gates (c523cf508).

---

<a id="pr-37"></a>

## PR #37 — Startup smoothing-length depth fix (2026-07-30, merge 6308b70f2)

A single upstream SWIFT fix for startup smoothing-length sanitisation.

### Upstream SWIFT
- When a gas or star particle's `h` is reset at startup (h = 0 or h > upper_h_max), its `depth_h` is now set to the cell depth so the two stay consistent (257b62373).

---

<a id="pr-36"></a>

## PR #36 — Obsidian AGN wind rework, SF-gas FoF galaxies, new FIRE G0 fit (2026-07-30, merge 2ae14470c)

One KIARA commit (1c49330c8) reworks the Obsidian AGN wind speeds and ADAF kicks. It also removes central-BH tracking, restricts FoF galaxy gas to star-forming gas, and replaces the FIRE-derived G0 fit. The rest is an upstream SWIFT sync.

> ⚠️ Restart files from earlier builds are not compatible. The `is_central_bh` field was removed from `bpart`.

### Bug fixes
- **ADAF energy injection could divide by zero** (1c49330c8). Energy is now injected only when `adaf_wt_sum > 0`.
- **Limiter sort-index guard bound was too loose** (1c49330c8). An index is now flagged out of range above `nparts_total/8`, instead of above `nparts_total`.

### New features / options
| parameter | default | what it does |
|---|---|---|
| `ObsidianAGN:adaf_decouple_time_factor` | 0 | Decoupling time for ADAF winds. It was previously hard-wired to 0. |

- **Variable (Simba-like) wind speed now also works for ADAF mode** (1c49330c8). Each mode with a negative wind-speed parameter (`adaf_`, `quasar_`, `slim_disk_wind_speed`) uses the variable M_BH-dependent speed. A positive value is used as a fixed speed. Δlog M_BH is floored at 0. The speed is floored at `minimum_v_kick_km_s` and capped at |`jet_velocity`|. The speed is stored in `bp->v_kick` for all states, including ADAF (it used to be zeroed in ADAF).

### Behaviour changes
- **ADAF kicks are probabilistic** (1c49330c8). A particle is kicked with probability `ObsidianAGN:adaf_kick_factor`, and a kicked particle is not heated. Otherwise it is heated. With a negative `adaf_wind_speed`, the kick speed is min(√(2E/m), |`adaf_wind_speed`|). The old split of energy between kick and heat, and the jet ramp on the ADAF speed, were removed.
- **Cooling shutoff is now `factor × min(t_sound, 10 dt)`, not `factor × min(t_sound, dt)`**, in all AGN modes (1c49330c8).
- **Every particle touched by BH feedback leaves subgrid-ISM mode**, not only kicked ones. Dust is destroyed only in jet particles, no longer in all ADAF-heated gas (1c49330c8).
- **Jet-velocity scaling with BH mass is normalised at 10⁹ M☉** instead of 10⁸ M☉ (`jet_velocity_scaling_with_BH_mass`) (1c49330c8).
- **Quasar/slim-disk decoupling-time assignment removed from the kick loop** (1c49330c8).
- **FoF galaxy gas includes only star-forming gas** (`WITH_FOF_GALAXIES`) (1c49330c8). This applies to the galaxy gas mass, the SFR, the maximum density and the densest-particle position.
- **Central-BH tracking removed** (1c49330c8). `is_central_bh` and the FoF most-massive-BH reduction are gone. `ObsidianAGN:reposition_central_only` is still read but does nothing.
- **New FIRE-derived G0 fit** (`KIARACooling:G0_computation_method = 6`) (1c49330c8). log G0 = log t_ff[Myr] + 3.18·log(log T + Z) − 3.76 + 3.37·exp(−0.173·log v_pot²)·min(1+z, 4). The ad hoc redshift factor and a floor of 100 km²/s² on the potential are new. T is capped at 1000 K and Z floored at 10⁻⁶.

### Other
- Added a `BH_FEEDBACK` debug message for BHs above 10⁸ M☉. The BH log line now includes v_kick (1c49330c8).

### Upstream SWIFT
- Proxy tags exchange (928e48372). DMO runs skip the sort-freeing loop, which is now timed (c049a817b).
- GEAR sinks: bug fixes and clean-up (511a16c90), softening updated on swallowing (692613465), newborn stars use smoothed density/u (ac9b42f05). GEAR added to CI (d7adc1946).
- Averaged output quantities are kept non-negative (e06f6eb31). Compression filters are checked before use (c7faf52c0). Trigger override is no longer recorded on restart (05f01d3d4).
- `cycle.h` updated, now with RISC-V support (9723bd670).
- Examples: idealised-cluster ICs (122e70b55), GEAR/AGORA script clean-up (764567688), Isolatedgalaxy_nfw_mn typo (1d3c892b4), gresho2d plotting (b8ddcc525).
- Contributor Covenant code of conduct adopted (dfc3ae93a). `.gitignore` updates (73902900f, 90030c447).

---

<a id="pr-35"></a>

## PR #35 — Cooling-shutoff follow-ups and BH repositioning by galaxy mass (2026-05-13, merge c88b100dd)

More cooling-shutoff fixes, a galaxy stellar-mass condition on BH repositioning and swallowing, and a workaround for a crash in `part_is_inhibited`.

### Bug fixes
- **Crash from out-of-range sort indices in the limiter loops** (7dfe7285b). New `check_part_sort_index` guard: an out-of-range index is replaced with 0 and a warning is printed. The commit calls this a "kloodgy" workaround, not a root-cause fix.
- **Cooling-shutoff edge cases** (db696078b). `dt` is added to the shutoff timer only if the timer was actually set. The timer is zeroed when a wind particle recouples. Particles with cooling shut off now skip the subgrid-ISM property update, as decoupled particles already did.

### Behaviour changes
- **Slim-disk mode now also shuts off cooling**, using `ObsidianAGN:quasar_cooling_shutoff_factor` (db696078b).
- **`ObsidianAGN:adaf_cooling_shutoff_factor` default changed from -1 to 0** (db696078b).
- **BHs reposition only onto gas in a galaxy of the same or larger stellar mass** (db696078b). A BH is repositioned onto, or swallowed by, another BH only if that BH sits in a galaxy of the same or larger stellar mass (7dfe7285b).
- **Snapshot fields** (7dfe7285b): `SubgridColdISMFraction` renamed `SubgridColdFraction`. The `IonMassFractions` field (non-RT builds) was removed.

### Other
- Debug-message frequency reduced and some warnings toned down (7dfe7285b).

### Upstream SWIFT
- Optional fixed METIS/ParMETIS seed for reproducible debugging (53aa2eebf).
- Corrected the rounding tolerance in the particle-position check for the limiter case (1c72788ec).
- New Balsara–Kim example driven by stars (7b501394a). makeIC scripts updated for the new swiftsimio writer (72659dfda). coolingHaloWithSpin test script fix (57b5d3312).
- Python formatter version bump (06c361ed5).

---

<a id="pr-34"></a>

## PR #34 — AGN cooling shutoff for all modes (2026-05-05, merge 11056dfb3)

Applies the cooling-shutoff timer to all AGN feedback and makes it count down correctly. Also tightens which gas BHs reposition onto and receive feedback from.

### Bug fixes
- **The cooling-shutoff timer only counted down for decoupled particles** (a888206a9). `feedback_recouple_part` now decrements `cooling_shutoff_delay_time` every step for any particle with the timer set, and clamps it at 0. Decoupling and recoupling are handled separately inside the same routine. When a BH sets the timer, `dt` is added because the first decrement happens immediately, so the shutoff lasts at least one step.

### New features / options
- New snapshot field `CoolingShutoffTimes`: time left with radiative cooling and heating switched off (a888206a9).

### Behaviour changes
- **Cooling shutoff by AGN mode** (a888206a9). ADAF-heated gas uses `ObsidianAGN:adaf_cooling_shutoff_factor` and quasar-mode gas uses `ObsidianAGN:quasar_cooling_shutoff_factor`.
- **BH repositioning and feedback skip non-cooling gas** (a888206a9). Repositioning ignores particles that are decoupled or have cooling shut off. It also targets only star-forming gas (SFR > 0). BH feedback is not applied to decoupled or cooling-shutoff particles.
- **`ObsidianAGN:reposition_central_only` no longer has any effect** (a888206a9). The check was removed from the repositioning code, though the parameter is still read.
- **Grackle `H2_self_shielding` changed from 4 to 3** in the KIARA cooling initialisation (a888206a9).
- The firehose chemistry interaction now calls `hydro_diffusive_feedback_reset` on the receiving particle, imposing maximal viscosity (a888206a9).

### Upstream SWIFT
- Added a missing sink condition when deciding whether hydro tasks can be split further (1250eb20c).

---

<a id="pr-33"></a>

## PR #33 — Upstream SWIFT sync (2026-05-04, merge 5e09e5436)

Brings in upstream SWIFT fixes only. No KIARA-specific changes.

### Upstream SWIFT
- Matrix inversion is scaled by the rms so it stays stable when values are small (35228607b).
- `cell_can_use_mesh` is now robust to floating-point errors (0c4e25cf0).
- The power-spectrum fold-factor check runs only when Nfold > 1 (b9beb8f9d).
- Removed duplicated sink logic in `runner_time_integration` (f263b0b05).
- Examples: `pre_supernovae_efficiency` renamed `stellar_winds_efficiency` (0a8ddc8b3); stellar-winds example initial temperature updated (4b9b720d4).
- Documentation link fixes (0e33c4e7c).

---

<a id="pr-32"></a>

## PR #32 — Initial KIARA model import: MAGMA2, KIARA cooling/chemistry/feedback, Obsidian BHs, KIARA-RT (2026-04-26, merge 1b3186832)

First merge of the KIARA galaxy-formation model into master. It rebases the model from the old `romeeld/swiftsim` fork (MAGMA2 hydro, KIARA chemistry/cooling via Grackle/crackle, KIARA stars/star formation/firehose feedback, Obsidian black holes, an experimental KIARA-RT module). It then adds five months of fixes and tuning on top: BH accretion, AGN wind speeds, the G0 (ISRF) models and snapshot I/O.

> ⚠️ Restart files from earlier builds are not compatible. The merge adds new `part`/`xpart`/`spart`/`bpart` fields for the new modules.

### Bug fixes
- **MAGMA2 conduction term differed between symmetric and non-symmetric loops** (8e9c9a209). `du/dt_cond` is now computed the same way in both.
- **Recoupled wind particles were put back onto the timeline a second time** (94d52f705). They are already on it, so the extra re-insertion was removed.
- **u↔T conversion used the wrong mean molecular weight** (e6fa93ca9). `cooling_convert_u_to_temp` and the inverse now compute μ from the tracked species fractions (HI, HII, H⁻, He, H2, e⁻). The old fixed-helium formula is gone, and the inverse was corrected from `T·μ·f` to `T·f/μ`.
- **Snapshot `Temperatures` used the wrong conversion** (eb856a5c1). Output temperatures now come from the physical internal energy and the particle's electron fraction via `cooling_convert_u_to_temp`.
- **`cooling_sputter_dust` skipped hydrogen when looping over elements and mis-accumulated total metallicity** (278384346). The loop now starts at element 0, skips H/He explicitly, and adds each metal to `metal_mass_fraction_total`.
- **BH seeding with FoF galaxies used halo mass instead of stellar mass** (76b4997c2). With `WITH_FOF_GALAXIES`, the seeding threshold is now compared with the group stellar mass.
- **`lum_thresh_always_jet` was applied only at kick time, not to the BH state** (781844de5). A BH above the luminosity threshold now switches on its jet in the state logic. The forced `jet_prob = 1` in the interaction loop was removed.
- **Firehose mixing used `xp->v_full` instead of `p->v`** (781844de5). KIARA chemistry and firehose exchange now use and update `p->v`.
- **Inconsistent "cold gas" definitions in BH accretion** (476cd27d0, c233d33b7, 8e86bdea8). Cold and co-rotating gas masses now use one definition. With the subgrid ISM, only `subgrid_fcold × dense_gas_fraction` of each neighbour counts (it was the H2 fraction). The `cold_disk_mass` field was renamed `corot_gas_mass`.
- **Duplicate `hydro_prepare_gradient` definition in MAGMA2** (d7556e205, c233d33b7). Removed, and the function was restored to its original layout.
- **Configure bug** (9f062f958), plus `subgrid=KIARA` compile fixes, static-function and Obsidian debugging-check fixes, and a build fix for hydro-only configurations (e5dabe62e, 008761e88, 9b1999be9, e40834248, 9726edee4, 2ffd4e01d, f4637aa60).

### New features / options
- **New subgrid physics modules**: MAGMA2 SPH (`--with-hydro=magma2`), KIARA chemistry (firehose wind–ISM mixing), KIARA cooling (Grackle/crackle with subgrid ISM, dust, H2 and G0), KIARA stars and star formation, KIARA feedback (decoupled winds with recoupling), Obsidian black holes, and KIARA-RT (f0e6d35c2, ac97b179b, e43a18d7c, 632fe0287, d03df6f9e, 0e8f3027d).
- **New configure options**: `--with-subgrid=SIMBA|KIARA|KIARART`, `--with-subgrid-black-holes=Obsidian` presets (also `ObsidianNoBH`), `--enable-fof-galaxies` (FoF galaxy finding, `WITH_FOF_GALAXIES`), and `--enable-{simba,kiara,firehose,obsidian,magma2}-debugging-checks`. Grackle is now linked with an rpath.
- **New run-time flags**: `--kiara` and `--kiarart` switch on hydro, limiter, sync, self-gravity, stars, star formation, cooling, feedback, black holes and FoF. The error that stopped RT and cooling from running together was removed.
- **New snapshot outputs**: `Temperatures`, G0 values (c83d9e0ec, e6fa93ca9), and unit-tagged subgrid temperature, dust temperature and density fields. `ElectronNumberDensities` is now given relative to n_H (d7556e205).
- **KIARA-RT** (7504a32d4, eb856a5c1) can use native KIARA/Grackle cooling. It works without subcycling and fails with a sorting error with subcycling. Radiation energy densities and fluxes are now corrected for changes in smoothing length.
- **Obsidian galaxy-centre tracking** (8e86bdea8, d68eb1005). FoF galaxies track their most massive BH (`is_central_bh`). Torque accretion is switched off when the BH is far from the centre (9f062f958).
- **Variable quasar/slim-disk wind speed** (95bca10b0, 278384346). A negative `quasar_wind_speed` / `slim_disk_wind_speed` gives v = |v_q| + (|v_sd|/3)·Δlog M_BH. A negative `slim_disk_wind_speed` makes the Δlog M_BH term quadratic. The speed is capped at the jet velocity.
- **FIRE-based G0 fit** (c83d9e0ec). `G0_computation_method = 6` uses a symbolic-regression fit in the free-fall time and the gravitational potential (marked preliminary).

Options added during the development cycle on top of the imported model:

| parameter | default | what it does |
|---|---|---|
| `SPH:target_neighbours` | 0 (unset) | Sets the neighbour number directly. Either this or `SPH:resolution_eta` must be given, and `SPH:resolution_eta` is now optional. MAGMA2 requires the compiled `const_kernel_target_neighbours` to be within 5% of this value. |
| `ObsidianAGN:bondi_BH_mass_cap_Msun` | FLT_MAX | Caps the BH mass used in the Bondi rate. |
| `ObsidianAGN:cold_gas_temperature_cut_K` | = `environment_temperature_cut_K` | Temperature below which gas counts as cold for accretion. |
| `ObsidianAGN:quasar_cooling_shutoff_factor` | = `adaf_cooling_shutoff_factor` | Cooling-shutoff multiplier for gas heated in quasar mode. |
| `ObsidianAGN:reposition_central_only` | 0 | Repositions only the central (most massive) BH. |
| `KIARACooling:G0_multiplier` | 1.0 | Scales the computed G0. |
| `KIARACooling:G0_computation_method` | 3 | Now read as an int. New methods `-3` and `6` (FIRE fit). |
| `KIARACooling:do_cooling_in_rt` | 0 | Runs cooling inside RT thermochemistry (KIARA-RT). |

### Behaviour changes
- **BH accretion uses the dense gas fraction, not the H2 fraction** (8e86bdea8). The commit calls this a major change.
- **Torque-accretion suppression refactored** (c233d33b7). A single `f_suppress` factor is now applied. A negative `ObsidianAGN:torque_accretion_norm` adds an exponential cutoff above M_BH = 10⁹ M☉.
- **Gas heated by AGN stops cooling** for `adaf_cooling_shutoff_factor × min(t_sound, dt)` so it does not drop straight back into ISM mode (8e86bdea8).
- **`ObsidianAGN:minimum_v_kick_km_s` default raised from 10 to 100** (278384346).
- **`KIARAFeedback:FIRE_eta_lower_slope_EOR` removed** (c78aa5f22).
- **Timestep-limiter "not synced" check disabled** (commented out) in `runner_time_integration.c`. Wind recoupling now runs in the time-integration loop (`feedback_recouple_part`).

### Other
- Integration and clean-up by Matthieu Schaller: snapshot I/O names follow SWIFT conventions (`CoolingTime`→`CoolingTimes`, 7532928e1, 09da22988). Expensive gradient maths moved from `end_density` to `prepare_gradient` (5affc77b6). Symmetry/MPI-rules unit tests now cover KIARA chemistry (bb617ca3c, 86bc2ec4b, aa004612e). Also `hydro_debug` decoupling info (af339d1b0), `.gitignore` for KIARA side tables (9416fa3b5), code formatting (5e9e9d916, 2f1e4defc), and stray files removed (30f586939).
- Stars ghost: bisection fallback added for when Newton–Raphson over-iterates on h (d7556e205). MAGMA2 `div_v` added for unit tests (c577ce601). Empty star-formation logger routines added (d68eb1005).
- Diagnostics: extended BH accretion log line (galaxy M*, SFR, h, f_suppress, t_dyn), and periodic G0 debug messages.

