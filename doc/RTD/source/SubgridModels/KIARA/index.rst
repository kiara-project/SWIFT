.. KIARA size-resolved dust
   Balu Sreedhar, 2026

.. _KIARA_dust:

KIARA dust
==========

The KIARA dust model evolves the dust mass of each element on the gas
particles with the built-in crackle chemistry. Optionally, each gas particle
also carries the size distribution of its carbonaceous and silicate grains on
a common grid of grain radii. The size bins describe how each material's dust
mass is distributed in radius; the dust mass itself, and its elemental
composition, remain those evolved by crackle.

Grain-size grid
---------------

Choose the number of radii per material at build time with
``--with-kiara-dust-size-bins=N``. The default is 10; 0 leaves the
size-resolved dust out of the build (no memory is used for it, and crackle
uses the single grain size ``KIARACooling:dust_grainsize``); otherwise ``N``
must be at least 2. Each bin adds 16 bytes to a gas particle (10 bins: 1184
instead of 1024 bytes) and nothing to a star particle. The number sets the
particle layout, so changing it requires rebuilding and restart files cannot
be converted.

Set ``KIARACooling:dust_grain_size_min_micron`` and
``KIARACooling:dust_grain_size_max_micron`` at run time to construct
logarithmically spaced representative radii including both endpoints. The
defaults are 0.001 and 1 micron (Li et al. 2021 use 0.0001 to 1 micron).

Alternatively, ``KIARACooling:dust_grain_sizes_micron`` supplies exactly
``N`` finite, positive, strictly increasing radii and overrides the endpoint
keys. An explicit grid may be non-uniform. The radii are physical grain
radii, not comoving lengths, and are shared by the cooling and the stellar
dust injection.

Surviving dust below the minimum represented radius is deposited in the
smallest bin; dust above the maximum is deposited in the largest bin. This
retains mass at the boundaries but cannot retain the unresolved grain number
or surface area. Physically destroyed dust is returned to gas-phase elements.
Six bins across a wider range remain a coarse approximation; a configurable
geometry does not imply convergence with respect to resolution.

``KIARACooling:dust_grainsize`` is the separate representative radius used by
crackle and does not define the size grid.

Dust sources
------------

``KIARACooling:dust_initial_source`` selects the source distribution used for
dust without an existing size distribution, for empty material rows, and for
the artificial self-enrichment seed. It defaults to ``SNII`` and also accepts
``AGB``. This is an explicit assumption about dust without a recorded source
history, not an inference of that history from its composition. The source
parameters and integration are shared with the stellar injection.

Stellar injection integrates the mass spectrum corresponding to Li et al.
(2021), equation 5, over geometric bin cells. The decaying lognormal form is
used (the printed equation omits the minus sign in the exponent). Both tails
are added to the endpoint bins rather than discarded or sampled randomly. The
number spectrum is proportional to
``a**(-p) * exp(-ln(a/a0)**2/(2*sigma**2))`` per logarithmic radius interval;
mass weighting contributes another factor of ``a**3``.

The source parameters are ``KIARAFeedback:dust_SNII_a0_micron`` (0.1),
``dust_SNII_sigma`` (0.6) and ``dust_SNII_p`` (0), with the corresponding
``dust_AGB_a0_micron`` (0.1), ``dust_AGB_sigma`` (0.47) and ``dust_AGB_p``
(4). Both materials use the same source spectrum for a given channel; their
masses and subsequent size distributions remain independent. The 100 Myr
stellar-age split between the SNII and AGB channels is an approximation.

The mass that condenses is set by the efficiencies
``KIARAFeedback:dust_SNII_carbon_efficiency`` (0.15),
``dust_SNII_silicate_efficiency`` (0.15), ``dust_AGB_carbon_efficiency`` (0.2)
and ``dust_AGB_silicate_efficiency`` (0.2), the Simba (Li et al. 2019) values;
``dust_boost_factor`` multiplies both SNII efficiencies. SNII ejecta condense
each element with its material's efficiency. AGB ejecta (C/O > 1 by number,
tested on the ejecta including the unprocessed envelope with the star's own
metals) condense only the excess carbon, C - 0.75 O, with the carbon
efficiency; O-rich AGB ejecta condense only the silicate elements. Carbon-rich
AGB stars dominate the carbon dust at low metallicity (chem5 at Z = 0.001:
about 80% of the stellar carbon dust), so ``dust_AGB_carbon_efficiency`` sets
the carbon share of low-metallicity dust.

Carbon yields
-------------

The chem5 yields make C/O fall with metallicity, while the observed C/O of HII
regions and stars rises from about a third solar at low metallicity to solar
(e.g. Nicholls et al. 2017). For a single stellar population the net C/O
(log, by number) is -0.43, -0.52, -0.50 and -0.51 at Z = 0.001, 0.004, 0.008
and 0.02: at low metallicity the AGB stars of 1.25-3 Msun, with strong third
dredge-up, give most of the carbon (78% at Z = 0.001), while the
non-rotating supernova yields of the massive stars have little carbon at all
metallicities (C/O of -1.1 at Z = 0.001 to -0.6 at 0.02). Two options change
the carbon yields, taking the extra carbon from the net hydrogen yield so the
ejected masses are unchanged:

- ``KIARAFeedback:AGB_carbon_reference_Z`` (default 0, off): the stars of at
  most 10 Msun use the carbon yields of the table at this metallicity (one of
  0.001, 0.004, 0.008, 0.02, 0.05) at every metallicity. The AGB yield sets
  agree best near Z = 0.008 (Ventura et al. 2013) and differ by about a factor
  of 3 at low metallicity. With 0.008 the single-population C/O becomes -0.74,
  -0.60, -0.50 and -0.35, close to the observed relation.
- ``KIARAFeedback:SNII_carbon_factor`` (default 1): multiplies the carbon
  yields of the massive stars (at least 13 Msun) at Z of at least 0.02, falling
  log-linearly to 1 at Z = 0.008, for the metallicity-dependent carbon of
  massive-star winds that the supernova yields leave out (the rotating models
  of Limongi & Chieffi 2018 give about twice the carbon at solar metallicity).
  With 1.3 and ``AGB_carbon_reference_Z`` 0.008 the single-population C/O at
  Z = 0.02 is about -0.27.

Evolution in crackle
--------------------

With size bins, crackle evolves the dust from its size distribution (there is
no option to keep the bins as bookkeeping only). In Li et al. (2021),
accretion growth and thermal sputtering change the radius of every grain at
the same rate, which crackle's rates give for 0.1 micron grains:

* growth: each element's accretion time scales with the area-weighted radius
  ``a_eff = sum(m) / sum(m / a)`` of its material (carbon in carbonaceous
  grains; O, Mg, Si, S, Ca and Fe in silicates and oxides), and the surviving
  grains then grow by the common ``da`` that adds the accreted mass;
* sputtering: every grain is eroded by the same
  ``da = 0.1 micron dt / t_sput(0.1 micron)``; grains smaller than ``da`` are
  destroyed;
* SN shocks: every grain loses the fraction of its mass that the
  (size-independent) shock destruction removes; or, with
  ``KIARACooling:dust_shock_destruction_model: 1``, the same total is taken
  with the size-dependent efficiency of Hirashita & Aoyama (2019, equation
  10), :math:`\epsilon(a) = 1 - \exp(-0.1 \times 0.1\,\mu{\rm m}/a)`: the
  grains of radius :math:`a` lose a mass fraction proportional to
  :math:`\epsilon(a)` (at most all of it), keeping their number, so mostly
  the small grains are destroyed. With the size-independent loss, repeated
  destruction and regrowth by accretion (which adds the same ``da`` to every
  grain) moves the dust from large to small grains; the size-dependent loss
  works the other way and needs shattering to balance it.
  ``KIARACooling:dust_destruction_eff_carbon`` (default
  ``dust_destruction_eff``) sets a separate efficiency for the carbonaceous
  dust: amorphous carbon grains are destroyed about three times more
  efficiently than silicates in 100 km/s shocks, and survive about five times
  less long (Bocchio et al. 2014).

In the subgrid ISM, crackle grows dust at the density and temperature of the
cold phase, for the cold mass fraction :math:`f_c` of each step, and only when
the cold phase is colder than ``KIARAStarFormation:threshold_temperature_K``.
Accretion is thought to happen mostly in the cold neutral and molecular gas.
Particles that have just entered the subgrid ISM, or cannot cool, have a
"cold" phase at the warm-ISM temperature and a density near the
star-formation threshold; growing dust there (as crackle did before) put most
of the dust of MW-like galaxies at z = 0 in this warm gas, with little
coagulation to balance the small grains that growth makes.

``KIARACooling:dust_carbon_growth_Z_threshold`` (:math:`Z_c` in solar units,
default 0 for none) slows the accretion growth of carbon dust in metal-poor
gas by :math:`S = 1/(1 + (Z_c/Z)^4)`, with :math:`Z` the gas and dust
metallicity; silicate growth is unchanged. In weakly shielded, metal-poor
clouds the accreted carbon mantles are thought to be photo-processed and
eroded rather than kept (Jones et al. 2013), and the dust of the SMC is
carbon-poor and silicate-dominated (Weingartner & Draine 2001). Without it,
the carbon share of the dust rises towards low metallicity, which makes the
extinction curves of SMC-mass galaxies the flattest instead of the steepest.
``KIARACooling:dust_carbon_growth_Z_width`` (:math:`\Delta Z` in solar units,
default 0) replaces the power law by a logistic,
:math:`S = 1/(1 + \exp((Z_c - Z)/\Delta Z))`, which switches carbon growth on
over a chosen width around :math:`Z_c`, as accretion runs away once its time
scale falls below the cycling time of the ISM (the critical metallicity of
Asano et al. 2013). The power law is itself a logistic in :math:`\ln Z`, of
width 1/4, too broad to separate LMC- from SMC-like galaxies.
``KIARACooling:dust_carbon_growth_tau_threshold`` (:math:`\tau_c`, default 0
for none) ties the same suppression to the shielding of the gas rather than
its metallicity: the carbon accretion rate is multiplied by
:math:`S = 1/(1 + (\tau_c/\tau_d)^2)`, with :math:`\tau_d` the Lyman-Werner
dust optical depth of the H2 shielding column (the one that attenuates the
photodissociation of H2 by the ISRF). Since :math:`\tau_d` grows roughly as
:math:`Z^2` (more metals, and more of them in dust), :math:`S` falls about as
steeply as the metallicity threshold, while dense, dusty gas can still grow
carbon. If both are set, both apply.
``KIARACooling:dust_carbon_growth_boost`` (default 1) multiplies the carbon
accretion growth rate, on top of :math:`S`, so that well above :math:`Z_c`
carbon grows that many times faster: the carbon share of the dust then rises
with metallicity, towards the roughly one third of the Milky Way's dust
(Draine 2003).

With ``KIARACooling:dust_aromatisation_time_Myr`` > 0, each gas particle also
tracks the aromatic share :math:`f` of its carbonaceous dust, the carrier of
the 2175 A extinction bump (snapshot field ``DustAromaticFractions``). Carbon
dust from AGB stars and carbon accreted in the ISM are taken to be aliphatic
or amorphous (no bump), and the interstellar UV converts them into aromatic
carbon at the rate :math:`df/dt = (1 - f)\,G_0/\tau`, with :math:`G_0` the
particle's radiation field in Habing units and :math:`\tau` the parameter
(e.g. Jones et al. 2013; Hirashita & Murga 2020). New carbon dilutes
:math:`f`, destruction and collisions leave it unchanged, and it moves with
the carbon dust in diffusion and wind mixing. With 0 (the default) it is not
tracked and all carbon dust counts as aromatic.

Because the aromatisation time is short compared with the lifetime of the
carbon dust, :math:`f` alone saturates near 1 at all metallicities.
``KIARACooling:dust_aromatic_balance_G0`` (:math:`G_*`, default 0) adds a
reversion of aromatic carbon in the subgrid ISM at the rate :math:`G_*/\tau`
(e.g. hydrogenation and aliphatic mantles in the dense ISM, Jones et al.
2013), so that :math:`f` relaxes on the time :math:`\tau/(G_0 + G_*)` to
:math:`G_0/(G_0 + G_*)`, and so follows the radiation field, which rises with
metallicity.

``KIARACooling:dust_aromatic_Z_threshold`` (:math:`Z_c` in solar units,
default 0 for none) suppresses the aromatic share in metal-poor gas, as in the
PAH deficit of metal-poor galaxies (Draine et al. 2007; Rémy-Ruyer et al.
2015): a fraction :math:`1 - S(Z)` of the UV processing reverts aromatic
carbon instead of forming it, with :math:`S = 1/(1 + (Z_c/Z)^4)` and
:math:`Z` the gas and dust metallicity. The relaxation time is unchanged and
:math:`f` relaxes to :math:`S(Z)\,G_0/(G_0 + G_*)`.

The mass destroyed in each material is taken from its elements in proportion
to their dust masses, and after crackle's per-element limits each material's
bins are rescaled to its dust mass, so that the bins always agree with the
element composition. Thermal sputtering outside crackle (hot and Firehose
gas) works in the same way.

The surface processes scale with the grain area per dust mass relative to 0.1
micron grains, ``0.1 micron / a_eff`` over both materials: H2 formation on
grains, the gas-grain heat exchange (and so the dust temperature),
photoelectric heating and recombination onto grains (and the Sternberg et
al. 2014 limit on the molecular fraction through its H2 formation rate).
Absorption of the interstellar radiation field (dust heating, dust shielding
of the Lyman-Werner band) is per dust mass, as for grains much smaller than
the wavelength. ``KIARACooling:dust_grainsize`` is not used with size bins.

Grains cannot grow beyond the largest radius of the grid, so its upper end
should allow for growth.

Grain collisions
----------------

Grain-grain collisions move dust between the bins without changing its mass
(Li et al. 2021, section 2.5.3). The grains are coupled to the turbulence of
the gas, with a velocity dispersion (Li et al., equation 15)

.. math::
   \sigma_{\rm gr} = 0.06\,{\rm km\,s^{-1}} \left(\frac{v_J}{c_s}\right)^2
   \frac{a}{0.1\,\mu{\rm m}} \left(\frac{n}{1\,{\rm cm^{-3}}}\right)^{-1/2}
   \frac{\rho_{\rm gr}}{2.4\,{\rm g\,cm^{-3}}},

where :math:`v_J = 0.7\,(L_J/1\,{\rm pc})^{1/2}` km/s is the turbulent
velocity at the Jeans length :math:`L_J`. Every step, each bin gets a velocity
whose components are drawn from a Gaussian of dispersion
:math:`\sigma_{\rm gr}/\sqrt{3}` (reproducibly, from the particle ID and the
time). Pairs of grains slower than the sticking threshold of Hirashita & Yan
(2009, equation 8) coagulate; pairs faster than 2 km/s shatter, into
fragments with a :math:`a^{-3.3}` spectrum following Hirashita & Yan (2009),
section 2.3. The material constants are those of Hirashita & Yan's table 2
(quartz for silicates, graphite for carbonaceous grains), with the common
grain density ``KIARACooling:dust_grain_density`` (2.4 g/cm^3). Grains only
collide with grains of the same material.

The cascade of Larson's law up to the Jeans length only makes sense in the
ISM: in diffuse gas the Jeans length is many kpc and the formula gives grains
in the circumgalactic and intergalactic medium hundreds of km/s, which grinds
them below the smallest bin. So the collisions only happen above the density
threshold of the subgrid ISM (``KIARACooling:subgrid_threshold_n_H_cgs``, with
more than 100 times the mean baryon density), and the grain velocities are at
most ``KIARACooling:dust_collision_velocity_cap`` (1) times the velocity
dispersion of the gas across the kernel, :math:`H|S|` from the trace-free
velocity shear :math:`S` of the Smagorinsky diffusion (no cap if diffusion is
off; 0 also switches the cap off).

In the subgrid ISM, the collisions happen by default in the cold phase, at the
density and temperature that crackle uses. There Li et al.'s grain velocities
are far below the 2 km/s shattering threshold, so the grains only coagulate.
With ``KIARACooling:dust_collision_phases: 1``, the dust spends the cold mass
fraction :math:`f_c` of each step at cold-phase conditions and the rest at
warm-phase conditions, as grains cycling between the phases would. The warm
phase is on the warm-ISM equation of state (``subgrid_threshold_T_K``) in
pressure balance with the clouds, :math:`\rho_w u_w = \rho u`, and has the same
dust-to-gas ratio.

With ``dust_collision_phases: 3``, the collisions of the cold phase are
averaged over the lognormal density distribution of the lognormal star
formation (Wada & Norman 2007). Its volume-weighted mean is the cold-phase
density :math:`\rho_c`, so :math:`\sigma^2 = 2\ln(\rho_c/\rho_0)`, and
weighted by mass (as the dust is) :math:`\ln\rho` is centred on
:math:`\ln\rho_0 + \sigma^2`. Each density is in pressure balance with the
cold phase, :math:`T = T_c\,\rho_c/\rho`, at least
``SPH:minimal_temperature``. The mass above the critical density is put at the
critical density, and the mass below the density at which :math:`T` would reach
the warm-ISM temperature (``subgrid_threshold_T_K``; this needs an isothermal
warm ISM, ``subgrid_warm_ism_EOS: 0``) at that density. The collision operator
(kernels and fragment masses) is averaged over the same distribution and over
the Maxwellian relative speeds of the grains of each pair of bins (the bin
velocities of the other settings are Gaussian), and tabulated at start-up
against the cold-phase density and temperature. In the cold phase this replaces
the random bin velocities and the velocity cap. Where the cold phase is already
denser than the critical density, it is used as is. Grain growth stays at the
mean cold-phase density: averaged over the distribution, crackle's rate
(:math:`\propto \rho\,T^{1/2}`) would be about 4 times higher in MW-like
gas at z = 0, but at the critical density the accretion time is a few Myr, so
the gas-phase metals of the dense clouds deplete well within their lifetime,
which one depletion per particle cannot follow. Averaged growth also adds its
mass mostly to the small grains, steepening the extinction curves of low-mass
galaxies, where coagulation is slow.

With ``dust_collision_phases: 4``, as 3, and the molecular fraction of the cold
phase (the particle's H\ :sub:`2` mass over its hydrogen mass, at most
:math:`f_c`) is spent in molecular clouds at the critical density, in pressure
balance with the cold phase (at least ``SPH:minimal_temperature`` and the CMB),
with the cold-phase Mach number; the lognormal covers the rest of the cold
phase. Coagulation is thought to happen mostly in dense molecular clouds
(Hirashita & Aoyama 2019), and at z = 0 the mass-weighted cold phase of MW-like
galaxies is too diffuse (n\ :sub:`H` of a few tens cm\ :sup:`-3`) for it to
keep up with accretion, which adds its mass to the small grains. Both the
molecular fraction and the coagulation rate (which scales with the dust-to-gas
ratio) rise with metallicity, so this coagulates the dust of metal-rich galaxies
fastest. No new parameters.

``KIARACooling:dust_grain_velocity_model: 1`` replaces Li et al.'s velocities
by those of Hirashita & Aoyama (2019, equation 18), for grains coupled to a
Kolmogorov cascade whose largest eddies move at Mach number :math:`M`:

.. math::
   \sigma_{\rm gr} = 1.1\,{\rm km\,s^{-1}}\, M^{3/2}
   \left(\frac{a}{0.1\,\mu{\rm m}}\right)^{1/2}
   \left(\frac{T}{10^4\,{\rm K}}\right)^{1/4}
   \left(\frac{n_{\rm H}}{1\,{\rm cm^{-3}}}\right)^{-1/4}
   \left(\frac{\rho_{\rm gr}}{3.5\,{\rm g\,cm^{-3}}}\right)^{1/2}.

:math:`M` is ``KIARACooling:dust_grain_velocity_mach_cold`` (1) in the cold
phase and ``dust_grain_velocity_mach_warm`` (3) in the warm phase and in ISM
gas without a cold phase, the values Hirashita & Aoyama adopt for dense clouds
and for shattering in the diffuse ISM. Larson's law makes the velocities of
grains deep in the cascade, whose stopping time is short, much smaller than
the Kolmogorov form, by 10 to 100 times in the ISM.

``KIARACooling:dust_coagulation`` and ``KIARACooling:dust_shattering`` (both 1
by default) switch the two processes. Grains stick whenever they are slower than the
2 km/s shattering threshold, as Hirashita & Aoyama (2019) assume for dense
clouds. (The Hirashita & Yan 2009 sticking threshold that Li et al. adopt,
0.003 to 0.03 km/s, is far below the cold-phase grain velocities of 0.03 to
0.3 km/s, so that almost no grains would coagulate.)

``KIARACooling:dust_coagulation_boost`` (default 1) multiplies the coagulation
rate in every phase. In this scheme grains coagulate only with grains of the
same material and of a different size bin, which leaves out carbon-silicate
and same-size collisions; superparticle models with one radius per particle
calibrate their coagulation up by a much larger factor (x22 in CosmicGrain,
Huscher & Finlator 2026). With ``KIARACooling:dust_coagulation_boost_molecular``
1 (default 0; needs ``dust_collision_phases`` 4) the factor applies only in the
molecular clouds, so that faster coagulation follows the molecular fraction,
which is low in metal-poor dwarfs.

Transport
---------

Wherever dust moves, its sizes move with it:

* stellar dust is added to the gas with the spectrum of its channel (SNII for
  stars younger than 100 Myr, AGB otherwise);
* diffusion and Firehose mixing exchange the dust of each bin with the same
  pairwise weights as the dust of each element;
* self-enrichment seeds dust with the ``dust_initial_source`` spectrum, and
  jets destroy all of a particle's dust.

In each case the moved dust sets the shape of the distribution, while the
dust masses of the elements set the amount of each material, so the bins and
the element composition always agree.

Validation
----------

``make check`` runs the stand-alone checks with 6 bins: the grid, the source
spectra, the radius transport (growth, sputtering), the bins kept consistent
with the element dust, the SN shock shrink, and the grain collisions (Li et
al. Eq. 15 and Hirashita & Yan Eq. 8 against their published forms, single
pair rates, conservation of each material's mass, coagulation moving mass to
larger grains and shattering to smaller ones). Run
``python3 tests/testKIARADustGrid.py`` to compile and run them with 2, 3, 6,
12 and 41 bins under the address and undefined-behaviour sanitizers. These
do not link crackle or GSL and do not replace a full KIARA build or a
convergence study.
