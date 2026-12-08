/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2019 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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
#ifndef SWIFT_FOF_STRUCT_H
#define SWIFT_FOF_STRUCT_H

/* Config parameters. */
#include <config.h>

#ifdef WITH_FOF

/**
 * @brief Particle-carried fields for the FoF scheme.
 */
struct fof_gpart_data {

  /*! Particle group ID */
  size_t group_id;

  /*! Size of the FOF group of this particle */
  size_t group_size;
};

#ifdef WITH_FOF_GALAXIES
/**
 * @brief Particle-carried fields for the FoF galaxies scheme (e.g. KIARA).
 */
struct fof_galaxy_data {

  /*! Host galaxy stellar mass */
  float stellar_mass;

  /*! Host galaxy gas mass */
  float gas_mass;

  /*! Host galaxy specific star formation rate = SFR/M* */
  float specific_sfr;

  /*! Host galaxy SFR-weighted rms radius of its star-forming gas about its
   * SFR-weighted centre (comoving; 0 if too few star-forming particles) */
  float sfr_radius;

  /*! Distance from the host galaxy's centre of mass (comoving), at the last
   * galaxy FoF call */
  float centre_distance;

  /*! FoF mass of the host halo, at the last halo FoF call (0 if not in a
   * halo) */
  float halo_mass;
};

#endif

#else

/**
 * @brief Particle-carried fields for the FoF scheme.
 */
struct fof_gpart_data {};

#endif

#endif /* SWIFT_FOF_STRUCT_H */
