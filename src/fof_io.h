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
#ifndef SWIFT_FOF_IO_H
#define SWIFT_FOF_IO_H

/* Config parameters. */
#include <config.h>

#include "engine.h"
#include "fof.h"

#ifdef WITH_FOF

INLINE static void convert_part_group_id(const struct engine *e,
                                         const struct part *p,
                                         const struct xpart *xp,
                                         long long *ret) {
  ret[0] = p->gpart->fof_data.group_id;
}

INLINE static void convert_sink_group_id(const struct engine *e,
                                         const struct sink *si,
                                         long long *ret) {
  ret[0] = si->gpart->fof_data.group_id;
}

INLINE static void convert_spart_group_id(const struct engine *e,
                                          const struct spart *sp,
                                          long long *ret) {
  ret[0] = sp->gpart->fof_data.group_id;
}

INLINE static void convert_bpart_group_id(const struct engine *e,
                                          const struct bpart *bp,
                                          long long *ret) {
  ret[0] = bp->gpart->fof_data.group_id;
}

#ifdef WITH_FOF_GALAXIES
/**
 * @brief Galaxy ID of a particle, from the galaxy FoF of this snapshot
 * (the default group ID if the snapshot did not invoke the FoF).
 */
INLINE static long long fof_galaxy_id_of_gpart(const struct engine *e,
                                               const struct gpart *gp) {
  if (e->fof_galaxy_ids != NULL && gp != NULL)
    return e->fof_galaxy_ids[gp - e->s->gparts];
  return (e->fof_galaxy_properties != NULL)
             ? (long long)e->fof_galaxy_properties->group_id_default
             : 0;
}

INLINE static void convert_part_galaxy_id(const struct engine *e,
                                          const struct part *p,
                                          const struct xpart *xp,
                                          long long *ret) {
  ret[0] = fof_galaxy_id_of_gpart(e, p->gpart);
}

INLINE static void convert_spart_galaxy_id(const struct engine *e,
                                           const struct spart *sp,
                                           long long *ret) {
  ret[0] = fof_galaxy_id_of_gpart(e, sp->gpart);
}

INLINE static void convert_bpart_galaxy_id(const struct engine *e,
                                           const struct bpart *bp,
                                           long long *ret) {
  ret[0] = fof_galaxy_id_of_gpart(e, bp->gpart);
}
#endif /* WITH_FOF_GALAXIES */

#endif /* WITH_FOF */

/**
 * @brief Specifies which FoF-related particle fields to write to a dataset
 *
 * @param parts The particle array.
 * @param xparts The extended particle array.
 * @param list The list of i/o properties to write.
 *
 * @return The number of fields to write.
 */
INLINE static int fof_write_parts(const struct part *parts,
                                  const struct xpart *xparts,
                                  struct io_props *list) {

#ifdef WITH_FOF_GALAXIES
  list[0] = io_make_output_field_convert_part(
      "FOFGalaxyIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, parts, xparts,
      convert_part_galaxy_id,
      "Friends-Of-Friends ID of the baryonic galaxy the particles belong to");
  list[3] = io_make_output_field_convert_part(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, parts, xparts,
      convert_part_group_id,
      "Friends-Of-Friends ID of the halo (group) the particles belong to");
  list[4] = io_make_output_field(
      "FOFHaloMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts,
      galaxy_data.halo_mass,
      "FoF mass of the host halo, at the last halo FoF call (0 if not in a "
      "halo)");
  list[1] = io_make_output_field(
      "GalaxySFRRadii", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, parts,
      galaxy_data.sfr_radius,
      "Co-moving SFR-weighted rms radius of the star-forming gas of the host "
      "galaxy, at the last galaxy FoF call (0 if too few star-forming "
      "particles)");
  list[2] = io_make_output_field(
      "GalaxyCentreDistances", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, parts,
      galaxy_data.centre_distance,
      "Co-moving distance from the host galaxy's centre of mass, at the last "
      "galaxy FoF call");
  return 5;
#elif WITH_FOF
  list[0] = io_make_output_field_convert_part(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, parts, xparts,
      convert_part_group_id,
      "Friends-Of-Friends ID of the group the particles belong to");
  return 1;
#else
  return 0;
#endif
}

/**
 * @brief Specifies which FoF-related g-particle fields to write to a dataset
 *
 * @param gparts The g-particle array.
 * @param list The list of i/o properties to write.
 *
 * @return The number of fields to write.
 */
INLINE static int fof_write_gparts(const struct gpart *gparts,
                                   struct io_props *list) {

#ifdef WITH_FOF

  list[0] = io_make_output_field(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, gparts,
      fof_data.group_id,
      "Friends-Of-Friends ID of the group the particles belong to");

  return 1;
#else
  return 0;
#endif
}

/**
 * @brief Specifies which FoF-related sink-particle fields to write to a dataset
 *
 * @param sinks The sink-particle array.
 * @param list The list of i/o properties to write.
 *
 * @return The number of fields to write.
 */
INLINE static int fof_write_sinks(const struct sink *sinks,
                                  struct io_props *list) {

#ifdef WITH_FOF

  list[0] = io_make_output_field_convert_sink(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, sinks,
      convert_sink_group_id,
      "Friends-Of-Friends ID of the group the particles belong to");
  return 1;

#else
  return 0;
#endif
}

/**
 * @brief Specifies which FoF-related s-particle fields to write to a dataset
 *
 * @param sparts The s-particle array.
 * @param list The list of i/o properties to write.
 *
 * @return The number of fields to write.
 */
INLINE static int fof_write_sparts(const struct spart *sparts,
                                   struct io_props *list) {

#ifdef WITH_FOF

#ifdef WITH_FOF_GALAXIES
  list[0] = io_make_output_field_convert_spart(
      "FOFGalaxyIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, sparts,
      convert_spart_galaxy_id,
      "Friends-Of-Friends ID of the baryonic galaxy the particles belong to");
  list[2] = io_make_output_field_convert_spart(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, sparts,
      convert_spart_group_id,
      "Friends-Of-Friends ID of the halo (group) the particles belong to");
  list[3] = io_make_output_field(
      "FOFHaloMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, sparts,
      galaxy_data.halo_mass,
      "FoF mass of the host halo, at the last halo FoF call (0 if not in a "
      "halo)");
  list[1] = io_make_output_field(
      "GalaxySFRRadii", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, sparts,
      galaxy_data.sfr_radius,
      "Co-moving SFR-weighted rms radius of the star-forming gas of the host "
      "galaxy, at the last galaxy FoF call (0 if too few star-forming "
      "particles)");
  return 4;
#elif WITH_FOF
  list[0] = io_make_output_field_convert_spart(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, sparts,
      convert_spart_group_id,
      "Friends-Of-Friends ID of the group the particles belong to");
  return 1;
#endif

#else
  return 0;
#endif
}

/**
 * @brief Specifies which FoF-related b-particle fields to write to a dataset
 *
 * @param bparts The b-particle array.
 * @param list The list of i/o properties to write.
 *
 * @return The number of fields to write.
 */
INLINE static int fof_write_bparts(const struct bpart *bparts,
                                   struct io_props *list) {

#ifdef WITH_FOF

#ifdef WITH_FOF_GALAXIES
  list[0] = io_make_output_field_convert_bpart(
      "FOFGalaxyIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, bparts,
      convert_bpart_galaxy_id,
      "Friends-Of-Friends ID of the baryonic galaxy the particles belong to");
  list[1] = io_make_output_field_convert_bpart(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, bparts,
      convert_bpart_group_id,
      "Friends-Of-Friends ID of the halo (group) the particles belong to");
  list[2] = io_make_output_field(
      "FOFHaloMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, bparts,
      galaxy_data.halo_mass,
      "FoF mass of the host halo, at the last halo FoF call (0 if not in a "
      "halo)");
  return 3;
#elif WITH_FOF
  list[0] = io_make_output_field_convert_bpart(
      "FOFGroupIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, bparts,
      convert_bpart_group_id,
      "Friends-Of-Friends ID of the group the particles belong to");
  return 1;
#endif

#else
  return 0;
#endif
}

#endif /* SWIFT_FOF_IO_H */
