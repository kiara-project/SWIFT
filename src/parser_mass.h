/*******************************************************************************
 * This file is part of SWIFT.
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
#ifndef SWIFT_PARSER_MASS_H
#define SWIFT_PARSER_MASS_H

/**
 * @file parser_mass.h
 * @brief Mass parameters given either in solar masses or as a multiple of
 * the initial gas particle mass.
 *
 * A mass parameter can be written as a plain number, in solar masses
 * ("1.8e7"), or as a multiple of the mean initial gas particle mass, with
 * the suffix "mgas" ("2 mgas", "2mgas", "2*mgas" or "2 m_gas"), so that it
 * scales with the mass resolution. The physics modules read such
 * parameters before the initial conditions, so a multiple is stored as
 * minus the multiple and converted once the gas particle mass is known
 * (parser_mass_resolve()). These parameters must therefore be positive in
 * solar masses.
 */

/* Config parameters. */
#include <config.h>

/* Standard headers */
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

/* Local headers */
#include "error.h"
#include "inline.h"
#include "parser.h"

/**
 * @brief Parse a mass parameter value string.
 *
 * @param name The parameter name (for messages).
 * @param str The value.
 * @param solar_mass The solar mass in internal units.
 * @return The mass in internal units, or minus the multiple of the gas
 * particle mass.
 */
static INLINE double parser_mass_parse(const char *name, const char *str,
                                       const double solar_mass) {

  char *end = NULL;
  const double x = strtod(str, &end);
  if (end == str) error("Parameter %s: cannot read a mass from '%s'.", name, str);

  /* Skip blanks and an optional '*' before a unit suffix */
  while (*end != '\0' && (isspace((unsigned char)*end) || *end == '*')) end++;

  if (*end == '\0') {
    if (x <= 0.)
      error("Parameter %s must be positive (got %e Msun).", name, x);
    return x * solar_mass;
  }

  /* Suffix: mgas or m_gas (any case), then nothing but blanks */
  char suffix[16] = {0};
  int n = 0;
  while (*end != '\0' && !isspace((unsigned char)*end) && n < 15)
    suffix[n++] = tolower((unsigned char)*end++);
  while (*end != '\0' && isspace((unsigned char)*end)) end++;
  if (*end != '\0' ||
      (strcmp(suffix, "mgas") != 0 && strcmp(suffix, "m_gas") != 0))
    error(
        "Parameter %s: '%s' is neither a mass in Msun nor a multiple of the "
        "gas particle mass ('<x> mgas').",
        name, str);
  if (x <= 0.)
    error("Parameter %s must be positive (got %e mgas).", name, x);
  return -x;
}

/**
 * @brief Read a compulsory mass parameter (Msun or a multiple of the gas
 * particle mass).
 *
 * @param params The parsed parameter file.
 * @param name The parameter name.
 * @param solar_mass The solar mass in internal units.
 * @return The mass in internal units, or minus the multiple of the gas
 * particle mass until parser_mass_resolve() is called.
 */
static INLINE double parser_get_param_mass(struct swift_params *params,
                                           const char *name,
                                           const double solar_mass) {
  char str[PARSER_MAX_LINE_SIZE];
  parser_get_param_string(params, name, str);
  return parser_mass_parse(name, str, solar_mass);
}

/**
 * @brief Read an optional mass parameter (Msun or a multiple of the gas
 * particle mass).
 *
 * @param params The parsed parameter file.
 * @param name The parameter name.
 * @param def_Msun The default value, in solar masses (>= 0; 0 is returned
 * as 0).
 * @param solar_mass The solar mass in internal units.
 * @return The mass in internal units, or minus the multiple of the gas
 * particle mass until parser_mass_resolve() is called.
 */
static INLINE double parser_get_opt_param_mass(struct swift_params *params,
                                               const char *name,
                                               const double def_Msun,
                                               const double solar_mass) {
  if (!parser_does_param_exist(params, name)) {
    char def[64];
    snprintf(def, sizeof(def), "%.17g", def_Msun);
    /* Record the default as used, as the other parser_get_opt_param_*() */
    char str[PARSER_MAX_LINE_SIZE];
    parser_get_opt_param_string(params, name, str, def);
    return def_Msun * solar_mass;
  }
  char str[PARSER_MAX_LINE_SIZE];
  parser_get_param_string(params, name, str);
  return parser_mass_parse(name, str, solar_mass);
}

/**
 * @brief Convert a mass parameter given as a multiple of the gas particle
 * mass (stored as minus the multiple) to internal units.
 *
 * @param m The parameter (in place).
 * @param m_gas The mean initial gas particle mass (internal units).
 * @param name The parameter name (for messages).
 */
static INLINE void parser_mass_resolve(float *m, const double m_gas,
                                       const char *name) {
  if (*m >= 0.f) return;
  if (m_gas <= 0.)
    error("Parameter %s is a multiple of the gas particle mass, but there is "
          "no gas.", name);
  *m = -(*m) * m_gas;
}

/**
 * @brief Double-precision version of parser_mass_resolve().
 */
static INLINE void parser_mass_resolve_double(double *m, const double m_gas,
                                              const char *name) {
  if (*m >= 0.) return;
  if (m_gas <= 0.)
    error("Parameter %s is a multiple of the gas particle mass, but there is "
          "no gas.", name);
  *m = -(*m) * m_gas;
}

#endif /* SWIFT_PARSER_MASS_H */
