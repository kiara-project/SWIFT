/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2015 Peter W. Draper (p.w.draper@durham.ac.uk)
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

/* Config parameters. */
#include <config.h>

/* This object's header. */
#include "engine.h"

/* Local headers. */
#include "fof.h"

/**
 * @brief Activate all the #gpart communications in preparation
 * fof a call to FOF.
 *
 * @param e The #engine to act on.
 */
void engine_activate_gpart_comms(struct engine *e) {

#ifdef WITH_MPI

  const ticks tic = getticks();

  struct scheduler *s = &e->sched;
  const int nr_tasks = s->nr_tasks;
  struct task *tasks = s->tasks;

  for (int k = 0; k < nr_tasks; ++k) {

    struct task *t = &tasks[k];

    if ((t->type == task_type_send) && (t->subtype == task_subtype_fof)) {
      scheduler_activate(s, t);
    } else if ((t->type == task_type_pack) &&
               (t->subtype == task_subtype_fof)) {
      scheduler_activate(s, t);
    } else if ((t->type == task_type_recv) &&
               (t->subtype == task_subtype_fof)) {
      scheduler_activate(s, t);
    } else {
      t->skip = 1;
    }
  }

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());

#else
  error("Calling an MPI function in non-MPI mode.");
#endif
}

/**
 * @brief Activate all the FOF linking tasks.
 *
 * Marks all the other task types to be skipped.
 *
 * @param e The #engine to act on.
 */
void engine_activate_fof_tasks(struct engine *e) {

  const ticks tic = getticks();

  struct scheduler *s = &e->sched;
  const int nr_tasks = s->nr_tasks;
  struct task *tasks = s->tasks;

  for (int k = 0; k < nr_tasks; k++) {

    struct task *t = &tasks[k];

    if (t->type == task_type_fof_self || t->type == task_type_fof_pair)
      scheduler_activate(s, t);
    else
      t->skip = 1;
  }

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}

/**
 * @brief Activate all the FOF attaching tasks.
 *
 * Marks all the other task types to be skipped.
 *
 * @param e The #engine to act on.
 */
void engine_activate_fof_attach_tasks(struct engine *e) {

  const ticks tic = getticks();

  struct scheduler *s = &e->sched;
  const int nr_tasks = s->nr_tasks;
  struct task *tasks = s->tasks;

  for (int k = 0; k < nr_tasks; k++) {

    struct task *t = &tasks[k];

    if (t->type == task_type_fof_attach_self ||
        t->type == task_type_fof_attach_pair)
      scheduler_activate(s, t);
    else
      t->skip = 1;
  }

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}

/**
 * @brief Run a FOF search.
 *
 * @param e the engine
 * @param props The FoF finder to run (e->fof_properties for the haloes,
 * e->fof_galaxy_properties for the galaxies).
 * @param dump_results Are we writing group catalogues to output files?
 * @param dump_debug_results Are we writing a txt-file debug catalogue
 * (including BH seed info)?
 * @param periodic_call Is this one of the finder's periodic calls (which
 * seed black holes if enabled and set the time of the next call)?
 * @param foreign_buffers_allocated Are the foreign buffers currently
 * allocated?
 */
void engine_fof(struct engine *e, struct fof_props *props,
                const int dump_results, const int dump_debug_results,
                const int periodic_call, const int foreign_buffers_allocated) {

#ifdef WITH_FOF

  const ticks tic = getticks();

  /* Black holes are only seeded in the periodic calls */
  const int seed_black_holes = periodic_call && props->seed_black_holes_enabled;

  /* The finder the FoF tasks and functions work with in this call */
  e->fof_current = props;
  fof_set_current_types(props);

  /* Start by cleaning up the foreign buffers */
  if (foreign_buffers_allocated) {
#ifdef WITH_MPI
    space_free_foreign_parts(e->s, /*clear pointers=*/1);
#endif
  }

  /* Free all the memory related to gas and stars sort arrays. */
  space_free_sort_indices(e->s);

  /* Initialise FOF parameters and allocate FOF arrays. */
  fof_allocate(e->s, props);

  /* Make FOF tasks */
  engine_make_fof_tasks(e);

  /* and activate them. */
  engine_activate_fof_tasks(e);

  /* Print the number of active tasks ? */
  if (e->verbose) engine_print_task_counts(e);

  /* Perform local FOF tasks for linkable particles. */
  engine_launch(e, "fof");

  /* Compute group sizes (only of local fragments with MPI) */
  fof_compute_local_sizes(props, e->s);

#ifdef WITH_MPI

  /* Allocate buffers to receive the gpart fof information */
  engine_allocate_foreign_particles(e, /*fof=*/1);

  /* Compute the local<->foreign group links (nothing to do without MPI)*/
  fof_search_foreign_cells(props, e->s);

  /* Link the foreign fragments and finalise global group list (nothing to do
   * without MPI) */
  fof_link_foreign_fragments(props, e->s);
#endif

  /* Count the total number of (linkable) groups,
   * assign unique group IDs and set the IDs in the particles */
  fof_assign_group_ids(props, e->s);

#ifdef WITH_MPI

  /* The gparts only need to be exchanged again if there is something to attach
   */
  if (props->with_attachables) {

    /* Activate the tasks exchanging all the required gparts */
    engine_activate_gpart_comms(e);

    /* Perform send and receive tasks. */
    engine_launch(e, "fof comms");
  }

#endif

  /* Compute the attachable->linkable links */
  fof_link_attachable_particles(props, e->s);

#ifdef WITH_MPI

  /* Free the foreign particles */
  space_free_foreign_parts(e->s, /*clear pointers=*/1);

#endif

  /* Compute group properties and act on the results
   * (seed BHs, dump catalogues..) */
  fof_compute_group_props(props, e->black_holes_properties,
                          e->physical_constants, e->cosmology, e->s,
                          dump_results, dump_debug_results, seed_black_holes);

  /* Reset flag and, after a periodic call, find the next FOF time */
#ifdef WITH_FOF_GALAXIES
  if (props->galaxy_mode) {
    e->run_fof_galaxy = 0;
    if (periodic_call) engine_compute_next_fof_galaxy_time(e);
  } else
#endif
  {
    e->run_fof = 0;
    if (periodic_call) engine_compute_next_fof_time(e);
  }

  /* Flag that a FOF has taken place */
  e->step_props |= engine_step_prop_fof;

  /* Free everything we allocated */
  fof_free_arrays(props);

#ifdef WITH_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  /* Restore the foreign buffers as they were*/
  if (foreign_buffers_allocated) {
#ifdef WITH_MPI
    engine_allocate_foreign_particles(e, /*fof=*/0);
#endif
  }

  e->fof_current = NULL;

  if (engine_rank == 0)
    message("Complete %s search took: %.3f %s.", props->section,
            clocks_from_ticks(getticks() - tic), clocks_getunit());
#else
  error("SWIFT was not compiled with FOF enabled!");
#endif
}

/**
 * @brief Run the FoF finders for a snapshot (Snapshots:invoke_fof).
 *
 * The halo finder sets the group IDs carried by the gparts (FOFGroupIDs).
 * With the galaxy finder, it runs first and its group IDs are kept in
 * e->fof_galaxy_ids for the snapshot (FOFGalaxyIDs), until
 * engine_fof_snapshot_done() is called after the snapshot is written.
 * Both write their group catalogues.
 *
 * @param e the engine
 * @param foreign_buffers_allocated Are the foreign buffers currently
 * allocated?
 */
void engine_fof_snapshot(struct engine *e,
                         const int foreign_buffers_allocated) {

#ifdef WITH_FOF
#ifdef WITH_FOF_GALAXIES
  engine_fof(e, e->fof_galaxy_properties, /*dump_results=*/1,
             /*dump_debug=*/0, /*periodic_call=*/0, foreign_buffers_allocated);

  /* Keep the galaxy IDs: the halo finder overwrites the gparts' IDs */
  const size_t nr_gparts = e->s->nr_gparts;
  if (e->fof_galaxy_ids != NULL) free(e->fof_galaxy_ids);
  e->fof_galaxy_ids = (long long *)malloc(
      (nr_gparts > 0 ? nr_gparts : 1) * sizeof(long long));
  if (e->fof_galaxy_ids == NULL)
    error("Failed to allocate the galaxy IDs for the snapshot");
  for (size_t i = 0; i < nr_gparts; ++i)
    e->fof_galaxy_ids[i] = (long long)e->s->gparts[i].fof_data.group_id;
#endif

  engine_fof(e, e->fof_properties, /*dump_results=*/1, /*dump_debug=*/0,
             /*periodic_call=*/0, foreign_buffers_allocated);
#else
  error("SWIFT was not compiled with FOF enabled!");
#endif
}

/**
 * @brief Release what engine_fof_snapshot() kept for the snapshot.
 *
 * @param e the engine
 */
void engine_fof_snapshot_done(struct engine *e) {

#ifdef WITH_FOF_GALAXIES
  if (e->fof_galaxy_ids != NULL) free(e->fof_galaxy_ids);
  e->fof_galaxy_ids = NULL;
#endif
}
