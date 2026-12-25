/* SPDX-License-Identifier: MIT */
#ifndef DISCRETE_BRANCHES_H
#define DISCRETE_BRANCHES_H

#include <curupixa/phylogenetics.h>

typedef enum { FULL, GRID, REFINE, COMPARE } fit_mode;
typedef struct {
  fit_mode mode;
  size_t rounds, points, patience;
  double minimum, maximum;
  bool fixed, k80;
} fit_options;

/* Both operations borrow inputs. The caller frees the returned tree.
 * Fixed fitting preserves the input's logical rooting and topology. */
crpx_status fit_branches (const crpx_tree *tree, const crpx_character_data *data,
                          const crpx_substitution_model *model, const fit_options *options,
                          crpx_global_t logger, crpx_tree **result);

/* One independent unrooted search with continuous or discrete lengths.
 * Only equal-rates and equal-frequency Kimura models are used by this CLI.
 * Supplying the previous output as start begins a fresh search on that topology. */
crpx_status search_topology (const crpx_tree *start, const crpx_character_data *data,
                             const crpx_substitution_model *model, const fit_options *opt,
                             bool grid, crpx_global_t logger, crpx_tree **result, double *score);
#endif
