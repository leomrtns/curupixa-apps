/* SPDX-License-Identifier: MIT */
#ifndef FIT_BRANCHES_H
#define FIT_BRANCHES_H

#include <curupixa/phylogenetics.h>

typedef enum { FULL, GRID, REFINE, COMPARE } fit_mode;
typedef struct {
  fit_mode mode;
  size_t rounds, points;
  double minimum, maximum;
} fit_options;

/* Borrow the inputs for this call. The caller frees the fitted copy.
 * The topology and the logical rooting always come from the input tree. */
crpx_status fit_branches (const crpx_tree *tree, const crpx_character_data *data,
                          const crpx_substitution_model *model, const fit_options *options,
                          crpx_global_t logger, crpx_tree **result);
#endif
