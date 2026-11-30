#include <stdbool.h>
#include <math.h>
#include "my_header.h"

/* The prior ratio for the symmetric gamma' Theta gamma parameterization. */
double gamma_mrf_log_ratio(int n_features, int current_model, int n_models,
    _Bool *proposal, _Bool **gamma, double **theta, double nu)
{
    double ratio = 0;
    for (int g = 0; g < n_features; g++) {
        int difference = proposal[g] - gamma[current_model][g];
        if (!difference) continue;
        double contribution = nu;
        for (int s = 0; s < n_models; s++)
            if (s != current_model)
                contribution += 2 * theta[current_model][s] * gamma[s][g];
        ratio += difference * contribution;
    }
    return ratio;
}

/* Proposal uses a 0.5 flip/swap mixture, with forced flips at boundaries. */
double gamma_log_hastings(int n_features, int old_count, int new_count)
{
    if (old_count == new_count) return 0;
    double forward = (old_count == 0 || old_count == n_features) ? 1 : 0.5;
    double reverse = (new_count == 0 || new_count == n_features) ? 1 : 0.5;
    return log(reverse) - log(forward);
}
