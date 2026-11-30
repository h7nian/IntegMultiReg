#include <stdbool.h>
#include <gsl/gsl_sf.h>
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include "my_header.h"
#include "utils.h"

/*
 * Update latent event times for censored observations in one subgroup.
 *
 * For right-censored outcomes the latent time must exceed the observed
 * censoring time.  The independence proposal is a lower-truncated Student-t conditional from a
 * Gaussian reference model. It conditions on the other latent responses only.
 * An MH correction using the original pMOM score retains the target density.
 */
void sample_censored_latent_response(int model, int n_platforms, int *selected_platforms, int n_selected_platforms, int *n_features, int sample_size,
                  double *latent_y, double *observed_y, double **covariates, double ***features, _Bool ***gamma, double *quadratic_form, double *log_likelihood,
                  int n_censored, int *censored_index, double logdet, gsl_rng *rng, int *n_platform_models, int **platform_models,
                  double *accept_y, double slab_scale, double covariate_scale, double intercept_scale, double first_platform_scale, int n_covariates, double alpha, double psi)
{
  (void)n_platforms;
  (void)quadratic_form;
  (void)logdet;

  int *selected_feature_index[n_selected_platforms];
  int n_selected_features[n_selected_platforms];
  for (int i = 0; i < n_selected_platforms; i++)
  {
    int platform_index = selected_platforms[i];
    int platform_model_index = -1;
    for (int ss = 0; ss < n_platform_models[platform_index]; ss++)
    {
      if (platform_models[platform_index][ss] == model)
      {
        platform_model_index = ss;
        break;
      }
    }
    if (platform_model_index == -1)
    {
      Rf_error("Subgroup not found");
    }

    selected_feature_index[i] = malloc(n_features[platform_index] * sizeof(int));
    if (!selected_feature_index[i])
    {
      Rf_error("malloc failed for selected_feature_index[%d]\n", i);
    }
    n_selected_features[i] = 0;
    find_indices_not_equal(n_features[platform_index], gamma[platform_index][platform_model_index], 0, selected_feature_index[i], &n_selected_features[i]);
  }
  int i, j;
  double **design = build_design_matrix(n_covariates, n_selected_platforms, n_selected_features, selected_feature_index, covariates, features, selected_platforms, sample_size);
  int n_subjects = sample_size;
  double censoring_time = 0;
    int total_selected_features = 0;
    for (int p = 0; p < n_selected_platforms; p++)
    {
      total_selected_features += n_selected_features[p];
    }
    int k_val = 1 + n_covariates + total_selected_features;
    int max_iter = 40;
    double tolerance = pow(10, -3);
    int moment_order = 1;
    double *precision = build_posterior_precision(k_val, n_covariates, n_selected_features[0], n_subjects, slab_scale, covariate_scale, intercept_scale, first_platform_scale, design);
    double *precision_copy = malloc((size_t) k_val * k_val * sizeof(double));
    if (!precision_copy) Rf_error("malloc failed for precision_copy");
    for (i = 0; i < k_val; i++)
      for (j = 0; j <= i; j++)
        precision_copy[i * k_val + j] = precision_copy[j * k_val + i] = precision[i * k_val + j];
    gsl_matrix_view m = gsl_matrix_view_array(precision, k_val, k_val);
    gsl_linalg_cholesky_decomp(&m.matrix);
    double *ynew = malloc((size_t) n_subjects * sizeof(double));
    if (!ynew) Rf_error("malloc failed for ynew");
    for (i = 0; i < n_subjects; i++)
      ynew[i] = latent_y[i];
    /* Reference precision H=I-X(A^-1)X', where A=X'X+D^-1.
     * Store A^-1 x_i so accepted scalar updates require only rank-one work. */
    double *inverse_x=calloc((size_t)n_subjects*k_val,sizeof(double));
    double *hat_diagonal=calloc(n_subjects,sizeof(double));
    double *beta_hat=calloc(k_val,sizeof(double));
    if(!inverse_x||!hat_diagonal||!beta_hat)Rf_error("Unable to allocate censoring proposal workspace");
    gsl_vector *rhs=gsl_vector_alloc(k_val),*solution=gsl_vector_alloc(k_val);
    for(i=0;i<n_subjects;i++){
      gsl_vector_set(rhs,0,1);
      for(j=1;j<k_val;j++)gsl_vector_set(rhs,j,design[i][j-1]);
      gsl_linalg_cholesky_solve(&m.matrix,rhs,solution);
      double leverage=0;
      for(j=0;j<k_val;j++){
        double value=gsl_vector_get(solution,j);
        inverse_x[i*k_val+j]=value;
        leverage+=gsl_vector_get(rhs,j)*value;
        beta_hat[j]+=value*latent_y[i];
      }
      hat_diagonal[i]=1-leverage;
      if(!R_FINITE(hat_diagonal[i])||hat_diagonal[i]<=0)
        Rf_error("Invalid conditional censoring precision");
    }
    gsl_vector_free(rhs);gsl_vector_free(solution);
    double quadratic=0;
    for(i=0;i<n_subjects;i++){
      double fitted=beta_hat[0];for(j=1;j<k_val;j++)fitted+=design[i][j-1]*beta_hat[j];
      quadratic+=latent_y[i]*(latent_y[i]-fitted);
    }
    const double degrees=2*alpha+n_subjects-1;
    for (i = 0; i < n_censored; i++)
    {
      int subject_index = censored_index[i];
      censoring_time = observed_y[subject_index];
      double fitted=beta_hat[0];for(j=1;j<k_val;j++)fitted+=design[subject_index][j-1]*beta_hat[j];
      double residual=latent_y[subject_index]-fitted;
      double hii=hat_diagonal[subject_index];
      double location=latent_y[subject_index]-residual/hii;
      double other_quadratic=quadratic-residual*residual/hii;
      /* Round-off can make a theoretically nonnegative quadratic tiny negative. */
      if(other_quadratic<0 && other_quadratic>-1e-8*fmax(1,fabs(quadratic)))other_quadratic=0;
      double scale2=(2*psi+other_quadratic)/(degrees*hii);
      if(!R_FINITE(scale2)||scale2<=0)Rf_error("Invalid conditional censoring scale");
      double scale=sqrt(scale2);
      double log_tail=pt((censoring_time-location)/scale,degrees,0,1);
      double proposed_y=location+scale*qt(log_tail+log(gsl_rng_uniform_pos(rng)),degrees,0,1);
      if(!R_FINITE(proposed_y)||proposed_y<=censoring_time)continue;
      double old_standard=(latent_y[subject_index]-location)/scale;
      double new_standard=(proposed_y-location)/scale;
      double log_proposal_ratio=(degrees+1)*(log(hypot(sqrt(degrees),new_standard))-
                                           log(hypot(sqrt(degrees),old_standard)));
      ynew[subject_index] = proposed_y;
      double *beta_mode = malloc(k_val * sizeof(double));
      double new_log_likelihood = log_likelihood_nonlocal(k_val, n_covariates, n_selected_features[0], n_subjects, alpha, psi, ynew, design, precision_copy,
                                        &m.matrix, beta_mode, moment_order, slab_scale, covariate_scale, intercept_scale, first_platform_scale, max_iter, tolerance, 0);
      free(beta_mode);
      double accept_u = gsl_ran_flat(rng, 0, 1);
      double log_accept_ratio = new_log_likelihood - *log_likelihood + log_proposal_ratio;
      if (log(accept_u) < log_accept_ratio)
      {
        double difference=proposed_y-latent_y[subject_index];
        quadratic+=2*difference*residual+difference*difference*hii;
        for(j=0;j<k_val;j++)beta_hat[j]+=difference*inverse_x[subject_index*k_val+j];
        latent_y[subject_index] = proposed_y;
        accept_y[subject_index] += 1;
        *log_likelihood = new_log_likelihood;
      }
      else
      {
        ynew[subject_index] = latent_y[subject_index];
      }
    }
    free(inverse_x);free(hat_diagonal);free(beta_hat);
    free(precision);
    free(precision_copy);
    free(ynew);
  
  for (i = 0; i < n_subjects; i++)
    free(design[i]);
  free(design);
  for (int i = 0; i < n_selected_platforms; i++)
    free(selected_feature_index[i]);
}
