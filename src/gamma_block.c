#include <math.h>
#include <stdlib.h>
#include <R.h>
#include <gsl/gsl_linalg.h>
#include "my_header.h"

/* Unnormalised full-conditional probabilities for one feature across a block
 * of subgroups. log_bf is log L(gamma=1)-log L(gamma=0); field includes nu and
 * the contribution from neighbours outside this block. */
void gamma_block_log_weights(int n, const double *log_bf, const double *field,
    const double *theta, double *log_weights)
{
    if (n < 1 || n > 8) Rf_error("Selection block size must be between 1 and 8");
    unsigned int states = 1U << n;
    for (unsigned int state = 0; state < states; state++) {
        double score = 0;
        for (int i = 0; i < n; i++) if ((state >> i) & 1U) {
            score += log_bf[i] + field[i];
            for (int j = 0; j < i; j++) if ((state >> j) & 1U)
                score += 2 * theta[i * n + j];
        }
        log_weights[state] = score;
    }
}

/* The same Laplace score and numerical controls as a local gamma proposal. */
double selection_model_log_likelihood(int model, int *n_features,
    int **model_platforms, int *n_model_platforms, int **platform_models,
    int *n_platform_models, int *sample_size, double **response,
    double ***covariates, double ****features, _Bool ***gamma,
    double *slab_scale, double covariate_scale, double intercept_scale,
    double first_platform_scale, int n_covariates, double alpha, double psi)
{
    int np = n_model_platforms[model];
    int *count = calloc(np, sizeof(int));
    int **index = calloc(np, sizeof(int *));
    if (!count || !index) Rf_error("Unable to allocate selection model indices");
    int k = 1 + n_covariates;
    for (int a = 0; a < np; a++) {
        int p = model_platforms[model][a], row = -1;
        for (int m = 0; m < n_platform_models[p]; m++)
            if (platform_models[p][m] == model) { row = m; break; }
        if (row < 0) Rf_error("Subgroup not found in selection model");
        index[a] = malloc(n_features[p] * sizeof(int));
        if (!index[a]) Rf_error("Unable to allocate selection feature indices");
        for (int g = 0; g < n_features[p]; g++)
            if (gamma[p][row][g]) index[a][count[a]++] = g;
        k += count[a];
    }
    int n = sample_size[model];
    double **design = build_design_matrix(n_covariates, np, count, index,
        covariates[model], features[model], model_platforms[model], n);
    double *precision = build_posterior_precision(k, n_covariates, count[0], n,
        slab_scale[model], covariate_scale, intercept_scale, first_platform_scale, design);
    double *copy = malloc((size_t)k * k * sizeof(double));
    double *beta = malloc(k * sizeof(double));
    if (!copy || !beta) Rf_error("Unable to allocate selection likelihood workspace");
    for (int j = 0; j < k*k; j++) copy[j] = precision[j];
    gsl_matrix_view chol = gsl_matrix_view_array(precision, k, k);
    int factor_status=gsl_linalg_cholesky_decomp(&chol.matrix);
    double score = factor_status==0 ? log_likelihood_nonlocal(k, n_covariates, count[0], n, alpha, psi,
        response[model], design, copy, &chol.matrix, beta, 1, slab_scale[model],
        covariate_scale, intercept_scale, first_platform_scale, 40, 1e-3, 0) : R_NaN;
    free(precision); free(copy); free(beta);
    for (int i = 0; i < n; i++) free(design[i]);
    free(design);
    for (int a = 0; a < np; a++) free(index[a]);
    free(index); free(count);
    if (!R_FINITE(score)) Rf_error("Non-finite selection model score");
    return score;
}

/* Add conditional Gibbs moves to the existing flip/swap kernel. For each of
 * at most eight distinct uniformly selected features per platform, update its
 * subgroup indicators jointly. Each affected subgroup needs only one alternative
 * likelihood evaluation for this feature. Subgroup blocks larger
 * than eight use a state-independent random subset, retaining outside fields. */
void sample_gamma_blocks(int n_platforms, int *n_features,
    int **model_platforms, int *n_model_platforms, int **platform_models,
    int *n_platform_models, int *sample_size, double **response,
    double ***covariates, double ****features, _Bool ***gamma,
    double *log_likelihood, double *nu, double ***theta, gsl_rng *rng,
    double *slab_scale, double covariate_scale, double intercept_scale,
    double first_platform_scale, int n_covariates, double alpha, double psi)
{
    for (int p = 0; p < n_platforms; p++) {
        int m = n_platform_models[p], b = m < 8 ? m : 8;
        if(m==0)continue;
        int updates=n_features[p]<8?n_features[p]:8;
        int visited[8];
        for(int update=0;update<updates;update++) {
        int *rows = malloc(m * sizeof(int));
        if (!rows) Rf_error("Unable to allocate selection block");
        for (int i = 0; i < m; i++) rows[i] = i;
        if (m > b) for (int i = 0; i < b; i++) {
            int j = i + gsl_rng_uniform_int(rng, m-i), swap = rows[i];
            rows[i] = rows[j]; rows[j] = swap;
        }
        int g,duplicate;
        do {
            g=gsl_rng_uniform_int(rng,n_features[p]);duplicate=0;
            for(int j=0;j<update;j++)if(visited[j]==g){duplicate=1;break;}
        } while(duplicate);
        visited[update]=g;
        double zero[8], one[8], log_bf[8], field[8], th[64], weights[256];
        for (int i = 0; i < b; i++) {
            int row = rows[i], model = platform_models[p][row];
            _Bool old = gamma[p][row][g];
            gamma[p][row][g] = !old;
            double alternate = selection_model_log_likelihood(model, n_features,
                model_platforms, n_model_platforms, platform_models, n_platform_models,
                sample_size, response, covariates, features, gamma, slab_scale,
                covariate_scale, intercept_scale, first_platform_scale, n_covariates, alpha, psi);
            gamma[p][row][g] = old;
            zero[i] = old ? alternate : log_likelihood[model];
            one[i] = old ? log_likelihood[model] : alternate;
            log_bf[i] = one[i] - zero[i];
            field[i] = nu[p];
            for (int j = b; j < m; j++)
                field[i] += 2 * theta[p][row][rows[j]] * gamma[p][rows[j]][g];
            for (int j = 0; j < b; j++) th[i*b+j] = theta[p][row][rows[j]];
        }
        gamma_block_log_weights(b, log_bf, field, th, weights);
        unsigned int states = 1U << b;
        double maximum = weights[0], total = 0;
        for (unsigned int s = 1; s < states; s++) if (weights[s] > maximum) maximum = weights[s];
        for (unsigned int s = 0; s < states; s++) { weights[s] = exp(weights[s]-maximum); total += weights[s]; }
        double u = gsl_rng_uniform(rng)*total;
        unsigned int draw = states-1;
        for (unsigned int s = 0; s < states; s++) { u -= weights[s]; if (u <= 0) { draw=s; break; } }
        for (int i = 0; i < b; i++) {
            _Bool selected = (draw >> i) & 1U;
            gamma[p][rows[i]][g] = selected;
            log_likelihood[platform_models[p][rows[i]]] = selected ? one[i] : zero[i];
        }
        free(rows);
        }

        /* Exchange whole feature columns across this platform's subgroups.
         * Pick an active cell uniformly, then a different feature uniformly.
         * The unordered pair probability is proportional to count_a+count_b,
         * unchanged by this exchange. The MRF prior is also invariant to a
         * complete permutation of two columns; only likelihoods enter MH. */
        if (n_features[p] > 1) {
            int active = 0;
            for (int a=0;a<m;a++) for (int j=0;j<n_features[p];j++) active += gamma[p][a][j];
            if (active > 0) {
                int pick=gsl_rng_uniform_int(rng,active),first=-1;
                for (int a=0;a<m && first<0;a++) for (int j=0;j<n_features[p];j++)
                    if (gamma[p][a][j] && pick--==0) { first=j;break; }
                int second=gsl_rng_uniform_int(rng,n_features[p]-1);
                if (second>=first) second++;
                double *proposed=malloc(m*sizeof(double));
                _Bool *changed=calloc(m,sizeof(_Bool));
                if (!proposed || !changed) Rf_error("Unable to allocate column exchange");
                double log_ratio=0;
                for (int a=0;a<m;a++) if (gamma[p][a][first]!=gamma[p][a][second]) {
                    changed[a]=1;_Bool tmp=gamma[p][a][first];
                    gamma[p][a][first]=gamma[p][a][second];gamma[p][a][second]=tmp;
                    int model=platform_models[p][a];
                    proposed[a]=selection_model_log_likelihood(model,n_features,model_platforms,n_model_platforms,
                        platform_models,n_platform_models,sample_size,response,covariates,features,gamma,
                        slab_scale,covariate_scale,intercept_scale,first_platform_scale,n_covariates,alpha,psi);
                    log_ratio+=proposed[a]-log_likelihood[model];
                }
                if (log(gsl_rng_uniform_pos(rng))<log_ratio) {
                    for(int a=0;a<m;a++) if(changed[a])log_likelihood[platform_models[p][a]]=proposed[a];
                } else for(int a=0;a<m;a++) if(changed[a]) {
                    _Bool tmp=gamma[p][a][first];gamma[p][a][first]=gamma[p][a][second];gamma[p][a][second]=tmp;
                }
                free(proposed);free(changed);
            }
        }
    }
}

/* Swap an included and excluded molecular feature in one subgroup, allowing
 * different platforms. Total included/excluded counts are unchanged, hence
 * the proposal is symmetric. The two platform-specific MRF contributions
 * are included explicitly. Clinical variables remain always included. */
void sample_gamma_cross_platform(int n_subgroups,int *n_features,
    int **model_platforms,int *n_model_platforms,int **platform_models,
    int *n_platform_models,int *sample_size,double **response,
    double ***covariates,double ****features,_Bool ***gamma,
    double *log_likelihood,double *nu,double ***theta,gsl_rng *rng,
    double *slab_scale,double covariate_scale,double intercept_scale,
    double first_platform_scale,int n_covariates,double alpha,double psi)
{
    for(int model=0;model<n_subgroups;model++) {
        int np=n_model_platforms[model];
        if(np<2)continue;
        int total=0,included=0;
        int row[np];
        for(int a=0;a<np;a++) {
            int p=model_platforms[model][a];row[a]=-1;
            for(int r=0;r<n_platform_models[p];r++)if(platform_models[p][r]==model){row[a]=r;break;}
            if(row[a]<0)Rf_error("Missing subgroup in cross-platform swap");
            total+=n_features[p];
            for(int g=0;g<n_features[p];g++)included+=gamma[p][row[a]][g];
        }
        if(included==0||included==total)continue;
        int active=gsl_rng_uniform_int(rng,included),inactive=gsl_rng_uniform_int(rng,total-included);
        int pa=-1,pb=-1,ra=-1,rb=-1,ga=-1,gb=-1;
        for(int a=0;a<np;a++) {
            int p=model_platforms[model][a];
            for(int g=0;g<n_features[p];g++) {
                if(gamma[p][row[a]][g]) {if(active--==0){pa=p;ra=row[a];ga=g;}}
                else if(inactive--==0){pb=p;rb=row[a];gb=g;}
            }
        }
        double prior=-nu[pa]+nu[pb];
        for(int a=0;a<n_platform_models[pa];a++)if(a!=ra)prior-=2*theta[pa][ra][a]*gamma[pa][a][ga];
        for(int a=0;a<n_platform_models[pb];a++)if(a!=rb)prior+=2*theta[pb][rb][a]*gamma[pb][a][gb];
        gamma[pa][ra][ga]=0;gamma[pb][rb][gb]=1;
        double proposed=selection_model_log_likelihood(model,n_features,model_platforms,n_model_platforms,
            platform_models,n_platform_models,sample_size,response,covariates,features,gamma,
            slab_scale,covariate_scale,intercept_scale,first_platform_scale,n_covariates,alpha,psi);
        if(log(gsl_rng_uniform_pos(rng))<proposed-log_likelihood[model]+prior)log_likelihood[model]=proposed;
        else {gamma[pa][ra][ga]=1;gamma[pb][rb][gb]=0;}
    }
}
