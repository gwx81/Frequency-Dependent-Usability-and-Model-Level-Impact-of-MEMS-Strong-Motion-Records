/*********************************************
Station-only partially non-ergodic Stan model
 ********************************************/

data {
  int N;
  int NEQ;
  int NSTAT;

  array[N] int<lower=1, upper=NEQ>   eq;
  array[N] int<lower=1, upper=NSTAT> stat;

  array[N] real Y;
  vector[N] rec_mu;

  array[NSTAT] vector[2] X_s;
}

transformed data {
  real delta = 1e-6;
  matrix[NSTAT, NSTAT] dist_s;

  for (i in 1:NSTAT) {
    for (j in i:NSTAT) {
      real d_s = distance(X_s[i], X_s[j]);
      dist_s[i, j] = d_s;
      dist_s[j, i] = d_s;
    }
  }
}

parameters {
  // Aleatory variability
  real<lower=1e-8> phi_0;
  real<lower=1e-8> tau_0;

  // Station term hyperparameters
  real<lower=1e-8> ell_1as;
  real<lower=1e-8> omega_1as;
  real<lower=1e-8> omega_1bs;

  // Constant shift
  real dc_0;

  // Independent station term
  vector[NSTAT] dc_1bs;

  // Non-centered latent normals
  vector[NSTAT] z_1as;

  // Between-event residual
  vector[NEQ] dB;
}

transformed parameters {
  vector[NSTAT] dc_1as;

  {
    matrix[NSTAT, NSTAT] COV_1as;
    matrix[NSTAT, NSTAT] L_1as;

    COV_1as = rep_matrix(0.0, NSTAT, NSTAT);

    for (i in 1:NSTAT) {
      COV_1as[i, i] = square(omega_1as) + delta;

      if (i < NSTAT) {
        for (j in (i + 1):NSTAT) {
          real C_1as;
          C_1as = square(omega_1as) * exp(-dist_s[i, j] / ell_1as);
          COV_1as[i, j] = C_1as;
          COV_1as[j, i] = C_1as;
        }
      }
    }

    L_1as = cholesky_decompose(COV_1as);
    dc_1as = L_1as * z_1as;
  }
}

model {
  vector[N] mu;

  phi_0 ~ lognormal(-1.20, 0.3);
  tau_0 ~ lognormal(-1.00, 0.3);

  dB ~ normal(0, tau_0);

  ell_1as   ~ inv_gamma(2., 10.);
  omega_1as ~ exponential(2.);
  omega_1bs ~ exponential(2.);

  dc_0 ~ normal(0., 0.1);

  z_1as ~ std_normal();
  dc_1bs ~ normal(0, omega_1bs);

  for (i in 1:N) {
    mu[i] = rec_mu[i]
          + dc_0
          + dc_1as[stat[i]]
          + dc_1bs[stat[i]]
          + dB[eq[i]];
  }

  Y ~ normal(mu, phi_0);
}

generated quantities {
  vector[N] mu;
  vector[N] resid_within;
  vector[NSTAT] site_term;

  for (s in 1:NSTAT) {
    site_term[s] = dc_1as[s] + dc_1bs[s];
  }

  for (i in 1:N) {
    mu[i] = rec_mu[i]
          + dc_0
          + dc_1as[stat[i]]
          + dc_1bs[stat[i]]
          + dB[eq[i]];
    resid_within[i] = Y[i] - mu[i];
  }
}
