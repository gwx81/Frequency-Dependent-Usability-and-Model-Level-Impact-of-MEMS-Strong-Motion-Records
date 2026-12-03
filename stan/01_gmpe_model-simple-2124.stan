data {
  int<lower=1> N;
  array[N] int<lower=1> E;
  array[N] int<lower=1> S;

  int<lower=1> Nevent;
  int<lower=1> Nstation;

  array[N] real Mw;
  array[N] real Rrup;
  array[N] real D;
  array[N] real log_Y;
  real cn_fixed;
  real cM_fixed;
}

transformed data {
  real eps_small = 1e-6;
  real c5=0.2;

  array[N] real c6_fixed;
  for (n in 1:N) {
    c6_fixed[n] = exp(log(10) * (-0.05 + 0.15 * Mw[n]));
  }
}

parameters {
  real c1;
  real <lower=1e-6> c2;
  real <upper=-1e-6> c3;
  real c8;

  real<lower=-10, upper=-1e-6> c4;
  real<lower=-0.1, upper=-1e-9> c7;

  vector[Nevent]   z_event;
  vector[Nstation] z_station;

  real<lower=1e-6> tau;
  real<lower=1e-6> phi_s2s;
  real<lower=1e-6> phi_ws;
}

transformed parameters {
  vector[Nevent]   eta_e_raw = tau     * z_event;
  vector[Nstation] eta_s_raw = phi_s2s * z_station;

  vector[Nevent]   eta_e = eta_e_raw - mean(eta_e_raw);
  vector[Nstation] eta_s = eta_s_raw - mean(eta_s_raw);
}

model {
  vector[N] mu;

  c1 ~ normal(-1, 5);
  c2 ~ normal(0.5, 1);
  c3 ~ normal(-0.1, 1);

  c4 ~ normal(-1.5, 2);

  c7 ~ normal(0, 0.01);
  c8 ~ normal(0, 1);

  z_event   ~ std_normal();
  z_station ~ std_normal();

  tau     ~ exponential(1);
  phi_s2s ~ exponential(1);
  phi_ws  ~ exponential(1);

  for (n in 1:N) {
    real Dc = fmin(D[n], 30.0) / 30.0;
    real mterm = Mw[n] - 5.0;
    real x  = cn_fixed * (cM_fixed - Mw[n]);
    real sp = log1p_exp(x);
    real F1 = c2 * mterm + c3 * sp + c8 * Dc;

    real R = fmax(Rrup[n], eps_small);
    real Mp = fmax(Mw[n] - 5.0, 0.0);   // max[(M-5),0]
    real F2 = (c4 + c5 * Mp) * log(sqrt(square(R) + square(c6_fixed[n]))) + c7 * R;

    mu[n] = c1 + F1 + F2 + eta_e[E[n]] + eta_s[S[n]];
  }

  log_Y ~ normal(mu, phi_ws);
}

generated quantities {
  vector[N] y_hat;
  vector[N] eps;

  for (n in 1:N) {
    real Dc = fmin(D[n], 30.0) / 30.0;
    real mterm = Mw[n] - 5.0;
    real x  = cn_fixed * (cM_fixed - Mw[n]);
    real sp = log1p_exp(x);
    real F1 = c2 * mterm + c3 * sp + c8 * Dc;

    real R = fmax(Rrup[n], eps_small);
    real Mp = fmax(Mw[n] - 5.0, 0.0);   // max[(M-5),0]
    real F2 = (c4 + c5 * Mp) * log(sqrt(square(R) + square(c6_fixed[n]))) + c7 * R;

    y_hat[n] = c1 + F1 + F2 + eta_e[E[n]] + eta_s[S[n]];
    eps[n]   = log_Y[n] - y_hat[n];
  }
}
