// Normal drift truncated at d > 0 (rtdists posdrift); derivation by .lba_normal_log_M() in R/distributions-lba.R

real lba_normal_g(real z) {
  return z * Phi(z) + exp(std_normal_lpdf(z |));
}

real lba_normal_h(real z) {
  return z * Phi(-z) - exp(std_normal_lpdf(z |));
}

// log M, assembled from signed terms in log space
real lba_normal_log_M(real t, real v, real b, real A, real s) {
  real z_lo = ((b - A) / t - v) / s;
  real z_hi = (b / t - v) / s;
  real delta = A / (t * s);
  if (delta < 1e-4) {
    // midpoint rule; u_m = v + s z_m written without its cancellation
    real z_m = 0.5 * (z_lo + z_hi);
    real u_m = (b - 0.5 * A) / t;
    real bracket = u_m + square(delta) / 24 * (u_m * (square(z_m) - 1) - 2 * s * z_m);
    if (bracket <= 0) return lba_log_floor();
    return log(delta) + std_normal_lpdf(z_m |) + log(bracket);
  }
  {
    real log_dPhi = lba_log_Phi_diff(z_lo, z_hi);
    real sum_z = z_lo + z_hi;
    // x = 0 guarded: log1m_exp(0) would put +Inf on the tape
    real x = 0.5 * delta * abs(sum_z);
    real log_dphi = x > 0
      ? log(s) + std_normal_lpdf((sum_z >= 0 ? z_lo : z_hi) |) + log1m_exp(-x)
      : negative_infinity();
    if (v > 0) {
      real l1 = log(v) + log_dPhi;
      if (sum_z >= 0) return log_sum_exp(l1, log_dphi);
      return l1 > log_dphi ? log_diff_exp(l1, log_dphi) : lba_log_floor();
    }
    if (v < 0) {
      // z_lo > 0 here, so the phi term is the larger one
      real l1 = log(-v) + log_dPhi;
      return log_dphi > l1 ? log_diff_exp(log_dphi, l1) : lba_log_floor();
    }
    return log_dphi;
  }
}

// Accumulator integral M over the drifts that finish at time t, in probability space
real lba_normal_M_lin(real z_lo, real z_hi, real u_lo, real s) {
  real sum_z = z_lo + z_hi;
  real dz = z_hi - z_lo;
  real dPhi = sum_z >= 0
    ? 0.5 * (erfc(0.7071067811865476 * z_lo) - erfc(0.7071067811865476 * z_hi))
    : 0.5 * (erfc(-0.7071067811865476 * z_hi) - erfc(-0.7071067811865476 * z_lo));
  real dphi = sum_z >= 0
    ? -exp(std_normal_lpdf(z_lo |)) * expm1(-0.5 * dz * sum_z)
    : exp(std_normal_lpdf(z_hi |)) * expm1(0.5 * dz * sum_z);
  return u_lo * dPhi + s * (dphi - z_lo * dPhi);
}

// log of M over the interval width, by a series around the midpoint of a narrow interval
real lba_normal_log_M_series(real z_m, real h, real u_m, real s, real r) {
  real h2 = square(h);
  real bracket;
  if (r < 8e-3) {
    real he2 = square(z_m) - 1;
    real he3 = z_m * he2 - 2 * z_m;
    real he4 = z_m * he3 - 3 * he2;
    real he5 = z_m * he4 - 4 * he3;
    bracket = u_m * (1 + h2 * (he2 / 6 + h2 * he4 / 120)) - s * h2 * (z_m / 3 + h2 * (he3 / 30 + h2 * he5 / 840));
  } else {
    real he1 = z_m;
    real he2 = z_m * he1 - 1;
    real he3 = z_m * he2 - 2 * he1;
    real he4 = z_m * he3 - 3 * he2;
    real he5 = z_m * he4 - 4 * he3;
    real he6 = z_m * he5 - 5 * he4;
    real he7 = z_m * he6 - 6 * he5;
    real he8 = z_m * he7 - 7 * he6;
    real he9 = z_m * he8 - 8 * he7;
    real even = 1 + h2 * (he2 / 6 + h2 * (he4 / 120 + h2 * (he6 / 5040 + h2 * he8 / 362880)));
    real odd = he1 / 3 + h2 * (he3 / 30 + h2 * (he5 / 840 + h2 * (he7 / 45360 + h2 * he9 / 3991680)));
    bracket = u_m * even - s * h2 * odd;
  }
  if (bracket <= 0) return lba_log_floor();
  return std_normal_lpdf(z_m |) + log(bracket);
}

// Single-accumulator log-PDF for LBA with normal drift
real lba_normal_single_lpdf(real t, real v, real b, real A, real s) {
  real delta = A / (t * s);
  if (delta < 1e-4) return lba_normal_log_M(t, v, b, A, s) - log(A) - lba_log_Phi(v / s);
  if (delta < 2.0 / 4001) {
    real u_m = (b - 0.5 * A) / t;
    real z_m = (u_m - v) / s;
    real r = delta * (abs(z_m) + 3);
    if (r < 0.3) {
      return lba_normal_log_M_series(z_m, 0.5 * delta, u_m, s, r) - log(t * s) - lba_log_Phi(v / s);
    }
    real u_lo = (b - A) / t;
    real M = lba_normal_M_lin((u_lo - v) / s, (b / t - v) / s, u_lo, s);
    if (M > 1e-280) return log(M) - log(A) - lba_log_Phi(v / s);
    return lba_normal_log_M(t, v, b, A, s) - log(A) - lba_log_Phi(v / s);
  }
  real u_lo = (b - A) / t;
  real z_lo = (u_lo - v) / s;
  real z_hi = (b / t - v) / s;
  if (delta < 0.1) {
    real w = 2000 * delta - 1;
    if (z_lo > w || z_hi < -w) {
      real u_m = (b - 0.5 * A) / t;
      real z_m = (u_m - v) / s;
      real r = delta * (abs(z_m) + 3);
      if (r < 0.3) {
        return lba_normal_log_M_series(z_m, 0.5 * delta, u_m, s, r) - log(t * s) - lba_log_Phi(v / s);
      }
    }
  }
  if (delta >= 1e-4) {
    real M = lba_normal_M_lin(z_lo, z_hi, u_lo, s);
    if (M > 1e-280) return log(M) - log(A) - lba_log_Phi(v / s);
  }
  return lba_normal_log_M(t, v, b, A, s) - log(A) - lba_log_Phi(v / s);
}

// Single-accumulator log-survival for LBA with normal drift
real lba_normal_single_lccdf(real t, real v, real b, real A, real s) {
  real z_lo = ((b - A) / t - v) / s;
  real z_hi = (b / t - v) / s;
  real delta = A / (t * s);
  real num;
  if (v >= 0) {
    real q = 0.5 * erfc(0.7071067811865476 * v / s);
    if (delta < 1e-4) {
      real z_m = 0.5 * (z_lo + z_hi);
      num = Phi(z_m) - q - square(delta) / 24 * z_m * exp(std_normal_lpdf(z_m |));
    } else {
      num = (lba_normal_g(z_hi) - lba_normal_g(z_lo)) / delta - q;
    }
    return lba_log_clip(num) - log1m(q);
  }
  {
    real log_pos = lba_log_Phi(v / s);
    if (delta < 1e-4) {
      real z_m = 0.5 * (z_lo + z_hi);
      num = exp(log_pos) - Phi(-z_m) - square(delta) / 24 * z_m * exp(std_normal_lpdf(z_m |));
    } else {
      num = exp(log_pos) - (lba_normal_h(z_hi) - lba_normal_h(z_lo)) / delta;
    }
    return lba_log_clip(num) - log_pos;
  }
}
