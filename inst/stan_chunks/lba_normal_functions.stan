// z * Phi(z) + phi(z), an antiderivative of the standard normal CDF
real lba_normal_g(real z) {
  return z * Phi(z) + exp(std_normal_lpdf(z |));
}

// z * Phi(-z) - phi(z), an antiderivative of the standard normal upper tail
real lba_normal_h(real z) {
  return z * Phi(-z) - exp(std_normal_lpdf(z |));
}

// 1 - z * Phi(-z) / phi(z) for z above 30, by its asymptotic series
real lba_normal_mills_gap(real z) {
  real q = inv_square(z);
  return q * (1 - q * (3 - q * (15 - q * (105 - 945 * q))));
}

// log survivor for a mean drift a > 30 SDs below zero, whose drifts up to e, or up to e + delta, are too slow to finish
real lba_normal_tail_log_surv(real a, real e, real delta) {
  real mid = e + 0.5 * delta;
  real hi = e + delta;
  real z_m = a + mid;
  real gap_a = lba_normal_mills_gap(a);
  if (delta * z_m < 1e-2) {
    real gap_m = lba_normal_mills_gap(z_m);
    real log_ratio = log1m(gap_m) - log1m(gap_a) - log1p(mid / a) - mid * (a + 0.5 * mid);
    return lba_log_clip(-expm1(log_ratio) - exp(log_ratio) * square(delta * z_m) / (24 * (1 - gap_m)));
  }
  return log1m(a * (exp(-e * (a + 0.5 * e)) * lba_normal_mills_gap(a + e)
                    - exp(-hi * (a + 0.5 * hi)) * lba_normal_mills_gap(a + hi)) / (delta * (1 - gap_a)));
}

// log of the drift rate times its normal density, integrated over the rates that reach b at time t
real lba_normal_log_M(real t, real v, real b, real A, real s) {
  real z_lo = ((b - A) / t - v) / s;
  real z_hi = (b / t - v) / s;
  real delta = A / (t * s);
  if (delta < 1e-4) {
    real z_m = 0.5 * (z_lo + z_hi);
    real u_m = (b - 0.5 * A) / t;
    real bracket = u_m + square(delta) / 24 * (u_m * (square(z_m) - 1) - 2 * s * z_m);
    if (bracket <= 0) return lba_log_floor();
    return log(delta) + std_normal_lpdf(z_m |) + log(bracket);
  }
  {
    real log_dPhi = lba_log_Phi_diff(z_lo, z_hi);
    real sum_z = z_lo + z_hi;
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
      real l1 = log(-v) + log_dPhi;
      return log_dphi > l1 ? log_diff_exp(log_dphi, l1) : lba_log_floor();
    }
    return log_dphi;
  }
}

// log density of one accumulator's finishing time t, with a normal drift rate truncated at zero
real lba_normal_single_lpdf(real t, real v, real b, real A, real s) {
  return lba_normal_log_M(t, v, b, A, s) - log(A) - lba_log_Phi(v / s);
}

// log probability that one accumulator has not finished by time t, with a normal drift truncated at zero
real lba_normal_single_lccdf(real t, real v, real b, real A, real s) {
  real z_lo = ((b - A) / t - v) / s;
  real z_hi = (b / t - v) / s;
  real delta = A / (t * s);
  real log_denom = lba_log_Phi(v / s);
  real num;
  if (delta < 1e-4) {
    real z_m = 0.5 * (z_lo + z_hi);
    real corr = square(delta) / 24 * z_m * exp(std_normal_lpdf(z_m |));
    num = (v >= 0 ? Phi(z_m) + expm1(log_denom) : exp(log_denom) - Phi(-z_m)) - corr;
  } else if (v >= 0) {
    num = (lba_normal_g(z_hi) - lba_normal_g(z_lo)) / delta + expm1(log_denom);
  } else {
    num = exp(log_denom) - (lba_normal_h(z_hi) - lba_normal_h(z_lo)) / delta;
  }
  if (num < 1e-300 && v / s < -30) return lba_normal_tail_log_surv(-v / s, (b - A) / (t * s), delta);
  return lba_log_clip(num) - log_denom;
}
