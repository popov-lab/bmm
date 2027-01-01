// log of x, or log(1e-300) when x has rounded to zero or below
real lba_log_clip(real x) {
  return log(fmax(x, 1e-300));
}

// log(1e-300), the smallest log probability the LBA functions return
real lba_log_floor() {
  return log(1e-300);
}

// 1 - z * Phi(-z) / phi(z) for z above 30, by its asymptotic series
real lba_mills_gap(real z) {
  real q = inv_square(z);
  return q * (1 - q * (3 - q * (15 - q * (105 - 945 * q))));
}

// log of the standard normal CDF
real lba_log_Phi(real z) {
  if (z >= 0) return log1m(0.5 * erfc(0.7071067811865476 * z));
  if (z > -37) return log(0.5 * erfc(-0.7071067811865476 * z));
  return std_normal_lpdf(z |) - log(-z) + log1m(lba_mills_gap(-z));
}

// log(Phi(hi) - Phi(lo)) for hi > lo
real lba_log_Phi_diff(real lo, real hi) {
  if (lo + hi >= 0) return log_diff_exp(lba_log_Phi(-lo), lba_log_Phi(-hi));
  return log_diff_exp(lba_log_Phi(hi), lba_log_Phi(lo));
}

// log of the standard normal probability of a narrow interval from z_lo to z_hi
real lba_log_phi_int_narrow(real z_lo, real z_hi) {
  real dz = z_hi - z_lo;
  real z_m = 0.5 * (z_lo + z_hi);
  return log(dz) + std_normal_lpdf(z_m |) + log1p(square(dz) / 24 * (square(z_m) - 1));
}
