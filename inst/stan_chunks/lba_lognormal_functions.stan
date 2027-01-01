// log(Phi(z_hi) - Phi(z_lo)) for an interval of width dz
real lba_lognormal_log_dPhi(real z_lo, real z_hi, real dz) {
  if (dz < 1e-4) return lba_log_phi_int_narrow(z_lo, z_hi);
  return lba_log_Phi_diff(z_lo, z_hi);
}

// log density of one accumulator's finishing time t, with a lognormal drift rate (meanlog v, sdlog s)
real lba_lognormal_single_lpdf(real t, real v, real b, real A, real s) {
  real z_hi = (log(b / t) - v) / s;
  real dz = -log1m(A / b) / s;
  return v + 0.5 * square(s) + lba_lognormal_log_dPhi(z_hi - dz - s, z_hi - s, dz) - log(A);
}

// log probability that one accumulator has not finished by time t, with a lognormal drift rate
real lba_lognormal_single_lccdf(real t, real v, real b, real A, real s) {
  real z_hi = (log(b / t) - v) / s;
  real dz = -log1m(A / b) / s;
  real z_lo = z_hi - dz;
  real log_tM = log(t) + v + 0.5 * square(s) + lba_lognormal_log_dPhi(z_lo - s, z_hi - s, dz);
  real log_u = log_sum_exp(log(A) + std_normal_lcdf(z_lo |), log(b) + lba_lognormal_log_dPhi(z_lo, z_hi, dz));
  return fmin((log_u > log_tM ? log_diff_exp(log_u, log_tM) : lba_log_floor()) - log(A), 0);
}
