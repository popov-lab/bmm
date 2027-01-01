// log density of response times and decisions under the 4-parameter diffusion model, all rows at once
real ddm_lpdf(vector rt, vector mu, vector drift, vector bound, vector ndt, vector zr, array[] int dec) {
  int N = rows(rt);
  vector[N] t = rt - ndt;
  if (min(t) <= 0 || min(zr) <= 0 || max(zr) >= 1) {
    return negative_infinity();
  }
  vector[N] up = to_vector(dec);
  vector[N] u = t ./ square(bound);
  vector[N] ws = zr + up .* (1 - 2 * zr);
  array[N] int idx_small;
  array[N] int idx_large;
  int n_small = 0;
  int n_large = 0;
  real lg = 0;
  for (n in 1:N) {
    if (u[n] < 0.4) {
      n_small += 1;
      idx_small[n_small] = n;
    } else {
      n_large += 1;
      idx_large[n_large] = n;
    }
  }
  if (n_small > 0) {
    vector[n_small] iu = inv(u[idx_small[1:n_small]]);
    vector[n_small] w = ws[idx_small[1:n_small]];
    vector[n_small] p = exp(-2 * (1 - w) .* iu);
    vector[n_small] r = exp(-2 * w .* iu);
    vector[n_small] q = p .* r;
    lg += -0.918938533204673 * n_small + 1.5 * sum(log(iu)) - 0.5 * dot_product(square(w), iu)
          + sum(log(w + (w + 2) .* q .* r + (w - 2) .* p + (w + 4) .* square(square(q) .* r)
                    + (w - 4) .* square(p .* q)));
  }
  if (n_large > 0) {
    vector[n_large] ul = u[idx_large[1:n_large]];
    vector[n_large] w = ws[idx_large[1:n_large]];
    vector[n_large] E2 = exp(-9.869604401089358 * ul);
    vector[n_large] E = sqrt(E2);
    vector[n_large] c = cos(pi() * w);
    lg += 1.1447298858494 * n_large - 4.934802200544679 * sum(ul) + sum(log(sin(pi() * w)))
          + sum(log1p(4 * c .* E2 .* E + 3 * (4 * square(c) - 1) .* square(square(E2))));
  }
  return dot_product((2 * up - 1) .* drift .* bound, ws) - 0.5 * dot_product(square(drift), t)
         - 2 * sum(log(bound)) + lg;
}
