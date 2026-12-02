functions {
  vector rhs(real t, vector y, real rate) {
    return rate * y;
  }
  vector rhs(real t, vector y, vector rate) {
    return rate .* y;
  }
  matrix jac(real t, vector y, real rate) {
    return append_col(diag_matrix(rep_vector(rate, num_elements(y))), y);
  }
  matrix jac(real t, vector y, vector rate) {
    return append_col(diag_matrix(rate), diag_matrix(y));
  }
  vector algebra(vector y, real rate) {
    return y - rate;
  }
}
transformed data {
  vector[1] y = [1]';
  array[1] vector[1] plain = ode_rk45(rhs, y, 0, {1}, 0.5);
  array[1] vector[1] analytic = ode_rk45(rhs, jac, y, 0, {1}, 0.5);
  array[1] vector[1] tolerances = ode_rk45_tol(rhs, jac, y, 0, {1}, 1e-6,
                                              1e-6, 1000, 0.5);
  real err = ode_jacobian_error(rhs, jac, 0, y, 0.5);
  vector[1] root = solve_newton(algebra, y, 0.5);
}
