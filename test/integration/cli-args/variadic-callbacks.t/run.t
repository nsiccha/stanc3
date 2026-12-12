Parentheses around callbacks are transparent, including overloaded names. Both
programs must typecheck and lower to C++, and format to the same resolved calls.

  $ stanc --o=plain.hpp model.stan
  $ stanc --auto-format --canonicalize=parentheses --o=plain.stan model.stan
  $ sed -e 's/(rhs,/(((rhs)),/g' -e 's/, jac,/, ((jac)),/g' -e 's/(algebra,/(((algebra)),/g' model.stan > parenthesized.stan
  $ stanc --o=parenthesized.hpp parenthesized.stan
  $ stanc --auto-format --canonicalize=parentheses --o=formatted.stan parenthesized.stan
  $ diff -u plain.stan formatted.stan

Parentheses must not let an invalid Jacobian bypass typechecking.

  $ sed 's/, ((jac)),/, ((rhs)),/g' parenthesized.stan > invalid.stan
  $ stanc --o=invalid.hpp invalid.stan 2> invalid.err
  [1]
  $ grep 'The return types are not compatible.' invalid.err
    The return types are not compatible.
  $ test ! -f invalid.hpp

Only user functions have generated callback functors. A user overload can
share a name with a built-in, even when both callbacks are parenthesized.

  $ sed 's/rhs/multiply/g' parenthesized.stan > overloaded.stan
  $ stanc --o=overloaded.hpp overloaded.stan
  $ grep 'struct multiply_variadic2_functor__' overloaded.hpp
  struct multiply_variadic2_functor__ {

Projections and built-ins have no user functor. Reject them at the offending
expression, in either callback position, without writing C++.

  $ cat > inputs <<'EOF'
  > functions {
  >   vector rhs(real t, vector y) { return t * y; }
  >   matrix jac(real t, vector y) { return t * identity_matrix(num_elements(y)); }
  > }
  > transformed data {
  >   vector[1] y = [1]';
  > EOF
  $ reject() {
  >   { cat inputs; echo "  print($1);"; echo '}'; } > bad.stan
  >   status=0
  >   stanc --o=bad.hpp bad.stan 2> bad.err || status=$?
  >   test "$status" = 1 && test ! -f bad.hpp &&
  >     grep -E '^Semantic error|^A callback|^\(<F1>|^  Expected [0-9]' bad.err
  > }
  $ reject 'ode_rk45((rhs, y).1, y, 0, {1})'
  Semantic error in 'bad.stan', line 7, column 17 to column 27:
  A callback to "ode_rk45" must be the name of a user-defined function.
  $ reject 'ode_rk45({rhs}[1], jac, y, 0, {1})'
  Semantic error in 'bad.stan', line 7, column 17 to column 25:
  A callback to "ode_rk45" must be the name of a user-defined function.
  $ reject 'ode_rk45(rhs, (jac, y).1, y, 0, {1})'
  Semantic error in 'bad.stan', line 7, column 22 to column 32:
  A callback to "ode_rk45" must be the name of a user-defined function.
  $ reject 'ode_jacobian_error(rhs, {jac}[1], 0, y)'
  Semantic error in 'bad.stan', line 7, column 32 to column 40:
  A callback to "ode_jacobian_error" must be the name of a user-defined function.
  $ reject 'ode_rk45(((multiply)), y, 0, {1})'
  Semantic error in 'bad.stan', line 7, column 19 to column 27:
  A callback to "ode_rk45" must be the name of a user-defined function.
  $ reject 'ode_jacobian_error(rhs, ((multiply)), 0, y)'
  Semantic error in 'bad.stan', line 7, column 34 to column 42:
  A callback to "ode_jacobian_error" must be the name of a user-defined function.

The minimum signature includes all callbacks and the outer result type.

  $ reject 'ode_rk45()'
  Semantic error in 'bad.stan', line 7, column 8 to column 18:
  (<F1>, vector, real, array[] real) => array[] vector
    Expected 4 arguments but found 0 arguments.
  $ reject 'dde_rk45()'
  Semantic error in 'bad.stan', line 7, column 8 to column 18:
  (<F1>, vector, data real, data array[] real, vector) => array[] vector
    Expected 5 arguments but found 0 arguments.
  $ reject 'ode_jacobian_error()'
  Semantic error in 'bad.stan', line 7, column 8 to column 28:
  (<F1>, <F2>, real, vector) => real
    Expected 4 arguments but found 0 arguments.
