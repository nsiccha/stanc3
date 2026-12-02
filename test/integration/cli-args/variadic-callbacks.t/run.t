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
