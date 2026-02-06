function mu = mufunc(theta2)

% This function computes the non-linear part of the utility (mu_ijt in the Guide)
% JT by S   (J : products, T: markets, S: simulated individuals)
% Written by Aviv Nevo, May 1998.

global x v

mu = x*diag(theta2)*v;
