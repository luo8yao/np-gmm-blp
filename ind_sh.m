function f = ind_sh(expdelta,expmu)
% JT by S (J : products, T: markets, S: simulated individuals)
% This function computes the "individual" probabilities of choosing each brand

% Written by Aviv Nevo, May 1998.
% Modified by Jinhyuk Lee, 2009

global T prods nn

numer = expmu.*kron(ones(1,nn),expdelta);  % exp(delta + mu) : JT by S

    a = reshape(numer,prods,T*nn);
    b = sum(a);
    c = repmat(b,prods,1);
    sum1 = reshape(c,prods*T,nn);
    denom = 1 + sum1;

f = numer./denom;
