function share = mktsh(expdelta, expmu)
% JT by 1  (J: # of products in each market, T: # of markets)
% This function computes the market share for each product

% Written by Aviv Nevo, May 1998.
% Modified by Jinhyuk Lee, 2009

share = mean(ind_sh(expdelta,expmu),2);
