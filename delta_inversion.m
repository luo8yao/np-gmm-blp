function delta = delta_inversion(expmu,lambda_base)

% This function computes the mean utility given lambda

% Written by Hui Liu, August 2022

global share

expdelta = share./mean(expmu.*lambda_base,2);
delta = log(expdelta);

end