function new_lambda = lambda_inversion(expmu, delta)
% This function computes lambda given delta

% Written by Hui Liu, 2022

global prods T nn 
    expu = exp(delta).*expmu;
    a = reshape(expu,prods,T*nn);
    b = sum(a);
    c = repmat(b,prods,1);
    sum1 = reshape(c,prods*T,nn);
    temp = 1 + sum1;

    new_lambda = 1./temp;
end