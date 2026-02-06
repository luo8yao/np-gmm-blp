function inv_H = inv_hessian(func,theta2)
% Computes finite difference Hessian

[fval,df0]=func(theta2);
N = length(theta2);
H0 = zeros(N);
dx = 1e-5;
for k=1:N
    theta_temp = theta2;
    theta_temp(k) = theta_temp(k) + dx;
    [fval,df] = func(theta_temp);
    H0(:,k) = (df - df0)/dx;
end
inv_H = inv((H0 + H0')/2);
end