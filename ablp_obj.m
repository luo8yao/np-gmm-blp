function [f, df, comp_obj, cpu_obj]= ablp_obj(theta2)
% This function computes the GMM objective function of Simple Model

% Written by Jinhyuk Lee, July 2009

global x IV WeightM PX 
global delta_base

% Step : Calculate Objective Function
tic;
t = cputime;

[delta, model_s_jt, shares, dlnsdxi3d] = ablp_inversion(theta2,delta_base);
if ~all(isfinite(delta)) || ~all(abs(delta)<log(realmax))
   f = 1e10;
   df = 1e10*ones(length(theta2),1);
   return
end

theta1 = PX*delta;
xi = delta - x*theta1; 

mom = xi'*IV;               % (1 by JT) * (JT by Ni) where Ni =  # of instruments.
f = mom/WeightM*mom';    % (1 by 1)

comp_obj = toc;
cpu_obj = cputime - t;

% Step : Calculate Gradient
if nargout>1                          % User-defined gradient
    temp = ABLP_jacob2(delta-delta_base,model_s_jt, shares,dlnsdxi3d)';
    df = 2*temp*IV/WeightM*mom';
end
end

function d_phi_d_theta = ABLP_jacob2(delta_diff,model_s_jt, ishares,dlnsdxi3d)
% This function computes the Jacobian of the implicit function that defines the mean utility

% Written by Jinhyuk Lee, 2009

global T prods nn x v

K = size(x,2);
% computing (d_phi)/(d_theta)
d_phi_d_theta = zeros(prods*T,K);
for k = 1:K 
    for t = 1:T
        ids = (1:prods)' + (t-1)*prods;
        temp = repmat(x(ids,k),1,nn) - repmat(x(ids,k)'*ishares(ids,:),prods,1);
        i_dsdtheta = ishares(ids,:).*repmat(v(k,:),prods,1).*temp;  % J by ns
        dsdtheta = mean(i_dsdtheta,2);
        
        A = i_dsdtheta*ishares(ids,:)';
        S = model_s_jt(ids);        % S() at market i.
        term1 = (A + A')./repmat(S*nn,[1,prods]);

        term2 = (ishares(ids,:)*ishares(ids,:)').*repmat(dsdtheta./(S.^2)/nn,1,prods);
        d_dlns_dxi_dtheta = -term1 + term2;     % d(d_lnS/d_xi)/d_sigma_k

        % d_lnS/d_sigma_k
        dlns_dtheta = dsdtheta./S;                    % d_lnS/d_sigma_k

        % d_phi_d_theta
        d_phi_d_theta(ids,k) = - dlnsdxi3d(:,:,t)\(d_dlns_dxi_dtheta*delta_diff(ids) + dlns_dtheta);
   end
end

end

