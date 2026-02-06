function [f, g, comp_obj, cpu_obj]= npgmm_obj(theta2)
% This function computes the GMM objective function and gradients of
% NPGMM

% Written by Hui Liu, August 2022

global x v IV WeightM T prods lambda_base PX 

% Step : Calculate Objective Function
tic;
t = cputime;

expmu = exp(mufunc(theta2));
delta = delta_inversion(expmu,lambda_base);
beta = PX*delta;
xi = delta - x*beta;

mom = xi'*IV;               % (1 by JT) * (JT by Ni) where Ni =  # of instruments.
f = mom/WeightM*mom'; 

comp_obj = toc;
cpu_obj = cputime - t;

% Step : Calculate Gradient
  if nargout > 1
      indi_choice_random = expmu.*lambda_base;
      dSdtheta2 = zeros(T*prods,length(theta2));
      for i = 1:length(theta2)
              dSdtheta2(:,i) = mean( (indi_choice_random.*x(:,i).*v(i,:)),2);
      end
      ddeltadtheta2 = -1./mean(indi_choice_random,2).*dSdtheta2;
      temp = PX*ddeltadtheta2;
      dxidtheta2 = ddeltadtheta2 - x*temp;

      g = 2*dxidtheta2'*IV/WeightM*mom';
  end

end