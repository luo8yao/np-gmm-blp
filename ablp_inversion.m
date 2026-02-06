function [new_delta, model_share, ishares, dlnsdxi3d] = ablp_inversion(theta2,delta_base)
% function [new_delta, dlnsddel_all, ind_shares, share_mean] = ablp_inversion(theta2,delta_base)
% invert delta in the ABLP estimation

% Written by Jinhyuk Lee, 2009

global share T prods nn 

expdelta = exp(delta_base);
expmu = exp(mufunc(theta2));
ishares = ind_sh(expdelta,expmu);                % JT by ns

model_share = mean(ishares,2);                    % JT by 1
H00 = repmat(model_share,[1,prods]);              % JT by J

measure_err = log(share) - log(model_share);    %JT by 1

f = zeros(prods*T,1); % JT by 1
dlnsdxi3d = zeros(prods,prods,T);

for t = 1:T
    ids = (1:prods)' + (t-1)*prods;
	temp = ishares(ids,:);  % individual mkt share in one market (J by ns)
    H0 = H00(ids,:);       % mkt share in one market (J by J) (J repeated)
	H1 = temp*temp'/nn;                    % share_j*share_k matrix  (J by J)
	H = diag(H0(:,1)) - H1;                % H = (d share) / (d xi) (J by J)
    dlnsdxi3d(:,:,t) = H./H0;

	f(ids,1) =  dlnsdxi3d(:,:,t)\measure_err(ids,1); 
end

new_delta = delta_base + f;

end