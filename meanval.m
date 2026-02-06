function [delta,i_total] = meanval(theta2)
% This function computes the mean utility level

% Written by Aviv Nevo, May 1998.

% Revised by Lee-Seo

global share expdeltaold tol_inner max_cm
global T prods

expdeltaold0 = expdeltaold;
expmu = exp(mufunc(theta2));    % exp(mu)
run_market_by_market = 1;

if run_market_by_market==0  % Run all markets at the same time
    i = 0;
    maxnorm = 1;
    while maxnorm > tol_inner && i<max_cm
       % the following two lines are equivalent; however, the latter saves on the number of exponents
       % computed at therefore speeds up the computation by 5-10%
       % delta = deltaold + log(s_jt) - log(mktsh(expmvalold,expmu));

         expdelta = expdeltaold0.*share./mktsh(expdeltaold0,expmu); 

         t = abs(expdelta- expdeltaold0);
            maxnorm = max(t);

         expdeltaold0 = expdelta;
         i = i + 1;
    end
    disp(['# of iterations for delta convergence:  ' num2str(i)])
    delta = log(expdelta);
else % Run market by market
    i_total = 0;
    for t = 1:T
        ids = (1:prods)' + (t-1)*prods;
        i = 0;
        maxnorm = 1;
        while maxnorm > tol_inner && i<max_cm
            expdelta = expdeltaold0(ids,:).*share(ids,:)./ind_shnorm2(expdeltaold0(ids,:),expmu(ids,:)); 
            maxnorm = max(abs(expdelta- expdeltaold0(ids,:)));
            expdeltaold0(ids,:) = expdelta;
            i = i + 1;
        end
        i_total = i_total + i;
    end
    disp(['# of average iterations for delta convergence:' num2str(i_total/T)])
    delta = log(expdeltaold0);
end

end

function PROB = ind_shnorm2(expmeanval_tt,expmu_tt)

global nn prods
numer = repmat(expmeanval_tt,1,nn).*expmu_tt;        
sum1 = 1+sum(numer);
sum2 = repmat(sum1,prods,1);
SS = numer./sum2;                     % simulated shares for each draw
PROB = mean(SS,2);                      % expected share (i.e. mean across draws)
end
