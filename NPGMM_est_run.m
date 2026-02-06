function est_output = NPGMM_est_run(di,nstarts,Eb0,n_mkt,n_brn,n_sim)
% NPGMM Estimation using DFS synthetic dataset in their Monte Carlo
% Experiments
% Written by Hui Liu (2022), largely based on the ABLP code of Lee–Seo (2013)

%%%%%%%%%%% 
% SETTINGS
%%%%%%%%%%%
global x v share IV PX WeightM max_NPGMM_iter 
global lambda_base expdeltaold  
global prods T nn                                     % for mksharesim.m
global tol_inner max_cm
global MY_INV_HESSIAN


randn('seed',154+di)                                  % reset normal random number generator
rand('seed',154+di)                                   % reset udiform random number generator

T = n_mkt;                                            % # Markets
prods = n_brn;                                        % # products
nn = n_sim;                                           % # draws to simulate shares
starts = nstarts;                                     % # random start values to check during estimation
max_cm = 3000;

tol_inner = 1.e-6;                                    % for contraction mapping
NPGMM_tol = 1e-6;
display_level = 2;                                    % 1: less, 2: more

%%%%%%%%%%%%%%%%%%%%%%%%
% TRUE PARAMETER VALUES
%%%%%%%%%%%%%%%%%%%%%%%%
costparams = ones(6,1)/2;
betatrue = [0 1.5 1.5 .5 -3]';                        % true mean tastes
betatrue(1) = Eb0;
K = size(betatrue,1)-1;                               % # attributes
covrc = diag( [ .5 .5 .5 .5 .2] );                    % true co-variances in tastes
rctrue = covrc(find(covrc));
v = randn(length(betatrue),nn);                       % draws for share integrals during estimation
rc = chol(covrc)'*v;                                  % draws for share integrals for data creation
sigmaxi=1;
covX = -.8*ones(K-1)+1.8*eye(K-1);                    % allow for correlation in X's
covX(1,3) = .3;
covX(2,3) = .3;
covX(3,1) = .3;
covX(3,2) = .3;

%%%%%%%%%%%%%%%%%%%%%
% SIMULATE DATA
%%%%%%%%%%%%%%%%%%%%%
randn('seed',4999+di)                                 % reset normal random number generator
rand('seed',4999+di)                                  % reset udiform random number generator
xi = randn( T*prods,1)*sigmaxi;                       % draw demand shocks
A = [kron(ones(T,1), randn( prods,K-1)*chol(covX))];  % product attributes
prand = rand( T*prods,1)*5;
price = 3 +   xi*1.5 +  prand + sum(A,2);
z = rand( T*prods,length(costparams)) + 1/4*repmat( abs( prand +  sum(A,2)*1.1 ) ,1,length(costparams));
x = [ones(T*prods,1) A price];

[share,nopurch] = mksharesim(betatrue,x,xi,rc);
y = log(share) - log(kron(nopurch,ones(prods,1)));    % log-odds ratio
iv = [ones(prods*T,1) A z];                           % matrix of instruments

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2SLS ESTIMATION OF HOMOGENEOUS LOGIT MODEL 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%xhat = iv*inv(iv'*iv)*iv'*x; % cause error because the size of iv when j
%is large
xhat = iv * ((iv' * iv) \ (iv' * x));
PX2sls = inv(xhat'*xhat)*xhat';                       % project. matrix on weighted x-space for 2SLS
beta2sls = PX2sls*y;
se2sls = sqrt(diag( mean((y-x*beta2sls).^2)*inv(xhat'*xhat) ));

expmeanval0 = exp(y);

IV = [ones(T*prods,1) A z A.^2 A.^3 z.^2 z.^3 prod(A,2) prod(z,2) kron(A(:,1),ones(1,size(z,2))).*z  kron(A(:,2),ones(1,size(z,2))).*z];
W = inv(IV'*IV);
PX = inv(x'*IV*W*IV'*x)*x'*IV*W*IV';
WeightM = IV'*IV;
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% NPGMM ESTIMATION OF RANDOM COEFFICIENTS LOGIT MODEL 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sigmatrue = diag(chol(covrc));   
n_ch = length(betatrue);
delta_lgt = y;   % Y  = delta_lgt
expdeltaold = exp(delta_lgt);

% Starting Points
theta20 = 0.5*abs(beta2sls);
startvalues = repmat(theta20',starts,1).* cat(2,ones(size(theta20)),rand([starts-1,size(theta20',2)] )' *1 )';
 
% Storage
iterations = zeros(starts,1);
major_iters = zeros(starts,1);
ExitInfos = zeros(starts,1);
fvals = zeros(starts,1);
NPGMM_Newton_time = zeros(starts,max_NPGMM_iter+1);    % time for outer update of delta
thetas = zeros(starts,2*n_ch);
fcounts = zeros(starts,1);
comp_time = zeros(starts,1);
cpu_time = zeros(starts,1);
meanval_time = zeros(starts,1);                        % time for initial computation of delta given starting point

if display_level==1
    Display_option = 'off';
elseif display_level==2
    Display_option = 'iter';
else
    Display_option = 'off';
end

for reps = 1:starts
    % Iditial guess for mean and heterogeneity parameters
    theta2 = startvalues(reps,:)';  % theta2
    theta2_old = theta2;
    delta_time = tic;
    delta_old = meanval(theta2); %it takes too long when J is large
    meanval_time(reps,:) = toc(delta_time);
    expmu = exp(mufunc(theta2));
    lambda_base = lambda_inversion(expmu, delta_old);

    %tic;
    NPGMM_Newton_outer = tic;
    t = cputime;
    NPGMM_iter = 0;
    fcount = 0;
    major_iter = 0;
    tolfun = 1e-2;  % loose initial tolerance
    MY_INV_HESSIAN = [];
    count_down_to_failure = 100;
    
    if display_level==1
        disp('====================================================================')
        disp(['Dataset ID :', num2str(di,'%4.0f')]);
        disp(['Startvalue ID : ', num2str(reps,'%4.0f')]);
        disp(['Inner_Iteration ID : ', num2str(NPGMM_iter+1,'%4.0f')]);
        disp('====================================================================')
        fprintf('iter      fval         grad        delta        theta     exitflag\n')
    end
    
    while  1
        NPGMM_iter = NPGMM_iter + 1; 
        if display_level==2
            disp('====================================================================')
            disp(['Dataset ID :', num2str(di,'%4.0f')]);
            disp(['Startvalue ID : ', num2str(reps,'%4.0f')]);
            disp(['Inner_Iteration ID : ', num2str(NPGMM_iter,'%4.0f')]);
        end
        
        % Minimize over theta2
        tolfun = max(tolfun/10,NPGMM_tol);
        options = optimset('GradObj','on','Hessian','off','LargeScale','off',...
                'TolX',1e-14,'TolFun',tolfun,'MaxFunEvals',1000,'MaxIter',400,...
                'Display',Display_option); 

        [theta2,fval,exitflag,output,grad] = fminunc(@npgmm_obj,theta2,options);

        fcount = fcount + output.funcCount;
        major_iter = major_iter + output.iterations;
        expmu = exp(mufunc(theta2));

        % updating delta using Newton's method, and then update lambda
        NPGMM_Newton_inner = tic;
        new_delta = ablp_inversion(theta2,delta_old);
        NPGMM_Newton_time(reps,NPGMM_iter) = toc(NPGMM_Newton_inner);

        lambda_base = lambda_inversion(expmu, new_delta);

        % Terminating conditions
        thetanorm = max(abs(theta2 - theta2_old));
        theta2_old = theta2;
        delta_error = max(abs(new_delta - delta_old));
        delta_old = new_delta;
        gradnorm = max(abs(grad)); 
        
        if display_level==2
            disp('====================================================================')
            fprintf('iter      fval         grad        delta        theta     exitflag\n')
        end
        fprintf('%2.0f  %11.6g  %11.6g  %11.6g  %11.6g  %7.0f\n  ', ...
                 NPGMM_iter, fval, gradnorm, delta_error, thetanorm, exitflag);
        if NPGMM_iter>max_NPGMM_iter
            disp('number of iterations exceeds max_iter')
            ExitInfo = -100;
            break;
        end
        if (thetanorm<NPGMM_tol)
           % if (gradnorm<ABLP_tol)  && (delta_error<ABLP_tol)
             if (delta_error<NPGMM_tol) 
                disp('Converged!!!!!!!!!!!!!!!!!!!!!!!!!!!')
                ExitInfo = 1;
                break;
            else
                count_down_to_failure = count_down_to_failure - 1;
                if count_down_to_failure<=0
                    disp('Failed!!!!!!!!!!!!!!!!!!!!!!!!!!!')
                    ExitInfo = -200;
                    break;
                end
                if exitflag~=1
                    MY_INV_HESSIAN = inv_hessian(@npgmm_obj,theta2);
                    theta2 = theta2 - MY_INV_HESSIAN*grad;        % newton step for minimization
                    disp('Finite difference Hessian computed');
                end
            end
        else
            count_down_to_failure = 100;
        end
    end
    disp(['time: ' num2str(cputime-t) ' seconds']);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Saving outputs of ABLP estimation per starting point
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
    iterations(reps,:) = NPGMM_iter;
    major_iters(reps,:) = major_iter;
    ExitInfos(reps,:) = ExitInfo;
    fvals(reps,:) = fval;
    theta1 = PX*new_delta;
    theta= [theta1;abs(theta2)];
    thetas(reps,:) = theta';
    fcounts(reps,:) = fcount;
    comp_time(reps,:) = toc(NPGMM_Newton_outer);
    cpu_time(reps,:) = cputime - t;
end

% return values
est_output.ExitInfos = ExitInfos;
est_output.iterations = iterations;
est_output.major_iters = major_iters;
est_output.fcounts = fcounts;
est_output.comp_time = comp_time;
est_output.cpu_time = cpu_time;
est_output.meanval_time = meanval_time;
est_output.thetas = thetas;
est_output.fvals = fvals;
est_output.Newton_time = NPGMM_Newton_time;



total_comp_time = sum(comp_time);
total_cpu_time = sum(cpu_time);
[min_fval,min_loc] = min(fvals);

% (0) ===================
diary table_result.out;

disp('==================================================================')
disp('                           NPGMM Estimation')
disp('==================================================================')
format short;
disp('(0) Environment')
disp('   nprod(J)  nmkt(T)  ns(S)     nchar(K)   beta0    std of xi   ')
disp([prods T nn n_ch betatrue(1,1) sigmaxi ])
disp('==================================================================')
disp(['Data ID : ', num2str(di,'%4.0f')]);
disp(['Maximum Number of Iters : ', num2str(max_NPGMM_iter,'%4.0f')]);
disp('==================================================================')
disp(['Comp_Time :', num2str(total_comp_time,'%15.2f')]);
disp(['CPU_Time :', num2str(total_cpu_time,'%15.2f')]);
disp('==================================================================')

format long;
disp('(1) Exitflag and Fval of the NPGMM Estimation ')
disp([ (1:starts)' ExitInfos fvals ])
disp('(2) Location and Minimum value on Convergence')
disp([min_loc, min_fval]) 

format short;
disp('(3) Iter, Fcount, and Comp/CPU Time of the NPGMM Estimation')
disp([ (1:starts)' iterations fcounts comp_time cpu_time ] )
disp('(4) True parameters')
disp([1 betatrue' sigmatrue'])
disp('(5) The NPGMM Estimate')
disp([ min_loc thetas(min_loc,:) ])
disp('(6) The NPGMM Fixed Points')
disp([ (1:starts)' thetas ])

disp('==================================================================')

diary off



