clear;clc;

global max_ABLP_iter max_NPGMM_iter

% setup maximum # of outer iteration for both ABLP and NPGMM
max_ABLP_iter = 100;
max_NPGMM_iter = 100;

% setup market values
ns = 1;               % # of simulations
nstarts = 1;          % # of random starting points
Eb0 = 0;
n_mkt = 100;
n_brn = 25;
n_sim = 1000;
optt = [2, 6];        % optimal number of threads for ABLP and NPGMM: J = 25, T = 100

% save the results
ABLP_Major_iters = zeros(nstarts,ns);
ABLP_Iterations = zeros(nstarts,ns);
ABLP_ExitInfos = zeros(nstarts,ns);
ABLP_Fcounts = zeros(nstarts,ns);
ABLP_Comp_time = zeros(nstarts,ns);
ABLP_Cpu_time = zeros(nstarts,ns);
ABLP_Meanval_time = zeros(nstarts,ns);
ABLP_Thetas = zeros(nstarts,10,ns);
ABLP_Fvals = zeros(nstarts,ns);
ABLP_outer_time = zeros(nstarts,max_ABLP_iter+1,ns);

NPGMM_Major_iters = zeros(nstarts,ns);
NPGMM_Iterations = zeros(nstarts,ns);
NPGMM_ExitInfos = zeros(nstarts,ns);
NPGMM_Fcounts = zeros(nstarts,ns);
NPGMM_Comp_time = zeros(nstarts,ns);
NPGMM_Cpu_time = zeros(nstarts,ns);
NPGMM_Meanval_time = zeros(nstarts,ns);
NPGMM_Thetas = zeros(nstarts,10,ns);
NPGMM_Fvals = zeros(nstarts,ns);
NPGMM_outer_time = zeros(nstarts,max_NPGMM_iter+1,ns);


for i = 1:ns

ndi = i+5; 

LASTN = maxNumCompThreads(optt(1))
pause(5);

ABLP_result = ABLP_est_run(ndi,nstarts,Eb0,n_mkt,n_brn,n_sim);

ABLP_Major_iters(:,i) = ABLP_result.major_iters;
ABLP_Iterations(:,i) = ABLP_result.iterations;
ABLP_ExitInfos(:,i) = ABLP_result.ExitInfos;
ABLP_Fcounts(:,i) = ABLP_result.fcounts;
ABLP_Comp_time(:,i) = ABLP_result.comp_time;
ABLP_Cpu_time(:,i) = ABLP_result.cpu_time;
ABLP_Meanval_time(:,i) = ABLP_result.meanval_time;
ABLP_Thetas(:,:,i) = ABLP_result.thetas;
ABLP_Fvals(:,i) = ABLP_result.fvals;
ABLP_outer_time(:,:,i) = ABLP_result.ABLP_time;

LASTN = maxNumCompThreads(optt(2))
pause(5);

NPGMM_result = NPGMM_est_run(ndi,nstarts,Eb0,n_mkt,n_brn,n_sim);

NPGMM_Major_iters(:,i) = NPGMM_result.major_iters;
NPGMM_Iterations(:,i) = NPGMM_result.iterations;
NPGMM_ExitInfos(:,i) = NPGMM_result.ExitInfos;
NPGMM_Fcounts(:,i) = NPGMM_result.fcounts;
NPGMM_Comp_time(:,i) = NPGMM_result.comp_time;
NPGMM_Cpu_time(:,i) = NPGMM_result.cpu_time;
NPGMM_Meanval_time(:,i) = NPGMM_result.meanval_time;
NPGMM_Thetas(:,:,i) = NPGMM_result.thetas;
NPGMM_Fvals(:,i) = NPGMM_result.fvals;
NPGMM_outer_time(:,:,i) = NPGMM_result.Newton_time;


end

