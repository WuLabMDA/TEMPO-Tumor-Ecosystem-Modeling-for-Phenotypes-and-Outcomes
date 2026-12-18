% =========================================================================
% Patient_N043_3T_PhaseBlend_Chemo_Immunotherapy.m
%
% PHASE-AWARE SIX-LAMBDA CHEMOTHERAPY + IMMUNOTHERAPY MODEL
%
% Patient-specific estimated parameters (ONLY SIX):
%
%   lambda_cc
%   lambda_treg
%   lambda_teff
%   lambda_m
%   lambda_ec
%   lambda_f
%
% Atezolizumab:
%
%   u_atezo = 1        treatment ON
%   k_atezo = 0.80     fixed assumed checkpoint blockade
%
% Remaining checkpoint activity:
%
%   1 - u_atezo*k_atezo
%
% =========================================================================


inputs = struct();

%% 1. PATHS

inputs.pathd.results_folder = ...
    'imc_bc_chemo_immunotherapy_N043_phaseaware_pseudotime';

inputs.pathd.short_name = ...
    'N043_chemo_immunotherapy';

inputs.pathd.runident = ...
    'N043_chemo_immunotherapy';


%% 2. SIX-STATE MODEL

inputs.model.input_model_type = 'charmodelC';
inputs.model.exe_type         = 'standard';
inputs.model.n_st             = 6;

inputs.model.st_names = ...
    char('CC','Treg','Teff','M','EC','F');


%% =========================================================================
% 3. REFERENCE Gr AND mu VALUES
% =========================================================================

%              CC      Treg     Teff     M       EC      F

Gr_ref = [2.881, 0.355, 0.0485, 0.010, 5.941, 5.085];

mu_ref = [0.0739, 0.050, 0.09039, 0.0245, 0.085, 0.011];


%% =========================================================================
% 4. AUTOMATICALLY CALCULATE lambda_i
% =========================================================================

lambda_ref = Gr_ref - mu_ref;

lambda_cc   = lambda_ref(1);
lambda_treg = lambda_ref(2);
lambda_teff = lambda_ref(3);
lambda_m    = lambda_ref(4);
lambda_ec   = lambda_ref(5);
lambda_f    = lambda_ref(6);


fprintf('\n');
fprintf('============================================================\n');
fprintf(' AUTOMATICALLY CALCULATED REFERENCE lambda VALUES\n');
fprintf(' lambda_i = Gr_i - mu_i\n');
fprintf('============================================================\n');

fprintf('lambda_cc   = %.8f\n',lambda_cc);
fprintf('lambda_treg = %.8f\n',lambda_treg);
fprintf('lambda_teff = %.8f\n',lambda_teff);
fprintf('lambda_m    = %.8f\n',lambda_m);
fprintf('lambda_ec   = %.8f\n',lambda_ec);
fprintf('lambda_f    = %.8f\n',lambda_f);

fprintf('============================================================\n\n');


%% =========================================================================
% 5. MODEL PARAMETER NAMES
% =========================================================================

inputs.model.par_names = char( ...
'lambda_cc', 'alpha_ar', 'alpha_ki67', 'k_cd68', 'k_cd163', 'k_vimentin', 'k_sma', 'k_caveolin1', 'k_cd31c', ...
'k_pd1', 'k_cd8', 'k_gzmb', 'kcarb_cc', ...
'lambda_treg', 'alpha_cd4', 'alpha_hladr', 'k_ido', 'k_cd31t', 'k_tox', 'k_foxp3', 'k_helios', 'kcarb_treg', ...
'lambda_teff', 'alpha_ox40', 'alpha_icos', 'alpha_cd3', 'k_cd45', 'k_pdl1', 'kcarb_teff', ...
'lambda_m', 'alpha_cd11c', 'alpha_cd68m', 'k_cd31m', 'k_pdpn', 'kcarb_m', ...
'lambda_ec', 'kcarb_ec', 'lambda_f', 'alpha_pdgfrb', 'k_caveolin1e', 'kcarb_f', ...
'lambda_late_cc', 'lambda_late_treg', 'lambda_late_teff', ...
'lambda_late_m', 'lambda_late_ec', 'lambda_late_f', ...
'phase_mid', 'phase_k', 'phase_mid_teff', 'phase_k_teff', ...
'k_atezo', 'u_atezo');

inputs.model.n_par = size(inputs.model.par_names,1);


%% =========================================================================
% 6. SIX-STATE CHEMOTHERAPY + IMMUNOTHERAPY MODEL
% =========================================================================

inputs.model.eqns = char( ...
'dCC = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_cc + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_cc)*CC*(1-CC/100) + (alpha_ar+alpha_ki67)*CC + (k_cd68+k_cd163)*(M/100)*CC + (k_vimentin+k_sma+k_caveolin1)*(F/100)*CC + k_cd31c*(EC/100)*CC - (k_cd8+k_gzmb)*(Teff/100)*CC - kcarb_cc*CC', ...
'dTreg = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_treg + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_treg)*Treg*(1-Treg/100) + (alpha_cd4+alpha_hladr)*Treg - k_ido*(M/100)*Treg + k_cd31t*EC*(Treg/100) - k_tox*Teff*(Treg/100) - k_foxp3*Treg*(Teff/100) - k_helios*Treg*Teff/100 - kcarb_treg*Treg', ...
'dTeff = ((1-1/(1+exp(-phase_k_teff*(t-phase_mid_teff))))*lambda_teff + (1/(1+exp(-phase_k_teff*(t-phase_mid_teff))))*lambda_late_teff)*Teff*(1-Teff/100) + (alpha_ox40+alpha_icos+alpha_cd3)*Teff + k_tox*Teff*Treg/100 - k_foxp3*Treg*Teff/100 - k_helios*Treg*Teff/100 - (k_cd8+k_gzmb)*Teff*CC/100 - (1-u_atezo*k_atezo)*k_pd1*Teff*CC/100 - k_cd45*Teff*M/100 - (1-u_atezo*k_atezo)*k_pdl1*M*Teff/100 - kcarb_teff*Teff', ...
'dM = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_m + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_m)*M*(1-M/100) + (alpha_cd11c+alpha_cd68m)*M + k_cd45*Teff*M/100 + k_cd31m*EC*M/100 + k_pdpn*F*M/100 - (k_cd163+k_cd68)*M*CC/100 - k_ido*M*Treg/100 - k_pdl1*M*Teff/100 - kcarb_m*M', ...
'dEC = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_ec + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_ec)*EC*(1-EC/100) - (k_vimentin-k_caveolin1)*F*EC/100 - k_cd31c*EC*CC/100 - k_cd31t*EC*Treg/100 - k_cd31m*EC*M/100 - kcarb_ec*EC', ...
'dF = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_f + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_f)*F*(1-F/100) + alpha_pdgfrb*F - k_caveolin1e*EC*F/100 + k_vimentin*EC*F/100 - k_pdpn*M*F/100 - (k_vimentin+k_sma+k_caveolin1)*F*CC/100 - kcarb_f*F');


%% =========================================================================
% 7. REFERENCE / FIXED MODEL PARAMETER VALUES
% =========================================================================

% k_atezo = 0.80 : assumed fixed fractional checkpoint blockade
% u_atezo = 1    : atezolizumab ON

inputs.model.par = [ ...
lambda_cc 0.115 0.134 0.299 0.123 0.508 0.171 0.329 0.136 0.103 0.132 0.130 0.135...
lambda_treg 0.109 0.112 0.114 0.135 0.091 0.127 0.0510 0.1072...
lambda_teff 0.131 0.121 0.12 0.187 0.129  0.119...
lambda_m 0.201 0.307 0.119 0.102 0.100...
lambda_ec 0.124...
lambda_f 1.0596 0.31 0.103...
0 0 0 0 0 0 ...      % lambda_late
1.20 8 ...                % phase_mid, phase_k
1.10 8 ...                % phase_mid_teff, phase_k_teff
0.80 1];                   % k_atezo, u_atezo


%% =========================================================================
% 8. VERIFY MODEL PARAMETER VECTOR
% =========================================================================

assert( ...
    numel(inputs.model.par) == inputs.model.n_par, ...
    ['ERROR: Number of parameter values does not match ', ...
    'inputs.model.par_names.']);


fprintf('Total model parameters              = %d\n', ...
    inputs.model.n_par);

fprintf('Patient-specific estimated lambdas  = 6\n');

fprintf('Remaining parameters                = fixed\n\n');


%% =========================================================================
% 9. N009 REAL EXPERIMENTAL DATA
% =========================================================================
%
% State order: [CC Treg Teff M EC F]
%
% =========================================================================

state_percent_min = 0;
state_percent_max = 100;

X_T0 = [40.90312418	10.08138619	34.68101864	5.513258073	2.257810449	6.563402468];

X_T1 = [7.127112417	15.65025716	30.52902278	22.26304188	3.159441587	21.27112417];

X_T2 = [22.71223815	0.220507166	4.07938258	4.07938258	1.764057332	67.14443219];


%% =========================================================================
% 10. NORMALIZED TIME / PSEUDO GRID
% =========================================================================

t_T0 = 0;
t_T1 = 1;
t_Tx = 1.50;
t_T2 = 2;

pseudo_dt = 0.1;

pseudo_time_all = unique([ ...
    (t_T0:pseudo_dt:t_T2)'; ...
    t_Tx]);

pseudo_time_all = ...
    sort(pseudo_time_all);

real_time = ...
    [t_T0;t_T1;t_T2];

is_real_time = ...
    abs(pseudo_time_all-t_T0)<1e-12 | ...
    abs(pseudo_time_all-t_T1)<1e-12 | ...
    abs(pseudo_time_all-t_T2)<1e-12;

is_pseudo_time = ...
    ~is_real_time;

fit_mask_default = ...
    pseudo_time_all <= t_Tx + 1e-12;


assert( ...
    t_T0 < t_T1 && ...
    t_T1 < t_Tx && ...
    t_Tx < t_T2, ...
    'Require T0 < T1 < Tx < T2.');


assert(all(X_T0>=0 & X_T0<=100));
assert(all(X_T1>=0 & X_T1<=100));
assert(all(X_T2>=0 & X_T2<=100));


%% =========================================================================
% 11. BASE AMIGO EXPERIMENT
% =========================================================================

inputs.exps.n_exp = 1;

inputs.exps.exp_y0{1} = ...
    X_T0;

inputs.exps.t_f{1} = ...
    t_T1;

inputs.exps.n_s{1} = ...
    2;

inputs.exps.t_s{1} = ...
    [t_T0 t_T1];

inputs.exps.exp_data{1} = [ ...
    X_T0;
    X_T1
];


inputs.exps.n_obs{1} = 6;


inputs.exps.obs_names{1} = char( ...
    'Cancer_Cells', ...
    'Regulatory_T_Cells', ...
    'Effector_T_Cells', ...
    'Macrophages', ...
    'Endothelial_Cells', ...
    'Fibroblast');


inputs.exps.obs{1} = char( ...
    'Cancer_Cells=CC', ...
    'Regulatory_T_Cells=Treg', ...
    'Effector_T_Cells=Teff', ...
    'Macrophages=M', ...
    'Endothelial_Cells=EC', ...
    'Fibroblast=F');


%% =========================================================================
% 12. EXPERIMENTAL DATA TYPE
% =========================================================================

inputs.exps.data_type  = 'real';
inputs.exps.noise_type = 'homo_var';


%% =========================================================================
% 13. PARAMETER ESTIMATION / FIM SETTINGS
% =========================================================================
%
% Estimate ONLY:
%
%   lambda_cc
%   lambda_treg
%   lambda_teff
%   lambda_m
%   lambda_ec
%   lambda_f
%
% =========================================================================

inputs.PEsol.PEcost_type = 'lsq';
inputs.PEsol.lsq_type    = 'Q_I';
inputs.PEsol.CramerRao   = 1;


%% =========================================================================
% 14. NUMERICAL SETTINGS
% =========================================================================

inputs.ivpsol.ivpsolver  = 'cvodes';
inputs.ivpsol.senssolver = 'cvodes';
inputs.ivpsol.rtol       = 1.0D-6;
inputs.ivpsol.atol       = 1.0D-6;


%% =========================================================================
% 15. OPTIMIZATION SETTINGS
% =========================================================================

inputs.nlpsol.nlpsolver        = 'hyb_de_fmincon';

inputs.nlpsol.eSS.maxeval      = 300000;

% inputs.nlpsol.eSS.maxtime    = 2;

inputs.nlpsol.eSS.local.solver = 'fmincon';

inputs.nlpsol.eSS.local.finish = 'fmincon';


% =========================================================================
% INDEPENDENT INTERVAL CALIBRATION
% =========================================================================
%
% Fit 1: T0 -> T1
% Fit 2: T1 -> T2
%
% k_atezo and u_atezo remain fixed.
%
% =========================================================================


inputs.plotd.plotlevel = 'full';