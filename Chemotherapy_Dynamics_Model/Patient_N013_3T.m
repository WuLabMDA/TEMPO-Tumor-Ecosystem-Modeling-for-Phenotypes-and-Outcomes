% =========================================================================
% Patient_N013_3T.m
%
% PHASE-AWARE SIX-LAMBDA CHEMOTHERAPY MODEL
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
% Late treatment/remodelling is represented by FIXED late-phase target rates:
%
%   lambda_late_cc, lambda_late_treg, lambda_late_teff,
%   lambda_late_m,  lambda_late_ec,   lambda_late_f
%
% Effective intrinsic rate:
%
%   lambda_i_eff(t) = (1-h(t))*lambda_i + h(t)*lambda_late_i
%
% This phase-blend formulation allows the six patient-specific lambda_i values
% to focus on the early/T1 dynamics while the late dynamics approach a fixed
% late-treatment target rate.
%
% with a smooth logistic phase function:
%
%   h(t) = 1/(1 + exp(-phase_k*(t-phase_mid)))
%
% Default global transition (immediately after Tx=1.50):
%   phase_mid = 1.55
%   phase_k   = 80
%
%
% IMPORTANT FOR MACHINE LEARNING
% ------------------------------
% lambda_late_i are fixed model quantities, not patient-specific fitted
% features. The patient-specific feature vector remains:
%
%   [lambda_cc lambda_treg lambda_teff lambda_m lambda_ec lambda_f]
%
% =========================================================================


inputs = struct();

%% 1. PATHS
inputs.pathd.results_folder = 'imc_bc_chemotherapy_N013_phaseaware_pseudotime';
inputs.pathd.short_name     = 'N013_phaseaware_pseudotime';
inputs.pathd.runident       = 'N013_phaseaware_pseudotime';
%% 2. SIX-STATE MODEL
inputs.model.input_model_type = 'charmodelC';
inputs.model.exe_type         = 'standard';   % Explicit: required by AMIGO_GRank
inputs.model.n_st              = 6;
inputs.model.st_names          = char('CC','Treg','Teff','M','EC','F');

%% =========================================================================
% 3. REFERENCE Gr AND mu VALUES
% =========================================================================
%
% These values are used ONLY to automatically construct the reference
% lambda_i values:
%
%             lambda_i = Gr_i - mu_i
%
% They are NOT estimated separately in the reduced model.
%
% State order:
%
%       CC      Treg     Teff     M       EC       F
%
% =========================================================================

     % Gr_cc   % Gr_treg  % Gr_teff  % Gr_m  % Gr_ec   % Gr_f
Gr_ref = [0.00915 0.055 4.85 5.10 0.105 8.85];  

 % mu_cc   % mu_treg  % mu_teff  % mu_m  % mu_ec   % mu_f
mu_ref = [ 0.27 0.09 0.00105 0.0025 0.015 0.001];     

%% =========================================================================
% 4. AUTOMATICALLY CALCULATE lambda_i
% =========================================================================
%
% No manual lambda calculation is required.
%
% =========================================================================


lambda_ref = Gr_ref - mu_ref;


% Give each value a readable name.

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
%
% Only lambda_* replaces Gr_* and mu_*.
%
% ALL alpha_*, k_* and kcarb_* parameters remain explicitly represented.
%
% =========================================================================


inputs.model.par_names = char( ...
'lambda_cc',  'alpha_ar',  'alpha_ki67', 'k_cd68', 'k_cd163', 'k_vimentin', 'k_sma', 'k_caveolin1',...
'k_cd31c','k_pd1', 'k_cd8','k_gzmb','kcarb_cc', ...
'lambda_treg', 'alpha_cd4', 'alpha_hladr','k_ido', 'k_cd31t','k_tox', 'k_foxp3', 'k_helios','kcarb_treg', ...
'lambda_teff', 'alpha_ox40', 'alpha_icos', 'alpha_cd3', 'k_cd45', 'k_pdl1', 'kcarb_teff', ...
'lambda_m', 'alpha_cd11c', 'alpha_cd68m', 'k_cd31m','k_pdpn', 'kcarb_m', ...
'lambda_ec', 'kcarb_ec', ...
'lambda_f', 'alpha_pdgfrb', 'k_caveolin1e','kcarb_f', ...
'lambda_late_cc','lambda_late_treg','lambda_late_teff', ...
'lambda_late_m','lambda_late_ec','lambda_late_f', ...
'phase_mid','phase_k','phase_mid_teff','phase_k_teff');

inputs.model.n_par = size(inputs.model.par_names,1);


%% =========================================================================
% 6. REDUCED SIX-STATE ODE MODEL
% =========================================================================
%
% GENERAL FORM:
%
% dX_i/dt =
%
%       lambda_i*X_i*(1-X_i/100)
%
%     + alpha terms
%
%     + explicit biological interaction terms
%
%     - kcarb_i*X_i
%
%
% The previous:
%
%       Gr_i*X_i*(1-X_i/100)
%
% and:
%
%       -mu_i*X_i
%
% are removed.
%
% =========================================================================


inputs.model.eqns = char( ...
'dCC = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_cc + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_cc)*CC*(1-CC/100) + (alpha_ar+alpha_ki67)*CC + (k_cd68+k_cd163)*(M/100)*CC + (k_vimentin+k_sma+k_caveolin1)*(F/100)*CC + k_cd31c*(EC/100)*CC - (k_pd1+k_cd8+k_gzmb)*(Teff/100)*CC - kcarb_cc*CC', ...
'dTreg = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_treg + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_treg)*Treg*(1-Treg/100) + (alpha_cd4+alpha_hladr)*Treg - k_ido*(M/100)*Treg + k_cd31t*EC*(Treg/100) - k_tox*Teff*(Treg/100) - k_foxp3*Treg*(Teff/100) - k_helios*Treg*Teff/100 - kcarb_treg*Treg', ...
'dTeff = ((1-1/(1+exp(-phase_k_teff*(t-phase_mid_teff))))*lambda_teff + (1/(1+exp(-phase_k_teff*(t-phase_mid_teff))))*lambda_late_teff)*Teff*(1-Teff/100) + (alpha_ox40+alpha_icos+alpha_cd3)*Teff + k_tox*Teff*Treg/100 - k_foxp3*Treg*Teff/100 - k_helios*Treg*Teff/100 - (k_pd1+k_cd8+k_gzmb)*Teff*CC/100 - k_cd45*Teff*M/100 - k_pdl1*M*Teff/100 - kcarb_teff*Teff', ...
'dM = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_m + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_m)*M*(1-M/100) + (alpha_cd11c+alpha_cd68m)*M + k_cd45*Teff*M/100 + k_cd31m*EC*M/100 + k_pdpn*F*M/100 - (k_cd163+k_cd68)*M*CC/100 - k_ido*M*Treg/100 - k_pdl1*M*Teff/100 - kcarb_m*M', ...
'dEC = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_ec + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_ec)*EC*(1-EC/100) - (k_vimentin-k_caveolin1)*F*EC/100 - k_cd31c*EC*CC/100 - k_cd31t*EC*Treg/100 - k_cd31m*EC*M/100 - kcarb_ec*EC', ...
'dF = ((1-1/(1+exp(-phase_k*(t-phase_mid))))*lambda_f + (1/(1+exp(-phase_k*(t-phase_mid))))*lambda_late_f)*F*(1-F/100) + alpha_pdgfrb*F - k_caveolin1e*EC*F/100 + k_vimentin*EC*F/100 - k_pdpn*M*F/100 - (k_vimentin+k_sma+k_caveolin1)*F*CC/100 - kcarb_f*F');


%% =========================================================================
% 7. REFERENCE / FIXED MODEL PARAMETER VALUES
% =========================================================================
%
% IMPORTANT:
%
% Order MUST match inputs.model.par_names exactly.
%
% The six lambda values are automatically calculated above.
%
% =========================================================================


inputs.model.par = [ ...
    lambda_cc 0.34 0.6027 0.0273 0.117 0.35 0.129 0.571 0.134 0.823 0.130 0.122 0.198 ...       
    lambda_treg 0.625 1.04 0.097 0.078 0.115 0.016 0.110 0.11 ...        
    lambda_teff 0.9100 0.986 0.751 0.4818 0.0108 0.19035 ...    
    lambda_m 0.65 1.244 0.08 0.06 0.179 ...      
    lambda_ec 0.2155 ... 
    lambda_f 0.673 0.0571 0.20023 ...
    0 0 0 0 0 0 ...      % lambda_late_* : runner replaces with fixed late rates
    1.20 8, ...                % phase_mid, phase_k
    1.20 8];                   % phase_mid_teff, phase_k_teff   

%% =========================================================================
% 8. VERIFY MODEL PARAMETER VECTOR
% =========================================================================
%
% This catches accidental mismatch between par_names and par.
%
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
% 9. N013 REAL EXPERIMENTAL DATA
% =========================================================================
%
% State order: [CC Treg Teff M EC F]
%
% =========================================================================

state_percent_min = 0;
state_percent_max = 100;

X_T0 = [79.1964996 1.034208433	6.165473349	2.207637232	1.571201273	9.824980111];

X_T1 = [5.431522826	2.632455848	29.62345885	30.78973675	2.465844718	29.05698101];

X_T2 = [2.54345	0.517598344	19.01169772	33.59565217	0.155279503	44.16977226];


%% =========================================================================
% 10. NORMALIZED TIME / PSEUDO GRID
% =========================================================================

t_T0 = 0;
t_T1 = 1;
t_Tx = 1.50;
t_T2 = 2;

pseudo_dt = 0.1;

% Base 0.1 grid plus the exact Tx value.
pseudo_time_all = unique([ ...
    (t_T0:pseudo_dt:t_T2)'; ...
    t_Tx]);

pseudo_time_all = sort(pseudo_time_all);

real_time = [t_T0;t_T1;t_T2];

is_real_time = ...
    abs(pseudo_time_all-t_T0)<1e-12 | ...
    abs(pseudo_time_all-t_T1)<1e-12 | ...
    abs(pseudo_time_all-t_T2)<1e-12;

is_pseudo_time = ~is_real_time;

fit_mask_default = pseudo_time_all <= t_Tx + 1e-12;

assert(t_T0 < t_T1 && t_T1 < t_Tx && t_Tx < t_T2, ...
    'Require T0 < T1 < Tx < T2.');

assert(all(X_T0>=0 & X_T0<=100));
assert(all(X_T1>=0 & X_T1<=100));
assert(all(X_T2>=0 & X_T2<=100));


%% =========================================================================
% 11. BASE AMIGO EXPERIMENT
% =========================================================================
%
% The runner replaces this with the weighted real+pseudo fitting dataset.
%
% =========================================================================

inputs.exps.n_exp = 1;

inputs.exps.exp_y0{1} = X_T0;

inputs.exps.t_f{1} = t_T1;

inputs.exps.n_s{1} = 2;

inputs.exps.t_s{1} = [t_T0 t_T1];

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
% 13. PARAMETER ESTIMATION / FIM SETTINGS: SIX LAMBDAS WITH FIXED BETA
% =========================================================================
%
% The runner selects ONLY:
%
%       lambda_cc
%       lambda_treg
%       lambda_teff
%       lambda_m
%       lambda_ec
%       lambda_f
%
% =========================================================================

% Base/default PE configuration.
%
% Preliminary late-rate calibration is overridden by the runner to use a
% heteroscedastic likelihood so all six cell types contribute comparably.
%
% The FINAL pseudo-time fit is overridden by the runner to:
%
%       PEcost_type = 'llk'
%       llk_type    = 'hetero'
%
% with inputs.exps.error_data{1} supplying the time- and state-specific
% standard deviations.  This preserves weighted real/pseudo observations
% without relying on PEsol.lsq_Qmat, which is absent from this R2019c build.
%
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
%inputs.nlpsol.eSS.maxtime      = 2;
inputs.nlpsol.eSS.local.solver = 'fmincon';
inputs.nlpsol.eSS.local.finish = 'fmincon';

% =========================================================================
% INDEPENDENT INTERVAL CALIBRATION NOTE
% =========================================================================
%
% Fit 1 estimates lambda^(01) from T0 -> T1.
% Fit 2 estimates lambda^(12) from T1 -> T2.
%
% The runner performs two separate AMIGO analyses.  The fitted lambda vectors
% are not constrained to be equal.
%
% =========================================================================

% Keep AMIGO's native diagnostic figures enabled; the runner exports them
% to PNG in the requested N009 results directory.
inputs.plotd.plotlevel = 'full';