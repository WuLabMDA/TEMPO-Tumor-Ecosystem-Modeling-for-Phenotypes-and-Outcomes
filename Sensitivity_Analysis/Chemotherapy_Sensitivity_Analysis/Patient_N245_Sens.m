% =========================================================================
% Patient_N245_Lambda6_Sens_Definitions.m
%
% AMIGO2 GLOBAL SENSITIVITY ANALYSIS DEFINITION
% PHASE-AWARE SIX-LAMBDA MODEL
% PATIENT: N245
%
% This file is intentionally SELF-CONTAINED, like the original sensitivity
% definition file.  It contains:
%   1) Paths
%   2) Full six-state model
%   3) Full parameter list
%   4) Full ODE equations
%   5) Reference/fixed parameter values
%   6) N245 experimental initial conditions
%   7) Loading of FINAL fitted patient lambdas
%   8) Global sensitivity / GRank settings
%
% The six sensitivity parameters are:
%   lambda_cc, lambda_treg, lambda_teff, lambda_m, lambda_ec, lambda_f
%
% The fitted lambda values are loaded from the final AMIGO_PE result file.
% The remaining biological parameters, lambda_late_* values and phase
% parameters remain fixed.
% =========================================================================
%% =========================================================================
% 1. PATIENT / OUTPUT SETTINGS
% =========================================================================

patient_id = 'N245';

sensitivity_root = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\AMIGO2_R2019c\IMC_BC_Analysis\Sensitivity_Analysis\Chemotherapy\New_Chemotherapy_Sensitivity_Analysis'];

patient_model_dir = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\AMIGO2_R2019c\', ...
    'IMC_BC_Analysis\Chemotherapy\Identifiability_Analysis_for_T0_T1\', ...
    'Patients_Model_Analysis\N245__Model_plus_Psuedo'];

patient_sens_dir = fullfile( ...
    sensitivity_root, ...
    patient_id);

figure_dir = fullfile( ...
    patient_sens_dir, ...
    'Figures');

native_figure_dir = fullfile( ...
    patient_sens_dir, ...
    'AMIGO_Native_Figures');

data_dir = fullfile( ...
    patient_sens_dir, ...
    'Data');

dirs_to_make = { ...
    sensitivity_root, ...
    patient_sens_dir, ...
    figure_dir, ...
    native_figure_dir, ...
    data_dir};

for ii = 1:numel(dirs_to_make)

    if ~isfolder(dirs_to_make{ii})
        [made, msg] = mkdir(dirs_to_make{ii});
        if ~made
            warning('N245:OutputFolderUnavailable', ...
                'Could not create %s: %s. Runner will use its local fallback.', ...
                dirs_to_make{ii}, msg);
        end
    end

end

%% =========================================================================
% 2. AMIGO RESULT IDENTIFIERS
% =========================================================================

inputs.pathd.results_folder = ...
    'sens_imc_bc_chemotherapy_N245_lambda6';

inputs.pathd.short_name = ...
    'sens_N245_lambda6';

inputs.pathd.runident = ...
    'N245_lambda6_sensitivity';

%% =========================================================================
% 3. MODEL TYPE / STATES
% =========================================================================

inputs.model.input_model_type = ...
    'charmodelC';

inputs.model.exe_type = ...
    'standard';

inputs.model.n_st = 6;

inputs.model.st_names = char( ...
    'CC', 'Treg', 'Teff', 'M', 'EC', 'F');

inputs.model.names_type = ...
    'custom';

% =========================================================================
% 4. REFERENCE Gr AND mu VALUES
% =========================================================================
%
% These are retained only to reconstruct the REFERENCE lambda values in the
% same way as the new parameter-estimation model:
%
%       lambda_i = Gr_i - mu_i
%
% The actual sensitivity analysis later replaces these six reference values
% with the FINAL patient-specific AMIGO_PE lambda estimates.
% =========================================================================
Gr_ref = [0.45 0.135 4.155 0.11 0.691 2.95];  

 % mu_cc   % mu_treg  % mu_teff  % mu_m  % mu_ec   % mu_f
mu_ref = [4.195 3.865 0.690 0.105 1.305 0.541];     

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
    lambda_cc 0.114 0.132 0.067 0.12 0.205 0.12 0.107 0.106 0.107 0.128 0.125 0.134 ...       
    lambda_treg 0.499 0.449 0.103 0.129 0.085 0.059 0.077 0.067 ...        
    lambda_teff 0.58 0.42 0.58 0.0905 0.0108 0.060 ...    
    lambda_m 0.423 0.652 0.101 0.084 0.096 ...      
    lambda_ec 0.062 ... 
    lambda_f  0.362 0.108 0.111 ...
    0 0 0 0 0 0 ...      % lambda_late_* : runner replaces with fixed late rates
    1.20 8, ...                % phase_mid, phase_k
    1.15 8];                   % phase_mid_teff, phase_k_teff   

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
% 9. N245 REAL EXPERIMENTAL DATA
% =========================================================================
%
% State order: [CC Treg Teff M EC F]
%
% =========================================================================

state_percent_min = 0;
state_percent_max = 100;

X_T0 = [62.96875	2.71875	8.6875	5.6875	1	18.9375];

X_T1 = [5.40166205	5.381875742	42.79778393	15.03759398	2.493074792	28.8880095];

X_T2 = [15.52238806	0	10.14925373	4.253731343	0.149253731	69.92537313];



t_T0 = 0;
t_T1 = 1;
t_Tx = 1.50;
t_T2 = 2;


%% =========================================================================
% 9. LOAD FINAL N245 AMIGO_PE FITTED LAMBDAS
% =========================================================================

preferred_result_file = fullfile( ...
    patient_model_dir, ...
    'N245_PhaseAware_PseudoTx_Lambda6_AllResults.mat');

if exist(preferred_result_file,'file') ~= 2

    result_candidates = dir(fullfile( ...
        patient_model_dir, ...
        '*Lambda6*AllResults.mat'));

    if isempty(result_candidates)

        error([ ...
            'Could not find final N245 Lambda6 AllResults MAT file in:\n%s'], ...
            patient_model_dir);

    elseif numel(result_candidates) > 1

        fprintf('\nMultiple candidate result files found:\n');

        for ii = 1:numel(result_candidates)

            fprintf( ...
                '  %d) %s\n', ...
                ii, ...
                result_candidates(ii).name);

        end

        error([ ...
            'More than one Lambda6 AllResults MAT file was found. ', ...
            'Specify preferred_result_file explicitly.']);

    else

        preferred_result_file = fullfile( ...
            result_candidates(1).folder, ...
            result_candidates(1).name);

    end

end

final_result_file = ...
    preferred_result_file;

fprintf('\nLoading final patient parameters:\n');
fprintf('%s\n\n',final_result_file);

Sfinal = ...
    load(final_result_file);

if ~isfield(Sfinal,'Results')

    error([ ...
        'The final result MAT file does not contain variable Results.']);

end

Final = ...
    Sfinal.Results;


%% =========================================================================
% 10. EXTRACT SIX FINAL FITTED EARLY LAMBDAS
% =========================================================================

if ~isfield(Final,'lambda_hat')

    error(['Results.lambda_hat was not found in the final result file.']);

end

lambda_hat = ...
    Final.lambda_hat(:)';

assert( ...
    numel(lambda_hat)==6, ...
    'Results.lambda_hat must contain six values.');

assert( ...
    all(isfinite(lambda_hat)), ...
    'Results.lambda_hat contains non-finite values.');


%% =========================================================================
% 11. EXTRACT SIX FIXED LATE-PHASE LAMBDAS
% =========================================================================

if ~isfield(Final,'lambda_late_fixed')

    error(['Results.lambda_late_fixed was not found in the final result file.']);

end

lambda_late_fixed = ...
    Final.lambda_late_fixed(:)';

assert( ...
    numel(lambda_late_fixed)==6, ...
    'Results.lambda_late_fixed must contain six values.');

assert( ...
    all(isfinite(lambda_late_fixed)), ...
    'Results.lambda_late_fixed contains non-finite values.');


%% =========================================================================
% 12. FIND EARLY / LATE / PHASE PARAMETER LOCATIONS
% =========================================================================

model_names = ...
    strtrim(cellstr(inputs.model.par_names));

lambda_names = { 'lambda_cc', 'lambda_treg', 'lambda_teff', 'lambda_m', 'lambda_ec', 'lambda_f'};

late_names = { 'lambda_late_cc', 'lambda_late_treg', 'lambda_late_teff', 'lambda_late_m', 'lambda_late_ec', 'lambda_late_f'};

lambda_idx = zeros(1,6);

late_idx = zeros(1,6);

for k = 1:6

    lambda_idx(k) = find(strcmp(model_names,lambda_names{k}),1);

    late_idx(k) = find(strcmp(model_names,late_names{k}),1);

end

phase_mid_idx = find(strcmp(model_names,'phase_mid'),1);

phase_k_idx = find(strcmp(model_names,'phase_k'),1);

phase_mid_teff_idx = find(strcmp(model_names,'phase_mid_teff'),1);

phase_k_teff_idx = find(strcmp(model_names,'phase_k_teff'),1);

%% =========================================================================
% 13. REPLACE REFERENCE VALUES WITH FINAL PATIENT VALUES
% =========================================================================

inputs.model.par(lambda_idx) = lambda_hat;

inputs.model.par(late_idx) = lambda_late_fixed;

% Keep exact phase settings from the final fit whenever available.

if isfield(Final,'phase_mid')

    inputs.model.par(phase_mid_idx) = Final.phase_mid;

elseif isfield(Final,'PHASE_MID')

    inputs.model.par(phase_mid_idx) = Final.PHASE_MID;

end


if isfield(Final,'phase_k')

    inputs.model.par(phase_k_idx) = Final.phase_k;

elseif isfield(Final,'PHASE_K')

    inputs.model.par(phase_k_idx) = Final.PHASE_K;

end


if isfield(Final,'PHASE_MID_TEFF')

    inputs.model.par(phase_mid_teff_idx) = Final.PHASE_MID_TEFF;

elseif isfield(Final,'phase_mid_teff')

    inputs.model.par(phase_mid_teff_idx) = Final.phase_mid_teff;

end


if isfield(Final,'PHASE_K_TEFF')

    inputs.model.par(phase_k_teff_idx) = Final.PHASE_K_TEFF;

elseif isfield(Final,'phase_k_teff')

    inputs.model.par(phase_k_teff_idx) = Final.phase_k_teff;

end


%% =========================================================================
% 14. DISPLAY FINAL PARAMETER VALUES USED
% =========================================================================

fprintf('\n============================================================\n');
fprintf(' FINAL N245 EARLY LAMBDAS USED FOR SENSITIVITY\n');
fprintf('============================================================\n');

for k = 1:6

    fprintf( '%-15s = % .10f\n', lambda_names{k}, lambda_hat(k));

end


fprintf('\n');
fprintf('============================================================\n');
fprintf(' FIXED N245 LATE-PHASE LAMBDAS\n');
fprintf('============================================================\n');

for k = 1:6

    fprintf( '%-20s = % .10f\n', late_names{k}, lambda_late_fixed(k));

end

fprintf('============================================================\n\n');

%% =========================================================================
% 15. EXPERIMENTAL SCHEME FOR SENSITIVITY ANALYSIS
% =========================================================================
%
% Evaluate sensitivity across the complete phase-aware trajectory T0 -> T2.
% =========================================================================

inputs.exps.n_exp = 1;

inputs.exps.exp_y0{1} = X_T0;

inputs.exps.t_f{1} = t_T2;

N_SENS_TIME = 41;

inputs.exps.n_s{1} = N_SENS_TIME;

inputs.exps.t_s{1} = linspace( t_T0, t_T2, N_SENS_TIME);


%% =========================================================================
% 16. OBSERVABLES
% =========================================================================

inputs.exps.n_obs{1} = 6;

inputs.exps.obs_names{1} = char( 'Cancer_Cells', 'Regulatory_T_Cells', 'Effector_T_Cells', 'Macrophages',  'Endothelial_Cells', 'Fibroblast');

inputs.exps.obs{1} = char( ...
    'Cancer_Cells=CC', ...
    'Regulatory_T_Cells=Treg', ...
    'Effector_T_Cells=Teff', ...
    'Macrophages=M', ...
    'Endothelial_Cells=EC', ...
    'Fibroblast=F');

% -------------------------------------------------------------------------
% IMPORTANT FOR AMIGO2 R2019c SENSITIVITY / GRANK
% -------------------------------------------------------------------------
% All observables are direct state observables:
%   CC, Treg, Teff, M, EC, F
%
% Explicitly provide their state indices so AMIGO_sens does not have to rely
% on a generated observation-function file. This also makes the fallback
% reported by AMIGO_sens deterministic.
inputs.exps.index_observables{1} = [1 2 3 4 5 6];

observable_names = { ...
    'Cancer_Cells', ...
    'Regulatory_T_Cells', ...
    'Effector_T_Cells', ...
    'Macrophages', ...
    'Endothelial_Cells', ...
    'Fibroblast'};

%% =========================================================================
% 17. GLOBAL SENSITIVITY PARAMETERS
% =========================================================================
%
% ONLY the six fitted patient-specific early lambda parameters vary.
%
% Everything else remains fixed.
% =========================================================================

inputs.PEsol.id_global_theta = char(lambda_names);

inputs.PEsol.global_theta_guess = lambda_hat;


%% =========================================================================
% 18. LAMBDA BOUNDS
% =========================================================================
%
% Same state-specific bounds used in the new parameter estimation pipeline.
%
% State order:
%
%   CC, Treg, Teff, M, EC, F
% =========================================================================

% -------------------------------------------------------------------------
% PATIENT-CENTERED GRANK RANGES
% -------------------------------------------------------------------------
%
% IMPORTANT:
% The original PE search bounds (-10 to +10 for every lambda) are much wider
% than an appropriate sensitivity neighborhood around the fitted N245 model.
% LHS sampling across the full PE box can generate unstable/explosive model
% trajectories. In AMIGO2 R2019c this may cause a sensitivity trajectory to
% terminate with a different number of time points, which then produces the
% "Arrays have incompatible sizes" error inside AMIGO_sens.
%
% For sensitivity ranking, sample around the FINAL fitted patient solution.
% Base half-width = +/-25% of |lambda_hat|, minimum 0.10;
% multiply by BOUND_SCALE = 0.10 for the successful N245 local test.
%
% These values are easy to change later for a robustness analysis.

% Original full half-width is +/-25% of |fitted lambda|, floor 0.10.
% N245 successfully completed 100/100 sensitivity samples at 10% of
% those original half-widths. This is a LOCAL sensitivity region.
% Larger widths have NOT yet been validated for 10,000 samples.
SENS_RELATIVE_RANGE = 0.25;
SENS_MIN_HALF_WIDTH = 0.10;
BOUND_SCALE = 0.10;

original_half_width = max( ...
    SENS_RELATIVE_RANGE .* abs(lambda_hat), ...
    SENS_MIN_HALF_WIDTH .* ones(size(lambda_hat)));

lambda_half_width = BOUND_SCALE .* original_half_width;

lambda_lower = lambda_hat - lambda_half_width;
lambda_upper = lambda_hat + lambda_half_width;

% Keep the sensitivity search inside the original PE admissible box.
PE_lambda_lower = [-10, -10, -10, -10, -10, -10];
PE_lambda_upper = [ 10,  10,  10,  10,  10,  10];

lambda_lower = max(lambda_lower,PE_lambda_lower);
lambda_upper = min(lambda_upper,PE_lambda_upper);

% Final safety check.
assert(all(lambda_lower < lambda_hat), ...
    'At least one GRank lower bound is not below its fitted lambda.');
assert(all(lambda_upper > lambda_hat), ...
    'At least one GRank upper bound is not above its fitted lambda.');

inputs.PEsol.global_theta_min = lambda_lower;
inputs.PEsol.global_theta_max = lambda_upper;

fprintf('\nPATIENT-CENTERED GRANK BOUNDS:\n');
for k = 1:6
    fprintf('  %-14s : [% .6f, % .6f]  fitted=% .6f\n', ...
        lambda_names{k},lambda_lower(k),lambda_upper(k),lambda_hat(k));
end


%% =========================================================================
% 19. AMIGO GLOBAL RANK SETTINGS
% =========================================================================

inputs.PEsol.GRankmethod = 'lhs';

inputs.rank.gr_samples =  10000;


%% =========================================================================
% 20. NUMERICAL SOLVERS
% =========================================================================

inputs.ivpsol.ivpsolver = 'cvodes';

inputs.ivpsol.senssolver = 'cvodes';

inputs.ivpsol.rtol = 1.0D-6;
inputs.ivpsol.atol = 1.0D-6;

% AMIGO2 R2019c compatibility:
% Do NOT add inputs.ivpsol.rtol_sens or inputs.ivpsol.atol_sens.
% Those fields are not recognized by AMIGO2_R2019c and cause AMIGO_Prep
% to fail in AMIGO_merge_struct. The supported tolerances above are used.


%% =========================================================================
% 21. DISPLAY SETTINGS
% =========================================================================

inputs.plotd.plotlevel = 'full';


%% =========================================================================
% 22. TABLE OF PARAMETER VALUES USED
% =========================================================================

Lambda_Values_Table = table( lambda_names(:), lambda_hat(:), lambda_lower(:), lambda_upper(:), lambda_late_fixed(:), ...
    'VariableNames',{ 'Parameter','Fitted_Lambda','GRank_Lower_Bound', 'GRank_Upper_Bound', 'Fixed_Late_Lambda'});


%% =========================================================================
% 23. FINAL VERIFICATION
% =========================================================================

assert( ...
    numel(inputs.model.par) == inputs.model.n_par, ...
    'Final parameter vector length does not equal inputs.model.n_par.');

assert( ...
    numel(inputs.PEsol.global_theta_guess)==6, ...
    'Sensitivity analysis must contain six lambda parameters.');

fprintf('\n============================================================\n');
fprintf(' N245 SENSITIVITY MODEL DEFINITION READY\n');
fprintf('============================================================\n');
fprintf('States                 : %d\n',inputs.model.n_st);
fprintf('Total model parameters : %d\n',inputs.model.n_par);
fprintf('Sensitivity parameters : 6\n');
fprintf('GRank samples          : %d\n',inputs.rank.gr_samples);
fprintf('Sensitivity interval   : %.2f -> %.2f\n',t_T0,t_T2);
fprintf('Sampling points        : %d\n',N_SENS_TIME);
fprintf('Output folder          : %s\n',patient_sens_dir);
fprintf('============================================================\n\n');












