function Run_Chemo_Immunotherapy_IntegratedLambda_MAT_AMIGO_GRank()
% ========================================================================
% CHEMOTHERAPY + IMMUNOTHERAPY: BATCH GLOBAL SENSITIVITY OF SIX ESTIMATED INTEGRATED LAMBDAS
% ========================================================================
% Loads each Patient_N***_Sens.m six-state definition without editing
% the file, with the identical in-memory integrated-lambda reparameterization
% used by the NEW integrated parameter-estimation pipeline:
%    lambda_effective(t) = theta + (h(t)-0.5)*delta
% where theta = Integrated_PE_Estimate and delta = Fixed_Phase_Contrast.
% Only theta (six parameters) varies; delta and all other rates are fixed.
%
% C: is the ONLY computational input/output disk.
% V: is a BEST-EFFORT backup destination after a local patient completes.
% No refitting is performed; sensitivity is evaluated at existing estimates.
%
% TEST FIRST: PATIENT_IDS = "N001" (default), 10000 LHS samples.
% ALL AFTER TEST: PATIENT_IDS = "ALL"; FULL_LHS_SAMPLES = 10000.
% Completion markers include LHS count, so a short test is rerun at 10000.
% ========================================================================
clc; clear all; close all;

%% 1. SETTINGS - EDIT HERE
PATIENT_IDS = "ALL";  % Change to "ALL" after successful test
RESUME_COMPLETED = true;
MIRROR_TO_V = true;
AMIGO_HOME = 'C:\AMIGO_LOCAL\AMIGO2_R2019c';
ROOT = fullfile(AMIGO_HOME,'IMC_BC_Analysis');
SENS_ROOT = fullfile(ROOT,'Sensitivity_Analysis','Chemotherapy_and_Immunotherapy', ...
    'New_Chemo_Immunothereapy_Sensitive_Analysis');
MODEL_ROOT = fullfile(ROOT,'Chemotherapy_Immunotherapy','Identifiable_Analysis');
PATIENT_RESULTS_ROOT = fullfile(MODEL_ROOT,'Patients_Model_Analysis');
REMOTE_SENS_ROOT = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
    'AMIGO2_R2019c\IMC_BC_Analysis\Sensitivity_Analysis\Chemotherapy_and_Immunotherapy\' ...
    'New_Chemo_Immunotherapy_Sensitivity_Analysis'];

TEST_LHS_SAMPLES = 10000;
FULL_LHS_SAMPLES = 10000;
N_SENS_TIME = 41;
SENS_RELATIVE_RANGE = 0.25; % Full reference neighbourhood (NOT silently used)
SENS_MIN_HALF_WIDTH = 0.10;
% Initial small-box diagnostic: 0.04 x full width = ~1% relative.
% Each attempt is a separate scientific parameter domain; it is logged.
GRANK_DOMAIN_FACTORS = 1;
RUN_FORWARD_SCREEN = true;
FORWARD_SCREEN_RANDOM = 36;
FORWARD_STATE_LIMIT = 1e5;
% Strict: never publish AMIGO rankings if a sample fails sensitivity integration.
% The existing AMIGO FAIL-FAST patch should raise an error on any failure.
% Without that patch, AMIGO may not raise; check returned diagnostics manually.
WRITE_NATIVE_FIGURES = true;
% This is the AMIGO2 derivative-based GRank LHS workflow, NOT Sobol analysis.
% The full reference neighbourhood may contain unstable trajectories.
% Never silently discard failed sensitivity samples or label partial output valid.

% Check local dependencies before processing any patient.
assert(isfolder(AMIGO_HOME),'Local AMIGO2 not found: %s',AMIGO_HOME);
assert(isfolder(PATIENT_RESULTS_ROOT), ...
    'Local fitted patient-results directory missing: %s',PATIENT_RESULTS_ROOT);
if ~isfolder(SENS_ROOT),mkdir(SENS_ROOT);end
cd(AMIGO_HOME);
startup = fullfile(AMIGO_HOME,'AMIGO_Startup.m');
if isfile(startup), run(startup); end
addpath(genpath(AMIGO_HOME),'-begin');
rehash;
for name = {'AMIGO_Prep','AMIGO_GRank'}
    location=which(name{1});
    assert(~isempty(location) && startsWith(string(location),string(AMIGO_HOME), ...
       'IgnoreCase',true), 'Expected LOCAL AMIGO2 function %s; found %s',name{1},location);
end

% Use ONLY the standalone sensitivity model files in the requested folder.
[ids,definitions]=discover_patient_sensitivity_scripts(SENS_ROOT);
assert(~isempty(ids), 'No Patient_N***_Sens.m files found in %s', SENS_ROOT);
if ~(isscalar(PATIENT_IDS) && strcmpi(PATIENT_IDS,"ALL"))
    requested=string(PATIENT_IDS(:));
    [found,idx]=ismember(requested,ids);
    assert(all(found),'Requested model(s) not found: %s', ...
        strjoin(cellstr(requested(~found)),', '));
    ids=ids(idx);definitions=definitions(idx);
end
[~,order]=sort(str2double(erase(ids,'N')));
ids=ids(order);definitions=definitions(order);

if isscalar(PATIENT_IDS) && strcmpi(PATIENT_IDS,"ALL")
    numSamples=FULL_LHS_SAMPLES;
else
    numSamples=TEST_LHS_SAMPLES;
end
assert(numSamples>=25 && mod(numSamples,25)==0, ...
    'GRank LHS sample count must be a multiple of 25 and at least 25.');
fprintf('\nSensitivity models: %d | LHS samples: %d | Local: %s\n', ...
    numel(ids),numSamples,SENS_ROOT);

statusFile=fullfile(SENS_ROOT,'Sensitivity_Batch_Status.csv');
statusPatient=strings(0,1);statusCode=strings(0,1);
statusMessage=strings(0,1);statusDuration=zeros(0,1);
statusBackup=strings(0,1);
for ii=1:numel(ids)
    pid=char(ids(ii));
    started=tic;
    outdir=fullfile(SENS_ROOT,pid);
    dataFolder=fullfile(outdir,'Data');
    marker=fullfile(dataFolder,[pid '_Sensitivity_COMPLETE.txt']);
    fprintf('\n====== %s (%d/%d) ======\n',pid,ii,numel(ids));
    resultStatus="SUCCESS";resultDetail="";backupStatus="Not requested";
    configKey=sprintf('Domain=%s;Range=%.17g;MinHalf=%.17g;TimePoints=%d;Screen=%d;Random=%d;StateLimit=%.17g', ...
        mat2str(GRANK_DOMAIN_FACTORS,17),SENS_RELATIVE_RANGE,SENS_MIN_HALF_WIDTH, ...
        N_SENS_TIME,RUN_FORWARD_SCREEN,FORWARD_SCREEN_RANDOM,FORWARD_STATE_LIMIT);
    try
        if RESUME_COMPLETED && isfile(marker) && ...
                contains(string(fileread(marker)),sprintf('LHS=%d',numSamples)) && ...
                contains(string(fileread(marker)),'Version=CI_IntegratedMAT_GRank_v1') && ...
                contains(string(fileread(marker)),['Config=' configKey newline]) && ...
                isfile(fullfile(dataFolder,[pid '_Lambda6_Sensitivity_Analysis.xlsx'])) && ...
                isfile(fullfile(dataFolder,[pid '_Lambda6_Sensitivity_AllResults.mat']))
            fprintf('%s already completed locally; skipping GRank.\n',pid);
            resultStatus="REUSED";
        else
            % Invalidate stale completion before starting a different run.
            if isfile(marker),delete(marker);end
            cd(AMIGO_HOME);
            close all;
            clear mex;
            run_one_patient(pid,char(definitions(ii)), ...
                PATIENT_RESULTS_ROOT,SENS_ROOT,numSamples,N_SENS_TIME, ...
                SENS_RELATIVE_RANGE,SENS_MIN_HALF_WIDTH,WRITE_NATIVE_FIGURES, ...
                GRANK_DOMAIN_FACTORS,RUN_FORWARD_SCREEN,FORWARD_SCREEN_RANDOM, ...
                FORWARD_STATE_LIMIT);
            % Complete marker written only after ALL data and figures succeed.
            fid=fopen(marker,'w');
            assert(fid>0,'Unable to write completion marker.');
            fprintf(fid,'Patient=%s\nCompleted=%s\nLHS=%d\nVersion=CI_IntegratedMAT_GRank_v1\nConfig=%s\n', ...
                pid,datestr(now,31),numSamples,configKey);
            errfile=fullfile(dataFolder,[pid '_ERROR.txt']);
            if isfile(errfile),delete(errfile);end
            fclose(fid);
        end
    catch ME
        resultStatus="FAILED";
        resultDetail=string(getReport(ME,'extended','hyperlinks','off'));
        fprintf(2,'Error in %s: %s\n',pid,ME.message);
        if ~isfolder(dataFolder),mkdir(dataFolder);end
        fid=fopen(fullfile(dataFolder,[pid '_ERROR.txt']),'w');
        if fid>0,fprintf(fid,'%s\n',char(resultDetail));fclose(fid);end
    end
    close all;
    try,cd(AMIGO_HOME);catch,end
    if MIRROR_TO_V && isfolder(outdir) && any(resultStatus==["SUCCESS","REUSED"])
        backupStatus=backup_one_patient(outdir,fullfile(REMOTE_SENS_ROOT,pid));
    end
    statusPatient(end+1,1)=string(pid); %#ok<AGROW>
    statusCode(end+1,1)=resultStatus; %#ok<AGROW>
    statusMessage(end+1,1)=resultDetail; %#ok<AGROW>
    statusDuration(end+1,1)=toc(started); %#ok<AGROW>
    statusBackup(end+1,1)=backupStatus; %#ok<AGROW>
    statusTable=table(statusPatient,statusCode,statusDuration,statusBackup,statusMessage, ...
       'VariableNames',{'Patient','Status','ElapsedSeconds','V_Backup','Details'});
    writetable(statusTable,statusFile);
    if MIRROR_TO_V && isfolder('V:\')
        try
            if ~isfolder(REMOTE_SENS_ROOT),mkdir(REMOTE_SENS_ROOT);end
            [ok,msg]=copyfile(statusFile,fullfile(REMOTE_SENS_ROOT,'Sensitivity_Batch_Status.csv'),'f');
            if ~ok,warning('CI status backup: %s',msg);end
        catch ME
            warning('CI status backup: %s',ME.message);
        end
    end
end
fprintf('\nAll requested patients checked. Status: %s\n',statusFile);
end

function run_one_patient(pid,modelFile,patientResultsRoot,sensitivityRoot, ...
    numSamples,N_SENS_TIME,SENS_RELATIVE_RANGE,SENS_MIN_HALF_WIDTH,WRITE_NATIVE_FIGURES, ...
    GRANK_DOMAIN_FACTORS,RUN_FORWARD_SCREEN,FORWARD_SCREEN_RANDOM, ...
    FORWARD_STATE_LIMIT)
%% 2. READ FITTED INTEGRATED PARAMETERS FROM THE PATIENT MAT (NOT XLSX)
% Generated by Integrated_Lambda6_ApproachB_RunnerOnly; strict schema.
matFile = find_integrated_mat(patientResultsRoot,pid);
S = load(matFile,'IntegratedResults');
assert(isfield(S,'IntegratedResults') && isstruct(S.IntegratedResults), ...
    'MAT file lacks IntegratedResults: %s',matFile);
R = S.IntegratedResults;
assert(isfield(R,'lambda_integrated_hat') && ...
       isfield(R,'lambda_delta_fixed'), ...
       'IntegratedResults missing lambda_integrated_hat/lambda_delta_fixed: %s',matFile);
lambda_hat=double(R.lambda_integrated_hat(:)');
lambda_delta_fixed=double(R.lambda_delta_fixed(:)');
assert(numel(lambda_hat)==6 && numel(lambda_delta_fixed)==6 && ...
       all(isfinite([lambda_hat lambda_delta_fixed])), ...
       'MAT must contain six finite fitted integrated theta and six fixed contrasts.');
lambda_names={'lambda_cc','lambda_treg','lambda_teff','lambda_m','lambda_ec','lambda_f'};
late_names={'lambda_late_cc','lambda_late_treg','lambda_late_teff', ...
    'lambda_late_m','lambda_late_ec','lambda_late_f'};
observable_names={'Cancer_Cells','Regulatory_T_Cells','Effector_T_Cells', ...
    'Macrophages','Endothelial_Cells','Fibroblast'};

%% 3. EXECUTE EXACT PATIENT MODEL AND REPARAMETERIZE IN MEMORY
[inputs,X0,X1,X2]=load_patient_sens_template(modelFile,pid);
model_names=strtrim(cellstr(inputs.model.par_names));
% Confirm treatment-on chemoimmunotherapy; preserve all template rates.
atezoK=find_single_index(model_names,'k_atezo');
atezoU=find_single_index(model_names,'u_atezo');
assert(abs(inputs.model.par(atezoU)-1)<1e-12, ...
    '%s: expected chemoimmunotherapy with u_atezo=1.',pid);
assert(isfinite(inputs.model.par(atezoK)) && inputs.model.par(atezoK)>=0 && ...
    inputs.model.par(atezoK)<=1,'%s: invalid fixed k_atezo.',pid);
fprintf('%s | CI treatment fixed: k_atezo=%.6g, u_atezo=%.6g\n', ...
    pid,inputs.model.par(atezoK),inputs.model.par(atezoU));
assert(inputs.model.n_st==6 && numel(X0)==6 && numel(X1)==6 && numel(X2)==6, ...
    'Expected six-state model and experimental T0/T1/T2 for %s.',pid);
earlyIdx=zeros(1,6);lateIdx=zeros(1,6);
for k=1:6
    earlyIdx(k)=find_single_index(model_names,lambda_names{k});
    lateIdx(k)=find_single_index(model_names,late_names{k});
end
oldEqns=cellstr(inputs.model.eqns);
assert(numel(oldEqns)==6,'Expected six original differential equations for %s.',pid);
newEqns=oldEqns;
% Exact symbolic name replacement avoids substring collisions for lambda_*.
for row=1:6
    expression=oldEqns{row};
    for k=1:6
        expression=regexprep(expression, ...
            ['(?<![A-Za-z0-9_])' lambda_names{k} '(?![A-Za-z0-9_])'], ...
            sprintf('INTEGRATED_EARLYTOKEN_%d_END',k));
        expression=regexprep(expression, ...
            ['(?<![A-Za-z0-9_])' late_names{k} '(?![A-Za-z0-9_])'], ...
            sprintf('INTEGRATED_LATETOKEN_%d_END',k));
    end
    for k=1:6
        expression=strrep(expression,sprintf('INTEGRATED_EARLYTOKEN_%d_END',k), ...
            sprintf('(%s-0.5*%s)',lambda_names{k},late_names{k}));
        expression=strrep(expression,sprintf('INTEGRATED_LATETOKEN_%d_END',k), ...
            sprintf('(%s+0.5*%s)',lambda_names{k},late_names{k}));
    end
    assert(~contains(expression,'INTEGRATED_'), ...
        'Unresolved parameter replacement for %s.',pid);
    newEqns{row}=expression;
end
inputs.model.eqns=char(newEqns);
inputs.model.par(earlyIdx)=lambda_hat;
inputs.model.par(lateIdx)=lambda_delta_fixed;
% Preserve phase settings used by the new integrated-lambda fitting pipeline.
phaseNames={'phase_mid','phase_k','phase_mid_teff','phase_k_teff'};
phaseFields={'phase_mid','phase_k','phase_mid_teff','phase_k_teff'};
phaseValues=zeros(1,4);
for k=1:4
    assert(isfield(R,phaseFields{k}) && isfinite(double(R.(phaseFields{k}))), ...
        'IntegratedResults lacks finite phase field %s in %s',phaseFields{k},matFile);
    phaseValues(k)=double(R.(phaseFields{k}));
end
for k=1:4
    ix=find_single_index(model_names,phaseNames{k});
    inputs.model.par(ix)=phaseValues(k);
end
assert(numel(inputs.model.par)==inputs.model.n_par, ...
    'Parameter count mismatch for %s.',pid);

% Strict algebraic verification against saved integrated fit.
if isfield(R,'lambda_early_implied') && isfield(R,'lambda_late_implied')
    assert(all(abs(lambda_hat-0.5*lambda_delta_fixed- ...
        double(R.lambda_early_implied(:)'))<1e-7), ...
        'Integrated MAT implied early-rate mismatch: %s',pid);
    assert(all(abs(lambda_hat+0.5*lambda_delta_fixed- ...
        double(R.lambda_late_implied(:)'))<1e-7), ...
        'Integrated MAT implied late-rate mismatch: %s',pid);
end

%% 4. PATIENT-CENTERED GRANK: VARY INTEGRATED THETA ONLY
boundsLower=[-10 -10 -20 -20 -10 -25];
boundsUpper=[ 10  10  20  20  10  25];
halfwidth=max(SENS_RELATIVE_RANGE.*abs(lambda_hat),SENS_MIN_HALF_WIDTH);
lambda_lower=max(boundsLower,lambda_hat-halfwidth);
lambda_upper=min(boundsUpper,lambda_hat+halfwidth);
assert(all(lambda_lower<lambda_hat) && all(lambda_hat<lambda_upper), ...
   'Fitted integrated lambda at or outside sensitivity bounds in %s.',pid);
inputs.PEsol.id_global_theta=char(lambda_names);
inputs.PEsol.global_theta_guess=lambda_hat;
inputs.PEsol.global_theta_min=lambda_lower;
inputs.PEsol.global_theta_max=lambda_upper;
inputs.PEsol.GRankmethod='lhs';
inputs.rank.gr_samples=numSamples;
inputs.exps.n_exp=1;
inputs.exps.exp_y0{1}=double(X0(:)');
inputs.exps.t_f{1}=2;
inputs.exps.n_s{1}=N_SENS_TIME;
inputs.exps.t_s{1}=linspace(0,2,N_SENS_TIME);
inputs.exps.n_obs{1}=6;
inputs.exps.obs_names{1}=char(observable_names);
inputs.exps.obs{1}=char('Cancer_Cells=CC','Regulatory_T_Cells=Treg', ...
    'Effector_T_Cells=Teff','Macrophages=M','Endothelial_Cells=EC','Fibroblast=F');
inputs.exps.index_observables{1}=1:6;
% GRank does not fit data. Remove original T0/T1 experimental arrays whose
% row counts would no longer match the new 41-point sensitivity time grid.
for field={'exp_data','error_data','data_type','noise_type'}
    if isfield(inputs.exps,field{1})
        inputs.exps=rmfield(inputs.exps,field{1});
    end
end
inputs.ivpsol.ivpsolver='cvodes';
inputs.ivpsol.senssolver='cvodes';
inputs.ivpsol.rtol=1e-6;
inputs.ivpsol.atol=1e-6;
if isfield(inputs.ivpsol,'rtol_sens'),inputs.ivpsol=rmfield(inputs.ivpsol,'rtol_sens');end
if isfield(inputs.ivpsol,'atol_sens'),inputs.ivpsol=rmfield(inputs.ivpsol,'atol_sens');end
inputs.plotd.plotlevel='full';

patient_id=pid;
patient_sens_dir=fullfile(sensitivityRoot,pid);
figure_dir=fullfile(patient_sens_dir,'Figures');
native_figure_dir=fullfile(patient_sens_dir,'AMIGO_Native_Figures');
data_dir=fullfile(patient_sens_dir,'Data');
for path={patient_sens_dir,figure_dir,native_figure_dir,data_dir}
    if ~isfolder(path{1}),mkdir(path{1});end
end
% Unique local AMIGO generated paths, preventing cross-patient collisions.
inputs.pathd.results_folder=sprintf('sens_ci_integrated_%s',pid);
inputs.pathd.short_name=sprintf('sensci_%s_lambda6',pid);
inputs.pathd.runident=sprintf('CI_%s_integrated_sensitivity',pid);
inputs_model=inputs;
final_result_file=matFile; % Field kept for backward-compatible output tables.
t_T0=0;t_T1=1;t_Tx=1.5;t_T2=2;
lambda_late_fixed=lambda_hat+0.5*lambda_delta_fixed; % implied LATE rates, not independent estimates
Lambda_Values_Table=table(lambda_names(:),lambda_hat(:), ...
    lambda_lower(:),lambda_upper(:),lambda_delta_fixed(:),lambda_late_fixed(:), ...
    'VariableNames',{'Parameter','Fitted_Lambda','GRank_Lower_Bound', ...
    'GRank_Upper_Bound','Fixed_Phase_Contrast','Implied_Late_Lambda'});

fprintf('%s | fitted integrated theta = %s\n',pid,mat2str(lambda_hat,5));
fprintf('%s | fixed contrast delta   = %s\n',pid,mat2str(lambda_delta_fixed,5));
fprintf('%s | LHS=%d; model=%s\n',pid,numSamples,modelFile);

%% 5. FORWARD DIAGNOSIS + CONTROLLED AMIGO2 GRANK ATTEMPTS
% DO NOT modify model equations. The tested integrated-lambda reparameterization
% is retained. AMIGO_GRank + LHS + CVODES remain the primary method.
% Important: changing the domain changes the scientific estimand.
fullLower=lambda_lower; fullUpper=lambda_upper;

retryLog=table(); results=[]; selectedFactor=NaN;
fig_before_grank=findall(0,'Type','figure');

for attempt=1:numel(GRANK_DOMAIN_FACTORS)
    factor=GRANK_DOMAIN_FACTORS(attempt);
    assert(factor>0 && factor<=1,'Domain factors must be in (0,1].');
    lb=lambda_hat-factor*(lambda_hat-fullLower);
    ub=lambda_hat+factor*(fullUpper-lambda_hat);
    fprintf('\n%s: attempt %d/%d; FULL-domain width factor=%.4g\n', ...
        pid,attempt,numel(GRANK_DOMAIN_FACTORS),factor);
    fprintf('lower=%s\nupper=%s\n',mat2str(lb,9),mat2str(ub,9));

    if RUN_FORWARD_SCREEN
        QC=check_forward_integrations(inputs,model_names,lambda_names, ...
            lambda_hat,lb,ub,X0,FORWARD_STATE_LIMIT,FORWARD_SCREEN_RANDOM,151+attempt);
        writetable(QC,fullfile(data_dir,sprintf('%s_Forward_Screen_Attempt%02d.csv',pid,attempt)));
        nBad=sum(~QC.Success);
        fprintf('%s: preliminary ode15s forward QC: %d/%d failed\n',pid,nBad,height(QC));
        if nBad>0
            retryLog=[retryLog;table(attempt,factor,string('SKIPPED_UNSTABLE_FORWARD'), ...
                string(sprintf('%d/%d failed',nBad,height(QC))), ...
                'VariableNames',{'Attempt','DomainFactor','Status','Details'})]; %#ok<AGROW>
            continue;
        end
    end

    inputs.PEsol.global_theta_min=lb;
    inputs.PEsol.global_theta_max=ub;
    % Unique generated code/results identifiers prevent stale MEX shadowing.
    inputs.pathd.results_folder=sprintf('sens_ci_intgr_%s_a%02d',pid,attempt);
    inputs.pathd.short_name=sprintf('sensci_%s_a%02d',pid,attempt);
    inputs.pathd.runident=sprintf('CI_%s_intgr_%02d',pid,attempt);
    close all;clear mex;
    % AMIGO_Prep executes from the local AMIGO installation.
    amigoRoot=regexp(sensitivityRoot, ...
        '^(.+?AMIGO2_R2019c)','match','once');
    assert(~isempty(amigoRoot),'Cannot determine local AMIGO2 root.');
    cd(amigoRoot);
    try
        AMIGO_Prep(inputs);
        fig_before_grank=findall(0,'Type','figure');
        grank_tag=sprintf('CI_%s_IntegratedLambda6_GRank_Attempt%02d',pid,attempt);
        candidate=AMIGO_GRank(inputs,grank_tag,'lhs');
        assert(isstruct(candidate) && isfield(candidate,'rank'), ...
            'AMIGO_GRank returned no rank structure.');
        results=candidate;
        selectedFactor=factor;
        lambda_lower=lb;lambda_upper=ub;
        retryLog=[retryLog;table(attempt,factor,string('SUCCESS'),string(''), ...
            'VariableNames',{'Attempt','DomainFactor','Status','Details'})]; %#ok<AGROW>
        break;
    catch ME
        retryLog=[retryLog;table(attempt,factor,string('FAILED_CVODES_OR_GRANK'), ...
            string(ME.message), ...
            'VariableNames',{'Attempt','DomainFactor','Status','Details'})]; %#ok<AGROW>
        fprintf(2,'%s: attempt %d failed: %s\n',pid,attempt,ME.message);
    end
end
writetable(retryLog,fullfile(data_dir,[pid '_GRank_Domain_Attempts.csv']));
if ~isfinite(selectedFactor)
    error(['%s: all candidate GRank domains failed either forward QC or CVODES. ' ...
        'See diagnostics under %s; no rankings are valid.'],pid,data_dir);
end
Lambda_Values_Table.GRank_Lower_Bound=lambda_lower(:);
Lambda_Values_Table.GRank_Upper_Bound=lambda_upper(:);
fprintf('%s: GRank completed at documented factor %.4g of original domain.\n', ...
    pid,selectedFactor);

%% =================================================================
% 3C. SAVE ALL NATIVE AMIGO FIGURES
% =================================================================

fig_after = findall(0,'Type','figure');

new_figs = setdiff(fig_after,fig_before_grank);

% If AMIGO reused/overwrote figure handles, save all currently open.
if isempty(new_figs)
    new_figs = fig_after;
end

for jf = 1:(WRITE_NATIVE_FIGURES * numel(new_figs))

    fig_handle = new_figs(jf);

    if ~ishandle(fig_handle)
        continue;
    end

    native_base = fullfile( ...
        native_figure_dir, ...
        sprintf('%s_AMIGO_Native_%02d',patient_id,jf));

    save_figure_compat(fig_handle,native_base);

end

%% =================================================================
% 3D. EXTRACT OBSERVABLE x PARAMETER SENSITIVITY MATRIX
% =================================================================

sensitivity_matrix = extract_amigo_sensitivity_matrix( ...
    results, ...
    numel(observable_names), ...
    numel(lambda_names));

if isempty(sensitivity_matrix)
    warning(['Could not find results.rank.g_d_obs_mean_mat. ', ...
             'The rank outputs will still be saved.']);
    sensitivity_matrix = nan( ...
        numel(observable_names), ...
        numel(lambda_names));
end

% Correct orientation if AMIGO returned parameter x observable.
if isequal(size(sensitivity_matrix), ...
        [numel(lambda_names),numel(observable_names)])

    sensitivity_matrix = sensitivity_matrix';

end

if ~isequal(size(sensitivity_matrix), ...
        [numel(observable_names),numel(lambda_names)])

    warning(['Sensitivity matrix size is %dx%d rather than expected ', ...
             '%dx%d. Saving raw values, but heatmap labels may not match.'], ...
        size(sensitivity_matrix,1), ...
        size(sensitivity_matrix,2), ...
        numel(observable_names), ...
        numel(lambda_names));
end

%% =================================================================
% 3E. EXTRACT AMIGO RANK METRICS
% =================================================================
%
% Desired metrics correspond to the older AMIGO plot:
%   rd_msqr
%   rd_mabs
%   rd_mean
%   rd_max
%   rd_min
%
% The helper first searches explicit AMIGO rank fields. If this AMIGO
% build stores them in global_par_rank_mat instead, it reconstructs the
% original lambda order using global_par_rank_index. Only as a final
% fallback are summary metrics calculated from the mean sensitivity
% matrix.
% =================================================================

[Rank_Metrics_Table, ...
 Sensitivity_Ranking_Table, ...
 rank_source] = ...
    extract_amigo_rank_metrics( ...
        results, ...
        lambda_names, ...
        lambda_hat, ...
        sensitivity_matrix);

fprintf('\nRank metric source: %s\n',rank_source);
% A returned struct is not sufficient evidence of completed sensitivity output.
% Every lambda needs at least one finite metric before manuscript exports.
rankNumbers=Rank_Metrics_Table{:,3:7};
assert(all(isfinite(rankNumbers(:))), ...
    '%s: missing finite rank metrics for one or more lambda parameters.',pid);


%% =================================================================
% 3F. BUILD SENSITIVITY TABLE
% =================================================================

if isequal(size(sensitivity_matrix), ...
        [numel(observable_names),numel(lambda_names)])

    Sensitivity_Matrix_Table = array2table( ...
        sensitivity_matrix, ...
        'VariableNames',lambda_names, ...
        'RowNames',observable_names);

else

    temp_names = arrayfun( ...
        @(k)sprintf('Parameter_%d',k), ...
        1:size(sensitivity_matrix,2), ...
        'UniformOutput',false);

    Sensitivity_Matrix_Table = array2table( ...
        sensitivity_matrix, ...
        'VariableNames',temp_names);
end

%% =================================================================
% 3G. SAVE EXCEL + CSV + MAT DATA
% =================================================================

excel_file = fullfile( ...
    data_dir, ...
    sprintf('%s_Lambda6_Sensitivity_Analysis.xlsx',patient_id));

% Remove stale workbook so old sheets cannot persist.
if exist(excel_file,'file') == 2
    delete(excel_file);
end

writetable( ...
    Lambda_Values_Table, ...
    excel_file, ...
    'Sheet','Lambda_Values');

writetable( ...
    Sensitivity_Matrix_Table, ...
    excel_file, ...
    'Sheet','Sensitivity_Matrix', ...
    'WriteRowNames',true);

writetable( ...
    Rank_Metrics_Table, ...
    excel_file, ...
    'Sheet','Rank_Metrics');

writetable( ...
    Sensitivity_Ranking_Table, ...
    excel_file, ...
    'Sheet','Sensitivity_Ranking');

Run_Metadata = table( ...
    {patient_id}, ...
    {final_result_file}, ...
    inputs.rank.gr_samples, ...
    t_T0, ...
    t_T2, ...
    N_SENS_TIME, ...
    {rank_source}, ...
    selectedFactor, ...
    'VariableNames',{ ...
        'Patient', ...
        'Final_PE_Result_File', ...
        'GRank_LHS_Samples', ...
        'Start_Time', ...
        'Final_Time', ...
        'Sensitivity_Time_Points', ...
        'Rank_Metric_Source','Full_Domain_Width_Factor'});

Run_Metadata.Treatment_Arm = {'Chemotherapy_Immunotherapy'};
Run_Metadata.k_atezo = inputs.model.par(atezoK);
Run_Metadata.u_atezo = inputs.model.par(atezoU);
writetable( ...
    Run_Metadata, ...
    excel_file, ...
    'Sheet','Run_Metadata');

% CSV copies for downstream analysis.
writetable( ...
    Lambda_Values_Table, ...
    fullfile(data_dir, ...
        sprintf('%s_Lambda6_Values.csv',patient_id)));

writetable( ...
    Sensitivity_Matrix_Table, ...
    fullfile(data_dir, ...
        sprintf('%s_Lambda6_Sensitivity_Matrix.csv',patient_id)), ...
    'WriteRowNames',true);

writetable( ...
    Rank_Metrics_Table, ...
    fullfile(data_dir, ...
        sprintf('%s_Lambda6_Rank_Metrics.csv',patient_id)));

writetable( ...
    Sensitivity_Ranking_Table, ...
    fullfile(data_dir, ...
        sprintf('%s_Lambda6_Sensitivity_Ranking.csv',patient_id)));

% Complete reproducible MATLAB object.
save( ...
    fullfile(data_dir, ...
        sprintf('%s_Lambda6_Sensitivity_AllResults.mat',patient_id)), ...
    'results', ...
    'inputs', ...
    'inputs_model', ...
    'lambda_hat', ...
    'lambda_late_fixed', ...
    'lambda_names', ...
    'observable_names', ...
    'sensitivity_matrix', ...
    'Lambda_Values_Table', ...
    'Sensitivity_Matrix_Table', ...
    'Rank_Metrics_Table', ...
    'Sensitivity_Ranking_Table', ...
    'Run_Metadata', ...
    'selectedFactor', ...
    'retryLog', ...
    'rank_source', ...
    '-v7.3');

%% =================================================================
% 3H. FIGURE 1: SIGNED SENSITIVITY HEATMAP
% =================================================================

if isequal(size(sensitivity_matrix), ...
        [numel(observable_names),numel(lambda_names)])

    fig = figure( ...
        'Color','w', ...
        'Position',[100 100 1050 700], ...
        'Visible','off');

    imagesc(sensitivity_matrix);

    cb = colorbar;
    cb.Label.String = 'Sensitivity';

    xticks(1:numel(lambda_names));
    yticks(1:numel(observable_names));

    xticklabels(strrep(lambda_names,'_','\_'));
    yticklabels(strrep(observable_names,'_',' '));

    xtickangle(45);

    xlabel('Estimated integrated \lambda parameters');
    ylabel('Model observables');

    title(sprintf( ...
        '%s: mean global sensitivity of observables to fitted \\lambda parameters', ...
        patient_id));

    set(gca, ...
        'FontSize',11, ...
        'FontWeight','bold', ...
        'TickLength',[0 0]);

    axis tight;

    % Add cell values.
    for rr = 1:size(sensitivity_matrix,1)
        for cc = 1:size(sensitivity_matrix,2)

            value = sensitivity_matrix(rr,cc);

            if isfinite(value)
                text( ...
                    cc,rr, ...
                    sprintf('%.3g',value), ...
                    'HorizontalAlignment','center', ...
                    'FontSize',9, ...
                    'FontWeight','bold');
            end
        end
    end

    save_figure_compat( ...
        fig, ...
        fullfile(figure_dir, ...
            sprintf('Fig01_%s_Lambda6_Sensitivity_Heatmap',patient_id)));

    close(fig);

    %% =============================================================
    % FIGURE 2: ABSOLUTE SENSITIVITY HEATMAP
    % =============================================================

    fig = figure( ...
        'Color','w', ...
        'Position',[100 100 1050 700], ...
        'Visible','off');

    imagesc(abs(sensitivity_matrix));

    cb = colorbar;
    cb.Label.String = '|Sensitivity|';

    xticks(1:numel(lambda_names));
    yticks(1:numel(observable_names));

    xticklabels(strrep(lambda_names,'_','\_'));
    yticklabels(strrep(observable_names,'_',' '));

    xtickangle(45);

    xlabel('Estimated integrated \lambda parameters');
    ylabel('Model observables');

    title(sprintf( ...
        '%s: absolute global sensitivity magnitude',patient_id));

    set(gca, ...
        'FontSize',11, ...
        'FontWeight','bold', ...
        'TickLength',[0 0]);

    axis tight;

    save_figure_compat( ...
        fig, ...
        fullfile(figure_dir, ...
            sprintf('Fig02_%s_Lambda6_Absolute_Sensitivity_Heatmap',patient_id)));

    close(fig);

end

%% =================================================================
% 3I. FIGURE 3: GROUPED RANKING PLOT
% =================================================================
%
% This is deliberately formatted to reproduce the idea of the older
% figure showing rd_msqr, rd_mabs, rd_mean, rd_max and rd_min.
% =================================================================

metric_names = { ...
    'rd_msqr', ...
    'rd_mabs', ...
    'rd_mean', ...
    'rd_max', ...
    'rd_min'};

metric_matrix = [ ...
    Rank_Metrics_Table.rd_msqr, ...
    Rank_Metrics_Table.rd_mabs, ...
    Rank_Metrics_Table.rd_mean, ...
    Rank_Metrics_Table.rd_max, ...
    Rank_Metrics_Table.rd_min];

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1150 680], ...
    'Visible','off');

bar(metric_matrix,'grouped');

yline(0,'k-','LineWidth',1);

xticks(1:numel(lambda_names));
xticklabels(strrep(lambda_names,'_','\_'));
xtickangle(35);

xlabel('Parameters','FontSize',15,'FontWeight','bold');
ylabel('Sensitivity Index','FontSize',15,'FontWeight','bold');

title(sprintf( ...
    '%s: six-\\lambda global sensitivity ranking metrics', ...
    patient_id), ...
    'FontSize',15, ...
    'FontWeight','bold');

legend( ...
    metric_names, ...
    'Location','best', ...
    'Interpreter','none');

grid on;
box off;

set(gca, ...
    'FontSize',12, ...
    'FontWeight','bold');

save_figure_compat( ...
    fig, ...
    fullfile(figure_dir, ...
        sprintf('Fig03_%s_Lambda6_Sensitivity_Ranking_Bars',patient_id)));

close(fig);

%% =================================================================
% 3J. FIGURE 4: RANK-METRIC HEATMAP
% =================================================================

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1050 620], ...
    'Visible','off');

imagesc(metric_matrix');

cb = colorbar;
cb.Label.String = 'Sensitivity ranking metric';

xticks(1:numel(lambda_names));
yticks(1:numel(metric_names));

xticklabels(strrep(lambda_names,'_','\_'));
yticklabels(metric_names);

xtickangle(45);

xlabel('Estimated integrated \lambda parameters');
ylabel('AMIGO sensitivity metric');

title(sprintf( ...
    '%s: global sensitivity metric heatmap',patient_id));

set(gca, ...
    'FontSize',11, ...
    'FontWeight','bold', ...
    'TickLength',[0 0]);

axis tight;

for rr = 1:size(metric_matrix,2)
    for cc = 1:size(metric_matrix,1)

        value = metric_matrix(cc,rr);

        if isfinite(value)
            text( ...
                cc,rr, ...
                sprintf('%.3g',value), ...
                'HorizontalAlignment','center', ...
                'FontSize',9, ...
                'FontWeight','bold');
        end
    end
end

save_figure_compat( ...
    fig, ...
    fullfile(figure_dir, ...
        sprintf('Fig04_%s_Lambda6_RankMetric_Heatmap',patient_id)));

close(fig);

%% =================================================================
% 3K. FIGURE 5: OVERALL PARAMETER RANKING
% =================================================================

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 900 560], ...
    'Visible','off');

Tplot = sortrows( ...
    Sensitivity_Ranking_Table, ...
    'Overall_Rank', ...
    'ascend');

barh( ...
    1:height(Tplot), ...
    Tplot.Overall_Score);

yticks(1:height(Tplot));
yticklabels(strrep(Tplot.Parameter,'_','\_'));
set(gca,'YDir','reverse');

xlabel('Overall sensitivity score');
ylabel('Parameter');

title(sprintf( ...
    '%s: ranked influence of six fitted \\lambda parameters', ...
    patient_id));

grid on;
box off;

set(gca, ...
    'FontSize',11, ...
    'FontWeight','bold');

save_figure_compat( ...
    fig, ...
    fullfile(figure_dir, ...
        sprintf('Fig05_%s_Lambda6_Overall_Sensitivity_Ranking',patient_id)));

close(fig);


%% =========================================================================
% 10. SAVE RUN SUMMARY
% =========================================================================

Run_Summary = table( ...
    {patient_id}, ...
    {'SUCCESS'}, ...
    {patient_sens_dir}, ...
    {final_result_file}, ...
    inputs.rank.gr_samples, ...
    N_SENS_TIME, ...
    t_T0, ...
    t_T2, ...
    {rank_source}, ...
    'VariableNames',{ ...
        'Patient', ...
        'Status', ...
        'Sensitivity_Folder', ...
        'Final_PE_Result_File', ...
        'GRank_LHS_Samples', ...
        'Sensitivity_Time_Points', ...
        'Start_Time', ...
        'Final_Time', ...
        'Rank_Metric_Source'});

summary_file = fullfile( ...
    data_dir, ...
    sprintf('%s_Lambda6_Sensitivity_Run_Summary.xlsx',patient_id));

if exist(summary_file,'file') == 2
    delete(summary_file);
end

writetable(Run_Summary,summary_file);

fprintf('\n============================================================\n');
fprintf(' COMPLETED: %s\n',patient_id);
fprintf('============================================================\n');
fprintf('Results directory : %s\n',patient_sens_dir);
fprintf('Data directory    : %s\n',data_dir);
fprintf('Figure directory  : %s\n',figure_dir);
fprintf('Native AMIGO figs : %s\n',native_figure_dir);
fprintf('Excel results     : %s\n',excel_file);
fprintf('Run summary       : %s\n',summary_file);
fprintf('============================================================\n\n');

close all;
clear mex;



end % run_one_patient

function QC=check_forward_integrations(inputs,parNames,lambdaNames, ...
    theta,lb,ub,X0,stateLimit,nRandom,seed)
% Independent ode15s test on the EXACT IN-MEMORY AMIGO equations.
% This does not certify CVODES sensitivities, and this finite screen cannot
% prove that every unsampled parameter combination is stable.
stateNames={'CC','Treg','Teff','M','EC','F'};
eqns=cellstr(inputs.model.eqns);
exprs=cell(1,6);
for j=1:6
    tok=regexp(strtrim(eqns{j}),['^d' stateNames{j} '\s*=\s*(.+)$'], ...
        'tokens','once');
    assert(~isempty(tok),'Unable to parse %s RHS.',stateNames{j});
    expr=regexprep(tok{1},';\s*$','');
    [beg,fin,words]=regexp(expr,'[A-Za-z_][A-Za-z0-9_]*', ...
        'start','end','match');
    for k=numel(words):-1:1
        ip=find(strcmp(parNames,words{k}),1);
        iy=find(strcmp(stateNames,words{k}),1);
        if ~isempty(ip),rep=sprintf('p(%d)',ip);
        elseif ~isempty(iy),rep=sprintf('y(%d)',iy);
        else,continue;
        end
        expr=[expr(1:beg(k)-1) rep expr(fin(k)+1:end)];
    end
    exprs{j}=expr;
end
rhs=str2func(['@(t,y,p)[' strjoin(exprs,';') ']']);
p0=double(inputs.model.par(:)');
idx=zeros(1,6);
for k=1:6,idx(k)=find_single_index(parNames,lambdaNames{k});end
P=theta(:)'; names={'Fitted baseline'};
for k=1:6
    q=theta;q(k)=lb(k);P(end+1,:)=q; %#ok<AGROW>
    names{end+1,1}=['Lower ' lambdaNames{k}]; %#ok<AGROW>
    q=theta;q(k)=ub(k);P(end+1,:)=q; %#ok<AGROW>
    names{end+1,1}=['Upper ' lambdaNames{k}]; %#ok<AGROW>
end
P(end+1,:)=lb;names{end+1,1}='All lower';
P(end+1,:)=ub;names{end+1,1}='All upper';
stream=RandStream('mt19937ar','Seed',seed);
for j=1:nRandom
    P(end+1,:)=lb+(ub-lb).*rand(stream,1,6); %#ok<AGROW>
    names{end+1,1}=sprintf('Joint random %03d',j); %#ok<AGROW>
end
n=size(P,1);Success=false(n,1);ReachedTime=nan(n,1);
MaxAbsState=nan(n,1);Diagnostic=strings(n,1);
for j=1:n
    p=p0;p(idx)=P(j,:);
    try
        opts=odeset('RelTol',1e-6,'AbsTol',1e-8, ...
            'Events',@(t,y)forward_state_limit_event(t,y,stateLimit));
        [tt,yy]=ode15s(@(t,y)rhs(t,y,p),[0 2],double(X0(:)),opts);
        ReachedTime(j)=tt(end);MaxAbsState(j)=max(abs(yy(:)));
        Success(j)=tt(end)>=2-1e-7 && all(isfinite(yy(:))) && ...
            MaxAbsState(j)<stateLimit;
        if Success(j),Diagnostic(j)="OK";
        else,Diagnostic(j)="Incomplete/explosive trajectory";end
    catch ME
        Diagnostic(j)=string(ME.message);
    end
end
QC=table(string(names(:)),Success,ReachedTime,MaxAbsState, ...
    P(:,1),P(:,2),P(:,3),P(:,4),P(:,5),P(:,6),Diagnostic, ...
    'VariableNames',{'Scenario','Success','ReachedTime','MaxAbsState', ...
    'lambda_cc','lambda_treg','lambda_teff','lambda_m','lambda_ec','lambda_f','Diagnostic'});
end

function [value,isterminal,direction]=forward_state_limit_event(~,y,maxState)
value=maxState-max(abs(y));isterminal=1;direction=-1;
end

function [ids,definitions]=discover_patient_sensitivity_scripts(sensRoot)
% Source of truth is exactly Patient_N***_Sens.m, not *_3T.m.
files=dir(fullfile(sensRoot,'Patient_N*_Sens.m'));
ids=strings(0,1);definitions=strings(0,1);
for k=1:numel(files)
    match=regexp(files(k).name,'^Patient_(N[0-9]+)_Sens\.m$', ...
       'tokens','once','ignorecase');
    if isempty(match),continue;end
    pid=upper(string(match{1}));
    assert(~any(ids==pid),'Duplicate sensitivity file for %s',pid);
    ids(end+1,1)=pid; %#ok<AGROW>
    definitions(end+1,1)=string(fullfile(files(k).folder,files(k).name)); %#ok<AGROW>
end
end

function matFile=find_integrated_mat(parent,pid)
% Never silently use old PhaseAware_PseudoTx_Lambda6_AllResults.mat.
filename=[pid '_IntegratedLambda6_AllResults.mat'];
files=dir(fullfile(parent,'**',filename));
assert(~isempty(files),'Integrated MAT missing on C: for %s under %s',pid,parent);
assert(numel(files)==1,'Ambiguous integrated MAT files for %s under %s',pid,parent);
matFile=fullfile(files(1).folder,files(1).name);
end

function patientFolder=find_fitted_patient_folder(parent,pid)
options={fullfile(parent,[pid '__Model_plus_Psuedo']), ...
    fullfile(parent,[pid '_Model_plus_Psuedo']), ...
    fullfile(parent,[pid '__Model_plus_Pseudo']), ...
    fullfile(parent,[pid '_Model_plus_Pseudo']), ...
    fullfile(parent,pid)};
valid=cellfun(@isfolder,options);
assert(any(valid),'No matching fitted-patient directory for %s in %s.',pid,parent);
if sum(valid)>1
    % Prefer the directory that actually contains the integrated workbook.
    matches=false(size(options));
    for k=1:numel(options)
        matches(k)=valid(k)&&isfile(fullfile(options{k}, ...
            'Integrated_Lambda6_ApproachB_RunnerOnly',[pid '_IntegratedLambda6_Results.xlsx']));
    end
    assert(sum(matches)==1,'Ambiguous patient results directories for %s.',pid);
    valid=matches;
end
patientFolder=options{find(valid,1)};
end

function idx=find_single_index(names,parameter)
idx=find(strcmp(names,parameter));
assert(isscalar(idx),'Expected exactly one model parameter named %s.',parameter);
end

function status=backup_one_patient(localDir,remoteDir)
% Safeguard: NEVER allow V: copy failures to invalidate a completed C: run.
status="Not attempted";
if ~isfolder('V:\')
    status="V drive unavailable";return;
end
try
    if ~isfolder(remoteDir),mkdir(remoteDir);end
    subdirs={'Data','Figures','AMIGO_Native_Figures'};
    for j=1:numel(subdirs)
        src=fullfile(localDir,subdirs{j});
        if ~isfolder(src),continue;end
        dst=fullfile(remoteDir,subdirs{j});
        if ~isfolder(dst),mkdir(dst);end
        items=dir(src);
        for k=1:numel(items)
            it=items(k);
            if it.isdir || contains(it.name,'_partial.') || ...
                    endsWith(it.name,'.incomplete_copy'),continue;end
            a=fullfile(src,it.name);b=fullfile(dst,it.name);
            temp=[b '.incomplete_copy'];
            [ok,msg]=copyfile(a,temp,'f');assert(ok,'%s',msg);
            copied=dir(temp);
            assert(~isempty(copied)&&copied.bytes==it.bytes,'Incomplete V copy for %s.',it.name);
            [ok,msg]=movefile(temp,b,'f');assert(ok,'%s',msg);
        end
    end
    status="Copied and size-verified";
catch ME
    status="V backup failed: "+string(ME.message);
    warning('%s',char(status));
end
end

function [inputs,X0,X1,X2]=load_patient_sens_template(file,pid)
% Read the existing sensitivity definition, but intentionally DO NOT execute
% its legacy PhaseAware MAT loading or its V: output-directory setup.
% Retain model, fixed rates, measured data and time grid before legacy
% loading, plus sections 15-16 (experiment/observables).
% The original Patient_N***_Sens.m is never modified.
source=fileread(file);
startA=regexp(source,'(?m)^\s*inputs\.model\.input_model_type\s*=','start','once');
stopA=regexp(source,'(?mi)^%\s*\d+\.\s*LOAD FINAL .*','start','once');
startB=regexp(source,'(?m)^% 15\. EXPERIMENTAL SCHEME .*','start','once');
stopB=regexp(source,'(?m)^% 17\. GLOBAL SENSITIVITY PARAMETERS\s*$','start','once');
assert(~isempty(startA) && ~isempty(stopA) && ...
       ~isempty(startB) && ~isempty(stopB) && ...
       startA<stopA && startB<stopB, ...
       ['Unexpected sensitivity template section headings in %s. ' ...
        'Do not run the legacy early-lambda MAT section by mistake.'],file);
inputs=struct(); patient_id=pid; %#ok<NASGU>
% Evaluate two VERBATIM original source chunks in local function workspace.
% These do not access legacy parameter MAT files.
eval(source(startA:stopA-1));
eval(source(startB:stopB-1));
assert(exist('X_T0','var')==1 && exist('X_T1','var')==1 && ...
       exist('X_T2','var')==1, 'Patient sensitivity model missing T0/T1/T2.');
X0=X_T0; X1=X_T1; X2=X_T2;
assert(isfield(inputs,'model') && isfield(inputs.model,'eqns'), ...
    'Sensitivity definition did not supply model equations.');
end

%% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function sensitivity_matrix = extract_amigo_sensitivity_matrix( ...
    results,nObs,nPar)

sensitivity_matrix = [];

if ~isstruct(results) || ~isfield(results,'rank')
    return;
end

R = results.rank;

candidate_fields = { ...
    'g_d_obs_mean_mat', ...
    'r_g_d_obs_mean_mat', ...
    'd_obs_mean_mat'};

for ii = 1:numel(candidate_fields)

    f = candidate_fields{ii};

    if ~isfield(R,f)
        continue;
    end

    raw = R.(f);

    if iscell(raw)

        found = false;

        for ic = 1:numel(raw)

            x = raw{ic};

            if isnumeric(x) && ~isempty(x)

                if isequal(size(x),[nObs nPar]) || ...
                   isequal(size(x),[nPar nObs])

                    sensitivity_matrix = double(x);
                    found = true;
                    break;
                end

            end

        end

        if found
            return;
        end

        % Old scripts use {1,1}; preserve that as a fallback.
        if ~isempty(raw) && isnumeric(raw{1})
            sensitivity_matrix = double(raw{1});
            return;
        end

    elseif isnumeric(raw)

        sensitivity_matrix = double(raw);
        return;

    end

end

end


function [RankTable,RankingTable,source_text] = ...
    extract_amigo_rank_metrics( ...
        results,param_names,lambda_hat,sensitivity_matrix)

nPar = numel(param_names);

metric_labels = { ...
    'rd_msqr', ...
    'rd_mabs', ...
    'rd_mean', ...
    'rd_max', ...
    'rd_min'};

M = nan(nPar,5);

source_text = 'unavailable';

native_rank_order = [];

if isstruct(results) && isfield(results,'rank')

    R = results.rank;

    % ---------------------------------------------------------------------
    % A. Try explicit rd_* fields first.
    % ---------------------------------------------------------------------

    all_found = true;

    for im = 1:numel(metric_labels)

        v = find_rank_metric_vector( ...
            R, ...
            metric_labels{im}, ...
            nPar);

        if isempty(v)
            all_found = false;
            break;
        end

        M(:,im) = v(:);

    end

    if all_found

        source_text = 'explicit AMIGO results.rank rd_* fields';

    else

        % -----------------------------------------------------------------
        % B. Try the native global rank matrix + native ranking index.
        % -----------------------------------------------------------------

        [nativeM,nativeIdx] = get_native_global_rank_matrix(R,nPar);

        if ~isempty(nativeM)

            native_rank_order = nativeIdx(:);

            nMetric = min(5,size(nativeM,2));

            M(:,:) = NaN;

            for rr = 1:min(size(nativeM,1),numel(nativeIdx))

                p = nativeIdx(rr);

                if p>=1 && p<=nPar
                    M(p,1:nMetric) = nativeM(rr,1:nMetric);
                end

            end

            source_text = ...
                'AMIGO global_par_rank_mat reordered to original lambda order';

        end
    end
end

% -------------------------------------------------------------------------
% C. Final fallback: derive five descriptive metrics from the mean
%    observable-by-parameter sensitivity matrix.
%
% This fallback is used only if the installed AMIGO2 build does not expose
% the five rd_* metrics in its returned rank structure.
% -------------------------------------------------------------------------

if all(~isfinite(M(:)))

    if ~isempty(sensitivity_matrix) && ...
            size(sensitivity_matrix,2)==nPar

        S = double(sensitivity_matrix);

        M(:,1) = sqrt(mean(S.^2,1,'omitnan'))';
        M(:,2) = mean(abs(S),1,'omitnan')';
        M(:,3) = mean(S,1,'omitnan')';
        M(:,4) = max(S,[],1,'omitnan')';
        M(:,5) = min(S,[],1,'omitnan')';

        source_text = ...
            'derived from g_d_obs_mean_mat because native rd_* metrics were unavailable';

    end
end

RankTable = table( ...
    param_names(:), ...
    lambda_hat(:), ...
    M(:,1), ...
    M(:,2), ...
    M(:,3), ...
    M(:,4), ...
    M(:,5), ...
    'VariableNames',{ ...
        'Parameter', ...
        'Fitted_Lambda', ...
        'rd_msqr', ...
        'rd_mabs', ...
        'rd_mean', ...
        'rd_max', ...
        'rd_min'});

% -------------------------------------------------------------------------
% Overall ranking.
%
% Prefer AMIGO's native rank order whenever available.
% Otherwise use rd_mabs, then rd_msqr as a robust magnitude score.
% -------------------------------------------------------------------------

overall_rank = nan(nPar,1);

if ~isempty(native_rank_order)

    native_rank_order = native_rank_order( ...
        native_rank_order>=1 & native_rank_order<=nPar);

    for rr = 1:numel(native_rank_order)
        overall_rank(native_rank_order(rr)) = rr;
    end
end

overall_score = abs(M(:,2));

bad_score = ~isfinite(overall_score);

overall_score(bad_score) = abs(M(bad_score,1));

if all(~isfinite(overall_score))
    overall_score = nan(nPar,1);
end

if any(~isfinite(overall_rank))

    [~,idx] = sort(overall_score,'descend','MissingPlacement','last');

    fallback_rank = nan(nPar,1);

    for rr = 1:numel(idx)
        fallback_rank(idx(rr)) = rr;
    end

    missing_rank = ~isfinite(overall_rank);
    overall_rank(missing_rank) = fallback_rank(missing_rank);
end

RankingTable = table( ...
    param_names(:), ...
    lambda_hat(:), ...
    overall_score, ...
    overall_rank, ...
    M(:,1), ...
    M(:,2), ...
    M(:,3), ...
    M(:,4), ...
    M(:,5), ...
    'VariableNames',{ ...
        'Parameter', ...
        'Fitted_Lambda', ...
        'Overall_Score', ...
        'Overall_Rank', ...
        'rd_msqr', ...
        'rd_mabs', ...
        'rd_mean', ...
        'rd_max', ...
        'rd_min'});

RankingTable = sortrows( ...
    RankingTable, ...
    'Overall_Rank', ...
    'ascend');

end


function v = find_rank_metric_vector(R,target,nPar)

v = [];

if ~isstruct(R)
    return;
end

fields = fieldnames(R);

target_l = lower(target);

% First pass: exact case-insensitive match.
for ii = 1:numel(fields)

    f = fields{ii};

    if strcmpi(f,target)

        x = R.(f);

        if isnumeric(x) && numel(x)>=nPar
            x = x(:);
            v = double(x(1:nPar));
            return;
        end
    end
end

% Second pass: suffix/contains match for AMIGO build-specific prefixes.
for ii = 1:numel(fields)

    f = fields{ii};
    fl = lower(f);

    if contains(fl,target_l)

        x = R.(f);

        if isnumeric(x) && numel(x)>=nPar
            x = x(:);
            v = double(x(1:nPar));
            return;
        end
    end
end

end


function [M,idx] = get_native_global_rank_matrix(R,nPar)

M = [];
idx = [];

matrix_fields = { ...
    'r_global_par_rank_mat', ...
    'global_par_rank_mat'};

index_fields = { ...
    'r_global_par_rank_index', ...
    'global_par_rank_index'};

for im = 1:numel(matrix_fields)

    if isfield(R,matrix_fields{im})

        candidate = R.(matrix_fields{im});

        if isnumeric(candidate) && ~isempty(candidate)
            M = double(candidate);
            break;
        end
    end
end

for ii = 1:numel(index_fields)

    if isfield(R,index_fields{ii})

        candidate = R.(index_fields{ii});

        if isnumeric(candidate) && ~isempty(candidate)
            idx = double(candidate(:));
            break;
        end
    end
end

if isempty(M)
    return;
end

if isempty(idx)
    idx = (1:min(nPar,size(M,1)))';
end

end


function save_figure_compat(fig,base_file)
% Save FIG + 300-dpi PNG + vector PDF using R2019c-compatible commands.

if ~ishandle(fig)
    return;
end

set(fig,'Color','w');
set(fig,'PaperPositionMode','auto');

savefig(fig,[base_file '.fig']);

print( ...
    fig, ...
    [base_file '.png'], ...
    '-dpng', ...
    '-r300');

print( ...
    fig, ...
    [base_file '.pdf'], ...
    '-dpdf', '-painters');

end
