%% TNBC INTEGRATED LAMBDA COUNTERFACTUAL | ORIGINAL FOUR-RULE OPTIMIZER
% Run the complete file. Requires Optimization Toolbox and existing patient files.
% Updated from the supplied Population-level Counterfactual Analysis V4.
% The only perturbed model quantities are fitted integrated theta values.
% For each trial: early=theta-delta/2, late=theta+delta/2.
% The six patient-specific contrasts delta remain fixed in ALL simulations.
% No legacy PhaseAware fit is loaded or used. No refitting is performed.
% Reuses each patient's ODE, fitted integrated lambdas, initial state and fixed phase contrasts.
% Target: ONE named pCR donor in the selected scenario target arm, chosen by baseline trajectory
% distance and frozen BEFORE optimization. No clinical/baseline covariate matching.
% Distance: time-averaged standardized RMS over all six states during T1--T2.
% FOUR-RULE exploratory success requires a pCR-donor neighborhood, no greater trajectory
% distance, >=10% modeled cancer-state endpoint reduction, and no cancer AUC rise.
% First seek feasibility, then minimize normalized squared lambda change.
% Finite local searches do not prove global minimality or infeasibility.
% Model-state percentages are composition measures, not absolute tumor burden.
% pCR ribbons describe between-patient modeled variation, not uncertainty.
% If original fits used T2, this is a retrospective analysis, not early prediction.
% No clinical conversion or causal drug effect is established.
clc;
clear;
close all;

root = 'C:\AMIGO_LOCAL\AMIGO2_R2019c\IMC_BC_Analysis';

% CHEMOTHERAPY
p.C.modelCode = fullfile(root, ...
    'Chemotherapy', ...
    'Identifiability_Analysis_for_T0_T1');

p.C.models = fullfile(p.C.modelCode, ...
    'Patients_Model_Analysis');

p.C.sens = fullfile(root, ...
    'Sensitivity_Analysis', ...
    'Chemotherapy', ...
    'New_Chemotherapy_Sensitivity_Analysis');

% CHEMOIMMUNOTHERAPY
p.CI.modelCode = fullfile(root, ...
    'Chemotherapy_Immunotherapy', ...
    'Identifiable_Analysis');

p.CI.models = fullfile(p.CI.modelCode, ...
    'Patients_Model_Analysis');

p.CI.sens = fullfile(root, ...
    'Sensitivity_Analysis', ...
    'Chemotherapy_and_Immunotherapy', ...
    'New_Chemo_Immunothereapy_Sensitive_Analysis');

% COMPLETED MODEL COHORT
p.cohort = fullfile(root, ...
    'Concensus_Clustering_Analysis', ...
    'Combined_Lambda_Treatment_Response.xlsx');

% All computational inputs and outputs reside on C:. V: is backup only.
p.outputRoot=fullfile(root,'Counterfactual_Analysis');
p.out=fullfile(p.outputRoot,['IntegratedLambda_FourRule_TwoScenarios_' datestr(now,'yyyymmdd_HHMMSSFFF')]);
ensure_output_folder(p.out);
probe=fullfile(p.out,'write_test.tmp');
fid=fopen(probe,'w'); assert(fid>=0,'Local output folder is not writable.');
fclose(fid); delete(probe);
fprintf('Local output folder: %s\n',p.out);

%% ========================================================================
% SETTINGS
% ========================================================================

cfg.topN = 4; % Keep sensitivity-selected integrated lambdas.
cfg.requiredLHSSamples = 10000;
cfg.requiredDomainFactor = 1;
% Require rankings from native AMIGO metrics, not descriptive fallback metrics.
cfg.requireNativeRankMetrics = true;
% Preserve original +/-30% normalized intervention box. This is not the
% same as the +/-25% nominal GRank domain and may extend outside that domain.
cfg.fitMatchTolerance = 1e-7;
cfg.parameterization = "IntegratedLambda6_FixedPhaseContrast";
% Optional explicit final cluster mapping (Patient + Consensus_Cluster).
% Leave empty to use the original cohort workbook lookup.
cfg.clusterMapFile = "";
% Per-cell metrics below are DIAGNOSTIC ONLY, not optimizer constraints or costs.
% Cutoffs calibrated from leave-one-out nearest pCR peers, same-arm peers,
% pooled as ONE set of thresholds shared between C and CI scenarios.
cfg.cellToleranceQuantile = 0.90;
cfg.cellToleranceMultiplier = 1.25; % exploratory; preregister sensitivity checks
cfg.cellToleranceFloor = 0.05;
cfg.shapeScaleFloor = 1.0; % state-% per normalized-time unit
cfg.optimizerMode = "OriginalFourRule";
% Restore the pre-cell-forcing optimization:
% Stage A minimizes violations of FOUR aggregate/cancer requirements.
% Stage B minimizes normalized squared lambda change subject to those rules.
% Per-cell level and slope errors do NOT affect either stage or success.
% Save full plots; winsorize VIEW only, without deleting observations.
cfg.plotDistancePercentile = 0.95;
cfg.maxPlotDistanceRatio = 5;


% Dimensionless perturbation bounds.
% Delta lambda_i = u_i * max(abs(lambda_i), lambdaScaleFloor).
cfg.deltaBound = 0.30;
cfg.lambdaScaleFloor = 0.25;

% Full-trajectory comparison window: T1 through T2.
% T0 is excluded from matching because initial states remain patient-specific.
cfg.matchTimes = linspace(1,2,41)';
cfg.displayTimes = linspace(0,2,201)';
% Floor is in model-state units; here the existing model assumes percentages.
cfg.referenceScaleFloor = 1.0;
% Exploratory radius: 90th percentile of pCR leave-one-out nearest distances.
% This is NOT a clinical pCR threshold, confidence region, or validation result.
cfg.referenceRadiusQuantile = 0.90;
cfg.referenceRadiusFloor = 1e-6;
% Explicit model-based requirements (predefined exploratory settings).
cfg.minCancerEndpointReduction = 0.10; % at least 10% below own baseline T2
cfg.maxCancerAUCIncrease = 0;           % no increase over T1--T2
cfg.constraintTolerance = 1e-5;        % dimensionless normalized constraints
cfg.metricDenominatorFloor = 1e-6;
cfg.nStarts = 3;                       % zero and two bounded starts
cfg.makeFigures = true;
cfg.figureDPI = 300;

% Test one RD patient per arm before running all RD patients.
cfg.testOnly = false;

% Maximum absolute difference from exported model dynamics.
% Assumes states are percentages.
cfg.baselineTolerance = 0.50;

cfg.maxIterations = 150;
cfg.maxFunctionEvaluations = 2500;

cfg.minReferencePatients = 8;

% Model output is assumed to use percentages.
cfg.stateLowerBound = 0;
cfg.stateUpperBound = 100;
cfg.stateTolerance = 1e-3;

cfg.featureTimes = [1, 2];

cfg.odeRelTol = 1e-8;
cfg.odeAbsTol = 1e-10;
cfg.odeMaxStep = 0.0025;
% Stop trial trajectories outside permitted state bounds. Baseline reproduction
% still uses the original solver settings without terminal state events.
cfg.stopInvalidTrial = false;

cfg.names = { ...
    'lambda_cc', ...
    'lambda_treg', ...
    'lambda_teff', ...
    'lambda_m', ...
    'lambda_ec', ...
    'lambda_f'};

cfg.states = {'CC', 'Treg', 'Teff', 'M', 'EC', 'F'};

% Phase settings must come from IntegratedResults; no defaults are used.
cfg.phaseNames={'phase_mid','phase_k','phase_mid_teff','phase_k_teff'};

assert(isscalar(cfg.topN) && ...
       cfg.topN >= 1 && ...
       cfg.topN <= numel(cfg.names) && ...
       cfg.topN == fix(cfg.topN), ...
       'cfg.topN must be an integer from 1 to 6.');

assert(cfg.deltaBound > 0 && cfg.referenceScaleFloor > 0 && ...
    cfg.minCancerEndpointReduction >= 0 && cfg.minCancerEndpointReduction < 1, ...
    'Invalid intervention settings.');
assert(cfg.referenceRadiusQuantile > 0 && cfg.referenceRadiusQuantile < 1, ...
    'Reference radius quantile must be between zero and one.');
assert(all(diff(cfg.matchTimes)>0) && cfg.matchTimes(1)>=0 && ...
    cfg.matchTimes(end)==cfg.featureTimes(end), 'Check matching time grid.');

assert(exist('fmincon', 'file') == 2, ...
    'Optimization Toolbox function fmincon is unavailable.');

assert(isfile(p.cohort), ...
    'Completed model cohort workbook not found: %s', p.cohort);

%% ========================================================================
% 2. LOAD COMPLETED MODEL COHORT
% ========================================================================

L = readtable(p.cohort, 'Sheet', 'Master_Data');
% Consensus label must come from the existing workbook, never imputed.
allColumns=string(L.Properties.VariableNames);
clusterCandidates=["Consensus_Cluster","ConsensusCluster","Consensus_Clusters", ...
    "Consensus_Cluster_Label","Consensus_Label","ConsensusClusterLabel", ...
    "Cluster","Cluster_Label","Cluster_ID","ClusterID"];
clusterColumn="";
for cc=1:numel(clusterCandidates)
    jj=find(strcmpi(allColumns,clusterCandidates(cc)),1);
    if ~isempty(jj),clusterColumn=allColumns(jj);break;end
end
if clusterColumn~=""
    L.ConsensusCluster=strtrim(string(L.(char(clusterColumn))));
    L.ConsensusCluster(ismissing(L.ConsensusCluster) | ...
        L.ConsensusCluster=="" | lower(L.ConsensusCluster)=="nan")="Unassigned";
else
    L.ConsensusCluster=repmat("Unassigned",height(L),1);
    % Search other sheets for a keyed Patient + consensus cluster mapping.
    [~,allSheets]=xlsfinfo(p.cohort);
    for ss=1:numel(allSheets)
        if strcmpi(allSheets{ss},'Master_Data'),continue;end
        try
            C=readtable(p.cohort,'Sheet',allSheets{ss});
            names=string(C.Properties.VariableNames);
            pidIdx=find(strcmpi(names,'Patient'),1);
            cIdx=[];
            for cc=1:numel(clusterCandidates)
                cIdx=find(strcmpi(names,clusterCandidates(cc)),1);
                if ~isempty(cIdx),break;end
            end
            if isempty(pidIdx)||isempty(cIdx),continue;end
            mapIDs=strtrim(string(C.(char(names(pidIdx)))));
            mapClusters=strtrim(string(C.(char(names(cIdx)))));
            assert(numel(unique(mapIDs))==numel(mapIDs), ...
                'Duplicate Patient IDs in consensus cluster sheet.');
            [found,loc]=ismember(strtrim(string(L.Patient)),mapIDs);
            L.ConsensusCluster(found)=mapClusters(loc(found));
            clusterColumn=string(allSheets{ss})+"!"+names(cIdx);
            break;
        catch ME
            warning('Cluster sheet %s skipped: %s',allSheets{ss},ME.message);
        end
    end
    if clusterColumn==""
        warning(['No keyed consensus-cluster labels found; cluster association ' ...
                 'will be reported as unavailable.']);
    end
end
L.ConsensusCluster(ismissing(L.ConsensusCluster) | ...
    L.ConsensusCluster=="" | lower(L.ConsensusCluster)=="nan")="Unassigned";
if strlength(cfg.clusterMapFile)>0
    assert(isfile(cfg.clusterMapFile),'Selected cluster mapping not found.');
    C=readtable(cfg.clusterMapFile);
    assert(all(ismember({'Patient','Consensus_Cluster'},C.Properties.VariableNames)), ...
        'Cluster map requires Patient and Consensus_Cluster.');
    mapIDs=strtrim(string(C.Patient));
    assert(numel(unique(mapIDs))==height(C),'Duplicate patient IDs in cluster map.');
    [found,loc]=ismember(strtrim(string(L.Patient)),mapIDs);
    L.ConsensusCluster(:)="Unassigned";
    L.ConsensusCluster(found)=strtrim(string(C.Consensus_Cluster(loc(found))));
    L.ConsensusCluster(ismissing(L.ConsensusCluster) | L.ConsensusCluster=="")="Unassigned";
    clusterColumn=cfg.clusterMapFile;
end
fprintf('Consensus cluster source column: %s\n',char(clusterColumn));

required = {'Patient', 'Treatment', 'Response'};

assert(all(ismember(required, L.Properties.VariableNames)), ...
    'Master_Data must contain Patient, Treatment, and Response.');

L.Patient = strtrim(string(L.Patient));

treatment = lower(strtrim(string(L.Treatment)));
treatment = regexprep(treatment, '[^a-z]', '');

L.Arm = strings(height(L), 1);

L.Arm(ismember(treatment, ...
    ["chemotherapy", "c"])) = "C";

L.Arm(ismember(treatment, ...
    ["chemoimmunotherapy", ...
     "chemotherapyimmunotherapy", ...
     "chemotherapyandimmunotherapy", ...
     "ci"])) = "CI";

L.Response = upper(strtrim(string(L.Response)));

assert(all(~ismissing(L.Patient) & strlength(L.Patient) > 0), ...
    'Missing or empty patient IDs.');

assert(all(ismember(L.Arm, ["C", "CI"])), ...
    'Unknown or missing treatment label.');

assert(all(ismember(L.Response, ["RD", "PCR"])), ...
    'Unknown or missing response label.');

assert(numel(unique(L.Patient)) == height(L), ...
    'Duplicate patient IDs.');

fprintf('\nTOTAL PATIENTS: %d\n', height(L));
fprintf('Chemotherapy: %d\n', sum(L.Arm == "C"));
fprintf('Chemoimmunotherapy: %d\n', sum(L.Arm == "CI"));
fprintf('RD: %d\n', sum(L.Response == "RD"));
fprintf('pCR: %d\n', sum(L.Response == "PCR"));

%% ========================================================================
% 3. CHECK DIRECTORIES
%
% No external-helper check is needed: helpers are local functions below.
% ========================================================================

for arm = ["C", "CI"]

    armPaths = p.(char(arm));

    assert(isfolder(armPaths.modelCode), ...
        'Model-code directory not found: %s', armPaths.modelCode);

    assert(isfolder(armPaths.models), ...
        'Model-results directory not found: %s', armPaths.models);

    assert(isfolder(armPaths.sens), ...
        'Sensitivity directory not found: %s', armPaths.sens);

end

%% ========================================================================
% 4. LOAD AND VALIDATE PATIENT-SPECIFIC MODELS
% ========================================================================

D = struct([]);

status = repmat("Not attempted", height(L), 1);
detail = strings(height(L), 1);
baselineErrors = nan(height(L), 1);
phaseSources = strings(height(L), 1);

fprintf('\nLoading and validating patient models...\n');

for i = 1:height(L)

    pid = L.Patient(i);
    arm = L.Arm(i);
    armPaths = p.(char(arm));

    try

        % ---------------------------------------------------------------
        % 4A. Locate patient model-results folder
        % ---------------------------------------------------------------

        % Same exact integrated MAT naming convention as both GRank runners.
        matFile=find_integrated_fit(armPaths.models,pid);
        fitFolder=fileparts(matFile);
        modelFolder=fileparts(fitFolder);
        modelBook=fullfile(fitFolder,[char(pid) '_IntegratedLambda6_Results.xlsx']);
        assert(isfile(modelBook) && isfile(matFile), ...
            'Integrated fit workbook or MAT missing in %s.',fitFolder);
        Q=load(matFile,'IntegratedResults');
        assert(isfield(Q,'IntegratedResults') && isstruct(Q.IntegratedResults) && ...
            isscalar(Q.IntegratedResults),'Missing IntegratedResults in %s.',matFile);
        Rfit=Q.IntegratedResults;
        theta=double(Rfit.lambda_integrated_hat(:)');
        delta=double(Rfit.lambda_delta_fixed(:)');
        assert(numel(theta)==6 && numel(delta)==6 && all(isfinite([theta delta])), ...
            'Expected six finite integrated lambdas and phase contrasts.');
        assert(isfield(Rfit,'lambda_early_implied') && isfield(Rfit,'lambda_late_implied'), ...
            'Integrated fit must contain implied phase rates.');
        assert(numel(Rfit.lambda_early_implied)==6 && numel(Rfit.lambda_late_implied)==6 && ...
            max(abs(theta-0.5*delta-double(Rfit.lambda_early_implied(:)')))<=cfg.fitMatchTolerance && ...
            max(abs(theta+0.5*delta-double(Rfit.lambda_late_implied(:)')))<=cfg.fitMatchTolerance, ...
            'Integrated fit does not satisfy the fixed-contrast parameterization.');
        thetaBook=read_named_values(modelBook,'Integrated_Lambda_PE_FIM', ...
            'Parameter','Integrated_PE_Estimate',cfg.names);
        deltaBook=read_named_values(modelBook,'Integrated_Lambda_PE_FIM', ...
            'Parameter','Fixed_Phase_Contrast',cfg.names);
        assert(max(abs(theta-thetaBook))<=cfg.fitMatchTolerance && ...
            max(abs(delta-deltaBook))<=cfg.fitMatchTolerance, ...
            'Integrated workbook and MAT parameter values disagree.');
        if all(ismember(cfg.names,L.Properties.VariableNames))
            cohortTheta=double(L{i,cfg.names});
            assert(all(isfinite(cohortTheta)) && max(abs(cohortTheta-theta))<=cfg.fitMatchTolerance, ...
                'Cohort integrated lambdas differ from fitted MAT; rebuild cohort workbook.');
        end

        % ---------------------------------------------------------------
        % 4C. Exported baseline dynamics
        % ---------------------------------------------------------------

        T = readtable(modelBook, 'Sheet', 'PE_Full_Dynamics');

        assert(all(ismember([{'Time'}, cfg.states], ...
            T.Properties.VariableNames)), ...
            'PE_Full_Dynamics must contain Time and all six cell states.');

        t = T.Time;
        X = T{:, cfg.states};

        assert(isnumeric(t) && isvector(t), ...
            'Time must be a numeric vector.');

        t = double(t(:));

        assert(isnumeric(X), ...
            'Exported cell states must be numeric.');

        X = double(X);

        assert(numel(t) >= 2 && ...
               size(X, 1) == numel(t) && ...
               size(X, 2) == 6 && ...
               all(isfinite(t)) && ...
               all(diff(t) > 0) && ...
               all(isfinite(X(:))), ...
               'Invalid exported model dynamics.');

        assert(abs(t(1)) <= 1e-10 && abs(t(end)-2)<=1e-10, ...
            'Exported trajectory must cover normalized T0=0 to T2=2.');

        assert(valid_trajectory(X, cfg), ...
            'Exported baseline trajectory violates configured state bounds.');

        baselineFeatures = make_features(t, X, cfg.featureTimes);

        % ---------------------------------------------------------------
        % 4D. Load exact patient definition and restore phase settings
        % ---------------------------------------------------------------

        M = load_patient_model(armPaths.modelCode, modelFolder, pid, cfg.names);

        [M, phaseSource] = restore_phase_settings( ...
            M, Rfit, cfg);

        phaseSources(i) = phaseSource;
        if arm=="CI"
            iu=parameter_indices(M.names,{'u_atezo'});
            ik=parameter_indices(M.names,{'k_atezo'});
            assert(abs(M.par(iu)-1)<1e-10 && isfinite(M.par(ik)) && ...
                M.par(ik)>=0 && M.par(ik)<=1, ...
                'CI model must retain active fixed atezolizumab treatment.');
        end

        % ---------------------------------------------------------------
        % 4E. Reproduce fitted baseline before any perturbation
        % ---------------------------------------------------------------

        [tCheck, Xcheck] = simulate_model(M, theta, delta, t, cfg);

        assert(valid_trajectory(Xcheck, cfg), ...
            'Re-simulated baseline violates configured state bounds.');

        baselineError = max(abs(Xcheck(:) - X(:)));
        baselineErrors(i) = baselineError;

        assert(baselineError <= cfg.baselineTolerance, ...
            ['Baseline reproduction failed: maximum difference %.6f ' ...
             'exceeds tolerance %.6f. Check fitted parameters, phase ' ...
             'settings, initial states, and ODE definition.'], ...
             baselineError, cfg.baselineTolerance);

        % ---------------------------------------------------------------
        % 4F. Sensitivity ranking is required only for RD intervention cases
        % ---------------------------------------------------------------

        selected = [];
        sensBook = '';

        if L.Response(i) == "RD"

            sensFolder = fullfile(armPaths.sens, char(pid), 'Data');

            sensBook = find_one_excel( ...
                sensFolder, ...
                [char(pid) '_Lambda6_Sensitivity_Analysis.xlsx'], ...
                '*Lambda6_Sensitivity_Analysis*.xlsx');

            selected = read_sensitivity_selection( ...
                sensBook, pid, theta, delta, cfg);

        end

        % ---------------------------------------------------------------
        % 4G. Save validated patient record
        % ---------------------------------------------------------------

        A = struct();

        A.pid = pid;
        A.arm = arm;
        A.response = L.Response(i);
        A.cluster = L.ConsensusCluster(i);

        A.folder = modelFolder;
        A.modelBook = modelBook;

        A.model = M;
        A.lambda = theta;
        A.delta = delta;
        A.fitMAT = matFile;
        A.sensitivityWorkbook = sensBook;

        A.t = t;
        A.X = X;

        A.selected = selected;
        A.features = baselineFeatures;

        A.baselineError = baselineError;
        A.phaseSource = phaseSource;

        % Useful diagnostic: features reproduced by the ODE.
        A.reproducedFeatures = make_features( ...
            tCheck, Xcheck, cfg.featureTimes);

        if isempty(D)
            D = A;
        else
            D(end + 1, 1) = A; %#ok<SAGROW>
        end

        status(i) = "Loaded";
        detail(i) = "OK";

    catch ME

        status(i) = "Excluded";
        detail(i) = string(ME.message);

    end

    fprintf('%3d/%3d  %-6s  %-2s  %s\n', ...
        i, height(L), char(pid), char(arm), char(status(i)));

    if status(i) == "Excluded"
        fprintf(2, '    %s\n', char(detail(i)));
    end

end

report = table( ...
    L.Patient, ...
    L.Arm, ...
    L.Response, ...
    status, ...
    baselineErrors, ...
    phaseSources, ...
    detail, ...
    'VariableNames', { ...
        'Patient', ...
        'Treatment', ...
        'Response', ...
        'Status', ...
        'BaselineMaxError', ...
        'PhaseSettingsSource', ...
        'Detail'});

writetable(report, ...
    fullfile(p.out, 'Patient_Loading_Report.xlsx'));
cohortCoverage=table();
for arm=["C","CI"]
    for response=["RD","PCR"]
        mask=report.Treatment==arm & report.Response==response;
        row=table(arm,response,sum(mask),sum(mask & report.Status=="Loaded"), ...
            sum(mask & report.Status=="Excluded"), ...
            'VariableNames',{'Treatment','Response','CohortN','ValidatedN','ExcludedN'});
        cohortCoverage=[cohortCoverage;row];
    end
end
writetable(cohortCoverage,fullfile(p.out,'Cohort_Eligibility_Audit.xlsx'));


assert(~isempty(D), ...
    ['No valid models loaded. Inspect Patient_Loading_Report.xlsx ' ...
     'for the exact patient-specific errors.']);

fprintf('\nVALIDATED MODELS: %d\n', numel(D));
fprintf('Chemotherapy: %d\n', sum([D.arm] == "C"));
fprintf('Chemoimmunotherapy: %d\n', sum([D.arm] == "CI"));
fprintf('RD: %d\n', sum([D.response] == "RD"));
fprintf('pCR: %d\n', sum([D.response] == "PCR"));

save(fullfile(p.out, 'Validated_Patient_Models.mat'), ...
    'D', 'cfg', 'report', '-v7.3');

%% 5. SHARED METRIC AND COMMON ACCEPTANCE RADIUS
% Common pointwise scale across BOTH pCR arms. For radius calibration,
% each held-out donor uses the pooled scale excluding itself, and its
% nearest OTHER donor within its own arm. Pool these nearest distances
% and apply ONE 90th-percentile radius to both target arms.
% This prevents a more permissive arm-specific radius driving comparisons.
reference=struct();
for arm=["C","CI"]
    Q=D(([D.arm]==arm) & ([D.response]=="PCR"));
    assert(numel(Q)>=cfg.minReferencePatients,'Too few pCR donors in %s.',char(arm));
    reference.(char(arm))=build_trajectory_reference(Q,cfg);
end
pooled=cat(3,reference.C.match,reference.CI.match);
pooledArms=[repmat("C",reference.C.n,1);repmat("CI",reference.CI.n,1)];
pooledIDs=[reference.C.patientIDs;reference.CI.patientIDs];
commonScale=max(std(pooled,0,3),cfg.referenceScaleFloor);
nearest=zeros(size(pooled,3),1);
for j=1:size(pooled,3)
    others=setdiff(1:size(pooled,3),j);
    looScale=max(std(pooled(:,:,others),0,3),cfg.referenceScaleFloor);
    peers=find(pooledArms==pooledArms(j)); peers(peers==j)=[];
    ds=zeros(numel(peers),1);
    for k=1:numel(peers)
        ds(k)=trajectory_distance(pooled(:,:,j),pooled(:,:,peers(k)), ...
            looScale,cfg.matchTimes);
    end
    nearest(j)=min(ds);
end
commonRadius=max(empirical_quantile(nearest,cfg.referenceRadiusQuantile), ...
    cfg.referenceRadiusFloor);
for arm=["C","CI"]
    R=reference.(char(arm));
    R.scale=commonScale; R.radius=commonRadius;
    R.looNearestDistance=nearest(pooledArms==arm);
    reference.(char(arm))=R;
end
% DIAGNOSTIC-ONLY per-cell LEVEL and SHAPE cutoffs. All pCR donors
% contribute exactly one nearest SAME-ARM pCR peer, with held-out scales.
% Thresholds remain identical across target arms (C and CI).
dt=diff(cfg.matchTimes);
pooledSlopes=diff(pooled,1,1)./reshape(dt,[],1,1);
commonShapeScale=max(std(pooledSlopes,0,3),cfg.shapeScaleFloor);
nearestLevel=zeros(size(pooled,3),6);
nearestShape=zeros(size(pooled,3),6);
for j=1:size(pooled,3)
    peers=find(pooledArms==pooledArms(j)); peers(peers==j)=[];
    loo= setdiff(1:size(pooled,3),j);
    looLevelScale=max(std(pooled(:,:,loo),0,3),cfg.referenceScaleFloor);
    looShapeScale=max(std(pooledSlopes(:,:,loo),0,3),cfg.shapeScaleFloor);
    ds=zeros(numel(peers),1);
    for k=1:numel(peers)
        ds(k)=trajectory_distance(pooled(:,:,j),pooled(:,:,peers(k)), ...
            looLevelScale,cfg.matchTimes);
    end
    [~,nearIdx]=min(ds);
    peer=peers(nearIdx);
    [nearestLevel(j,:),nearestShape(j,:)]=cell_level_shape_errors( ...
        pooled(:,:,j),pooled(:,:,peer),looLevelScale,looShapeScale,cfg.matchTimes);
end
cellLevelLimits=zeros(1,6); cellShapeLimits=zeros(1,6);
for k=1:6
    cellLevelLimits(k)=max(cfg.cellToleranceFloor, ...
        cfg.cellToleranceMultiplier*empirical_quantile( ...
            nearestLevel(:,k),cfg.cellToleranceQuantile));
    cellShapeLimits(k)=max(cfg.cellToleranceFloor, ...
        cfg.cellToleranceMultiplier*empirical_quantile( ...
            nearestShape(:,k),cfg.cellToleranceQuantile));
end
for arm=["C","CI"]
    R=reference.(char(arm));
    R.shapeScale=commonShapeScale;
    R.levelLimits=cellLevelLimits;
    R.shapeLimits=cellShapeLimits;
    reference.(char(arm))=R;
end
cellCalibration=table(pooledIDs,pooledArms,nearest,nearestLevel,nearestShape, ...
    'VariableNames',{'PCRPatient','Arm','NearestDistance','NearestLevelErrors','NearestShapeErrors'});
writetable(cellCalibration,fullfile(p.out,'PCR_Cell_Reference_Calibration.xlsx'));
cellThresholds=table(string(cfg.states(:)),cellLevelLimits(:),cellShapeLimits(:), ...
    'VariableNames',{'CellPopulation','LevelTolerance','ShapeTolerance'});
writetable(cellThresholds,fullfile(p.out,'PCR_Cell_Diagnostic_Tolerances.xlsx'));
referenceAudit=table(pooledIDs,pooledArms,nearest, ...
    repmat(commonRadius,numel(nearest),1),'VariableNames', ...
    {'PCRPatient','Treatment','LeaveOneOutNearestDistance','CommonRadius'});
writetable(referenceAudit,fullfile(p.out,'PCR_Reference_Audit.xlsx'));
save(fullfile(p.out,'PCR_Trajectory_References.mat'), ...
    'reference','commonScale','commonRadius','cfg','-v7.3');

%% 6. TWO SCENARIOS PER RD PATIENT
RD=D([D.response]=="RD");
assert(~isempty(RD),'No validated RD models.');
if cfg.testOnly
    keep=[];
    for arm=["C","CI"]
        j=find([RD.arm]==arm,1);
        if ~isempty(j), keep(end+1)=j; end
    end
    RD=RD(keep);
end
scenarioNames=["Within","Cross"];
O=struct([]); optimizationReport=table();
for i=1:numel(RD)
    for q=1:2
        scenario=scenarioNames(q); targetArm=RD(i).arm;
        if scenario=="Cross"
            if targetArm=="C", targetArm="CI"; else, targetArm="C"; end
        end
        status="Failed"; detail=""; out=[]; saveStatus="Not applicable"; saveDetail="";
        fprintf('\n%s (%s), %s target %s: %d/%d patients\n', ...
            char(RD(i).pid),char(RD(i).arm),char(scenario),char(targetArm),i,numel(RD));
        try
            out=optimize_cf_patient(RD(i),reference.(char(targetArm)),cfg);
            out.Scenario=scenario; out.TargetTreatment=targetArm;
            if isempty(O), O=out; else, O(end+1,1)=out; end
            status=out.Status; detail=out.Detail;
        catch ME
            detail=string(ME.message);
            fprintf(2,'FAILED: %s\n',ME.message);
        end
        % Saving errors are separate from optimization results.
        if ~isempty(out)
            try
                atomic_save(fullfile(p.out,char(out.Treatment+"_"+out.Patient+"_"+ ...
                    scenario+"_to_"+targetArm+"_CF.mat")),struct('out',out,'cfg',cfg));
                saveStatus="Saved";
            catch ME
                saveStatus="Save failed"; saveDetail=string(ME.message);
                fprintf(2,'SAVE ERROR (result retained in O): %s\n',ME.message);
            end
        end
        row=table(RD(i).pid,RD(i).arm,scenario,targetArm,status,detail,saveStatus,saveDetail, ...
            'VariableNames',{'Patient','Treatment','Scenario','TargetTreatment', ...
            'Status','Detail','SaveStatus','SaveDetail'});
        optimizationReport=[optimizationReport;row];
        checkpoint=struct(); checkpoint.O=O; checkpoint.reference=reference;
        checkpoint.cfg=cfg; checkpoint.optimizationReport=optimizationReport;
        try
            atomic_save(fullfile(p.out,'Counterfactual_Checkpoint.mat'),checkpoint);
        catch ME
            error('Counterfactual:CheckpointSaveFailed', ...
                ['Local checkpoint failed. Stop to protect computed results; O remains ' ...
                 'in memory. Save the workspace before restarting. Details: %s'],ME.message);
        end
    end
end
writetable(optimizationReport,fullfile(p.out,'Optimization_Report.xlsx'));

%% 7. LONG-FORM OUTPUTS, ONE ROW PER PATIENT AND SCENARIO
summaryTable=table();
parameterTable=table();
for i=1:numel(O)
    A=O(i);
    T=table(A.Patient,A.Treatment,A.TargetPCRPatient,A.Status, ...
        A.MeetsCriteria,A.SearchConverged,A.DistanceOriginal,A.DistanceCF, ...
        A.TargetRadius,A.BaselineInTargetRegion,A.CancerEndpointOriginal, ...
        A.CancerEndpointCF,A.CancerEndpointLimit,A.CancerEndpointReductionPercent, ...
        A.CancerAUCOriginal,A.CancerAUCCF,A.CancerAUCLimit, ...
        A.PerturbationBurden,A.MaxConstraintViolation, ...
        'VariableNames',{'Patient','Treatment','TargetPCRPatient','Status', ...
        'MeetsExploratoryCriteria','SearchConverged','DistanceOriginal','DistanceCF', ...
        'ExploratoryTargetRadius','BaselineInTargetRegion','CC_T2_Original', ...
        'CC_T2_Candidate','CC_T2_Limit','CC_T2_ReductionPercent', ...
        'CC_AUC_Original','CC_AUC_Candidate','CC_AUC_Limit', ...
        'NormalizedPerturbationBurden','MaxNormalizedConstraintViolation'});
    T.Scenario=A.Scenario; T.TargetTreatment=A.TargetTreatment;
    T.SuccessAndConverged=A.MeetsCriteria && A.SearchConverged;
    T.ConsensusCluster=A.ConsensusCluster;
    T.Diagnostic_AllCellLevels=all(A.PassLevel);
    T.Diagnostic_AllCellShapes=all(A.PassShape);
    T.Diagnostic_AllCellNonWorsening=all(A.PassCellNonWorsening);
    T.Diagnostic_MismatchedCells=A.FailingCells;
    for ck=1:6
        ckey=cfg.states{ck};
        T.(['LevelError_' ckey])=A.LevelError(ck);
        T.(['ShapeError_' ckey])=A.ShapeError(ck);
        T.(['Diagnostic_LevelPass_' ckey])=A.PassLevel(ck);
        T.(['Diagnostic_ShapePass_' ckey])=A.PassShape(ck);
    end
    T.PassNeighborhood=A.ConstraintValues(1)<=cfg.constraintTolerance;
    T.PassNoDistanceWorsening=A.ConstraintValues(2)<=cfg.constraintTolerance;
    T.PassCancerEndpoint=A.ConstraintValues(3)<=cfg.constraintTolerance;
    T.PassCancerAUC=A.ConstraintValues(4)<=cfg.constraintTolerance;
    T.Parameterization=A.Parameterization;
    T.FitMAT=A.FitMAT;
    T.SensitivityWorkbook=A.SensitivityWorkbook;
    T.OptimizerMode=A.OptimizerMode;
    T.NumberOfAcceptanceRules=A.NumAcceptanceConstraints;
    bad=A.ConstraintValues>cfg.constraintTolerance;
    T.UnmetAcceptanceRules=strjoin(A.ConstraintNames(bad),", ");
    if ~any(bad), T.UnmetAcceptanceRules="None"; end
    summaryTable=[summaryTable;T];
    for k=1:numel(cfg.names)
        isSelected=ismember(k,A.SelectedIndices);
        normalizedChange=NaN;
        j=find(A.SelectedIndices==k,1);
        if ~isempty(j), normalizedChange=A.NormalizedPerturbation(j); end
        P=table(A.Patient,A.Treatment,string(cfg.names{k}),isSelected, ...
            A.LambdaOriginal(k),A.LambdaCF(k),A.DeltaLambda(k),normalizedChange, ...
            'VariableNames',{'Patient','Treatment','Parameter','Selected', ...
            'OriginalLambda','CandidateLambda','DeltaLambda','NormalizedChange'});
        P.FixedPhaseContrast=A.FixedPhaseContrast(k);
        P.ImpliedEarlyOriginal=A.ImpliedEarlyOriginal(k);
        P.ImpliedEarlyCandidate=A.ImpliedEarlyCF(k);
        P.ImpliedLateOriginal=A.ImpliedLateOriginal(k);
        P.ImpliedLateCandidate=A.ImpliedLateCF(k);
        P.Parameterization=A.Parameterization;
        P.Scenario=A.Scenario; P.TargetTreatment=A.TargetTreatment;
        P.ConsensusCluster=A.ConsensusCluster;
        P.SuccessAndConverged=A.MeetsCriteria && A.SearchConverged;
        parameterTable=[parameterTable;P];
    end
end
if ~isempty(summaryTable)
    writetable(summaryTable,fullfile(p.out,'Counterfactual_Summary.xlsx'));
    writetable(parameterTable,fullfile(p.out,'Lambda_Changes.xlsx'));
end

[comparisonTable,pairedTable]=compare_scenarios(O,optimizationReport);
writetable(comparisonTable,fullfile(p.out,'Arm_Scenario_Comparison.xlsx'));
writetable(pairedTable,fullfile(p.out,'Paired_Scenario_Comparison.xlsx'));
ruleAudit=table();
if ~isempty(O)
    ruleNames=O(1).ConstraintNames;
    for arm=["C","CI"]
        for scenario=["Within","Cross"]
            selected=O([O.Treatment]==arm & [O.Scenario]==scenario);
            nAttempt=sum(optimizationReport.Treatment==arm & optimizationReport.Scenario==scenario);
            for k=1:4
                nPass=0;
                if ~isempty(selected)
                    cv=vertcat(selected.ConstraintValues);
                    nPass=sum(cv(:,k)<=cfg.constraintTolerance);
                end
                row=table(arm,scenario,ruleNames(k),nAttempt,numel(selected), ...
                    nPass,numel(selected)-nPass, ...
                    'VariableNames',{'Treatment','Scenario','Rule','Attempted', ...
                    'Returned','PassedAmongReturned','FailedAmongReturned'});
                ruleAudit=[ruleAudit;row];
            end
        end
    end
    writetable(ruleAudit,fullfile(p.out,'Four_Rule_Acceptance_Audit.xlsx'));
end
save(fullfile(p.out,'Counterfactual_Population.mat'), ...
    'O','reference','cfg','report','optimizationReport','summaryTable', ...
    'parameterTable','comparisonTable','pairedTable','ruleAudit','-v7.3');
write_analysis_notes(p.out,cfg);
fid=fopen(fullfile(p.out,'Two_Scenario_Interpretation.txt'),'w');
assert(fid>=0,'Cannot write scenario notes.');
fprintf(fid,['Within and Cross are target-donor scenarios, NOT treatment switches.\n' ...
    'Patient equations, initial conditions, fixed phase contrasts and selected integrated parameter identities are unchanged between scenarios.\n' ...
    'Both scenarios use a common pooled-pCR scale and common radius.\n' ...
    'Only four aggregate/cancer rules determine feasibility; per-cell metrics are diagnostics.\n' ...
    'Radius calibration pools within-arm nearest pCR distances under pooled leave-one-out scales.\n' ...
    'Primary success requires feasibility AND solver convergence; feasibility alone is also reported.\n' ...
    'Failures remain in all-attempt denominators; missing pairs are not classified as failures of feasibility.\n' ...
    'Burden is compared only among successful candidates, and paired burden only when both succeed.\n' ...
    'Arm comparisons are descriptive model comparisons, not causal clinical treatment rankings.\n' ...
    'Finite local searches do not prove minimum changes or impossibility.\n']);
fclose(fid);
if cfg.makeFigures && ~isempty(O)
    try
    for scenario=scenarioNames
        selected=O([O.Scenario]==scenario);
        if isempty(selected), continue; end
        folder=fullfile(p.out,char(scenario)); if ~isfolder(folder), mkdir(folder); end
        plot_cf_v2(selected,reference,cfg,folder, ...
            optimizationReport(optimizationReport.Scenario==scenario,:));
        plot_separate_panels(selected,cfg,folder,scenario);
    end
    plot_scenario_comparisons(O,comparisonTable,pairedTable,cfg,p.out);
    plot_population_analyses(O,optimizationReport,cfg,p.out);
    catch ME
        warning('Figure export incomplete: %s. Numerical results were saved.',ME.message);
        fid=fopen(fullfile(p.out,'Figure_Export_Error.txt'),'w');
        if fid>=0, fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off')); fclose(fid); end
        close all;
    end
end
fprintf('\nCompleted %d patient-scenario attempts; %d returned.\n', ...
    height(optimizationReport),numel(O));
fprintf('Output: %s\n',p.out);
% Cohort loading exclusions are separate from attempted-scenario denominators.
fprintf('RD loaded %d of %d; see Patient_Loading_Report.xlsx.\n',sum(report.Status=="Loaded" & report.Response=="RD"),sum(report.Response=="RD"));

%% COPY COMPLETED FOUR-RULE RESULTS TO V DRIVE
% Run ONLY after the main analysis completes. Local results stay intact.
sourceFolder=p.out;
destinationRoot=['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
    'AMIGO2_R2019c\IMC_BC_Analysis\Counterfactual_Analysis'];
try
assert(isfolder(sourceFolder),'Source missing: %s',sourceFolder);
assert(isfolder('V:\'),'V drive is unavailable.');
if ~isfolder(destinationRoot),mkdir(destinationRoot);end
[~,sourceName]=fileparts(sourceFolder);
destination=fullfile(destinationRoot, ...
    sourceName);
[ok,msg]=copyfile(sourceFolder,destination);
assert(ok,'Copy failed: %s',msg);
files=dir(fullfile(sourceFolder,'**','*'));
files=files(~[files.isdir]);
for i=1:numel(files)
    f=fullfile(files(i).folder,files(i).name);
    rel=f(numel(sourceFolder)+2:end);
    g=fullfile(destination,rel);
    assert(isfile(g),'Missing destination file: %s',g);
    info=dir(g);
    assert(info.bytes==files(i).bytes,'Size mismatch: %s',g);
end
fprintf('Verified %d files in %s\n',numel(files),destination);
catch ME
    warning('V backup incomplete: %s. Local results remain at %s.',ME.message,p.out);
    fid=fopen(fullfile(p.out,'V_Backup_Error.txt'),'w');
    if fid>=0, fprintf(fid,'%s\n',ME.message); fclose(fid); end
end

%% LOCAL FUNCTIONS -- KEEP BELOW ALL SCRIPT SECTIONS
function file = find_integrated_fit(parent,pid)
    % Exact filename, no fallback to the old early-phase model.
    filename=[char(pid) '_IntegratedLambda6_AllResults.mat'];
    files=dir(fullfile(parent,'**',filename));
    assert(numel(files)==1, ...
        'Expected one integrated MAT for %s under %s, found %d.', ...
        char(pid),parent,numel(files));
    file=fullfile(files(1).folder,files(1).name);
end


function file = find_one_excel(folder, preferredName, pattern)

    assert(isfolder(folder), ...
        'Folder not found: %s', folder);

    preferred = fullfile(folder, preferredName);

    if isfile(preferred)
        file = preferred;
        return;
    end

    files = dir(fullfile(folder, pattern));

    if ~isempty(files)

        files = files(~[files.isdir]);

        files = files(~startsWith({files.name}, '~$'));

    end

    assert(numel(files) == 1, ...
        'Expected one matching Excel file in %s; found %d.', ...
        folder, numel(files));

    file = fullfile(files(1).folder, files(1).name);

end


function values = read_named_values( ...
    file, sheet, nameColumn, valueColumn, orderedNames)

    T = readtable(file, 'Sheet', sheet);

    assert(all(ismember( ...
        {nameColumn, valueColumn}, T.Properties.VariableNames)), ...
        'Missing required columns %s and/or %s in sheet %s.', ...
        nameColumn, valueColumn, sheet);

    labels = strtrim(string(T.(nameColumn)));
    rawValues = T.(valueColumn);

    if isnumeric(rawValues)
        rawValues = double(rawValues);
    else
        rawValues = str2double(string(rawValues));
    end

    values = nan(1, numel(orderedNames));

    for k = 1:numel(orderedNames)

        j = find(strcmpi(labels, string(orderedNames{k})));

        assert(numel(j) == 1, ...
            'Expected one value for %s in sheet %s; found %d.', ...
            orderedNames{k}, sheet, numel(j));

        values(k) = rawValues(j);

    end

    assert(all(isfinite(values)), ...
        'Non-finite parameter values in %s, sheet %s.', file, sheet);

end


function selected = read_sensitivity_selection(file, pid, theta, delta, cfg)
    parameterNames=cfg.names; topN=cfg.topN;
    pid=char(pid);
    [~,stem]=fileparts(file);
    assert(strcmp(stem,[pid '_Lambda6_Sensitivity_Analysis']), ...
        'Sensitivity workbook does not match requested patient: %s.',pid);
    marker=fullfile(fileparts(file),[pid '_Sensitivity_COMPLETE.txt']);
    assert(isfile(marker),'No completed sensitivity marker: %s',marker);
    markerText=fileread(marker);
    assert(~isempty(regexp(markerText,['(?m)^LHS=' num2str(cfg.requiredLHSSamples) '\s*$'],'once')), ...
        'Sensitivity completion marker does not match required LHS count.');
    attemptFile=fullfile(fileparts(file),[pid '_GRank_Domain_Attempts.csv']);
    assert(isfile(attemptFile),'Missing GRank attempt log.');
    attempts=readtable(attemptFile);
    assert(any(strcmpi(string(attempts.Status),'SUCCESS') & ...
        abs(attempts.DomainFactor-cfg.requiredDomainFactor)<1e-12), ...
        'Latest GRank attempt log does not contain required successful domain.');
    meta=readtable(file,'Sheet','Run_Metadata');
    assert(height(meta)==1 && meta.GRank_LHS_Samples==cfg.requiredLHSSamples && ...
        abs(meta.Full_Domain_Width_Factor-cfg.requiredDomainFactor)<1e-12, ...
        'Sensitivity run does not match the required sample count/domain.');
    assert(strcmpi(strtrim(string(meta.Patient)),string(pid)), ...
        'Sensitivity metadata patient ID mismatch.');
    % Match basename, since C: and V: copies can legitimately differ in path.
    fitSource=string(meta.Final_PE_Result_File);
    assert(endsWith(fitSource,string([pid '_IntegratedLambda6_AllResults.mat']), ...
        'IgnoreCase',true),'Sensitivity was not generated from the integrated fit.');
    fitted=read_named_values(file,'Lambda_Values','Parameter','Fitted_Lambda',parameterNames);
    contrast=read_named_values(file,'Lambda_Values','Parameter','Fixed_Phase_Contrast',parameterNames);
    assert(max(abs(fitted-theta))<=cfg.fitMatchTolerance && ...
        max(abs(contrast-delta))<=cfg.fitMatchTolerance, ...
        'Sensitivity parameters differ from integrated fit.');
    if cfg.requireNativeRankMetrics
        source=lower(strtrim(string(meta.Rank_Metric_Source)));
        assert(startsWith(source,"explicit amigo results.rank") || ...
               startsWith(source,"amigo global_par_rank_mat"), ...
            'Native AMIGO ranking metrics required; descriptive fallback not accepted.');
    end
    rankedFit=read_named_values(file,'Sensitivity_Ranking','Parameter','Fitted_Lambda',parameterNames);
    assert(max(abs(rankedFit-theta))<=cfg.fitMatchTolerance, ...
        'Sensitivity ranking values do not match integrated fit.');


    S = readtable(file, 'Sheet', 'Sensitivity_Ranking');

    assert(all(ismember( ...
        {'Parameter', 'Overall_Rank'}, S.Properties.VariableNames)), ...
        'Sensitivity_Ranking must contain Parameter and Overall_Rank.');

    labels = strtrim(string(S.Parameter));
    ranks = S.Overall_Rank;

    if isnumeric(ranks)
        ranks = double(ranks);
    else
        ranks = str2double(string(ranks));
    end

    % Keep only the six intended integrated-lambda parameters.
    keep = ismember(lower(labels), lower(string(parameterNames))) ...
        & isfinite(ranks);

    labels = labels(keep);
    ranks = ranks(keep);

    assert(numel(unique(lower(labels))) == numel(labels), ...
        'Sensitivity ranking contains duplicate integrated-lambda parameters.');

    assert(numel(labels) == 6 && isequal(sort(ranks(:)) , (1:6)'), ...
        'Expected six unique integrated-lambda ranks forming a permutation of 1:6.');

    [~, order] = sort(ranks, 'ascend');
    labels = labels(order);

    selected = zeros(1, topN);

    for k = 1:topN

        j = find(strcmpi(string(parameterNames), labels(k)));

        assert(numel(j) == 1, ...
            'Cannot uniquely match sensitivity parameter %s.', ...
            char(labels(k)));

        selected(k) = j;

    end

end


function M = load_patient_model(folder, patientFolder, pid, earlyNames)

    filename=['Patient_' char(pid) '_3T.m'];
    modelFile=fullfile(folder,filename);
    if ~isfile(modelFile)
        modelFile=fullfile(patientFolder,filename);
        if ~isfile(modelFile)
            files=dir(fullfile(folder,'**',filename));
            assert(numel(files)==1,'Missing or ambiguous patient ODE definition for %s.',char(pid));
            modelFile=fullfile(files(1).folder,files(1).name);
        end
    end

    % Execute only the patient definition, not the fitting runner.
    % The definition must create inputs and X_T0.
    [inputs, y0] = read_patient_definition(modelFile);

    assert(isfield(inputs, 'model'), ...
        'Patient definition did not create inputs.model.');

    requiredFields = {'par_names', 'par', 'eqns'};

    assert(all(isfield(inputs.model, requiredFields)), ...
        'inputs.model must contain par_names, par, and eqns.');

    M = struct();

    M.y0 = double(y0(:));
    M.names = cellstr(strtrim(string(inputs.model.par_names)));
    M.names = M.names(:);

    M.par = double(inputs.model.par(:));

    assert(numel(M.y0) == 6 && all(isfinite(M.y0)), ...
        'Patient initial state must contain six finite values.');

    assert(numel(M.names) == numel(M.par), ...
        'Parameter names and parameter values have different lengths.');

    assert(all(isfinite(M.par)), ...
        'Patient parameter vector contains non-finite values.');

    assert(numel(unique(M.names)) == numel(M.names), ...
        'Patient parameter names are not unique.');

    M.earlyIdx = parameter_indices(M.names, earlyNames);

    lateNames = strrep(earlyNames, 'lambda_', 'lambda_late_');

    M.lateIdx = parameter_indices(M.names, lateNames);

    M.rhs = compile_ode_equations( ...
        inputs.model.eqns, M.names);

    % Validate basic RHS evaluation immediately.
    dy = M.rhs(0, M.y0, M.par);

    assert(isnumeric(dy) && numel(dy) == 6 && ...
           all(isfinite(dy(:))), ...
           'Compiled patient ODE did not return six finite derivatives.');

end


function [inputs, y0] = read_patient_definition(definitionFile)

    % Isolate definition-script variables from the main analysis workspace.
    % Restore the working directory and MATLAB path after execution.
    originalFolder = pwd;
    originalPath = path;

    cleanupObject = onCleanup(@() ...
        restore_matlab_environment(originalFolder, originalPath)); %#ok<NASGU>

    run(definitionFile);

    assert(exist('inputs', 'var') == 1, ...
        'Patient definition did not create inputs.');

    assert(exist('X_T0', 'var') == 1, ...
        'Patient definition did not create X_T0.');

    y0 = X_T0;

end


function restore_matlab_environment(originalFolder, originalPath)

    path(originalPath);

    if isfolder(originalFolder)
        cd(originalFolder);
    end

end


function [M, source] = restore_phase_settings(M, R, cfg)
    for k=1:numel(cfg.phaseNames)
        key=cfg.phaseNames{k};
        assert(isfield(R,key) && isnumeric(R.(key)) && isscalar(R.(key)) && ...
            isfinite(R.(key)),'Missing integrated-fit phase setting: %s',key);
        j=parameter_indices(M.names,{key});
        M.par(j)=double(R.(key));
    end
    source="IntegratedResults MAT";
end

function idx = parameter_indices(allNames, requestedNames)

    idx = zeros(1, numel(requestedNames));

    for k = 1:numel(requestedNames)

        j = find(strcmp(allNames, requestedNames{k}));

        assert(numel(j) == 1, ...
            'Missing or duplicate model parameter: %s', ...
            requestedNames{k});

        idx(k) = j;

    end

end


function rhs = compile_ode_equations(eqns, parameterNames)

    % Supports six direct AMIGO equations:
    %   dCC = ...
    %   dTreg = ...
    %   dTeff = ...
    %   dM = ...
    %   dEC = ...
    %   dF = ...
    %
    % Extra algebraic-equation lines or C-specific syntax require an
    % explicit model-specific adapter; they are not guessed here.

    states = {'CC', 'Treg', 'Teff', 'M', 'EC', 'F'};

    lines = cellstr(string(eqns));
    lines = lines(:);

    assert(numel(lines) == 6, ...
        ['Expected six direct ODE equations. This definition contains ' ...
         '%d lines and needs a model-specific RHS adapter.'], ...
         numel(lines));

    expressions = cell(1, 6);

    for i = 1:6

        token = regexp( ...
            strtrim(lines{i}), ...
            ['^d' states{i} '\s*=\s*(.+)$'], ...
            'tokens', 'once');

        assert(~isempty(token), ...
            'ODE %d must start with d%s =', i, states{i});

        expression = strtrim(token{1});

        % Remove a trailing equation delimiter.
        expression = regexprep(expression, ';\s*$', '');

        % Substitute complete identifiers in one pass. This avoids
        % accidentally replacing tokens inside previously inserted code.
        expression = substitute_model_symbols( ...
            expression, parameterNames, states);

        expressions{i} = expression;

    end

    rhs = str2func( ...
        ['@(t,y,p) [' strjoin(expressions, ';') ']']);

end


function expression = substitute_model_symbols( ...
    expression, parameterNames, states)

    [starts, ends, tokens] = regexp( ...
        expression, '[A-Za-z_][A-Za-z0-9_]*', ...
        'start', 'end', 'match');

    % Replace from right to left to preserve earlier token positions.
    for k = numel(tokens):-1:1

        token = tokens{k};

        pIndex = find(strcmp(parameterNames, token), 1);
        sIndex = find(strcmp(states, token), 1);

        if ~isempty(pIndex)

            replacement = sprintf('p(%d)', pIndex);

        elseif ~isempty(sIndex)

            replacement = sprintf('y(%d)', sIndex);

        else

            % Preserve MATLAB functions, scientific-notation tokens,
            % and the independent variable t.
            continue;

        end

        expression = [ ...
            expression(1:starts(k)-1), ...
            replacement, ...
            expression(ends(k)+1:end)];

    end

end


function [t, X] = simulate_model( ...
    M, theta, delta, timeGrid, cfg)

    par = M.par;

    assert(numel(theta) == numel(M.earlyIdx) && ...
           numel(delta) == numel(M.lateIdx), ...
           'Incorrect number of integrated lambda or phase contrast values.');

    % Original ODE phase blend: (1-h)*early+h*late.
    % Algebraically identical to theta+(h-0.5)*delta; delta held fixed.
    par(M.earlyIdx) = theta(:)-0.5*delta(:);
    par(M.lateIdx) = theta(:)+0.5*delta(:);

    timeGrid = double(timeGrid(:));

    assert(numel(timeGrid) >= 2 && ...
           all(isfinite(timeGrid)) && ...
           all(diff(timeGrid) > 0), ...
           'Simulation time grid must be finite and strictly increasing.');

    assert(abs(timeGrid(1)) <= 1e-10, ...
        'Simulation must start at normalized T0 = 0.');

    fun = @(t, y) M.rhs(t, y, par);

    options = odeset( ...
        'RelTol', cfg.odeRelTol, ...
        'AbsTol', cfg.odeAbsTol, ...
        'MaxStep', cfg.odeMaxStep);

    if isfield(cfg,'stopInvalidTrial') && cfg.stopInvalidTrial
        options=odeset(options,'Events',@(t,y) trial_state_boundary(t,y,cfg));
        warningID='MATLAB:ode15s:IntegrationTolNotMet';
        previousWarning=warning('query',warningID);
        cleanupWarning=onCleanup(@()warning(previousWarning)); %#ok<NASGU>
        warning('error',warningID);
    end

    [t, X] = ode15s(fun, timeGrid, M.y0, options);

    assert(numel(t) == numel(timeGrid) && ...
           size(X, 1) == numel(timeGrid) && ...
           size(X, 2) == 6 && ...
           all(isfinite(X(:))), ...
           'ODE solver returned incomplete or non-finite dynamics.');

    assert(max(abs(t(:) - timeGrid)) <= ...
           1e-10 * max(1, max(abs(timeGrid))), ...
           'ODE output times do not match the requested time grid.');

end


function z = make_features(t, X, featureTimes)

    t = t(:);

    assert(numel(t) >= 2 && ...
           size(X, 1) == numel(t) && ...
           size(X, 2) == 6 && ...
           all(isfinite(t)) && ...
           all(diff(t) > 0) && ...
           all(isfinite(X(:))), ...
           'Invalid trajectory supplied to make_features.');

    assert(all(featureTimes >= t(1)) && ...
           all(featureTimes <= t(end)), ...
           'Trajectory does not cover all requested feature times.');

    values = interp1(t, X, featureTimes(:), 'pchip');

    % Time-major order:
    % CC(T1), Treg(T1), ..., F(T1), CC(T2), ..., F(T2).
    z = reshape(values.', 1, []);

    assert(all(isfinite(z)), ...
        'Feature extraction returned non-finite values.');

end


function ok = valid_trajectory(X, cfg)

    ok = isnumeric(X) && ...
         size(X, 2) == 6 && ...
         ~isempty(X) && ...
         all(isfinite(X(:))) && ...
         all(X(:) >= ...
             cfg.stateLowerBound - cfg.stateTolerance) && ...
         all(X(:) <= ...
             cfg.stateUpperBound + cfg.stateTolerance);

end


function R=build_trajectory_reference(Q,cfg)
    R=struct();
    R.n=numel(Q);
    R.patientIDs=reshape([Q.pid],[],1);
    R.matchTimes=cfg.matchTimes(:);
    R.displayTimes=cfg.displayTimes(:);
    R.match=zeros(numel(R.matchTimes),6,R.n);
    R.display=zeros(numel(R.displayTimes),6,R.n);
    for j=1:R.n
        % Use reproduced ODE trajectories consistently with RD simulations.
        [t,X]=simulate_model(Q(j).model,Q(j).lambda,Q(j).delta,Q(j).t,cfg);
        assert(t(1)<=R.displayTimes(1) && t(end)>=R.displayTimes(end), ...
            'pCR donor %s does not cover display times.',char(Q(j).pid));
        R.match(:,:,j)=interp1(t,X,R.matchTimes,'pchip');
        R.display(:,:,j)=interp1(t,X,R.displayTimes,'pchip');
    end
    R.scale=max(std(R.match,0,3),cfg.referenceScaleFloor);
    R.looNearestDistance=zeros(R.n,1);
    for j=1:R.n
        % Recompute scale without the held-out donor.
        others=setdiff(1:R.n,j);
        looScale=max(std(R.match(:,:,others),0,3),cfg.referenceScaleFloor);
        ds=zeros(numel(others),1);
        for k=1:numel(others)
            ds(k)=trajectory_distance(R.match(:,:,j), ...
                R.match(:,:,others(k)),looScale,R.matchTimes);
        end
        R.looNearestDistance(j)=min(ds);
    end
    R.radius=max(empirical_quantile(R.looNearestDistance, ...
        cfg.referenceRadiusQuantile),cfg.referenceRadiusFloor);
    R.median=quantile3(R.display,0.50);
    R.q25=quantile3(R.display,0.25);
    R.q75=quantile3(R.display,0.75);
end

function q=empirical_quantile(x,p)
% Linear interpolation of sorted samples; no Statistics Toolbox required.
    x=sort(x(isfinite(x)));
    assert(~isempty(x),'No finite values for quantile.');
    h=1+(numel(x)-1)*p;
    a=floor(h); b=ceil(h);
    q=x(a)+(h-a)*(x(b)-x(a));
end

function Y=quantile3(X,p)
    X=sort(X,3);
    n=size(X,3); h=1+(n-1)*p; a=floor(h); b=ceil(h);
    Y=X(:,:,a)+(h-a)*(X(:,:,b)-X(:,:,a));
end

function d=trajectory_distance(X,Y,scale,t)
% Equal weight per cell state; trapezoidal average across matching times.
    e=((X-Y)./scale).^2;
    d=sqrt(max(0,trapz(t,mean(e,2))/(t(end)-t(1))));
end

function out=optimize_cf_patient(A,R,cfg)
    [tb,Xb]=simulate_model(A.model,A.lambda,A.delta,A.t,cfg);
    B=interp1(tb,Xb,R.matchTimes,'pchip');
    donorDistances=zeros(R.n,1);
    for j=1:R.n
        donorDistances(j)=trajectory_distance(B,R.match(:,:,j),R.scale,R.matchTimes);
    end
    [d0,donor]=min(donorDistances);
    target=R.match(:,:,donor); % freeze donor before changing any lambdas
    endpoint0=B(end,1);
    auc0=trapz(R.matchTimes,B(:,1));
    endpointLimit=(1-cfg.minCancerEndpointReduction)*endpoint0;
    aucLimit=(1+cfg.maxCancerAUCIncrease)*auc0;
    idx=A.selected;
    assert(numel(idx)==cfg.topN,'Incorrect selected-parameter count.');
    scale=max(abs(A.lambda(idx)),cfg.lambdaScaleFloor);
    n=numel(idx); bound=cfg.deltaBound*ones(n,1);
    starts=zeros(n,cfg.nStarts);
    for j=2:cfg.nStarts
        % Three distinct deterministic starts: zero and opposite interior vectors.
        % Additional starts (if configured) explore different directions.
        if j<=3
            starts(:,j)=(-1)^j*0.5*bound.*(-1).^((1:n)'-1);
        else
            starts(:,j)=0.75*bound.*sin((1:n)'*(j-1)*sqrt(2));
        end
    end
    opts=optimoptions('fmincon','Algorithm','sqp','Display','off', ...
        'MaxIterations',cfg.maxIterations, ...
        'MaxFunctionEvaluations',cfg.maxFunctionEvaluations, ...
        'ConstraintTolerance',cfg.constraintTolerance);
    cachedU=[]; cachedE=[];
    trace=struct('Start',{},'Stage',{},'ExitFlag',{},'Violation',{},'Message',{});
    bestU=zeros(n,1); bestE=evaluate(bestU); bestFlag=0;
    % Stage A: minimize normalized violations, rather than disguise partial
    % improvement as successful arrival at a pCR-like region.
    for j=1:cfg.nStarts
        try
            [u,~,flag,info]=fmincon(@violation_objective,starts(:,j), ...
                [],[],[],[],-bound,bound,[],opts);
            E=evaluate(u);
            add_trace(j,"Find feasible candidate",flag,E,info.message);
            consider(u,E,flag);
            if E.valid && all(E.c<=cfg.constraintTolerance)
                % Stage B: minimum normalized parameter change subject to
                % all criteria. Retain stage A if this refinement fails.
                [u2,~,flag2,info2]=fmincon(@(v)sum(v.^2),u, ...
                    [],[],[],[],-bound,bound,@constraints,opts);
                E2=evaluate(u2);
                add_trace(j,"Minimize change",flag2,E2,info2.message);
                consider(u2,E2,flag2);
            end
        catch ME
            E=struct('c',ones(4,1)*1e3,'valid',false);
            add_trace(j,"Search error",-999,E,ME.message);
        end
    end
    E=evaluate(bestU);
    assert(E.valid,'No valid candidate simulation returned.');
    % Calculate cellwise diagnostics ONLY AFTER candidate selection.
    % They cannot influence feasibility, search objective or candidate choice.
    [baselineLevel,baselineShape]=cell_level_shape_errors( ...
        B,target,R.scale,R.shapeScale,R.matchTimes);
    finalMatch=interp1(E.t,E.X,R.matchTimes,'pchip');
    [E.level,E.shape]=cell_level_shape_errors( ...
        finalMatch,target,R.scale,R.shapeScale,R.matchTimes);
    feasible=all(E.c<=cfg.constraintTolerance);
    thetaCF=A.lambda; thetaCF(idx)=thetaCF(idx)+scale.*bestU(:)';
    out=struct();
    out.Patient=A.pid; out.Treatment=A.arm; out.Response=A.response;
    out.ConsensusCluster=A.cluster;
    out.TargetPCRPatient=R.patientIDs(donor);
    out.TargetDonorIndex=donor;
    out.TargetRadius=R.radius;
    out.BaselineInTargetRegion=d0<=R.radius;
    out.DistanceOriginal=d0; out.DistanceCF=E.distance;
    out.DistanceReduction=d0-E.distance;
    out.DistanceReductionPercent=100*(d0-E.distance)/max(d0,cfg.metricDenominatorFloor);
    out.CancerEndpointOriginal=endpoint0; out.CancerEndpointCF=E.endpoint;
    out.CancerEndpointLimit=endpointLimit;
    out.CancerEndpointReductionPercent=100*(endpoint0-E.endpoint)/ ...
        max(abs(endpoint0),cfg.metricDenominatorFloor);
    out.CancerAUCOriginal=auc0; out.CancerAUCCF=E.auc;
    out.CancerAUCLimit=aucLimit;
    out.LambdaOriginal=A.lambda; out.LambdaCF=thetaCF;
    out.DeltaLambda=thetaCF-A.lambda; out.FixedPhaseContrast=A.delta;
    out.ImpliedEarlyOriginal=A.lambda-0.5*A.delta;
    out.ImpliedLateOriginal=A.lambda+0.5*A.delta;
    out.ImpliedEarlyCF=thetaCF-0.5*A.delta;
    out.ImpliedLateCF=thetaCF+0.5*A.delta;
    out.Parameterization=cfg.parameterization;
    out.FitMAT=string(A.fitMAT);
    out.SensitivityWorkbook=string(A.sensitivityWorkbook);
    out.SelectedIndices=idx; out.SelectedParameters=string(cfg.names(idx));
    out.ParameterScale=scale; out.NormalizedPerturbation=bestU(:)';
    out.PerturbationBurden=norm(bestU);
    out.ConstraintValues=E.c(:)';
    out.ConstraintNames=["Donor neighborhood","No distance worsening", ...
        "Cancer endpoint reduction","No cancer AUC increase"];
    out.OptimizerMode=cfg.optimizerMode;
    out.NumAcceptanceConstraints=4;
    out.CellMetricsAreDiagnosticOnly=true;
    out.MaxConstraintViolation=max([0;E.c(:)]);
    out.LevelErrorOriginal=baselineLevel;
    out.ShapeErrorOriginal=baselineShape;
    out.LevelError=E.level;
    out.ShapeError=E.shape;
    out.LevelLimits=R.levelLimits;
    out.ShapeLimits=R.shapeLimits;
    % Diagnostic flags do not enter feasibility, candidate selection, or cost.
    out.PassLevel=((E.level-R.levelLimits)./R.levelLimits)<=cfg.constraintTolerance;
    out.PassShape=((E.shape-R.shapeLimits)./R.shapeLimits)<=cfg.constraintTolerance;
    levelWorsening=(E.level-baselineLevel)./max(baselineLevel,cfg.metricDenominatorFloor);
    shapeWorsening=(E.shape-baselineShape)./max(baselineShape,cfg.metricDenominatorFloor);
    out.PassCellNonWorsening=max(levelWorsening,shapeWorsening)<=cfg.constraintTolerance;
    out.DiagnosticAllCellsPass=all(out.PassLevel & out.PassShape & out.PassCellNonWorsening);
    failed=find(~(out.PassLevel & out.PassShape & out.PassCellNonWorsening));
    if isempty(failed)
        out.FailingCells="None";
    else
        out.FailingCells=strjoin(string(cfg.states(failed)),', ');
    end
    out.MeetsCriteria=feasible; out.SearchConverged=bestFlag>0;
    out.ExitFlag=bestFlag; out.SearchTrace=trace;
    if feasible && bestFlag>0
        out.Status="Meets exploratory model criteria";
    elseif feasible
        out.Status="Feasible candidate; solver not converged";
    else
        out.Status="No feasible solution found";
    end
    out.Detail="Fixed donor "+out.TargetPCRPatient+ ...
        "; finite local search; no clinical conversion established.";
    out.Time=E.t; out.StatesOriginal=Xb; out.StatesCF=E.X;
    out.MatchTimes=R.matchTimes; out.TargetTrajectory=target;
    out.BaselineMaxError=A.baselineError;

    function E=evaluate(u)
        u=u(:);
        if ~isempty(cachedU) && isequal(u,cachedU)
            E=cachedE; return;
        end
        E=struct('valid',false,'distance',Inf,'endpoint',NaN,'auc',NaN, ...
            'c',ones(4,1)*1e3,'t',[],'X',[]);
        try
            thetaTrial=A.lambda;
            thetaTrial(idx)=thetaTrial(idx)+scale.*u';
            trialCfg=cfg; trialCfg.stopInvalidTrial=true;
            [t,X]=simulate_model(A.model,thetaTrial,A.delta,A.t,trialCfg);
            if valid_trajectory(X,cfg) && all(abs(u)<=bound+1e-8)
                C=interp1(t,X,R.matchTimes,'pchip');
                E.distance=trajectory_distance(C,target,R.scale,R.matchTimes);
                E.endpoint=C(end,1); E.auc=trapz(R.matchTimes,C(:,1));
                E.c=[(E.distance-R.radius)/max(R.radius,cfg.metricDenominatorFloor); ...
                    (E.distance-d0)/max(d0,cfg.metricDenominatorFloor); ...
                    (E.endpoint-endpointLimit)/max(abs(endpoint0),cfg.metricDenominatorFloor); ...
                    (E.auc-aucLimit)/max(abs(auc0),cfg.metricDenominatorFloor)];
                assert(numel(E.c)==4,'Four-rule optimizer expects exactly four constraints.');
                E.valid=all(isfinite(E.c)); E.t=t; E.X=X;
            end
        catch
            % Invalid simulations cannot satisfy the constraints.
        end
        cachedU=u; cachedE=E;
    end
    function J=violation_objective(u)
        E=evaluate(u);
        % Original aggregate feasibility objective: no per-cell terms.
        J=sum(max(E.c,0).^2);
        if ~E.valid, J=1e6; end
    end
    function [c,ceq]=constraints(u)
        E=evaluate(u); c=E.c; ceq=[];
    end
    function consider(u,E,flag)
        if ~E.valid, return; end
        feasibleE=all(E.c<=cfg.constraintTolerance);
        feasibleBest=bestE.valid && all(bestE.c<=cfg.constraintTolerance);
        choose=false;
        if feasibleE && ~feasibleBest
            choose=true;
        elseif feasibleE && feasibleBest
            choose=sum(u.^2)<sum(bestU.^2)-1e-12 || ...
                (abs(sum(u.^2)-sum(bestU.^2))<=1e-12 && flag>bestFlag);
        elseif ~feasibleBest
            choose=sum(max(E.c,0).^2)<sum(max(bestE.c,0).^2);
        end
        if choose, bestU=u(:); bestE=E; bestFlag=flag; end
    end
    function add_trace(start,stage,flag,E,msg)
        trace(end+1)=struct('Start',start,'Stage',stage,'ExitFlag',flag, ...
            'Violation',max([0;E.c(:)]),'Message',string(msg));
    end
end

function write_analysis_notes(folder,cfg)
    f=fopen(fullfile(folder,'Interpretation_and_Settings.txt'),'w');
    assert(f>=0,'Cannot write analysis notes.');
    cleanup=onCleanup(@()fclose(f)); %#ok<NASGU>
    fprintf(f,'TNBC retrospective model counterfactuals -- exploratory\n');
    fprintf(f,'Optimizer restored to the pre-cell-forcing four-rule feasibility-first method.\n');
    fprintf(f,'It is not the earliest 12-endpoint distance-plus-alpha objective.\n');
    fprintf(f,'Stage A minimizes squared positive normalized violations of 4 rules; stage B minimizes sum(u.^2) subject to those 4 rules.\n');
    fprintf(f,'No per-cell level, slope, or non-worsening constraints or penalties enter optimization.\n');
    fprintf(f,'Target donor fixed separately within each scenario target arm.\n');
    fprintf(f,'No baseline covariate, demographic or consensus-cluster matching performed.\n');
    fprintf(f,'Matching window: %.2f to %.2f normalized time; %d points.\n', ...
        cfg.matchTimes(1),cfg.matchTimes(end),numel(cfg.matchTimes));
    fprintf(f,'Distance: integrated RMS standardized by pCR pointwise SD (floor %.4g).\n', ...
        cfg.referenceScaleFloor);
    fprintf(f,'Common radius: %.0fth percentile of pooled within-arm pCR leave-one-out nearest distances.\n', ...
        100*cfg.referenceRadiusQuantile);
    fprintf(f,'Radius is an exploratory reference rule, NOT clinical pCR or a validated classifier.\n');
    fprintf(f,'Cancer-state T2 required reduction: %.1f%%; T1--T2 AUC may rise %.1f%%.\n', ...
        100*cfg.minCancerEndpointReduction,100*cfg.maxCancerAUCIncrease);
    fprintf(f,'Normalized constraint tolerance: %.8g.\n',cfg.constraintTolerance);
    fprintf(f,'States assumed percentages: cancer fraction is NOT absolute tumor burden.\n');
    fprintf(f,'Phase contrasts and initial conditions fixed. %d selected integrated lambdas vary; both implied phases shift equally.\n',cfg.topN);
    fprintf(f,'Only FOUR aggregate/cancer constraints are enforced. Per-cell level, slope and non-worsening flags are DIAGNOSTICS ONLY.\n');
    fprintf(f,'No feasible solution found means finite local search failed; not proven impossible.\n');
    fprintf(f,'Best-effort candidates are saved but explicitly marked as not meeting criteria.\n');
    fprintf(f,'Solver convergence alone does not establish target attainment or clinical benefit.\n');
    fprintf(f,'PCR IQR ribbons describe modeled between-patient variation, not confidence intervals.\n');
    fprintf(f,'If fits used T2, analyses are retrospective; do not claim early prediction.\n');
    fprintf(f,'Diagnostic cell tolerance quantile %.2f, multiplier %.2f; not acceptance rules.\n',cfg.cellToleranceQuantile,cfg.cellToleranceMultiplier);
    fprintf(f,'RD inclusion requires a completed %d-sample GRank run at domain factor %.4g and matching fitted parameters.\n',cfg.requiredLHSSamples,cfg.requiredDomainFactor);
    fprintf(f,'Normalized intervention bound %.3g with scale floor %.3g; may extend beyond the sensitivity sampling domain.\n',cfg.deltaBound,cfg.lambdaScaleFloor);
    fprintf(f,'Native AMIGO metrics required: %d.\n',cfg.requireNativeRankMetrics);
    fprintf(f,'Success proportions use attempted eligible RD cases; see Cohort_Eligibility_Audit.xlsx for exclusions.\n');
    fprintf(f,'Parameter uncertainty, causal interventions and prospective validation are not assessed.\n');
    fprintf(f,'Check saved phase settings, normalization and model validity before scientific use.\n');
end
function plot_cf_v2(O,reference,cfg,outdir,optimizationReport)
    figdir=fullfile(outdir,'Figures');
    if ~isfolder(figdir), mkdir(figdir); end
    blue=[0.16 0.39 0.72]; orange=[0.85 0.32 0.12];
    green=[0.12 0.52 0.29]; pale=[0.86 0.91 0.87];
    arms=string({O.Treatment})'; ids=string({O.Patient})';
    armNames=["C","CI"];
    labels=ids+" ("+arms+")";
    distance0=[O.DistanceOriginal]'./[O.TargetRadius]';
    distanceCF=[O.DistanceCF]'./[O.TargetRadius]';
    endpoint0=[O.CancerEndpointOriginal]';
    endpointCF=[O.CancerEndpointCF]';
    endpointLimit=[O.CancerEndpointLimit]';
    ok=[O.MeetsCriteria]';
    order=[find(arms=="C");find(arms=="CI")];

    % A. Show the target boundary and label each individual, including n=2.
    f=figure('Color','w','Position',[80 80 1200 max(480,22*numel(O)+170)]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on;
    for j=1:numel(order)
        k=order(j);
        plot([distance0(k) distanceCF(k)],[j j],'-','Color',[0.65 0.65 0.65], ...
            'HandleVisibility','off');
    end
    h0=scatter(distance0(order),1:numel(order),42,blue,'filled');
    h1=scatter(distanceCF(order),1:numel(order),48,orange,'filled');
    hb=xline(1,'--','Color',green,'LineWidth',1.4);
    yticks(1:numel(order)); yticklabels(cellstr(labels(order)));
    ylim([0.5 numel(order)+0.5]); set(gca,'YDir','reverse');
    xlim([0 max([1.2;distance0;distanceCF])*1.08]);
    xlabel('Distance / exploratory target radius (<=1 meets distance rule)');
    title('A. Full trajectory: T1 to T2'); grid on;
    legend([h0 h1 hb],{'Original RD','Candidate','Target boundary'},'Location','southoutside');
    nexttile; hold on;
    for j=1:numel(order)
        k=order(j);
        plot([endpoint0(k) endpointCF(k)],[j j],'-','Color',[0.65 0.65 0.65], ...
            'HandleVisibility','off');
    end
    h0=scatter(endpoint0(order),1:numel(order),42,blue,'filled');
    h1=scatter(endpointCF(order),1:numel(order),48,orange,'filled');
    hl=scatter(endpointLimit(order),1:numel(order),70,green,'|','LineWidth',2);
    yticks(1:numel(order)); yticklabels(cellstr(labels(order)));
    ylim([0.5 numel(order)+0.5]); set(gca,'YDir','reverse');
    xlim([0 max([endpoint0;endpointCF;endpointLimit;1])*1.08]);
    xlabel('Cancer-cell state at T2 (model percentage units)');
    title('B. Cancer endpoint: candidate must be below green marker'); grid on;
    legend([h0 h1 hl],{'Original RD','Candidate','Required maximum'},'Location','southoutside');
    sgtitle(sprintf('Exploratory model criteria: %d/%d returned candidates meet ALL rules', ...
        sum(ok),numel(O)));
    export_cf_v2(f,figdir,'01_Patient_Target_and_Cancer_Endpoint',cfg);

    % B. Status counts over ALL attempts, including failures.
    counts=zeros(2,3);
    for a=1:2
        counts(a,1)=sum(arms==armNames(a) & ok);
        counts(a,2)=sum(arms==armNames(a) & ~ok);
        counts(a,3)=sum(optimizationReport.Treatment==armNames(a) & ...
            optimizationReport.Status=="Failed");
    end
    f=figure('Color','w','Position',[80 80 950 520]);
    bar(counts,'grouped'); xticks(1:2); xticklabels({'Chemotherapy','Chemoimmunotherapy'});
    ylabel('Number of RD patients');
    ylim([0 max(1,max(counts(:)))*1.25]);
    yticks(0:max(1,ceil(max(counts(:))/8)):max(1,ceil(max(counts(:))*1.25)));
    legend({'Meets model criteria','No feasible solution found','Analysis failed'}, ...
        'Location','southoutside');
    title('Search outcomes -- model criteria are not clinical pCR'); grid on;
    export_cf_v2(f,figdir,'02_Search_Outcomes_All_Attempts',cfg);

    for i=1:numel(O)
        A=O(i); R=reference.(char(A.TargetTreatment));
        donor=A.TargetDonorIndex;
        stem=char(A.Treatment+"_"+A.Patient);
        stem=regexprep(stem,'[^a-zA-Z0-9_-]','_');
        candidateLabel='Candidate (criteria met)';
        if ~A.MeetsCriteria, candidateLabel='Best effort (criteria NOT met)'; end
        armLabel='Chemotherapy';
        if A.Treatment=="CI", armLabel='Chemoimmunotherapy'; end
        stateLabels={'Cancer cells','Regulatory T cells','Effector T cells', ...
            'Macrophages','Endothelial cells','Fibroblasts'};
        context=sprintf('%s | %s | fixed pCR donor %s | pCR reference n=%d', ...
            char(A.Patient),armLabel,char(A.TargetPCRPatient),R.n);
        context=[context ' | ' char(A.Scenario) ' target arm ' char(A.TargetTreatment)];

        % C. Actual named donor + descriptive pCR population range.
        f=figure('Color','w','Position',[50 50 1500 900]);
        tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
        for k=1:6
            nexttile; hold on;
            t=R.displayTimes;
            hband=fill([t;flipud(t)],[R.q25(:,k);flipud(R.q75(:,k))],pale, ...
                'EdgeColor','none');
            hd=plot(t,R.display(:,k,donor),'-','Color',green,'LineWidth',2.1);
            h0=plot(A.Time,A.StatesOriginal(:,k),'-','Color',blue,'LineWidth',1.8);
            h1=plot(A.Time,A.StatesCF(:,k),'--','Color',orange,'LineWidth',1.8);
            xline(cfg.matchTimes(1),':','Color',[0.4 0.4 0.4],'HandleVisibility','off');
            xlim([0 2]); xticks([0 1 2]); xticklabels({'T0','T1','T2'});
            ylabel('Model cell state (%)'); title(stateLabels{k}); grid on; box off;
            if k==1
                legend([hband hd h0 h1],{'pCR middle 50% (descriptive)', ...
                    ['Fixed donor ' char(A.TargetPCRPatient)],'Original RD',candidateLabel}, ...
                    'Location','best','FontSize',9);
            end
        end
        sgtitle({context;string(A.Status)+ ...
            " | optimization compares T1--T2; ribbon is NOT the target"}, ...
            'Interpreter','none','FontSize',13);
        export_cf_v2(f,figdir,['03_Trajectories_With_Named_PCR_' stem],cfg);

        % Supplement: six independent level and slope DIAGNOSTIC ratios.
        % One is a diagnostic reference cut-off, not an enforced acceptance rule.
        f=figure('Color','w','Position',[75 75 1200 490]);
        tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
        v={A.LevelError./A.LevelLimits,A.ShapeError./A.ShapeLimits};
        names={'Diagnostic level error / reference cutoff','Diagnostic slope error / reference cutoff'};
        for mm=1:2
            nexttile;hold on;
            b=bar(1:6,v{mm},.94,'FaceColor','flat');
            passDiagnostic=v{mm}<=1+cfg.constraintTolerance;
            cb=repmat(orange,6,1);cb(passDiagnostic,:)=repmat(green,sum(passDiagnostic),1);
            b.CData=cb;
            xlim([.52 6.48]);xticks(1:6);xticklabels(cfg.states);
            yline(1,'k--','Diagnostic cutoff','LabelHorizontalAlignment','left');
            ylabel('Diagnostic error ratio (NOT enforced)');title(names{mm});
            grid on;box off;
        end
        sgtitle({context;['Diagnostic mismatches (not acceptance failures): ' char(A.FailingCells)]}, ...
            'Interpreter','none');
        export_cf_v2(f,figdir,['03B_Six_Cell_Level_Shape_Audit_' stem],cfg);

        % D. Observed-model pCR feature distributions at T1 and T2.
        % No lines connecting unrelated cell categories.
        f=figure('Color','w','Position',[50 50 1500 850]);
        tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
        base=interp1(A.Time,A.StatesOriginal,cfg.featureTimes,'pchip');
        cand=interp1(A.Time,A.StatesCF,cfg.featureTimes,'pchip');
        donorFeatures=interp1(R.displayTimes,R.display(:,:,donor),cfg.featureTimes,'pchip');
        for k=1:6
            nexttile; hold on;
            for h=1:numel(cfg.featureTimes)
                vals=zeros(R.n,1);
                for j=1:R.n
                    vals(j)=interp1(R.displayTimes,R.display(:,k,j),cfg.featureTimes(h),'pchip');
                end
                jitter=linspace(-0.12,0.12,R.n)';
                hp=scatter(h+jitter,vals,18,[0.67 0.73 0.68],'filled');
                h0=scatter(h-0.19,base(h,k),65,blue,'filled');
                h1=scatter(h+0.19,cand(h,k),70,orange,'filled');
                hd=scatter(h,donorFeatures(h,k),75,green,'d','filled');
            end
            xlim([0.5 numel(cfg.featureTimes)+0.5]);
            xticks(1:numel(cfg.featureTimes)); xticklabels({'T1','T2'});
            ylabel('Model cell state (%)'); title(stateLabels{k}); grid on; box off;
            if k==1
                legend([hp hd h0 h1],{'pCR patients (modeled)','Fixed pCR donor', ...
                    'Original RD',candidateLabel},'Location','best','FontSize',9);
            end
        end
        sgtitle({context;'Endpoint displays complement the FULL T1--T2 trajectory objective'}, ...
            'Interpreter','none','FontSize',13);
        export_cf_v2(f,figdir,['04_T1_T2_PCR_Distributions_' stem],cfg);

        % E. Simple numeric criteria, with pCR donor and explicit maxima.
        f=figure('Color','w','Position',[60 60 1450 520]);
        tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
        donorAUC=trapz(R.matchTimes,R.match(:,1,donor));
        metricValues={ ...
            [A.DistanceOriginal A.DistanceCF 0], ...
            [A.CancerEndpointOriginal A.CancerEndpointCF R.match(end,1,donor)], ...
            [A.CancerAUCOriginal A.CancerAUCCF donorAUC]};
        limits=[min(A.TargetRadius,A.DistanceOriginal), ...
            A.CancerEndpointLimit,A.CancerAUCLimit];
        metricTitles={'Trajectory distance to fixed donor', ...
            'Cancer-cell endpoint at T2','Cancer-cell area: T1 to T2'};
        units={'Standardized RMS distance','Model cell state (%)', ...
            'Model state (%) x normalized time'};
        for k=1:3
            nexttile;
            b=bar(metricValues{k},0.6,'FaceColor','flat');
            b.CData=[blue;orange;green]; hold on;
            hlim=yline(limits(k),'k--','LineWidth',1.4);
            xticks(1:3); xticklabels({'Original RD','Candidate','Fixed donor'}); xtickangle(20);
            ymax=max([metricValues{k} limits(k) 0.01]); ylim([0 ymax*1.25]);
            for h=1:3
                text(h,metricValues{k}(h)+ymax*0.025,sprintf('%.3g',metricValues{k}(h)), ...
                    'HorizontalAlignment','center','FontSize',10);
            end
            ylabel(units{k}); title(metricTitles{k}); grid on; box off;
            legend(hlim,'Required maximum','Location','southoutside');
        end
        sgtitle({context;char(A.Status)},'Interpreter','none','FontSize',13);
        export_cf_v2(f,figdir,['05_Explicit_Criteria_' stem],cfg);

        % F. Selected lambda changes only; unselected values are in Excel.
        f=figure('Color','w','Position',[80 80 1050 500]); hold on;
        ix=A.SelectedIndices;
        for j=1:numel(ix)
            k=ix(j);
            plot([A.LambdaOriginal(k) A.LambdaCF(k)],[j j],'-', ...
                'Color',[0.55 0.55 0.55],'LineWidth',2);
            text(max(A.LambdaOriginal(k),A.LambdaCF(k)),j+0.12, ...
                sprintf('  change %+.3g; scaled %+.1f%%', ...
                A.DeltaLambda(k),100*A.NormalizedPerturbation(j)), ...
                'FontSize',10,'VerticalAlignment','top');
        end
        h0=scatter(A.LambdaOriginal(ix),1:numel(ix),70,blue,'filled');
        h1=scatter(A.LambdaCF(ix),1:numel(ix),75,orange,'filled');
        yticks(1:numel(ix)); yticklabels(stateLabels(ix));
        ylim([0.5 numel(ix)+0.6]);
        xlabel('Integrated lambda (model parameter units)');
        title({context;'Only sensitivity-selected parameters shown; scaled % uses configured floor'}, ...
            'Interpreter','none','FontSize',12);
        legend([h0 h1],{'Original RD',candidateLabel},'Location','southoutside');
        grid on; box off;
        export_cf_v2(f,figdir,['06_Selected_Lambda_Changes_' stem],cfg);
    end
    fprintf('\nInterpretable PNG/PDF figures saved: %s\n',figdir);
end

function export_cf_v2(f,folder,stem,cfg)
    drawnow;
    if exist('exportgraphics','file')==2
        exportgraphics(f,fullfile(folder,[stem '.png']),'Resolution',cfg.figureDPI);
        exportgraphics(f,fullfile(folder,[stem '.pdf']),'ContentType','vector');
    else
        set(f,'PaperPositionMode','auto');
        print(f,fullfile(folder,[stem '.png']),'-dpng',sprintf('-r%d',cfg.figureDPI));
        print(f,fullfile(folder,[stem '.pdf']),'-dpdf','-painters');
    end
    close(f);
end

function [T,P]=compare_scenarios(O,attempts)
% All attempts remain in denominators. Successful means feasible + converged.
    T=table(); P=table();
    for arm=["C","CI"]
        for scenario=["Within","Cross"]
            n=sum(attempts.Treatment==arm & attempts.Scenario==scenario);
            if isempty(O), A=O;
            else, A=O([O.Treatment]==arm & [O.Scenario]==scenario); end
            feasible=0; success=0; medBurden=NaN; medCancer=NaN;
            medDistance=NaN;
            if ~isempty(A)
                feasible=sum([A.MeetsCriteria]);
                good=[A.MeetsCriteria] & [A.SearchConverged];
                success=sum(good);
                if any(good)
                    medBurden=median([A(good).PerturbationBurden]);
                    medCancer=median([A(good).CancerEndpointReductionPercent]);
                    medDistance=median([A(good).DistanceCF]./[A(good).TargetRadius]);
                end
            end
            pct=100*success/max(n,1); if n==0, pct=NaN; end
            row=table(arm,scenario,n,numel(A),n-numel(A),feasible,success,pct, ...
                medBurden,medCancer,medDistance,'VariableNames', ...
                {'Treatment','Scenario','Attempts','Returned','Failed','Feasible', ...
                'SuccessfulConverged','SuccessPercentAllAttempts', ...
                'MedianBurdenSuccessful','MedianCancerReductionSuccessful', ...
                'MedianDistanceRatioSuccessful'});
            T=[T;row];
        end
    end
    keys=unique(attempts(:,{'Patient','Treatment'}),'rows','stable');
    for i=1:height(keys)
        arm=keys.Treatment(i); pid=keys.Patient(i);
        W=[]; X=[];
        if ~isempty(O)
            W=find([O.Patient]==pid & [O.Treatment]==arm & [O.Scenario]=="Within",1);
            X=find([O.Patient]==pid & [O.Treatment]==arm & [O.Scenario]=="Cross",1);
        end
        w=false; x=false; wb=NaN; xb=NaN; delta=NaN;
        category="Missing scenario result"; preference="Not compared";
        if ~isempty(W), w=O(W).MeetsCriteria && O(W).SearchConverged; wb=O(W).PerturbationBurden; end
        if ~isempty(X), x=O(X).MeetsCriteria && O(X).SearchConverged; xb=O(X).PerturbationBurden; end
        if ~isempty(W) && ~isempty(X)
            if w && x
                category="Both successful"; delta=xb-wb;
                if abs(delta)<=1e-6, preference="Tie";
                elseif delta<0, preference="Cross: lower burden";
                else, preference="Within: lower burden"; end
            elseif w, category="Within only"; preference="Within only successful";
            elseif x, category="Cross only"; preference="Cross only successful";
            else, category="Neither successful"; end
        end
        row=table(pid,arm,~isempty(W),~isempty(X),w,x,wb,xb,delta,category,preference, ...
            'VariableNames',{'Patient','Treatment','WithinReturned','CrossReturned', ...
            'WithinSuccessful','CrossSuccessful','WithinBurden','CrossBurden', ...
            'CrossMinusWithinBurdenBothSuccessful','Category','Preference'});
        P=[P;row];
    end
end

function plot_separate_panels(O,cfg,folder,scenario)
    folder=fullfile(folder,'Figures'); if ~isfolder(folder), mkdir(folder); end
    labels=string({O.Patient})'+" ("+string({O.Treatment})'+")";
    blue=[.16 .39 .72]; orange=[.85 .32 .12]; green=[.12 .52 .29];
    n=numel(O);
    for panel=1:2
        f=figure('Color','w','Position',[80 60 950 max(500,23*n+180)]);
        hold on;
        if panel==1
            a=[O.DistanceOriginal]'./[O.TargetRadius]';
            b=[O.DistanceCF]'./[O.TargetRadius]';
            limit=ones(n,1); stem='01A_Trajectory_Target';
            caption='Full six-cell trajectory, T1 to T2';
            axisLabel='Distance / common pCR radius (<=1 passes neighborhood rule)';
        else
            a=[O.CancerEndpointOriginal]'; b=[O.CancerEndpointCF]';
            limit=[O.CancerEndpointLimit]'; stem='01B_Cancer_Endpoint';
            caption='Cancer endpoint: candidate must be <= required maximum';
            axisLabel='Cancer-cell state at T2 (model percentage units)';
        end
        for j=1:n
            plot([a(j) b(j)],[j j],'-','Color',[.7 .7 .7],'HandleVisibility','off');
        end
        h0=scatter(a,1:n,38,blue,'filled');
        h1=scatter(b,1:n,44,orange,'filled');
        if panel==1, hl=xline(1,'--','Color',green,'LineWidth',1.5);
        else, hl=scatter(limit,1:n,75,green,'|','LineWidth',2); end
        yticks(1:n); yticklabels(cellstr(labels)); set(gca,'YDir','reverse');
        ylim([.5 n+.5]);
        if panel==1
            cap=min(cfg.maxPlotDistanceRatio,max(1.5, ...
                empirical_quantile([a;b],cfg.plotDistancePercentile)));
            % View-only censoring: no case excluded from tables/statistics.
            cla;hold on;
            for jj=1:n
                plot([min(a(jj),cap) min(b(jj),cap)],[jj jj],'-', ...
                    'Color',[.7 .7 .7],'HandleVisibility','off');
            end
            h0=scatter(min(a,cap),1:n,38,blue,'filled');
            h1=scatter(min(b,cap),1:n,44,orange,'filled');
            hl=xline(1,'--','Color',green,'LineWidth',1.5);
            for jj=find(a>cap | b>cap)'
                text(cap*.98,jj,'>','HorizontalAlignment','right');
            end
            xlim([0 cap*1.04]);
            axisLabel=sprintf('%s (display capped at %.2f)',axisLabel,cap);
        else
            xlim([0 max([a;b;limit;1])*1.08]);
        end
        grid on;
        xlabel(axisLabel); title({char(scenario+" target: "+caption), ...
            sprintf('%d/%d feasible; convergence recorded separately',sum([O.MeetsCriteria]),n)});
        legend([h0 h1 hl],{'Original RD','Candidate','Required boundary'},'Location','southoutside');
        export_cf_v2(f,folder,stem,cfg);
    end
end

function plot_scenario_comparisons(O,T,P,cfg,outdir)
% Full-data ECDFs and paired outcomes. Treatment/scenario palette is fixed.
    folder=fullfile(outdir,'Scenario_Comparisons'); ensure_output_folder(folder);
    labels={'C within','C cross','CI within','CI cross'};
    pal=scenario_palette();
    group=zeros(numel(O),1);
    for i=1:numel(O)
        group(i)=1+2*(O(i).Treatment=="CI")+(O(i).Scenario=="Cross");
    end
    f=figure('Color','w','Position',[70 70 1000 540]);
    b=bar(1:4,T.SuccessPercentAllAttempts,0.94,'FaceColor','flat');
    b.CData=pal; xlim([.52 4.48]); ylim([0 106]);
    xticks(1:4);xticklabels(labels);ylabel('Successful / all attempted (%)');
    title({'Four-rule counterfactual feasibility','Combined trajectory + cancer rules; per-cell shape is NOT enforced'});
    for k=1:4
        if isfinite(T.SuccessPercentAllAttempts(k))
            text(k,T.SuccessPercentAllAttempts(k)+2.5, ...
                sprintf('%d/%d',T.SuccessfulConverged(k),T.Attempts(k)), ...
                'HorizontalAlignment','center');
        end
    end
    grid on;box off; export_cf_v2(f,folder,'07_Arm_Scenario_Success_Rates',cfg);
    % Export both the combined 3-panel figure and each panel separately.
    % Deep-green dotted references: distance/radius = 1 and CC reduction = 10%.
    captions={'Distance / common pCR radius (all returned)', ...
        'Cancer-cell endpoint reduction (%) (all returned)', ...
        'Normalized perturbation burden (successful only)'};
    metricSuffixes={'Distance_to_PCR_Radius', ...
        'Cancer_Endpoint_Reduction', 'Perturbation_Burden'};
    scenarioSuffixes={'C_Within','C_Cross','CI_Within','CI_Cross'};
    thresholdGreen=[0 89 46]/255;  % #00592E
    thresholdWidth=2.8;

    % Process all four scenarios together, followed by each scenario alone.
    % Use common x-axis limits in the single-scenario plots for comparability.
    combinedLimits=nan(3,2);
    for scenarioIndex=1:5
        if scenarioIndex==1
            scenarioGroups=1:4;
            figureTitle='Population counterfactual distributions: four target scenarios';
            stem='08_Scenario_Distributions';
        else
            scenarioGroups=scenarioIndex-1;
            figureTitle=['Population counterfactual distributions: ' labels{scenarioGroups}];
            stem=['08_Scenario_Distributions_' scenarioSuffixes{scenarioGroups}];
        end

        f=figure('Color','w','Position',[60 60 1550 480]);
        tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
        for m=1:3
            ax=nexttile;
            plot_cf_distribution_axis(ax,O,group,scenarioGroups,m,pal, ...
                labels,captions,thresholdGreen,thresholdWidth);
            if scenarioIndex==1
                combinedLimits(m,:)=xlim(ax);
            else
                xlim(ax,combinedLimits(m,:));
            end
        end
        sgtitle(figureTitle);
        export_cf_v2(f,folder,stem,cfg);

        % A fresh full-size axes is drawn for each stand-alone panel.
        % This avoids stretched/cropped axes from copying tiledlayout objects.
        for m=1:3
            single=figure('Color','w','Position',[80 80 1050 760]);
            ax=axes('Parent',single,'Position',[.12 .13 .83 .82]);
            plot_cf_distribution_axis(ax,O,group,scenarioGroups,m,pal, ...
                labels,captions,thresholdGreen,thresholdWidth);
            if scenarioIndex>1
                xlim(ax,combinedLimits(m,:));
            end
            standaloneStem=[stem '_' metricSuffixes{m}];
            export_cf_v2(single,folder,standaloneStem,cfg);
        end
    end
    cats=["Both successful","Within only","Cross only","Neither successful", ...
        "Missing scenario result"];
    counts=zeros(2,numel(cats)); arms=["C","CI"];
    for a=1:2
        for k=1:numel(cats)
            counts(a,k)=sum(P.Treatment==arms(a) & P.Category==cats(k));
        end
    end
    f=figure('Color','w','Position',[80 80 1100 540]);
    bar(counts,0.94,'stacked');xlim([.52 2.48]);
    xticks(1:2);xticklabels({'Chemotherapy RD','Chemoimmunotherapy RD'});
    ylabel('Number of RD patients');legend(cellstr(cats),'Location','southoutside');
    title('Within-patient scenario success');grid on;box off;
    export_cf_v2(f,folder,'09_Paired_Scenario_Outcomes',cfg);
    f=figure('Color','w','Position',[80 80 1050 490]);tiledlayout(1,2);
    for a=1:2
        nexttile;hold on;
        ix=find(P.Treatment==arms(a) & P.Category=="Both successful");
        for j=1:numel(ix)
            k=ix(j); plot([1 2],[P.WithinBurden(k) P.CrossBurden(k)], ...
                '-o','Color',pal(1+2*(a-1),:),'MarkerSize',4);
        end
        xticks(1:2);xticklabels({'Within','Cross'});xlim([.75 2.25]);
        ylabel('Normalized perturbation burden');
        title(sprintf('%s, both successful (n=%d)',char(arms(a)),numel(ix)));
        grid on;box off;
        if isempty(ix),text(1.5,.5,'No qualifying pairs','HorizontalAlignment','center');end
    end
    sgtitle('Paired burden: only patients successful in both target scenarios');
    export_cf_v2(f,folder,'10_Paired_Parameter_Burden',cfg);
end

function plot_cf_distribution_axis(ax,O,group,scenarioGroups,m,pal, ...
    labels,captions,thresholdGreen,thresholdWidth)
% Draws the identical ECDF in combined and standalone formats.
    hold(ax,'on');
    nDrawn=0;
    for g=scenarioGroups
        A=O(group==g);
        if m==3 && ~isempty(A)
            A=A([A.MeetsCriteria] & [A.SearchConverged]);
        end
        if isempty(A),continue;end
        if m==1
            vals=[A.DistanceCF]./[A.TargetRadius];
        elseif m==2
            vals=[A.CancerEndpointReductionPercent];
        else
            vals=[A.PerturbationBurden];
        end
        vals=sort(vals(isfinite(vals)));
        if isempty(vals),continue;end
        stairs(ax,[vals(1) vals],[0 (1:numel(vals))/numel(vals)], ...
            'LineWidth',2.8,'Color',pal(g,:), ...
            'DisplayName',sprintf('%s (n=%d)',labels{g},numel(vals)));
        nDrawn=nDrawn+1;
    end
    if m==1
        xline(ax,1,':','Color',thresholdGreen, ...
            'LineWidth',thresholdWidth,'HandleVisibility','off');
    elseif m==2
        xline(ax,10,':','Color',thresholdGreen, ...
            'LineWidth',thresholdWidth,'HandleVisibility','off');
    end
    xlabel(ax,captions{m},'FontWeight','bold');
    ylabel(ax,'Cumulative fraction','FontWeight','bold');
    ylim(ax,[0 1]);
    set(ax,'FontWeight','bold','FontSize',14,'LineWidth',1.4);
    grid(ax,'on');box(ax,'off');
    if nDrawn>0
        legend(ax,'show','Location','best','FontSize',11);
    else
        text(ax,.5,.5,'No data','Units','normalized', ...
            'HorizontalAlignment','center');
    end
end

function pal=scenario_palette()
    pal=[0 .447 .741;.850 .325 .098;.929 .694 .125;.494 .184 .556];
end

function [level,shape]=cell_level_shape_errors(X,Y,levelScale,shapeScale,t)
% BOTH errors are RMS per cell, equal weight per normalized time point.
% Slope comparison uses aligned finite difference rates on T1--T2.
    t=t(:);
    assert(size(X,2)==6 && isequal(size(X),size(Y)), ...
        'Expected matching six-cell trajectories.');
    assert(isequal(size(levelScale),size(X)), ...
        'Expected time-by-cell reference level scales.');
    dX=diff(X,1,1)./diff(t);
    dY=diff(Y,1,1)./diff(t);
    assert(isequal(size(shapeScale),size(dX)), ...
        'Expected midpoint-by-cell reference shape scales.');
    z=((X-Y)./levelScale).^2;
    level=sqrt(max(0,trapz(t,z,1)/(t(end)-t(1))));
    ts=(t(1:end-1)+t(2:end))/2;
    zs=((dX-dY)./shapeScale).^2;
    shape=sqrt(max(0,trapz(ts,zs,1)/(ts(end)-ts(1))));
end

function plot_population_analyses(O,attempts,cfg,outdir)
% New manuscript population figures. Never remove real observations.
    folder=fullfile(outdir,'Manuscript_Population_Figures');
    ensure_output_folder(folder);
    pal=scenario_palette(); labels={'C within','C cross','CI within','CI cross'};
    group=zeros(numel(O),1);
    for j=1:numel(O)
        group(j)=1+2*(O(j).Treatment=="CI")+(O(j).Scenario=="Cross");
    end
    success=[O.MeetsCriteria] & [O.SearchConverged];
    % A. Neighborhood attainment alone vs FOUR aggregate/cancer criteria.
    denom=zeros(4,1); rate=zeros(4,3);counts=zeros(4,3);
    for g=1:4
        arm="C";if g>=3,arm="CI";end
        scenario="Within";if mod(g,2)==0,scenario="Cross";end
        denom(g)=sum(attempts.Treatment==arm & attempts.Scenario==scenario);
        A=O(group==g);
        if isempty(A),continue;end
        counts(g,1)=sum([A.DistanceCF]./[A.TargetRadius] <= 1+cfg.constraintTolerance);
        counts(g,2)=sum([A.MeetsCriteria]);
        counts(g,3)=sum([A.MeetsCriteria] & [A.SearchConverged]);
        if denom(g)>0,rate(g,:)=100*counts(g,:)/denom(g);end
    end
    fig=figure('Color','w','Position',[50 50 1200 590]);
    tiledlayout(1,2,'TileSpacing','compact');
    nexttile;
    b=bar(1:4,rate,0.92,'grouped');
    neutral=[.68 .75 .80;.35 .60 .68;.10 .44 .45];
    for h=1:3,b(h).FaceColor=neutral(h,:);end
    xticks(1:4);xticklabels(labels);xlim([.52 4.48]);ylim([0 105]);
    ylabel('RD patients / all attempted (%)');
    legend({'Neighborhood only','All four aggregate/cancer rules','All criteria + convergence'}, ...
        'Location','southoutside');title('Model feasibility by requirement');grid on;box off;
    nexttile;hold on;
    for g=1:4
        bar(g,rate(g,3),.92,'FaceColor',pal(g,:));
        text(g,rate(g,3)+2,sprintf('%d/%d',counts(g,3),denom(g)), ...
            'HorizontalAlignment','center');
    end
    xlim([.52 4.48]);ylim([0 105]);xticks(1:4);xticklabels(labels);
    ylabel('Fully successful / all attempts (%)');title('Four-rule feasibility plus solver convergence');
    grid on;box off;
    export_cf_v2(fig,folder,'11_Neighborhood_And_FourRule_Success',cfg);
    writetable(table(string(labels(:)),denom,counts(:,1),counts(:,2),counts(:,3), ...
        'VariableNames',{'Scenario','Attempted','NeighborhoodReached','Feasible','FullySuccessful'}), ...
        fullfile(folder,'11_Success_Counts.xlsx'));
    % B. Parameter frequency, magnitude, signed shift. Denominator successful.
    freq=nan(4,6);meanAbs=nan(4,6);meanSigned=nan(4,6);
    changes=table();
    for g=1:4
        A=O((group==g) & success(:)); n=numel(A);
        if n==0,continue;end
        signed=zeros(n,6);
        for i=1:n
            for q=1:numel(A(i).SelectedIndices)
                k=A(i).SelectedIndices(q);
                signed(i,k)=A(i).NormalizedPerturbation(q);
            end
        end
        freq(g,:)=100*mean(abs(signed)>1e-4,1);
        meanAbs(g,:)=mean(abs(signed),1);
        meanSigned(g,:)=mean(signed,1);
        for k=1:6
            changes=[changes;table(string(labels{g}),string(cfg.names{k}), ...
                freq(g,k),meanAbs(g,k),meanSigned(g,k),n, ...
                'VariableNames',{'Scenario','Lambda','FrequencyPercent','MeanAbsoluteChange', ...
                'MeanSignedChange','SuccessfulPatients'})]; %#ok<AGROW>
        end
    end
    if ~isempty(changes), writetable(changes,fullfile(folder,'12_Lambda_Change_Summary.xlsx')); end
    fig=figure('Color','w','Position',[70 70 1300 740]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

    axFreq=nexttile;
    imagesc(axFreq,freq,[0 100]);
    title(axFreq,'Frequency of nonzero changes (%)');

    axMagnitude=nexttile;
    imagesc(axMagnitude,meanAbs);
    title(axMagnitude,'Mean absolute normalized change');

    lambdaTicks={'\lambda_{cc}','\lambda_{treg}','\lambda_{teff}', ...
        '\lambda_{m}','\lambda_{ec}','\lambda_{f}'};
    for ax=[axFreq axMagnitude]
        set(ax,'XTick',1:6,'XTickLabel',lambdaTicks, ...
            'YTick',1:4,'YTickLabel',labels, ...
            'TickLabelInterpreter','tex','FontWeight','bold', ...
            'FontSize',15,'LineWidth',1.5,'Box','on', ...
            'XColor','k','YColor','k');
        xtickangle(ax,40);
        xlabel(ax,'Lambda parameter','FontWeight','bold');
        ylabel(ax,'Treatment and target scenario','FontWeight','bold');
        colormap(ax,parula);
        colorbar(ax);
    end
    sgtitle('Sensitivity-guided lambda vulnerabilities (successful candidates only)');
    export_cf_v2(fig,folder,'12_Lambda_Frequency_And_Magnitude',cfg);
    % C. Consensus-cluster association, report UNAVAILABLE if labels absent.
    cluster=string({O.ConsensusCluster})';
    usable=~ismissing(cluster) & cluster~="Unassigned" & cluster~="";
    if any(usable)
        clusters=unique(cluster(usable),'stable');
        TC=table();
        for g=1:4
            arm="C";if g>=3,arm="CI";end
            scenario="Within";if mod(g,2)==0,scenario="Cross";end
            for j=1:numel(clusters)
                c=clusters(j);
                at=O(group==g & cluster==c);
                N=numel(at); K=sum([at.MeetsCriteria] & [at.SearchConverged]);
                if N==0,continue;end
                TC=[TC;table(string(labels{g}),c,N,K,100*K/N, ...
                    'VariableNames',{'Scenario','ConsensusCluster','Returned','Successful', ...
                    'SuccessPercentOfReturned'})]; %#ok<AGROW>
            end
        end
        writetable(TC,fullfile(folder,'13_Cluster_Results.xlsx'));
        vals=nan(numel(clusters),4);countsCell=zeros(numel(clusters),4);
        for r=1:height(TC)
            j=find(clusters==TC.ConsensusCluster(r),1);
            g=find(string(labels)==TC.Scenario(r),1);
            vals(j,g)=TC.SuccessPercentOfReturned(r);
            countsCell(j,g)=TC.Returned(r);
        end
        fig=figure('Color','w','Position',[70 70 1100 max(440,45*numel(clusters)+200)]);
        imagesc(vals,[0 100]);colormap(parula);cb=colorbar;cb.Label.String='Successful / returned (%)';
        xticks(1:4);xticklabels(labels);yticks(1:numel(clusters));
        yticklabels(cellstr(clusters));xlabel('Target scenario');ylabel('Consensus cluster');
        title('Exploratory cluster-specific feasibility (n shown)');
        for j=1:numel(clusters)
            for g=1:4
                if countsCell(j,g)>0
                    text(g,j,sprintf('%d',countsCell(j,g)), ...
                        'Color','k','HorizontalAlignment','center','FontWeight','bold');
                end
            end
        end
        export_cf_v2(fig,folder,'13_Cluster_Associated_Success',cfg);
    else
        fid=fopen(fullfile(folder,'13_Cluster_Analysis_Not_Available.txt'),'w');
        fprintf(fid,['Master_Data lacked a recognized consensus-cluster column. ' ...
            'Add Consensus_Cluster or set clusterCandidates explicitly. ' ...
            'No cluster labels were inferred.\n']);fclose(fid);
    end
    % D. Paired comparison of cross minus within success, burden & reduction.
    TP=table();
    ids=unique(string({O.Patient}),'stable');
    for j=1:numel(ids)
        i=find(string({O.Patient})==ids(j) & string({O.Scenario})=="Within",1);
        k=find(string({O.Patient})==ids(j) & string({O.Scenario})=="Cross",1);
        if isempty(i)||isempty(k),continue;end
        w=O(i);c=O(k);
        ws=w.MeetsCriteria && w.SearchConverged;
        cs=c.MeetsCriteria && c.SearchConverged;
        both=ws && cs;
        bd=NaN;cancerDelta=NaN;dd=NaN;effDiff=NaN;
        if both
            bd=c.PerturbationBurden-w.PerturbationBurden;
            cancerDelta=c.CancerEndpointReductionPercent-w.CancerEndpointReductionPercent;
            dd=c.DistanceCF/c.TargetRadius-w.DistanceCF/w.TargetRadius;
            % Cancer endpoint reduction per scaled perturbation norm.
            % Interpret cautiously when perturbation burden approaches zero.
            effCross=c.CancerEndpointReductionPercent / ...
                max(c.PerturbationBurden,cfg.metricDenominatorFloor);
            effWithin=w.CancerEndpointReductionPercent / ...
                max(w.PerturbationBurden,cfg.metricDenominatorFloor);
            effDiff=effCross-effWithin;
        end
        TP=[TP;table(w.Patient,w.Treatment,w.ConsensusCluster,ws,cs,both,bd,cancerDelta,dd,effDiff, ...
            'VariableNames',{'Patient','Arm','ConsensusCluster','WithinSuccess', ...
            'CrossSuccess','BothSuccessful','CrossMinusWithinBurden', ...
            'CrossMinusWithinCancerReduction','CrossMinusWithinDistanceRatio', ...
            'CrossMinusWithinCancerReductionPerBurden'})]; %#ok<AGROW>
    end
    if ~isempty(TP), writetable(TP,fullfile(folder,'14_Paired_Comparison.xlsx')); end
    if isempty(TP), TP=table(strings(0,1),false(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
        'VariableNames',{'Arm','BothSuccessful','CrossMinusWithinBurden','CrossMinusWithinCancerReduction','CrossMinusWithinDistanceRatio','CrossMinusWithinCancerReductionPerBurden'}); end
    fig=figure('Color','w','Position',[80 80 1350 510]);
    tiledlayout(1,3,'TileSpacing','compact');
    fields={'CrossMinusWithinBurden','CrossMinusWithinCancerReduction', ...
        'CrossMinusWithinDistanceRatio'};
    captions={'Perturbation burden (lower favors cross)', ...
        'Cancer endpoint reduction, pp (higher favors cross)', ...
        'Distance / radius (lower favors cross)'};
    for f=1:3
        nexttile;hold on;
        for a=1:2
            arm="C";if a==2,arm="CI";end
            vals=TP.(fields{f})(TP.Arm==arm & TP.BothSuccessful);
            if isempty(vals),continue;end
            x=a+.13*linspace(-1,1,numel(vals))';
            scatter(x,vals,35,pal(1+2*(a-1),:),'filled','MarkerFaceAlpha',.7);
            plot([a-.24 a+.24],[median(vals) median(vals)],'k-','LineWidth',2);
        end
        yline(0,'k:');xlim([.58 2.42]);xticks([1 2]);xticklabels({'C','CI'});
        ylabel(captions{f});title(sprintf('Paired outcome %d',f));grid on;box off;
    end
    sgtitle('Cross minus within: paired RD patients successful in both scenarios');
    export_cf_v2(fig,folder,'14_Paired_Outcome_Differences',cfg);
    % Joint efficiency comparison; NOT an estimate of switching treatment.
    fig=figure('Color','w','Position',[80 80 900 500]);hold on;
    for a=1:2
        arm="C";if a==2,arm="CI";end
        vals=TP.CrossMinusWithinCancerReductionPerBurden( ...
            TP.Arm==arm & TP.BothSuccessful);
        vals=vals(isfinite(vals));
        if isempty(vals),continue;end
        xx=a+.13*linspace(-1,1,numel(vals))';
        scatter(xx,vals,40,pal(1+2*(a-1),:),'filled');
        plot([a-.24 a+.24],[median(vals) median(vals)],'k-','LineWidth',2);
    end
    yline(0,'k:');xlim([.58 2.42]);xticks([1 2]);
    xticklabels({'Chemotherapy','Chemoimmunotherapy'});
    ylabel('Cross minus within: endpoint reduction / perturbation burden');
    title({'Paired perturbation-adjusted cancer-cell reduction', ...
        'Successful in BOTH scenarios; descriptive only'});
    grid on;box off;
    export_cf_v2(fig,folder,'14B_Paired_Burden_Adjusted_Benefit',cfg);
    % E. View-only clipping to control long-tailed patient distance scatter.
    for scenario=["Within","Cross"]
        A=O(string({O.Scenario})==scenario);
        if isempty(A),continue;end
        original=[A.DistanceOriginal]'./[A.TargetRadius]';
        candidate=[A.DistanceCF]'./[A.TargetRadius]';
        cap=min(cfg.maxPlotDistanceRatio,max(1.5,empirical_quantile( ...
            [original;candidate],cfg.plotDistancePercentile)));
        obsOriginal=min(original,cap);obsCandidate=min(candidate,cap);
        fig=figure('Color','w','Position',[80 60 1000 max(530,20*numel(A)+170)]);
        hold on;
        for j=1:numel(A)
            plot([obsOriginal(j) obsCandidate(j)],[j j],'-', ...
                'Color',[.75 .75 .75],'HandleVisibility','off');
        end
        hb=xline(1,'--','Color',[.1 .55 .3],'LineWidth',1.6);
        h0=scatter(obsOriginal,1:numel(A),35,pal(1,:),'filled');
        h1=scatter(obsCandidate,1:numel(A),40,pal(2,:),'filled');
        ix=find(original>cap | candidate>cap);
        for j=ix(:)'
            text(cap*.98,j,'>','HorizontalAlignment','right','FontWeight','bold');
        end
        yticks(1:numel(A));yticklabels(cellstr(string({A.Patient})'+ ...
            " ("+string({A.Treatment})'+")"));
        set(gca,'YDir','reverse');ylim([.5 numel(A)+.5]);xlim([0 cap*1.04]);
        grid on;box off;
        xlabel(sprintf('Distance / common pCR radius (display clipped at %.2f)',cap));
        title({char(scenario+" target: patient-level RD-to-pCR distance"), ...
            sprintf('%d patients exceed display cap; all kept in calculations',numel(ix))});
        legend([h0 h1 hb],{'Original RD','Candidate','Neighborhood boundary'}, ...
            'Location','southoutside');
        export_cf_v2(fig,folder,['15_Clean_Distance_' char(scenario)],cfg);
    end
end

function ensure_output_folder(folder)
    if ~isfolder(folder)
        [ok,msg]=mkdir(folder);
        assert(ok,'Cannot create output folder %s: %s',folder,msg);
    end
end

function atomic_save(file,payload)
% Write a temporary file on the same drive before replacing a checkpoint.
% An existing complete checkpoint is retained if temporary-file writing fails.
    folder=fileparts(file); ensure_output_folder(folder);
    temporary=[tempname(folder) '.mat'];
    cleanupTemporary=onCleanup(@()delete_if_present(temporary)); 
    save(temporary,'-struct','payload','-v7.3');
    [ok,msg]=movefile(temporary,file,'f');
    assert(ok,'Cannot finalize save %s: %s',file,msg);
end

function delete_if_present(file)
    if isfile(file), delete(file); end
end

function [value,isterminal,direction]=trial_state_boundary(~,y,cfg)
% No clipping or renormalization: invalid trials are terminated and rejected.
    value=[y(:)-(cfg.stateLowerBound-cfg.stateTolerance); ...
           (cfg.stateUpperBound+cfg.stateTolerance)-y(:)];
    isterminal=ones(size(value));
    direction=-ones(size(value));
end




