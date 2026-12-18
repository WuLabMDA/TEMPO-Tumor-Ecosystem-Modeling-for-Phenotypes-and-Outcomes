% FIX 2026-11-13: Cast returned CHAR result folder to STRING for table() batch status.
% This resolves 'Invalid parameter name: V:\...' after a saved fit is resumed.
% UPDATED: perturb T2 once with a patient-specific deterministic seed, fit
% against T0 / T1 / perturbed-T2 PCHIP targets, assess against the ACTUAL T2,
% and export clean FIM correlation plus observed-versus-modeled endpoint plots.
% Original patient model files stay unchanged.
% BATCH: every exact Patient_N***_3T.m is processed and saved inside its
% matching existing folder under Patients_Model_Analysis.
%% ========================================================================
% CHEMOTHERAPY + IMMUNOTHERAPY: SIX INTEGRATED AMIGO2 LAMBDAS
% ========================================================================
% Uses ORIGINAL Patient_N***_3T.m scripts without editing their source.
% Original ODE rate: (1-h)*lambda_i + h*lambda_late_i.
% Internally reparameterized to theta_i + (h-0.5)*delta_i.
% Six theta_i are estimated; six delta_i are held fixed.
% This runner processes ONLY the CI arm (atezolizumab ON); keeps patient models unchanged.
% LEGACY_PATIENT contrasts involve patient T2: RETROSPECTIVE use only.
%% ========================================================================
clc; clear; close all;
rng(101,'twister');

%% 1. CONFIGURATION (EDIT HERE ONLY)
% LOCAL-FIRST execution: all AMIGO2 compilation, fits, diagnostics and
% figures are written on C:; V: is only an optional backup destination.
AMIGO_HOME = 'C:\AMIGO_LOCAL\AMIGO2_R2019c';
ROOT = fullfile(AMIGO_HOME,'IMC_BC_Analysis');
REMOTE_ROOT = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
               'AMIGO2_R2019c\IMC_BC_Analysis'];
MIRROR_TO_V = true;      % Best effort after each patient; never abort local fits
IMPORT_PRIOR_V_FITS = true; % Reuse older V: fits on C: if available
% Run mode: true preserves already valid fits and regenerates missing figures.
% Set false only if you explicitly want to refit every patient.

% Choose "N001" for a single-patient test; "ALL" processes every CI patient.
PATIENT_IDS = "ALL";
RESUME_SAVED_FITS = true;
PLOT_MODE = 'ALL';
PLOT_DPI = 180;
EXPORT_VECTOR_PDF = false; % Lower peak renderer memory than 300
MIN_FILE_BYTES = 200; % Reject obviously incomplete PNG files
% For additional crash isolation, launch one patient per MATLAB process externally.
ARM = "CI";
MODEL_CODE = fullfile(ROOT,'Chemotherapy_Immunotherapy','Identifiable_Analysis');
PARENT = fullfile(MODEL_CODE,'Patients_Model_Analysis');
REMOTE_MODEL_CODE = fullfile(REMOTE_ROOT,'Chemotherapy_Immunotherapy','Identifiable_Analysis');
REMOTE_PARENT = fullfile(REMOTE_MODEL_CODE,'Patients_Model_Analysis');
% Set MATLAB itself to a local working directory, and load the LOCAL AMIGO2.
assert(isfolder(AMIGO_HOME),'Missing local AMIGO2 folder: %s',AMIGO_HOME);
cd(AMIGO_HOME);
localStartup = fullfile(AMIGO_HOME,'AMIGO_Startup.m');
if isfile(localStartup)
    run(localStartup);
end
% Remove cached V: AMIGO2 paths and take preference for local installation.
oldPaths = strsplit(path,pathsep);
for p = 1:numel(oldPaths)
    pp = oldPaths{p};
    if startsWith(string(pp),"V:\",'IgnoreCase',true) && ...
            contains(lower(string(pp)),"amigo2")
        try, rmpath(pp); catch, end
    end
end
addpath(AMIGO_HOME,'-begin');
activeAmigo = which('AMIGO_Prep');
if isempty(activeAmigo) || ~startsWith(string(activeAmigo),string(AMIGO_HOME),'IgnoreCase',true)
    error(['Local AMIGO2 is not active. Run the LOCAL AMIGO_Startup.m ' ...
           'under %s, then rerun. Active AMIGO_Prep: %s'],AMIGO_HOME,activeAmigo);
end
fprintf('Local AMIGO2: %s\n',activeAmigo);
fprintf('Local patient working folder: %s\n',PARENT);
fprintf('Optional remote backup folder: %s\n',REMOTE_PARENT);

% LEGACY_PATIENT uses each CI patient's existing T2-guided early/late fit.
% FIXED_VECTOR uses pre-specified contrasts shared across this arm.
DELTA_SOURCE = 'LEGACY_PATIENT';
FIXED_DELTA = [NaN NaN NaN NaN NaN NaN];

% Perturbed-T2-guided retrospective fitting (same principle as legacy runner).
% This is a single reproducible perturbation, NOT prospective validation.
T2_GUIDED_MODE = 'PERTURBED_T2_GUIDED';  % or 'MEASURED_T2'
T2_PERTURB_FRACTION = 0.10;
T2_PERTURB_ABS_FLOOR = 0.10;
T2_PERTURB_SEED_OFFSET = 7000;
USE_INTERPOLATED_PSEUDO = false; % Recommended: fit measured T1 and T2 guide; no pseudo-observation inflation
PSEUDO_EARLY_TOTAL = 0.50;
PSEUDO_LATE_TOTAL = 0.50;
REAL_T1_WEIGHT = 10;
REAL_T2_WEIGHT = 10;
RELATIVE_SIGMA = 0.05;
ABS_SIGMA_FLOOR = 0.25;
N_TIME = 21;  % Must include 0, 1 and 2

% Independent-observation practical-identifiability diagnostics.
% Uses actual T1/T2; T0 is fixed initial condition (not independent fit data).
ID_FD_REL_STEP = 0.01;
ID_SV_REL_TOL = 1e-3;  % Heuristic effective-rank cutoff
ID_WARN_CONDITION = 1e4;
ID_WARN_REL_CI = 0.50;
ID_BOUND_FRACTION = 0.02;

PHASE_VALUES = [1.20,8,1.10,8];
EARLY_LB = [-10 -10 -20 -20 -10 -25];
EARLY_UB = [ 10  10  20  20  10  25];
LATE_LB = -10*ones(1,6);
LATE_UB =  10*ones(1,6);

assert(exist('AMIGO_Prep','file')==2 && exist('AMIGO_PE','file')==2, ...
    'AMIGO2 must be initialized and on the MATLAB path.');
assert(isfolder(MODEL_CODE),'Missing CHEMOIMMUNOTHERAPY model-code directory: %s',MODEL_CODE);
assert(isfolder(PARENT),'Missing CHEMOIMMUNOTHERAPY patient-results directory: %s',PARENT);

% Discover chemoimmunotherapy patient definitions from the model-code root AND
% patient subfolders. Exact names only: Patient_N<digits>_3T.m.
% A definition in MODEL_CODE takes priority. Otherwise prefer one located
% in the matching patient's results folder. Ambiguous duplicates fail clearly.
[availableIDs,availableDefinitions] = discover_ci_patient_models(MODEL_CODE,PARENT);
assert(~isempty(availableIDs), ...
    'No files matching Patient_N***_3T.m were found under %s.',MODEL_CODE);

if isscalar(string(PATIENT_IDS)) && strcmpi(string(PATIENT_IDS),"ALL")
    ids=availableIDs;
    definitions=availableDefinitions;
else
    ids=unique(strtrim(string(PATIENT_IDS(:))), 'stable');
    [found,where]=ismember(ids,availableIDs);
    assert(all(found),'Patient model(s) not found: %s',strjoin(cellstr(ids(~found)),', '));
    definitions=availableDefinitions(where);
end

% Natural numerical ordering, e.g., N001 before N003.
patientNumbers=str2double(regexprep(cellstr(ids),'^N',''));
[~,order]=sort(patientNumbers);
ids=ids(order);
definitions=definitions(order);

fprintf('\nDiscovered %d chemoimmunotherapy patient model(s).\n',numel(ids));
for kk=1:numel(ids)
    fprintf('  %-8s %s\n',char(ids(kk)),char(definitions(kk)));
end

% Save status within the requested Patients_Model_Analysis folder.
summaryPath=fullfile(PARENT,'Integrated_Lambda6_CI_Batch_Status.xlsx');
allStatus=table();
for ii=1:numel(ids)
    pid=ids(ii);
    definition=definitions(ii);
    fprintf('\n======== CHEMOIMMUNOTHERAPY INTEGRATED AMIGO2: %s (%d/%d) ========\n', ...
        char(pid),ii,numel(ids));
    destination="";
    started=tic;
    try
        config=struct();
        config.root=ROOT; config.arm=ARM; config.pid=pid;
        config.modelCode=MODEL_CODE; config.parent=PARENT;
        config.remoteParent=REMOTE_PARENT;
        config.amigoHome=AMIGO_HOME;
        config.mirrorToV=MIRROR_TO_V;
        config.importPrior=IMPORT_PRIOR_V_FITS;
        config.definitionPath=char(definition);
        config.DELTA_SOURCE=DELTA_SOURCE; config.FIXED_DELTA=FIXED_DELTA;
        config.USE_INTERPOLATED_PSEUDO=USE_INTERPOLATED_PSEUDO;
        config.T2_GUIDED_MODE=T2_GUIDED_MODE;
        config.T2_PERTURB_FRACTION=T2_PERTURB_FRACTION;
        config.T2_PERTURB_ABS_FLOOR=T2_PERTURB_ABS_FLOOR;
        config.T2_PERTURB_SEED_OFFSET=T2_PERTURB_SEED_OFFSET;
        config.PSEUDO_EARLY_TOTAL=PSEUDO_EARLY_TOTAL;
        config.PSEUDO_LATE_TOTAL=PSEUDO_LATE_TOTAL;
        config.REAL_T1_WEIGHT=REAL_T1_WEIGHT;
        config.REAL_T2_WEIGHT=REAL_T2_WEIGHT;
        config.RELATIVE_SIGMA=RELATIVE_SIGMA;
        config.ABS_SIGMA_FLOOR=ABS_SIGMA_FLOOR;
        config.N_TIME=N_TIME;
        config.ID_FD_REL_STEP=ID_FD_REL_STEP;
        config.ID_SV_REL_TOL=ID_SV_REL_TOL;
        config.ID_WARN_CONDITION=ID_WARN_CONDITION;
        config.ID_WARN_REL_CI=ID_WARN_REL_CI;
        config.ID_BOUND_FRACTION=ID_BOUND_FRACTION;
        config.PHASE_VALUES=PHASE_VALUES;
        config.EARLY_LB=EARLY_LB; config.EARLY_UB=EARLY_UB;
        config.LATE_LB=LATE_LB; config.LATE_UB=LATE_UB;
        config.RESUME_SAVED_FITS=RESUME_SAVED_FITS;
        config.PLOT_MODE=PLOT_MODE;
        config.PLOT_DPI=PLOT_DPI;
        config.EXPORT_VECTOR_PDF=EXPORT_VECTOR_PDF;
        config.MIN_FILE_BYTES=MIN_FILE_BYTES;
        % Save a crash breadcrumb BEFORE potentially calling AMIGO or rendering.
        checkpoint_phase(PARENT,pid,"Start patient","");
        cd(AMIGO_HOME); % Never run models from a mapped drive
        [destination,status] = process_patient_with_resume(config);
        detail="";
        checkpoint_phase(PARENT,pid,"Finished",status);
        fprintf('%s: %s\n',char(status),char(destination));
    catch ME
        status="Failed"; detail=string(getReport(ME,'basic','hyperlinks','off'));
        warning('Integrated fit CI / %s: %s',char(pid),ME.message);
    end
    elapsedSeconds=toc(started);
    % IMPORTANT: process_patient_with_resume may return a CHAR path.
    % MATLAB table() can mistake that path for a name-value argument.
    % Explicitly convert EVERY textual field to scalar STRING data.
    nextRow=table(string(pid),string(ARM),string(definition), ...
        string(destination),string(status),string(detail),double(elapsedSeconds), ...
        'VariableNames',{'Patient','Arm','ModelFile','ResultsFolder', ...
                         'Status','Detail','ElapsedSeconds'});
    allStatus=[allStatus;nextRow]; %#ok<AGROW>
    % Checkpoint after EACH patient, including failed fits.
    % The batch log lives on C: even if V: disappears.
    % Status failure must not abandon a successfully saved patient fit.
    try
        writetable(allStatus,summaryPath);
        save(fullfile(PARENT,'Integrated_Lambda6_CI_Batch_Status.mat'),'allStatus');
    catch statusME
        warning('Local CI status update failed (fit remains safe): %s',statusME.message);
    end
    if MIRROR_TO_V && isfile(summaryPath)
        try
            sync_single_file(summaryPath,fullfile(REMOTE_PARENT, ...
                'Integrated_Lambda6_CI_Batch_Status.xlsx'));
        catch ME
            warning('V: status mirroring deferred: %s',ME.message);
        end
    end
    fprintf('Finished %d of %d; success=%d; failed=%d.\n', ...
        ii,numel(ids),sum(ismember(allStatus.Status,["New fit","Resumed saved fit","Success"])),sum(allStatus.Status=="Failed"));
    % Avoid accumulating graphics handles between many patient runs.
    close all;
    cd(AMIGO_HOME);
end

disp(allStatus(:,{'Patient','Status','ResultsFolder'}));
fprintf('Batch status: %s\n',summaryPath);

% Generate a concise descriptive summary across completed patient fits.
try
    plot_highlevel_cohort(allStatus,PARENT,PLOT_DPI,EXPORT_VECTOR_PDF,MIN_FILE_BYTES);
    if MIRROR_TO_V
        try
            sync_directory_tree(fullfile(PARENT,'Integrated_Lambda6_CI_HighLevel_Cohort'), ...
                fullfile(REMOTE_PARENT,'Integrated_Lambda6_CI_HighLevel_Cohort'));
        catch ME
            warning('V: cohort mirroring deferred: %s',ME.message);
        end
    end
catch ME
    warning('High-level cohort plotting skipped: %s',ME.message);
end


%% ========================================================================
% ALL HELPER FUNCTIONS LIVE IN THIS RUNNER ONLY
%% ========================================================================
function [ids,definitions]=discover_ci_patient_models(modelCode,parent)
    % Recursive scan handles both model-code root and patient subfolders.
    raw=[dir(fullfile(modelCode,'Patient_N*_3T.m')); ...
         dir(fullfile(modelCode,'**','Patient_N*_3T.m'))];
    ids=strings(0,1);
    definitions=strings(0,1);
    if isempty(raw),return;end
    candidateID=strings(0,1);
    candidatePath=strings(0,1);
    candidatePriority=zeros(0,1);
    for k=1:numel(raw)
        filename=raw(k).name;
        token=regexp(filename,'^Patient_(N[0-9]+)_3T\.m$','tokens','once');
        if isempty(token),continue;end
        fullpath=string(fullfile(raw(k).folder,filename));
        if any(candidatePath==fullpath),continue;end
        pid=string(token{1});
        score=2;
        if strcmpi(raw(k).folder,modelCode)
            score=0;
        elseif startsWith(string(raw(k).folder),string(parent),'IgnoreCase',true)
            [~,folderName]=fileparts(raw(k).folder);
            if strcmpi(folderName,char(pid)) || ...
                    startsWith(string(folderName),pid+"_",'IgnoreCase',true)
                score=1;
            end
        end
        candidateID(end+1,1)=pid; %#ok<AGROW>
        candidatePath(end+1,1)=fullpath; %#ok<AGROW>
        candidatePriority(end+1,1)=score; %#ok<AGROW>
    end
    ids=unique(candidateID);
    definitions=strings(size(ids));
    for j=1:numel(ids)
        matches=find(candidateID==ids(j));
        best=min(candidatePriority(matches));
        bestMatches=matches(candidatePriority(matches)==best);
        assert(numel(bestMatches)==1, ...
            'Ambiguous duplicate patient definitions for %s: %s', ...
            char(ids(j)),strjoin(cellstr(candidatePath(bestMatches)),', '));
        definitions(j)=candidatePath(bestMatches);
    end
end

function outdir=fit_one_integrated_patient(c)
    pid=char(c.pid); arm=char(c.arm);
    % Use the original patient-specific model discovered in the batch scan.
    originalDefinition=char(c.definitionPath);
    assert(isfile(originalDefinition),'Missing patient model file: %s',originalDefinition);

    % Identify the existing patient folder under Patients_Model_Analysis.
    % Older projects use either single/double underscore and Psuedo typo.
    % Never put results into another patient's folder or create one silently.
    folder=resolve_patient_folder(c.parent,pid,true);
    assert(startsWith(string(folder),string(c.parent),'IgnoreCase',true), ...
        'Patient output folder is outside Patients_Model_Analysis.');
    outdir=fullfile(folder,'Integrated_Lambda6_ApproachB_RunnerOnly');
    if ~isfolder(outdir),mkdir(outdir);end
    figdir=fullfile(outdir,'Figures');
    if ~isfolder(figdir),mkdir(figdir);end

    % Execute original definition in a helper function workspace. Does not
    % modify any patient .m file and preserves its full interaction network.
    [inputs,X0,X1,X2]=load_original_patient_definition(originalDefinition);
    stateNames={'CC','Treg','Teff','M','EC','F'};
    thetaNames={'lambda_cc','lambda_treg','lambda_teff', ...
        'lambda_m','lambda_ec','lambda_f'};
    lateNames={'lambda_late_cc','lambda_late_treg','lambda_late_teff', ...
        'lambda_late_m','lambda_late_ec','lambda_late_f'};
    modelNames=strtrim(cellstr(inputs.model.par_names));
    % The CI model must include the checkpoint blockade parameters and
    % retain their original values. Never substitute a chemotherapy model.
    atezoK=find(strcmp(modelNames,'k_atezo'));
    atezoU=find(strcmp(modelNames,'u_atezo'));
    assert(isscalar(atezoK) && isscalar(atezoU), ...
        'Patient %s does not contain CI immunotherapy parameters.',pid);
    assert(abs(double(inputs.model.par(atezoU))-1)<1e-10, ...
        'Patient %s has u_atezo~=1; this is not treatment-on CI.',pid);
    fprintf('%s: CI model confirmed; u_atezo=%.0f, k_atezo=%.3f\n', ...
        pid,inputs.model.par(atezoU),inputs.model.par(atezoK));
    thetaIdx=zeros(1,6); deltaIdx=zeros(1,6);
    for k=1:6
        a=find(strcmp(modelNames,thetaNames{k}));
        b=find(strcmp(modelNames,lateNames{k}));
        assert(isscalar(a) && isscalar(b), ...
            'Missing or duplicate original lambda slots: %s.',thetaNames{k});
        thetaIdx(k)=a; deltaIdx(k)=b;
    end

    % *** KEY CHANGE: REWRITE IN MEMORY, NOT THE PATIENT FILE ***
    % Retain the original parameter names so AMIGO2 recognizes them.
    oldEqns=cellstr(inputs.model.eqns);
    assert(numel(oldEqns)==6,'Expected six direct ODE equations in %s.',pid);
    newEqns=oldEqns;
    for j=1:6
        expression=oldEqns{j};
        for k=1:6
            % Placeholders prevent replacement collisions inside names.
            pEarly=sprintf('INTEGRATED_EARLYTOKEN_%d_END',k);
            pLate=sprintf('INTEGRATED_LATETOKEN_%d_END',k);
            patternE=['(?<![A-Za-z0-9_])' thetaNames{k} '(?![A-Za-z0-9_])'];
            patternL=['(?<![A-Za-z0-9_])' lateNames{k} '(?![A-Za-z0-9_])'];
            expression=regexprep(expression,patternE,pEarly);
            expression=regexprep(expression,patternL,pLate);
        end
        for k=1:6
            pEarly=sprintf('INTEGRATED_EARLYTOKEN_%d_END',k);
            pLate=sprintf('INTEGRATED_LATETOKEN_%d_END',k);
            expression=strrep(expression,pEarly, ...
                sprintf('(%s-0.5*%s)',thetaNames{k},lateNames{k}));
            expression=strrep(expression,pLate, ...
                sprintf('(%s+0.5*%s)',thetaNames{k},lateNames{k}));
        end
        newEqns{j}=expression;
        % Ensure EVERY state retains its source ODE and neither old-rate
        % placeholders nor wrong substitutions remain.
        assert(~contains(expression,'INTEGRATED_'),'Internal token error.');
    end
    inputs.model.eqns=char(newEqns);
    assert(size(inputs.model.eqns,1)==6,'ODE reparameterization failed.');
    % Direct algebraic equivalence test for every cell population.
    % The old model expression and new integrated expression have identical
    % intrinsic-rate values when theta=(early+late)/2 and delta=late-early.
    for k=1:6
        hCheck=[0.001 0.25 0.5 0.9 0.999];
        eCheck=0.27*k; lCheck=-0.13*k;
        thetaCheck=(eCheck+lCheck)/2;deltaCheck=lCheck-eCheck;
        oldRate=(1-hCheck).*eCheck+hCheck.*lCheck;
        newRate=thetaCheck+(hCheck-0.5).*deltaCheck;
        assert(max(abs(oldRate-newRate))<1e-12, ...
            'Phase-contrast algebra check failed for cell %d.',k);
    end

    legacyEarly=nan(1,6);legacyLate=nan(1,6);
    switch upper(c.DELTA_SOURCE)
        case 'LEGACY_PATIENT'
            mat=fullfile(folder,[pid '_PhaseAware_PseudoTx_Lambda6_AllResults.mat']);
            if ~isfile(mat)
                % This legacy contrast is required by the estimation model.
                % Import once to C:; never access V: during optimization.
                remoteFolder=remote_patient_folder(c.remoteParent,pid);
                if ~isempty(remoteFolder)
                    remoteMat=fullfile(remoteFolder,[pid '_PhaseAware_PseudoTx_Lambda6_AllResults.mat']);
                    if isfile(remoteMat)
                        try
                            [ok,msg]=copyfile(remoteMat,mat);
                            assert(ok,'%s',msg);
                            fprintf('%s: legacy phase contrast cached on C:.\n',pid);
                        catch ME
                            warning('%s: unable to import legacy contrast: %s',pid,ME.message);
                        end
                    end
                end
            end
            assert(isfile(mat),['Missing local legacy fit for %s: %s. ' ...
                'Copy its *_PhaseAware_PseudoTx_Lambda6_AllResults.mat ' ...
                'from V: into the matching C: patient folder.'],pid,mat);
            S=load(mat,'Results');
            assert(isfield(S,'Results') && ...
                isfield(S.Results,'lambda_hat') && ...
                isfield(S.Results,'lambda_late_fixed'), ...
                'Legacy MAT lacks Results.lambda_hat / lambda_late_fixed.');
            legacyEarly=reshape(double(S.Results.lambda_hat),1,[]);
            legacyLate=reshape(double(S.Results.lambda_late_fixed),1,[]);
            assert(numel(legacyEarly)==6 && numel(legacyLate)==6 && ...
                all(isfinite([legacyEarly legacyLate])),'Invalid legacy rates.');
            delta=legacyLate-legacyEarly;
            fprintf(['Retrospective warning: fixed phase contrasts were derived ' ...
                'from the SAME patient''s old T2-informed fit.\n']);
        case 'FIXED_VECTOR'
            delta=reshape(double(c.FIXED_DELTA),1,[]);
        otherwise
            error('Unknown DELTA_SOURCE %s.',c.DELTA_SOURCE);
    end
    assert(numel(delta)==6 && all(isfinite(delta)), ...
        'Provide exactly six finite fixed phase contrasts.');
    assert(any(abs(delta)>1e-10), ...
        'All fixed contrasts are zero: the model would have no phase change.');

    inputs.model.par(deltaIdx)=delta;
    phaseNames={'phase_mid','phase_k','phase_mid_teff','phase_k_teff'};
    for k=1:4
        j=find(strcmp(modelNames,phaseNames{k}));
        assert(isscalar(j),'Missing phase parameter: %s.',phaseNames{k});
        inputs.model.par(j)=c.PHASE_VALUES(k);
    end

    %% T0--T2 observations; pseudo points are downweighted
    X0=double(X0(:)');X1=double(X1(:)');X2=double(X2(:)');
    assert(numel(X0)==6 && numel(X1)==6 && numel(X2)==6 && ...
        all(isfinite([X0 X1 X2])),'Expected six valid T0, T1, T2 states.');
    % Guided T2 is used to FIT; original measured T2 remains for diagnostics.
    patientNumber=str2double(regexprep(pid,'\D',''));
    assert(isfinite(patientNumber),'Cannot parse numeric patient ID %s.',pid);
    perturbSeed=c.T2_PERTURB_SEED_OFFSET+patientNumber;
    perturbSigma=zeros(1,6);
    switch upper(char(c.T2_GUIDED_MODE))
        case 'PERTURBED_T2_GUIDED'
            perturbSigma=max(c.T2_PERTURB_FRACTION.*abs(X2), ...
                c.T2_PERTURB_ABS_FLOOR.*ones(1,6));
            stream=RandStream('mt19937ar','Seed',perturbSeed);
            X2guide=X2+perturbSigma.*randn(stream,1,6);
            X2guide=max(0,min(100,X2guide));
            guidedLabel='Perturbed T2 guided fit';
        case 'MEASURED_T2'
            X2guide=X2;
            guidedLabel='Measured T2 fit';
        otherwise
            error('Unknown T2_GUIDED_MODE: %s',char(c.T2_GUIDED_MODE));
    end
    fprintf('Fit target T2: %s; measured=%s, guide=%s\n', ...
        guidedLabel,mat2str(X2,4),mat2str(X2guide,4));
    if c.USE_INTERPOLATED_PSEUDO
        tFit=linspace(0,2,c.N_TIME)';
        target=zeros(numel(tFit),6);
        for j=1:6
            target(:,j)=pchip([0 1 2],[X0(j) X1(j) X2guide(j)],tFit);
        end
    else
        tFit=[0;1;2];target=[X0;X1;X2guide];
    end
    idx0=find(abs(tFit-0)<1e-10,1);
    idx1=find(abs(tFit-1)<1e-10,1);
    idx2=find(abs(tFit-2)<1e-10,1);
    assert(~isempty(idx0)&&~isempty(idx1)&&~isempty(idx2), ...
        'T0, T1, T2 must appear exactly on fit grid.');
    target(idx0,:)=X0;target(idx1,:)=X1;target(idx2,:)=X2guide;
    w=zeros(numel(tFit),1);w(idx0)=1;
    w(idx1)=c.REAL_T1_WEIGHT;w(idx2)=c.REAL_T2_WEIGHT;
    maskE=tFit>0 & tFit<1; maskL=tFit>1 & tFit<2;
    if any(maskE),w(maskE)=c.PSEUDO_EARLY_TOTAL/sum(maskE);end
    if any(maskL),w(maskL)=c.PSEUDO_LATE_TOTAL/sum(maskL);end
    sigma=max(c.RELATIVE_SIGMA.*abs(target),c.ABS_SIGMA_FLOOR) ./ ...
        sqrt(repmat(w,1,6));
    assert(all(isfinite(sigma(:))) && all(sigma(:)>0));

    %% AMIGO2 six-parameter estimation
    inputs.exps.n_exp=1;
    inputs.exps.exp_y0{1}=X0;
    inputs.exps.t_f{1}=2;
    inputs.exps.n_s{1}=numel(tFit);
    inputs.exps.t_s{1}=tFit(:)';
    inputs.exps.exp_data{1}=target;
    inputs.exps.data_type='real';
    inputs.exps.noise_type='hetero';
    inputs.exps.error_data{1}=sigma;
    inputs.PEsol.PEcost_type='llk';
    inputs.PEsol.llk_type='hetero';
    inputs.PEsol.CramerRao=1;
    inputs.PEsol.id_global_theta=char(thetaNames);

    % Bound BOTH implied early (theta - delta/2) and late (theta+delta/2).
    thetaLowerBound=max(c.EARLY_LB+delta/2,c.LATE_LB-delta/2);
    thetaUpperBound=min(c.EARLY_UB+delta/2,c.LATE_UB-delta/2);
    assert(all(thetaLowerBound<thetaUpperBound), ...
        'Phase contrasts incompatible with the early/late parameter bounds.');
    if all(isfinite(legacyEarly))
        init=(legacyEarly+legacyLate)/2;
    else
        init=double(inputs.model.par(thetaIdx));
    end
    init=min(max(init,thetaLowerBound+1e-5),thetaUpperBound-1e-5);
    inputs.PEsol.global_theta_guess=init;
    inputs.PEsol.global_theta_min=thetaLowerBound;
    inputs.PEsol.global_theta_max=thetaUpperBound;
    inputs.pathd.results_folder=[pid '_CI_IntegratedRunnerOnly'];
    inputs.pathd.short_name=[pid '_CI_IntegratedRunnerOnly'];
    inputs.pathd.runident=[pid '_CI_IntegratedRunnerOnly'];
    inputs.nlpsol.nlpsolver='hyb_de_fmincon';
    inputs.nlpsol.DE.itermax=300;
    inputs.nlpsol.eSS.maxeval=300000;
    inputs.nlpsol.eSS.maxtime=90;

    AMIGO_Prep(inputs);
    [fitResult,fitInputs,fitPrivate]=AMIGO_PE(inputs,[pid '_CI_IntegratedRunnerOnly_PE']);
    assert(isfield(fitResult,'fit') && isfield(fitResult.fit,'thetabest'), ...
        'AMIGO_PE failed to return parameters.');
    theta=reshape(double(fitResult.fit.thetabest),1,[]);
    assert(numel(theta)>=6 && all(isfinite(theta(1:6))), ...
        'AMIGO2 returned invalid parameter estimates.');
    theta=theta(1:6);

    %% Post-fit simulation and diagnostics
    impliedEarly=theta-delta/2;
    impliedLate=theta+delta/2;
    par=reshape(double(inputs.model.par),1,[]);
    par(thetaIdx)=theta;
    rhs=compile_integrated_rhs(inputs.model.eqns,modelNames,stateNames);
    tDense=linspace(0,2,401)';
    [tSim,XSim]=ode15s(@(t,y)rhs(t,y,par),tDense,X0(:), ...
        odeset('RelTol',1e-7,'AbsTol',1e-9));
    assert(numel(tSim)==numel(tDense)&&all(isfinite(XSim(:))), ...
        'Integrated model forward simulation failed.');
    observed=[X0;X1;X2];
    predicted=interp1(tSim,XSim,[0;1;2],'pchip');
    residual=predicted-observed;
    rmse=sqrt(mean(residual(:).^2));
    maxError=max(abs(residual(:)));
    guideResidual=predicted(end,:)-X2guide;
    guideRMSE=sqrt(mean(guideResidual.^2));
    originalT2RMSE=sqrt(mean((predicted(end,:)-X2).^2));
    H=repmat(1./(1+exp(-c.PHASE_VALUES(2).*(tSim-c.PHASE_VALUES(1)))),1,6);
    H(:,3)=1./(1+exp(-c.PHASE_VALUES(4).*(tSim-c.PHASE_VALUES(3))));
    LambdaEffective=repmat(theta,numel(tSim),1)+ ...
        (H-0.5).*repmat(delta,numel(tSim),1);
    %% Practical identifiability from INDEPENDENT measured T1/T2 observations
    % AMIGO's FIM uses the chosen fitting targets; this separate analysis
    % does not count interpolated pseudo-points as independent observations.
    % The local approximation cannot replace profile likelihood or repeated fits.
    idQC=real_observation_identifiability(rhs,par,thetaIdx,theta, ...
        thetaLowerBound,thetaUpperBound,X0,X1,X2,c,thetaNames);
    fprintf('%s: independent-observation sensitivity rank=%d/6; ', ...
        pid,idQC.effectiveRank);
    fprintf('condition=%.3g; near bounds=%d; wide relative CI=%d\n', ...
        idQC.conditionNumber,sum(idQC.nearBound),sum(idQC.wideCI));
    if idQC.effectiveRank<6 || idQC.conditionNumber>c.ID_WARN_CONDITION
        warning('%s: practical identifiability weak from real T1/T2 data; examine QC tables.',pid);
    end
    % Covariance of six AMIGO2-fitted integrated theta parameters.
    % Correlation is valid only when diagonal variances are finite and >0.
    covariance=nan(6,6);
    corrMatrix=nan(6,6);
    ci95=nan(6,1);
    if isfield(fitResult.fit,'conf_interval') && ...
        numel(fitResult.fit.conf_interval)>=6
        ci95=real(double(fitResult.fit.conf_interval(1:6)));
        ci95=ci95(:);
    end
    if isfield(fitResult.fit,'g_var_cov_mat') && ...
        size(fitResult.fit.g_var_cov_mat,1)>=6
        C=double(fitResult.fit.g_var_cov_mat(1:6,1:6));
        C=(C+C')/2;
        covariance=C;
        v=diag(C);
        if all(isfinite(C(:))) && all(v>0)
            corrMatrix=C./sqrt(v*v');
            corrMatrix=max(-1,min(1,corrMatrix));
            corrMatrix(1:7:end)=1;
        else
            warning('%s: FIM covariance invalid/singular; correlation heatmap marked unavailable.',pid);
        end
        fallback=1.96*sqrt(max(0,diag(C)));
        ci95(~isfinite(ci95))=fallback(~isfinite(ci95));
    end

    LambdaTable=table(string(thetaNames(:)),init(:),theta(:),delta(:), ...
        impliedEarly(:),impliedLate(:),ci95, ...
        'VariableNames',{'Parameter','InitialGuess','Integrated_PE_Estimate', ...
        'Fixed_Phase_Contrast','Implied_Early_Lambda','Implied_Late_Lambda', ...
        'FIM_95_HalfWidth'});
    TrajectoryTable=array2table([tSim XSim],'VariableNames',[{'Time'},stateNames]);
    EffectiveTable=array2table([tSim LambdaEffective], ...
        'VariableNames',[{'Time'},thetaNames]);
    T2GuidanceTable=table(string(stateNames(:)),X2(:),X2guide(:), ...
        perturbSigma(:),predicted(end,:)',(predicted(end,:)'-X2(:)), ...
        (predicted(end,:)'-X2guide(:)), ...
        'VariableNames',{'CellType','Measured_T2','Guided_T2', ...
        'Perturbation_SD','Model_T2','Error_vs_Measured','Error_vs_Guide'});
    FIMCorrelationTable=array2table(corrMatrix, ...
        'VariableNames',thetaNames,'RowNames',thetaNames);
    FIMCovarianceTable=array2table(covariance, ...
        'VariableNames',thetaNames,'RowNames',thetaNames);
    RealFIMParameterTable=table(string(thetaNames(:)),theta(:), ...
        idQC.scale(:),idQC.local95halfWidth(:),idQC.relative95halfWidth(:), ...
        idQC.nearBound(:),idQC.wideCI(:), ...
        'VariableNames',{'Parameter','IntegratedEstimate','ParameterScale', ...
        'RealData_Local95HalfWidth','RealData_Relative95HalfWidth', ...
        'NearOptimizationBound','WideLocalInterval'});
    RealFIMSummaryTable=table(idQC.effectiveRank,idQC.conditionNumber, ...
        idQC.minSingular,idQC.maxSingular,idQC.success, ...
        'VariableNames',{'EffectiveRank','ConditionNumber', ...
        'SmallestSingularValue','LargestSingularValue','ValidSensitivityMatrix'});
    RealSensitivityTable=array2table(idQC.J(1:6,:), ...
        'VariableNames',thetaNames,'RowNames', ...
        strcat(repmat({'T1_'},1,6),stateNames));
    RealSensitivityTable=[RealSensitivityTable;array2table(idQC.J(7:12,:), ...
        'VariableNames',thetaNames,'RowNames', ...
        strcat(repmat({'T2_'},1,6),stateNames))];
    MeasuredTable=array2table([[0;1;2] observed predicted], ...
        'VariableNames',[{'Time'},strcat(stateNames,'_Observed'), ...
        strcat(stateNames,'_Model')]);
    wb=fullfile(outdir,[pid '_IntegratedLambda6_Results.xlsx']);
    if isfile(wb), delete(wb); end
    writetable(LambdaTable,wb,'Sheet','Integrated_Lambda_PE_FIM');
    writetable(TrajectoryTable,wb,'Sheet','PE_Full_Dynamics');
    writetable(EffectiveTable,wb,'Sheet','Effective_Lambda_Trajectories');
    writetable(MeasuredTable,wb,'Sheet','Real_Time_Fit_Check');
    writetable(T2GuidanceTable,wb,'Sheet','Perturbed_T2_Guide');
    writetable(FIMCorrelationTable,wb,'Sheet','FIM_Parameter_Correlation', ...
        'WriteRowNames',true);
    writetable(FIMCovarianceTable,wb,'Sheet','FIM_Parameter_Covariance', ...
        'WriteRowNames',true);
    writetable(RealFIMParameterTable,wb,'Sheet','RealData_Identifiability');
    writetable(RealFIMSummaryTable,wb,'Sheet','RealData_FIM_Summary');
    writetable(RealSensitivityTable,wb,'Sheet','RealData_Sensitivity', ...
        'WriteRowNames',true);
    settings=table(string(c.DELTA_SOURCE),string(c.T2_GUIDED_MODE), ...
        perturbSeed,c.T2_PERTURB_FRACTION,c.T2_PERTURB_ABS_FLOOR, ...
        c.USE_INTERPOLATED_PSEUDO,rmse,maxError,guideRMSE,originalT2RMSE, ...
        'VariableNames',{'ContrastSource','T2GuidanceMode', ...
        'PerturbationSeed','PerturbationFraction','PerturbationAbsFloor', ...
        'PseudoDataUsed','RealPointRMSE','RealPointMaxAbsError', ...
        'GuidedT2RMSE','MeasuredT2RMSE'});
    writetable(settings,wb,'Sheet','Fit_Metadata');
    IntegratedResults=struct();
    IntegratedResults.lambda_integrated_hat=theta;
    IntegratedResults.lambda_delta_fixed=delta;
    IntegratedResults.lambda_early_implied=impliedEarly;
    IntegratedResults.lambda_late_implied=impliedLate;
    IntegratedResults.phase_mid=c.PHASE_VALUES(1);
    IntegratedResults.phase_k=c.PHASE_VALUES(2);
    IntegratedResults.phase_mid_teff=c.PHASE_VALUES(3);
    IntegratedResults.phase_k_teff=c.PHASE_VALUES(4);
    IntegratedResults.contrast_source=c.DELTA_SOURCE;
    IntegratedResults.uses_target_T2=true;
    IntegratedResults.t2_guidance_mode=char(c.T2_GUIDED_MODE);
    IntegratedResults.t2_measured=X2;
    IntegratedResults.t2_guide=X2guide;
    IntegratedResults.t2_perturb_sd=perturbSigma;
    IntegratedResults.t2_perturb_seed=perturbSeed;
    IntegratedResults.fim_covariance=covariance;
    IntegratedResults.fim_correlation=corrMatrix;
    IntegratedResults.real_data_identifiability=idQC;
    IntegratedResults.guided_t2_rmse=guideRMSE;
    IntegratedResults.measured_t2_rmse=originalT2RMSE;
    IntegratedResults.real_rmse=rmse;
    IntegratedResults.real_max_abs_error=maxError;
    save(fullfile(outdir,[pid '_IntegratedLambda6_AllResults.mat']), ...
        'IntegratedResults','fitResult','fitInputs','fitPrivate', ...
        'LambdaTable','TrajectoryTable','EffectiveTable','MeasuredTable', ...
        'T2GuidanceTable','FIMCorrelationTable','FIMCovarianceTable','settings', ...
        'RealFIMParameterTable','RealFIMSummaryTable','RealSensitivityTable','-v7.3');

    % Fit has been safely persisted. No graphics are rendered in the fitting phase.
    checkpoint_phase(c.parent,string(pid),"Fit saved",outdir);
    fprintf('%s: fit safely saved; RMSE %.4f; max error %.4f\n',pid,rmse,maxError);
end


function q=real_observation_identifiability(rhs,par,thetaIdx,theta,lb,ub,X0,X1,X2,c,thetaNames)
    % Finite-difference Jacobian of 12 INDEPENDENT real endpoints (T1,T2).
    % X0 is the model initial condition, not a repeated observation.
    % Rows are T1: CC,Treg,Teff,M,EC,F; then T2 in that same order.
    % Columns are sensitivities to dimensionless scaled theta parameters.
    q.J=nan(12,6);
    q.singularValues=nan(6,1);
    q.scale=max(abs(theta(:)'),1);
    q.local95halfWidth=nan(6,1);
    q.relative95halfWidth=nan(6,1);
    q.nearBound=min((theta-lb)./(ub-lb),(ub-theta)./(ub-lb))<=c.ID_BOUND_FRACTION;
    q.wideCI=true(1,6);
    q.effectiveRank=0;
    q.conditionNumber=Inf;
    q.minSingular=NaN;q.maxSingular=NaN;q.success=false;
    % Real measurement error scales: no interpolation is used in this QC.
    % The same σ model is used for each measurement, without inventing extra data.
    realObs=[X1(:);X2(:)];
    sig=max(c.RELATIVE_SIGMA*abs(realObs),c.ABS_SIGMA_FLOOR);
    if any(sig<=0 | ~isfinite(sig)),return;end
    for k=1:6
        span=ub(k)-lb(k);
        requested=max(1e-6,c.ID_FD_REL_STEP*q.scale(k));
        % Allow one-sided derivative near a bound, if necessary.
        lo=max(lb(k),theta(k)-requested);
        hi=min(ub(k),theta(k)+requested);
        if ~(hi>lo) || span<=0,return;end
        pLo=par;pHi=par;
        pLo(thetaIdx(k))=lo;pHi(thetaIdx(k))=hi;
        try
            [~,a]=ode15s(@(t,y)rhs(t,y,pLo),[0 1 2],X0(:), ...
                odeset('RelTol',1e-7,'AbsTol',1e-9));
            [~,b]=ode15s(@(t,y)rhs(t,y,pHi),[0 1 2],X0(:), ...
                odeset('RelTol',1e-7,'AbsTol',1e-9));
            fd=([b(2,:)';b(3,:)']-[a(2,:)';a(3,:)'])/(hi-lo);
            q.J(:,k)=(fd*q.scale(k))./sig;
        catch ME
            warning('Real-data sensitivity failed for %s: %s',thetaNames{k},ME.message);
            return;
        end
    end
    if ~all(isfinite(q.J(:))),return;end
    sing=svd(q.J,'econ');
    q.singularValues=sing;
    q.maxSingular=sing(1);q.minSingular=sing(end);
    if sing(1)<=0,return;end
    q.effectiveRank=sum(sing > c.ID_SV_REL_TOL*sing(1));
    q.conditionNumber=sing(1)/max(sing(end),realmin);
    q.success=true;
    % Local confidence widths are ONLY reported if the full six-dimensional
    % measurement-based sensitivity matrix has numerical rank 6.
    if q.effectiveRank==6
        F=q.J'*q.J;
        covScaled=(F+F')/2;
        covScaled=pinv(covScaled);
        vars=max(0,diag(covScaled));
        q.local95halfWidth=(1.96*sqrt(vars).*q.scale(:));
        q.relative95halfWidth=q.local95halfWidth ./ max(abs(theta(:)),1);
        q.wideCI=(q.relative95halfWidth>c.ID_WARN_REL_CI)';
    end
end

function [inputs,X0,X1,X2]=load_original_patient_definition(file)
    % run executes in this local workspace; source files stay unchanged.
    run(file);
    assert(exist('inputs','var')==1 && exist('X_T0','var')==1 && ...
        exist('X_T1','var')==1 && exist('X_T2','var')==1, ...
        'Original definition must supply inputs and X_T0,X_T1,X_T2.');
    X0=X_T0;X1=X_T1;X2=X_T2;
end

function rhs=compile_integrated_rhs(eqns,parNames,stateNames)
    lines=cellstr(eqns);
    assert(numel(lines)==6,'Expected six direct state equations.');
    expressions=cell(1,6);
    for a=1:6
        token=regexp(strtrim(lines{a}), ...
            ['^d' stateNames{a} '\s*=\s*(.+)$'],'tokens','once');
        assert(~isempty(token),'Bad equation for %s.',stateNames{a});
        s=regexprep(strtrim(token{1}),';\s*$','');
        [starts,ends,words]=regexp(s, ...
            '[A-Za-z_][A-Za-z0-9_]*','start','end','match');
        for b=numel(words):-1:1
            p=find(strcmp(parNames,words{b}),1);
            x=find(strcmp(stateNames,words{b}),1);
            if ~isempty(p)
                replacement=sprintf('par(%d)',p);
            elseif ~isempty(x)
                replacement=sprintf('y(%d)',x);
            else
                continue;
            end
            s=[s(1:starts(b)-1) replacement s(ends(b)+1:end)];
        end
        expressions{a}=s;
    end
    rhs=str2func(['@(t,y,par)[' strjoin(expressions,';') ']']);
end

function export_pair(fig,folder,name,dpi)
    drawnow;
    exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',dpi);
    exportgraphics(fig,fullfile(folder,[name '.pdf']),'ContentType','vector');
end


function plot_highlevel_patient(pid,figdir,t,X,observed,theta,ci95,QC,X1,X2,predicted,c)
    blue=[.09 .37 .68]; orange=[.87 .36 .15];
    labels={'CC','Treg','Teff','M','EC','F'};
    f=figure('Color','w','Position',[40 40 1500 980],'Visible','off');
    lo=tiledlayout(f,2,2,'TileSpacing','loose','Padding','loose');
    ax=nexttile(lo);hold(ax,'on');
    h1=plot(ax,t,X(:,1),'Color',blue,'LineWidth',2.3);
    h2=plot(ax,t,X(:,3),'Color',orange,'LineWidth',2.3);
    scatter(ax,[0 1 2],observed(:,1),46,blue,'filled');
    scatter(ax,[0 1 2],observed(:,3),46,orange,'filled');
    xlim(ax,[0 2]);xticks(ax,[0 1 2]);xticklabels(ax,{'T0','T1','T2'});
    xlabel(ax,'Normalized treatment time');ylabel(ax,'Cell fraction (%)');
    legend(ax,[h1 h2],{'Cancer cells','Effector T cells'},'Location','best','Box','off');
    title(ax,'A | Representative model trajectories');highlevel_axes(ax);

    ax=nexttile(lo);hold(ax,'on');
    theta=theta(:);ci95=ci95(:);
    ok=isfinite(ci95)&ci95>=0;
    scatter(ax,1:6,theta,55,blue,'filled');
    if any(ok)
        errorbar(ax,find(ok),theta(ok),ci95(ok),'LineStyle','none', ...
            'LineWidth',1.2,'Color',blue,'CapSize',7);
    end
    yline(ax,0,':','Color',[.5 .5 .5]);xlim(ax,[.5 6.5]);
    xticks(ax,1:6);xticklabels(ax,labels);
    ylabel(ax,'Integrated lambda (model units)');
    title(ax,'B | Fitted rates and FIM 95% intervals');highlevel_axes(ax);

    ax=nexttile(lo);hold(ax,'on');
    sv=QC.singularValues(:);
    if all(isfinite(sv)) && sv(1)>0
        semilogy(ax,1:6,sv/sv(1),'o-','Color',blue,'LineWidth',2, ...
            'MarkerFaceColor',blue);
        yline(ax,1e-3,'--','Relative rank cutoff');
        ylim(ax,[max(1e-8,min([sv(:)/sv(1);1e-3])/3) 2]);
    else
        text(ax,.5,.5,'Singular values unavailable','Units','normalized', ...
            'HorizontalAlignment','center');
    end
    xticks(ax,1:6);xlabel(ax,'Singular-value index');
    ylabel(ax,'Relative singular value (log scale)');
    title(ax,sprintf('C | Local rank %d/6',QC.effectiveRank));highlevel_axes(ax);

    ax=nexttile(lo);hold(ax,'on');
    limit=max([X1(:);X2(:);predicted(:);1]);
    limit=min(105,max(12,ceil((limit+3)/10)*10));
    plot(ax,[0 limit],[0 limit],'--','Color',[.55 .55 .55]);
    h1=scatter(ax,X1,predicted(2,:),60,blue,'filled');
    h2=scatter(ax,X2,predicted(3,:),60,orange,'s','filled');
    xlim(ax,[0 limit]);ylim(ax,[0 limit]);axis(ax,'square');
    xlabel(ax,'Measured cell fraction (%)');ylabel(ax,'Modeled cell fraction (%)');
    legend(ax,[h1 h2],{'T1 fit','T2-guided fit'},'Location','northwest','Box','off');
    title(ax,'D | Endpoint fit (not held-out prediction)');highlevel_axes(ax);

    sgtitle(lo,[pid ' | Integrated six-population model'], ...
        'FontWeight','bold','FontSize',16);
    export_safe(f,figdir,'00_HighLevel_Patient_Summary',c);close(f);
end

function plot_highlevel_cohort(status,parent,dpi,pdfFlag,minbytes)
    S=status(ismember(status.Status,["New fit","Resumed saved fit","Success"]),:);
    if isempty(S),return;end
    ids=strings(0,1); rates=zeros(0,6); relci=zeros(0,6);
    ranks=zeros(0,1); rmse=zeros(0,1);
    for i=1:height(S)
        id=char(S.Patient(i));
        f=fullfile(char(S.ResultsFolder(i)),[id '_IntegratedLambda6_AllResults.mat']);
        if ~isfile(f),continue;end
        try
            Q=load(f,'IntegratedResults','RealFIMParameterTable');
            v=Q.IntegratedResults;
            rate=reshape(v.lambda_integrated_hat,1,6);
            if numel(rate)~=6 || any(~isfinite(rate)),continue;end
            ids(end+1,1)=string(id);
            rates(end+1,:)=rate;
            ranks(end+1,1)=v.real_data_identifiability.effectiveRank;
            rmse(end+1,1)=v.measured_t2_rmse;
            if isfield(Q,'RealFIMParameterTable')
                ci=reshape(Q.RealFIMParameterTable.RealData_Relative95HalfWidth,1,6);
            else
                ci=nan(1,6);
            end
            relci(end+1,:)=ci;
        catch ME
            warning('Cohort patient %s omitted: %s',id,ME.message);
        end
    end
    n=numel(ranks);
    if n==0,return;end
    out=fullfile(parent,'Integrated_Lambda6_CI_HighLevel_Cohort');
    if ~isfolder(out),mkdir(out);end
    writetable(table(ids,ranks,rmse,'VariableNames', ...
        {'Patient','NumericalRank','MeasuredT2RMSE'}), ...
        fullfile(out,'Cohort_HighLevel_Values.xlsx'));
    blue=[.09 .37 .68];orange=[.87 .36 .15];
    labels={'CC','Treg','Teff','M','EC','F'};
    f=figure('Color','w','Position',[40 40 1500 980],'Visible','off');
    lo=tiledlayout(f,2,2,'TileSpacing','loose','Padding','loose');
    ax=nexttile(lo);bar(ax,0:6,histcounts(ranks,-.5:6.5),.7,'FaceColor',blue);
    xticks(ax,0:6);xlabel(ax,'Local numerical rank');ylabel(ax,'Patients');
    title(ax,sprintf('A | Full rank: %d/%d patients',sum(ranks==6),n));highlevel_axes(ax);

    ax=nexttile(lo);r=sort(rmse(isfinite(rmse)));
    if ~isempty(r)
        scatter(ax,1:numel(r),r,48,blue,'filled');hold(ax,'on');
        yline(ax,median(r),'--','Median','Color',orange);
        xlim(ax,[.5 numel(r)+.5]);
    end
    xlabel(ax,'Patients (ordered by error)');
    ylabel(ax,'Measured T2 RMSE (percentage points)');
    title(ax,'B | Retrospective fitting accuracy');highlevel_axes(ax);

    ax=nexttile(lo);hold(ax,'on');
    for k=1:6
        a=rates(:,k);a=a(isfinite(a));if isempty(a),continue;end
        q=simple_q(a,[.25 .50 .75]);
        plot(ax,[k k],[q(1) q(3)],'-','Color',blue,'LineWidth',4);
        scatter(ax,k,q(2),58,orange,'filled');
    end
    xlim(ax,[.5 6.5]);xticks(ax,1:6);xticklabels(ax,labels);
    ylabel(ax,'Integrated lambda');
    title(ax,'C | Cohort lambda distributions (median and IQR)');highlevel_axes(ax);

    ax=nexttile(lo);hold(ax,'on');
    for k=1:6
        a=relci(:,k);a=a(isfinite(a));if isempty(a),continue;end
        q=simple_q(a,[.25 .50 .75]);
        plot(ax,[k k],[q(1) q(3)],'-','Color',blue,'LineWidth',4);
        scatter(ax,k,q(2),58,orange,'filled');
    end
    yline(ax,.5,'--','Relative uncertainty threshold');
    xlim(ax,[.5 6.5]);xticks(ax,1:6);xticklabels(ax,labels);
    ylabel(ax,'Local relative FIM 95% half-width');
    title(ax,'D | Across-patient local uncertainty');highlevel_axes(ax);
    sgtitle(lo,sprintf('Chemoimmunotherapy cohort | Integrated lambda model (n=%d)',n), ...
        'FontWeight','bold','FontSize',16);
    opt=struct('PLOT_DPI',dpi,'EXPORT_VECTOR_PDF',pdfFlag,'MIN_FILE_BYTES',minbytes);
    export_safe(f,out,'00_HighLevel_Cohort_Summary',opt);close(f);
end

function q=simple_q(x,p)
    x=sort(x(isfinite(x)));q=nan(size(p));
    for k=1:numel(p)
        z=1+(numel(x)-1)*p(k);a=floor(z);b=ceil(z);
        q(k)=x(a)+(z-a)*(x(b)-x(a));
    end
end

function highlevel_axes(ax)
    set(ax,'FontName','Arial','FontSize',11,'LineWidth',1, ...
        'Box','off','TickDir','out');
    grid(ax,'on');
end

function render_saved_patient_figures(c,outdir)
    pid=char(c.pid);
    matfile=fullfile(outdir,[pid '_IntegratedLambda6_AllResults.mat']);
    Q=load(matfile,'IntegratedResults','LambdaTable','TrajectoryTable', ...
        'MeasuredTable','T2GuidanceTable');
    assert(isfield(Q,'IntegratedResults') && isfield(Q,'LambdaTable'), ...
        'Incomplete saved fit for %s.',pid);
    v=Q.IntegratedResults;
    figdir=fullfile(outdir,'Figures');
    if ~isfolder(figdir),mkdir(figdir);end
    stateNames={'CC','Treg','Teff','M','EC','F'};
    thetaNames={'lambda_cc','lambda_treg','lambda_teff','lambda_m','lambda_ec','lambda_f'};
    theta=reshape(double(v.lambda_integrated_hat),1,6);
    delta=reshape(double(v.lambda_delta_fixed),1,6);
    ci95=reshape(double(Q.LambdaTable.FIM_95_HalfWidth),6,1);
    idQC=v.real_data_identifiability;
    tSim=double(Q.TrajectoryTable.Time);
    XSim=double(Q.TrajectoryTable{:,stateNames});
    observed=double(Q.MeasuredTable{:,strcat(stateNames,'_Observed')});
    predicted=double(Q.MeasuredTable{:,strcat(stateNames,'_Model')});
    X1=observed(2,:);X2=observed(3,:);X2guide=reshape(double(v.t2_guide),1,6);
    corrMatrix=double(v.fim_correlation);
    H=repmat(1./(1+exp(-v.phase_k.*(tSim-v.phase_mid))),1,6);
    H(:,3)=1./(1+exp(-v.phase_k_teff.*(tSim-v.phase_mid_teff)));
    LambdaEffective=repmat(theta,numel(tSim),1)+(H-0.5).*repmat(delta,numel(tSim),1);

    if ~strcmpi(c.PLOT_MODE,'NONE') && ...
            needs_render(figdir,'00_HighLevel_Patient_Summary',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "00_HighLevel_Patient_Summary");
        try
            plot_highlevel_patient(pid,figdir,tSim,XSim,observed, ...
                theta,ci95,idQC,X1,X2,predicted,c);
        catch ME
            close all;
            warning('High-level patient figure failed for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if ~strcmpi(c.PLOT_MODE,'ALL'),return;end
    if needs_render(figdir,'01_Integrated_ODE_Fit',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "01_Integrated_ODE_Fit");
        try
        %% Fig01: ONE continuous solid line for the T0-T2 model trajectory.
        % The dashed time segment is intentionally removed. T2 guide is hidden.
        labelLong = {'Cancer Cells','Regulatory T Cells','Effector T Cells', ...
                     'Macrophages','Endothelial Cells','Fibroblasts'};
        blueColor   = [0.05 0.43 0.77];
        goldColor   = [0.96 0.69 0.04];
        crossColor  = [0.52 0.17 0.88];
        fig=figure('Color','w','Position',[80 80 1560 920],'Visible','off');
        for j=1:6
            ax=subplot(2,3,j); hold(ax,'on');
            plot(ax,tSim,XSim(:,j),'-','LineWidth',2.5,'Color',blueColor);
            % Original measured observations; the perturbed T2 fitting guide
            % is NEVER plotted on this main dynamics figure.
            plot(ax,[0 1 2],observed(:,j),'o','LineStyle','none', ...
                'MarkerSize',7.5,'MarkerFaceColor',goldColor, ...
                'MarkerEdgeColor',goldColor);
            plot(ax,2,predicted(3,j),'x','LineStyle','none', ...
                'MarkerSize',10,'LineWidth',2.3,'Color',crossColor);
            title(ax,labelLong{j},'FontWeight','bold','FontSize',12);
            xlabel(ax,'Normalized treatment time');
            ylabel(ax,'Percent');
            xlim(ax,[0 2.04]);
            values=[XSim(:,j);observed(:,j);predicted(3,j)];
            lowerY=min(values); upperY=max(values);
            margin=max(0.7,0.075*max(1,upperY-lowerY));
            ylim(ax,[max(0,lowerY-margin),min(105,upperY+margin)]);
            set(ax,'FontSize',10,'LineWidth',0.8,'Layer','top');
            grid(ax,'on');box(ax,'off');
        end
        sgtitle([pid ': integrated AMIGO2 model dynamics (T0-T2)'], ...
            'FontSize',15,'FontWeight','bold');
        annotation(fig,'textbox',[.07 .005 .86 .035], ...
            'String','Blue solid: modeled T0-T2   |   Yellow circles: measured T0, T1, T2   |   Purple X: modeled T2', ...
            'HorizontalAlignment','center','EdgeColor','none','FontSize',10);
        export_safe(fig,figdir,'01_Integrated_ODE_Fit',c);
        close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'02_Effective_Lambda_Trajectories',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "02_Effective_Lambda_Trajectories");
        try
        fig=figure('Color','w','Position',[80 80 1500 900],'Visible','off');
        for j=1:6
            subplot(2,3,j);hold on;
            plot(tSim,LambdaEffective(:,j),'k-','LineWidth',2);
            yline(theta(j),'--','Color',[.12 .45 .64]);
            title(stateNames{j});xlabel('Normalized treatment time');
            ylabel('Effective lambda');grid on;box off;
        end
        sgtitle([pid ': integrated effective lambda trajectories']);
        export_safe(fig,figdir,'02_Effective_Lambda_Trajectories',c);
        close(fig);
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'03_Observed_vs_Model',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "03_Observed_vs_Model");
        try
        %% Fig03: endpoint agreement, like the original observed-vs-model plot.
        % Blue circles: T1 measured vs fitted; orange squares: unperturbed
        % measured T2 vs T2-guided model prediction. The x-axis always denotes
        % REAL measured values, even when the fit used perturbed T2.
        fig=figure('Color','w','Position',[80 80 1120 950],'Visible','off');
        ax=axes(fig); hold(ax,'on');
        h1=scatter(ax,X1,predicted(2,:),95,[0.06 0.43 0.76],'filled', ...
            'DisplayName','T1 fitted');
        h2=scatter(ax,X2,predicted(3,:),105,[0.87 0.32 0.06],'s','filled', ...
            'DisplayName','T2-guided prediction');
        cap=max([X1 X2 predicted(2,:) predicted(3,:) 1]);
        cap=min(105,max(12,ceil((cap+3)/5)*5));
        identity=plot(ax,[0 cap],[0 cap],'--','Color',[0.92 .63 .05], ...
            'LineWidth',2,'DisplayName','Identity');
        for j=1:6
            % Short labels use left/right alignment to stay within the axes.
            xpos=X1(j); ypos=predicted(2,j);
            if xpos>0.78*cap, hAlign='right'; dx=-0.018*cap;
            else, hAlign='left'; dx=0.012*cap; end
            labelY=ypos+0.014*cap;
            if labelY>0.96*cap, labelY=ypos-0.024*cap; end
            text(ax,xpos+dx,labelY,stateNames{j},'FontSize',10, ...
                'HorizontalAlignment',hAlign,'Clipping','on');
        end
        xlim(ax,[0 cap]);ylim(ax,[0 cap]);axis(ax,'square');
        xlabel(ax,'Observed cell population (%)','FontWeight','bold');
        ylabel(ax,'Modeled cell population (%)','FontWeight','bold');
        title(ax,sprintf('%s: observed versus model endpoint agreement',pid), ...
            'FontWeight','bold');
        legend(ax,[h1 h2 identity],{'T1 fitted','T2-guided prediction','Identity'}, ...
            'Location','northwest','Box','off');
        set(ax,'FontSize',12,'FontWeight','bold');grid(ax,'on');box(ax,'off');
        export_safe(fig,figdir,'03_Observed_vs_Model',c);close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'04_T2_Guidance_Diagnostics',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "04_T2_Guidance_Diagnostics");
        try
        %% Fig04: actual T2 anchor versus the perturbed guide and prediction.
        fig=figure('Color','w','Position',[80 80 1200 620],'Visible','off');
        ax=axes(fig);hold(ax,'on');
        x=1:6;
        h0=plot(ax,x,X2,'ko','MarkerSize',9,'MarkerFaceColor','k', ...
            'LineStyle','none');
        hGuide=plot(ax,x,X2guide,'d','Color',[.5 .2 .65], ...
            'MarkerSize',9,'MarkerFaceColor',[.5 .2 .65],'LineStyle','none');
        hFit=plot(ax,x,predicted(3,:),'s','Color',[.87 .32 .06], ...
            'MarkerSize',9,'MarkerFaceColor',[.87 .32 .06],'LineStyle','none');
        xlim(ax,[.5 6.5]);xticks(ax,1:6);xticklabels(ax,stateNames);
        ylabel(ax,'Cell population (%)','FontWeight','bold');
        title(ax,sprintf('%s: measured versus perturbed T2 guide and model',pid), ...
            'FontWeight','bold');
        legend(ax,[h0 hGuide hFit], ...
            {'Original measured T2','Fit target (T2 guide)','Fitted model at T2'}, ...
            'Location','northeastoutside');
        grid(ax,'on');box(ax,'off');set(ax,'FontSize',11);
        export_safe(fig,figdir,'04_T2_Guidance_Diagnostics',c);close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'05_FIM_Parameter_Correlation',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "05_FIM_Parameter_Correlation");
        try
        %% Fig05: FIM-based parameter-correlation heatmap.
        fig=figure('Color','w','Position',[80 80 1000 820],'Visible','off');
        ax=axes(fig);
        if all(isfinite(corrMatrix(:)))
            imagesc(ax,corrMatrix,[-1 1]);
            colormap(ax,parula(256));
            cbar=colorbar(ax);cbar.Label.String='FIM parameter correlation';
            axis(ax,'image');
            xticks(ax,1:6);yticks(ax,1:6);
            xticklabels(ax,thetaNames);yticklabels(ax,thetaNames);
            xtickangle(ax,45);
            set(ax,'TickLabelInterpreter','none','FontSize',10,'FontWeight','bold');
            % Cell-value text intentionally omitted for a clean correlation heatmap.
        else
            axis(ax,'off');
            text(ax,.5,.5,'FIM correlation unavailable: covariance not finite or has non-positive variance', ...
                'Units','normalized','HorizontalAlignment','center','FontSize',13);
        end
        title(ax,sprintf('%s: FIM correlation of integrated lambda estimates',pid), ...
            'FontWeight','bold');
        export_safe(fig,figdir,'05_FIM_Parameter_Correlation',c);close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'06_Integrated_Lambda_FIM_Intervals',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "06_Integrated_Lambda_FIM_Intervals");
        try
        %% Fig06: estimated integrated lambda with FIM interval where available.
        fig=figure('Color','w','Position',[80 80 1120 620],'Visible','off');
        ax=axes(fig);hold(ax,'on');
        plot(ax,1:6,theta,'o','MarkerSize',9, ...
            'MarkerFaceColor',[.12 .38 .67],'Color',[.12 .38 .67]);
        for k=1:6
            if isfinite(ci95(k)) && ci95(k)>=0
                plot(ax,[k k],theta(k)+[-ci95(k) ci95(k)],'-', ...
                    'Color',[.12 .38 .67],'LineWidth',2);
                plot(ax,k+[-.08 .08],repmat(theta(k)+ci95(k),1,2),'-', ...
                    'Color',[.12 .38 .67],'LineWidth',1.3);
                plot(ax,k+[-.08 .08],repmat(theta(k)-ci95(k),1,2),'-', ...
                    'Color',[.12 .38 .67],'LineWidth',1.3);
            end
        end
        xlim(ax,[.5 6.5]);xticks(ax,1:6);xticklabels(ax,thetaNames);
        set(ax,'TickLabelInterpreter','none','FontSize',11,'FontWeight','bold');
        xtickangle(ax,35);ylabel(ax,'Estimated integrated lambda (model units)');
        title(ax,sprintf('%s: integrated lambda estimates and FIM 95%% half-widths',pid));
        grid(ax,'on');box(ax,'off');
        export_safe(fig,figdir,'06_Integrated_Lambda_FIM_Intervals',c);close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'07_RealData_FIM_SingularValues',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "07_RealData_FIM_SingularValues");
        try
        %% Fig07: measured-endpoint singular-value spectrum (not pseudo-time FIM).
        fig=figure('Color','w','Position',[80 80 1050 660],'Visible','off');
        ax=axes(fig);hold(ax,'on');
        if all(isfinite(idQC.singularValues)) && idQC.maxSingular>0
            semilogy(ax,1:6,idQC.singularValues,'o-', ...
                'Color',[.05 .43 .77],'LineWidth',2,'MarkerFaceColor',[.05 .43 .77]);
            yline(ax,idQC.maxSingular*c.ID_SV_REL_TOL,':', ...
                'Relative rank threshold','LineWidth',1.2);
            ylabel(ax,'Singular value (log scale)');
        else
            text(ax,.5,.5,'Independent-observation sensitivities unavailable', ...
                'Units','normalized','HorizontalAlignment','center');
        end
        xlabel(ax,'Singular-value index');
        title(ax,sprintf('%s: real T1/T2 identifiability (rank %d/6)', ...
            pid,idQC.effectiveRank),'FontWeight','bold');
        xlim(ax,[.7 6.3]);xticks(ax,1:6);grid(ax,'on');box(ax,'off');
        export_safe(fig,figdir,'07_RealData_FIM_SingularValues',c);close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
    if needs_render(figdir,'08_RealData_Parameter_Sensitivities',c)
        checkpoint_phase(c.parent,string(pid),"Rendering", "08_RealData_Parameter_Sensitivities");
        try
        %% Fig08: standardized sensitivities using REAL T1 and T2 only.
        fig=figure('Color','w','Position',[80 80 1200 760],'Visible','off');
        ax=axes(fig);
        imagesc(ax,idQC.J);colormap(ax,parula(256));colorbar(ax);
        xticks(ax,1:6);xticklabels(ax,thetaNames);xtickangle(ax,35);
        yticks(ax,1:12);
        yticklabels(ax,[strcat(repmat({'T1_'},1,6),stateNames), ...
            strcat(repmat({'T2_'},1,6),stateNames)]);
        set(ax,'TickLabelInterpreter','none','FontSize',10);
        title(ax,sprintf('%s: real-observation parameter sensitivities',pid), ...
            'FontWeight','bold');
        export_safe(fig,figdir,'08_RealData_Parameter_Sensitivities',c);close(fig);
    
        catch ME
            close all;
            warning('Figure rendering error for %s: %s',pid,ME.message);
            checkpoint_phase(c.parent,string(pid),"Figure error",string(ME.message));
        end
    end
end

function outdir=find_saved_patient_folder(c)
    folder=resolve_patient_folder(c.parent,char(c.pid),false);
    if isempty(folder)
        outdir='';
    else
        outdir=fullfile(folder,'Integrated_Lambda6_ApproachB_RunnerOnly');
    end
end

function folder=resolve_patient_folder(parent,pid,createIfMissing)
    % Original CI folders include spellings such as N001_Model_plus_Psuedo.
    % Prefer an existing corresponding patient folder; do not match prefix N0010.
    names={ [pid '__Model_plus_Psuedo'],[pid '_Model_plus_Psuedo'], ...
            [pid '__Model_plus_Pseudo'],[pid '_Model_plus_Pseudo'],pid};
    names=unique(names,'stable');
    hits={};
    for k=1:numel(names)
        candidate=fullfile(parent,names{k});
        if isfolder(candidate),hits{end+1}=candidate;end %#ok<AGROW>
    end
    if isempty(hits)
        % Also handle other case/spelling variations in existing folders.
        d=dir(parent);
        expression=['^' regexptranslate('escape',pid) '(_{1,2}Model_plus_(Psuedo|Pseudo))?$'];
        for k=1:numel(d)
            if d(k).isdir && ~isempty(regexpi(d(k).name,expression,'once'))
                candidate=fullfile(parent,d(k).name);
                if ~any(strcmpi(hits,candidate)),hits{end+1}=candidate;end %#ok<AGROW>
            end
        end
    end
    if numel(hits)>1
        error('Multiple matching folders for %s: %s',pid,strjoin(hits,' | '));
    elseif numel(hits)==1
        folder=hits{1};
    elseif createIfMissing
        folder=fullfile(parent,[pid '_Model_plus_Psuedo']);
        [ok,msg]=mkdir(folder);
        assert(ok,'Cannot create folder %s: %s',folder,msg);
    else
        folder='';
    end
end

function [outdir,status]=process_patient_with_resume(c)
    outdir=find_saved_patient_folder(c);
    if c.RESUME_SAVED_FITS && c.importPrior
        try
            outdir=import_saved_fit_from_remote(c,outdir);
        catch ME
            warning('Optional V: fit import skipped for %s: %s',char(c.pid),ME.message);
        end
    end
    canResume=false;
    if c.RESUME_SAVED_FITS && ~isempty(outdir)
        f=fullfile(outdir,[char(c.pid) '_IntegratedLambda6_AllResults.mat']);
        book=fullfile(outdir,[char(c.pid) '_IntegratedLambda6_Results.xlsx']);
        if isfile(f) && isfile(book)
            try
                Q=load(f,'IntegratedResults','LambdaTable','TrajectoryTable','MeasuredTable');
                v=Q.IntegratedResults;
                canResume=isfield(v,'lambda_integrated_hat') && ...
                    numel(v.lambda_integrated_hat)==6 && ...
                    all(isfinite(v.lambda_integrated_hat)) && ...
                    height(Q.LambdaTable)==6 && ...
                    height(Q.TrajectoryTable)>=3 && ...
                    height(Q.MeasuredTable)==3;
            catch ME
                warning('Existing results failed validation for %s: %s',char(c.pid),ME.message);
            end
        end
    end
    if canResume
        status="Resumed saved fit";
        checkpoint_phase(c.parent,string(c.pid),"Reusing fit",outdir);
    else
        checkpoint_phase(c.parent,string(c.pid),"Fitting","");
        outdir=fit_one_integrated_patient(c);
        status="New fit";
    end
    if ~strcmpi(c.PLOT_MODE,'NONE')
        % Plotting cannot corrupt a saved fit; it can be retried independently.
        render_saved_patient_figures(c,outdir);
    end
    % A disconnected V: MUST NOT change a successfully saved local result.
    if c.mirrorToV
        try
            [localPatient,~]=fileparts(outdir);
            [~,patientFolderName]=fileparts(localPatient);
            remoteOut=fullfile(c.remoteParent,patientFolderName, ...
                'Integrated_Lambda6_ApproachB_RunnerOnly');
            sync_directory_tree(outdir,remoteOut);
            checkpoint_phase(c.parent,c.pid,"Remote copy completed",remoteOut);
        catch ME
            warning('%s: V: mirror deferred; LOCAL results remain safe: %s', ...
                char(c.pid),ME.message);
            checkpoint_phase(c.parent,c.pid,"Remote copy deferred",ME.message);
        end
    end
end

function tf=needs_render(folder,name,c)
    f=fullfile(folder,[name '.png']);
    tf=~isfile(f);
    if ~tf
        d=dir(f);tf=isempty(d) || d.bytes<c.MIN_FILE_BYTES;
    end
    if ~tf && c.EXPORT_VECTOR_PDF
        tf=~isfile(fullfile(folder,[name '.pdf']));
    end
end

function export_safe(fig,folder,name,c)
    % Each PNG is committed independently. PDF is optional to limit graphics load.
    png=fullfile(folder,[name '.png']);
    temp=fullfile(folder,[name '_partial.png']);
    exportgraphics(fig,temp,'Resolution',c.PLOT_DPI);
    assert(isfile(temp),'PNG export failed for %s',name);
    info=dir(temp);
    assert(info.bytes>=c.MIN_FILE_BYTES,'Truncated PNG for %s',name);
    [ok,msg]=movefile(temp,png,'f');
    assert(ok,'Could not publish figure %s: %s',name,msg);
    if c.EXPORT_VECTOR_PDF
        pdf=fullfile(folder,[name '.pdf']);
        pdftmp=fullfile(folder,[name '_partial.pdf']);
        exportgraphics(fig,pdftmp,'ContentType','vector');
        [ok,msg]=movefile(pdftmp,pdf,'f');
        assert(ok,'PDF export failed for %s: %s',name,msg);
    end
end

function checkpoint_phase(parent,pid,stage,detail)
    % Independent lightweight breadcrumb survives unexpected MATLAB exits.
    file=fullfile(parent,['Integrated_Lambda_Crash_Breadcrumb_' char(pid) '.txt']);
    fid=fopen(file,'w');
    if fid<0,return;end
    fprintf(fid,'%s | %s | %s\n',datestr(now,31),char(stage),char(detail));
    fclose(fid);
end


%% ========================================================================
% LOCAL-FIRST BACKUP HELPERS (V: is optional, C: is authoritative)
% ========================================================================
function folder=remote_patient_folder(remoteParent,pid)
    if ~isfolder(remoteParent)
        folder='';return;
    end
    folder=resolve_patient_folder(remoteParent,pid,false);
end

function outdir=import_saved_fit_from_remote(c,outdir)
    pid=char(c.pid);
    if isempty(outdir)
        localPatient=resolve_patient_folder(c.parent,pid,true);
        outdir=fullfile(localPatient,'Integrated_Lambda6_ApproachB_RunnerOnly');
    end
    mat=fullfile(outdir,[pid '_IntegratedLambda6_AllResults.mat']);
    xls=fullfile(outdir,[pid '_IntegratedLambda6_Results.xlsx']);
    if isfile(mat) && isfile(xls)
        return;
    end
    remoteFolder=remote_patient_folder(c.remoteParent,pid);
    if isempty(remoteFolder),return;end
    old=fullfile(remoteFolder,'Integrated_Lambda6_ApproachB_RunnerOnly');
    if ~isfolder(old),return;end
    srcMat=fullfile(old,[pid '_IntegratedLambda6_AllResults.mat']);
    srcXls=fullfile(old,[pid '_IntegratedLambda6_Results.xlsx']);
    if ~(isfile(srcMat) && isfile(srcXls)),return;end
    if ~isfolder(outdir),mkdir(outdir);end
    if ~isfile(mat)
        [ok,msg]=copyfile(srcMat,mat);
        if ~ok,error('Importing %s failed: %s',pid,msg);end
    end
    if ~isfile(xls)
        [ok,msg]=copyfile(srcXls,xls);
        if ~ok,error('Importing %s workbook failed: %s',pid,msg);end
    end
    fprintf('%s: imported previous saved fit to C: for resume.\n',pid);
end

function sync_directory_tree(localDir,remoteDir)
    if ~isfolder(localDir),return;end
    assert(isfolder('V:\'), ...
        'Mapped V: drive is disconnected (backup deferred).');
    if ~isfolder(remoteDir)
        [ok,msg]=mkdir(remoteDir);
        assert(ok,'Cannot create remote backup directory %s: %s',remoteDir,msg);
    end
    listing=dir(localDir);
    for i=1:numel(listing)
        item=listing(i);
        if strcmp(item.name,'.') || strcmp(item.name,'..'),continue;end
        if contains(item.name,'_partial.'),continue;end
        from=fullfile(localDir,item.name);
        to=fullfile(remoteDir,item.name);
        if item.isdir
            sync_directory_tree(from,to);
        else
            sync_single_file(from,to);
        end
    end
end

function sync_single_file(localFile,remoteFile)
    assert(isfile(localFile),'Missing local source %s',localFile);
    assert(isfolder('V:\'), ...
        'Mapped V: drive is disconnected (backup deferred).');
    parent=fileparts(remoteFile);
    if ~isfolder(parent)
        [ok,msg]=mkdir(parent);
        assert(ok,'Remote backup folder inaccessible: %s (%s)',parent,msg);
    end
    % Skip copies of unchanged remote files to reduce mapped-drive traffic.
    % Same byte count and recent modification date is sufficient for backup
    % convenience; this is not a cryptographic checksum.
    if isfile(remoteFile)
        sourceInfo=dir(localFile);remoteInfo=dir(remoteFile);
        if ~isempty(sourceInfo) && ~isempty(remoteInfo) && ...
                sourceInfo.bytes==remoteInfo.bytes && ...
                abs(sourceInfo.datenum-remoteInfo.datenum)<(2/86400)
            return;
        end
    end
    % Write a temporary file remotely, validate the copied size, then
    % publish it. Interrupted copies never replace a complete remote file.
    tempFile=[remoteFile '.incomplete_copy'];
    [ok,msg]=copyfile(localFile,tempFile,'f');
    assert(ok,'Could not transfer %s: %s',localFile,msg);
    a=dir(localFile);b=dir(tempFile);
    assert(~isempty(b) && b.bytes==a.bytes, ...
        'Remote file verification failed: %s',remoteFile);
    [ok,msg]=movefile(tempFile,remoteFile,'f');
    assert(ok,'Cannot finalize V: copy %s: %s',remoteFile,msg);
end
