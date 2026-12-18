%% ========================================================================
% POPULATION IDENTIFIABILITY SUMMARY FOR INTEGRATED LAMBDAS (CHEMOTHERAPY)
% ========================================================================
% Runs locally on C:, mirrors final outputs to V:.
%
% MAIN MANUSCRIPT FIGURES
%  01_Main_Population_FIM_Correlation
%     Cohort-level Fisher-z aggregated FIM parameter correlation heatmap.
%
%  02_Main_Identifiability_Summary
%     Two-panel figure answering the local identifiability question:
%       A. Frequency of strong pairwise dependence (|r| >= threshold)
%       B. Distribution of patient-specific FIM 95%% half-widths
%
% SUPPLEMENTARY FIGURES
%  S01_Supplement_Correlation_IQR
%     Between-patient variability (IQR) of each pairwise correlation.
%  S02_Supplement_Lambda_Estimates_and_FIM_HalfWidths
%     Two-panel figure: integrated lambda estimates and FIM half-widths.
%  S03_Supplement_Lambda_Compact_IQR_and_FIM
%     Compact dot-interval summary of cohort medians, patient IQRs, and
%     median patient-specific FIM half-widths.
%
% INPUTS PER PATIENT WORKBOOK
%  * FIM_Parameter_Correlation
%  * Integrated_Lambda_PE_FIM
%
% IMPORTANT NOTE
%  FIM half-widths are patient-specific local uncertainty summaries under
%  the fitted model assumptions. They are NOT cohort confidence intervals.
%% ========================================================================
clear all; clc; close all;
rng(121,'twister');

%% 1. USER CONFIGURATION
localBase = ['C:\AMIGO_LOCAL\AMIGO2_R2019c\IMC_BC_Analysis\' ...
    'Chemotherapy\Identifiability_Analysis_for_T0_T1\Patients_Model_Analysis'];
remoteBase = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
    'AMIGO2_R2019c\IMC_BC_Analysis\Chemotherapy\' ...
    'Identifiability_Analysis_for_T0_T1\Patients_Model_Analysis'];

sourceVDir = remoteBase;
baseDir = localBase;
outputDir = fullfile(localBase,'Population_IntegratedLambda6_FIM');
outputVDir = fullfile(remoteBase,'Population_IntegratedLambda6_FIM');

COPY_INPUTS_FROM_V = true;
REQUIRE_COMPLETE_V_COPY = true;

expectedN = 72;
strongThreshold = 0.50;
useMedianFisherZ = true;
figureDPI = 350;

param = {'lambda_cc','lambda_treg','lambda_teff', ...
         'lambda_m','lambda_ec','lambda_f'};
shortLabels = {'CC','Treg','Teff','M','EC','F'};
nParam = numel(param);

if ~exist(baseDir,'dir'), mkdir(baseDir); end
if ~exist(outputDir,'dir'), mkdir(outputDir); end

%% 1A. COPY MATCHED INTEGRATED-LAMBDA WORKBOOKS FROM V: TO C:
if COPY_INPUTS_FROM_V
    assert(isfolder(sourceVDir),'V: source directory inaccessible: %s',sourceVDir);
    sourceFiles = dir(fullfile(sourceVDir,'**','N*_IntegratedLambda6_Results.xlsx'));
    assert(~isempty(sourceFiles), ...
        'No integrated lambda result workbooks found on V: %s',sourceVDir);
    previousInputs = dir(fullfile(baseDir,'**','N*_IntegratedLambda6_Results.xlsx'));
    for old=1:numel(previousInputs)
        delete(fullfile(previousInputs(old).folder,previousInputs(old).name));
    end
    stagedCount = 0;
    seenIDs = strings(0,1);
    for k = 1:numel(sourceFiles)
        match = regexp(sourceFiles(k).name, ...
            '^(N[0-9]+)_IntegratedLambda6_Results\.xlsx$', 'tokens','once');
        if isempty(match), continue; end
        pid = string(match{1});
        sourceFile = fullfile(sourceFiles(k).folder,sourceFiles(k).name);
        relative = strrep(sourceFiles(k).folder,[sourceVDir filesep],'');
        parts = strsplit(relative,filesep);
        patientFolder = '';
        for partIdx = 1:numel(parts)
            part = parts{partIdx};
            if strcmpi(part,char(pid)) || ...
                    (startsWith(part,[char(pid) '_']) && contains(part,'Model_plus_'))
                patientFolder = part;
                break;
            end
        end
        if isempty(patientFolder)
            warning('Skipping workbook outside matching patient folder: %s',sourceFile);
            continue;
        end
        assert(~any(seenIDs==pid), ...
            'Duplicate integrated lambda workbook on V: for %s',char(pid));
        seenIDs(end+1,1) = pid; %#ok<AGROW>
        destFolder = fullfile(baseDir,patientFolder,'Integrated_Lambda6_ApproachB_RunnerOnly');
        if ~isfolder(destFolder), mkdir(destFolder); end
        destFile = fullfile(destFolder,sourceFiles(k).name);
        [ok,msg] = copyfile(sourceFile,destFile,'f');
        assert(ok,'Cannot stage %s on C: %s',sourceFile,msg);
        copiedInfo = dir(destFile);
        assert(~isempty(copiedInfo) && copiedInfo.bytes==sourceFiles(k).bytes, ...
            'Size mismatch after staging %s',sourceFiles(k).name);
        stagedCount = stagedCount + 1;
    end
    fprintf('Staged %d patient workbooks from V: to %s\n',stagedCount,baseDir);
    assert(stagedCount>0,'No valid patient workbooks staged from V:.');
end

%% 2. FIND EXACTLY THE NEW INTEGRATED-LAMBDA WORKBOOKS
files = dir(fullfile(baseDir,'**','N*_IntegratedLambda6_Results.xlsx'));
assert(~isempty(files), ['No N*_IntegratedLambda6_Results.xlsx files found. ' ...
    'These are NEW integrated-lambda files; legacy workbook names are not used.']);

patientList = {};
fileList = {};
for k=1:numel(files)
    token=regexp(files(k).name,'^(N[0-9]+)_IntegratedLambda6_Results\.xlsx$', ...
                 'tokens','once');
    if isempty(token), continue; end
    pid=token{1};
    path=fullfile(files(k).folder,files(k).name);
    relativeFolder = strrep(files(k).folder,[baseDir filesep],'');
    segments=strsplit(relativeFolder,filesep);
    isMatchingPatientFolder = false;
    for s=1:numel(segments)
        if strcmpi(segments{s},pid) || ...
           (startsWith(segments{s},[pid '_']) && contains(segments{s},'Model_plus_'))
            isMatchingPatientFolder = true;
            break;
        end
    end
    if ~isMatchingPatientFolder
        warning('Ignoring workbook not in matching patient folder: %s',path);
        continue;
    end
    ix=find(strcmp(patientList,pid),1);
    if ~isempty(ix)
        error('Duplicate integrated-lambda workbook for %s:\n%s\n%s', ...
               pid,fileList{ix},path);
    end
    patientList{end+1,1}=pid; %#ok<SAGROW>
    fileList{end+1,1}=path; %#ok<SAGROW>
end
assert(~isempty(patientList),'No patient-matched integrated workbooks found.');
patientNum=cellfun(@(x)str2double(x(2:end)),patientList);
[~,order]=sort(patientNum);
patientList=patientList(order); fileList=fileList(order);
nCandidates=numel(patientList);
fprintf('Found %d UNIQUE patient integrated-lambda workbook(s).\n',nCandidates);
if nCandidates~=expectedN
    warning('Expected %d chemotherapy workbooks, discovered %d. Inspect exclusions.', ...
        expectedN,nCandidates);
end

%% 3. READ EACH PATIENT: CORRELATIONS AND ESTIMATES
corrStack=nan(nParam,nParam,nCandidates);
lambdaHat=nan(nCandidates,nParam);
fimHalf=nan(nCandidates,nParam);
validCorr=false(nCandidates,1);
validLambda=false(nCandidates,1);
readMessages=strings(nCandidates,1);
for i=1:nCandidates
    filename=fileList{i};
    fprintf('[%3d/%3d] %s\n',i,nCandidates,patientList{i});
    notes=strings(1,0);
    try
        R=read_corr_sheet(filename,param);
        corrStack(:,:,i)=R;
        validCorr(i)=true;
    catch ME
        notes(end+1)="Correlation: "+string(ME.message); %#ok<SAGROW>
        warning('%s: correlation skipped: %s',patientList{i},ME.message);
    end
    try
        [est,half]=read_lambda_sheet(filename,param);
        lambdaHat(i,:)=est;
        fimHalf(i,:)=half;
        validLambda(i)=true;
    catch ME
        notes(end+1)="Lambda: "+string(ME.message); %#ok<SAGROW>
        warning('%s: lambda estimates skipped: %s',patientList{i},ME.message);
    end
    readMessages(i)=strjoin(notes,' | ');
end
nCorr=sum(validCorr); nLambda=sum(validLambda);
assert(nCorr>=1,'No valid patient FIM correlation matrices.');
assert(nLambda>=1,'No valid integrated lambda estimates.');
fprintf('Valid correlation matrices: %d; valid lambda worksheets: %d.\n',nCorr,nLambda);

%% 4. COHORT-LEVEL CORRELATION SUMMARIES
cohortCorr=nan(nParam); correlationIQR=nan(nParam);
strongFrequency=nan(nParam); nPerPair=zeros(nParam);
for a=1:nParam
    for b=1:nParam
        if a==b
            cohortCorr(a,b)=1;
            correlationIQR(a,b)=0;
            strongFrequency(a,b)=NaN;
            nPerPair(a,b)=nCorr;
            continue;
        end
        r=squeeze(corrStack(a,b,:));
        r=r(isfinite(r) & abs(r)<=1);
        nPerPair(a,b)=numel(r);
        if isempty(r),continue;end
        z=atanh(max(-1+1e-7,min(1-1e-7,r)));
        if useMedianFisherZ
            cohortCorr(a,b)=tanh(median(z));
        else
            cohortCorr(a,b)=tanh(mean(z));
        end
        pct=prctile(r,[25 75]);
        correlationIQR(a,b)=pct(2)-pct(1);
        strongFrequency(a,b)=mean(abs(r)>=strongThreshold);
    end
end
cohortCorr=(cohortCorr+cohortCorr')/2;
correlationIQR=(correlationIQR+correlationIQR')/2;
strongFrequency=(strongFrequency+strongFrequency')/2;
nPerPair=max(nPerPair,nPerPair');
cohortCorr(1:nParam+1:end)=1;
correlationIQR(1:nParam+1:end)=0;
strongFrequency(1:nParam+1:end)=NaN;

%% 5. COHORT LAMBDA STATISTICS: BETWEEN-PATIENT VS WITHIN-PATIENT UNCERTAINTY
medianLambda=nan(nParam,1); q1Lambda=medianLambda; q3Lambda=medianLambda;
medianHalf=medianLambda; q1Half=medianLambda; q3Half=medianLambda;
nEstimate=zeros(nParam,1); nHalf=zeros(nParam,1);
for j=1:nParam
    v=lambdaHat(:,j);v=v(isfinite(v));
    if ~isempty(v)
        q=prctile(v,[25 50 75]);
        q1Lambda(j)=q(1);medianLambda(j)=q(2);q3Lambda(j)=q(3);
        nEstimate(j)=numel(v);
    end
    h=fimHalf(:,j);h=h(isfinite(h) & h>0);
    if ~isempty(h)
        q=prctile(h,[25 50 75]);
        q1Half(j)=q(1);medianHalf(j)=q(2);q3Half(j)=q(3);
        nHalf(j)=numel(h);
    end
end

% Additional compact identifiability descriptors for annotation/reporting.
offMask=~eye(nParam);
offCorr=abs(cohortCorr(offMask));
cohortMedianAbsCorr=median(offCorr(isfinite(offCorr)),'omitnan');
cohortMaxAbsCorr=max(offCorr(isfinite(offCorr)),[],'omitnan');
offStrong=strongFrequency(offMask);
medianStrongFreq=median(offStrong(isfinite(offStrong)),'omitnan');
maxStrongFreq=max(offStrong(isfinite(offStrong)),[],'omitnan');
cohortMedianFIMHalf=median(medianHalf(isfinite(medianHalf)),'omitnan');
cohortMaxMedianFIMHalf=max(medianHalf(isfinite(medianHalf)),[],'omitnan');

if useMedianFisherZ, aggLabel='Fisher-z median';
else, aggLabel='Fisher-z mean'; end

%% 6. MAIN MANUSCRIPT FIGURE 01: POPULATION FIM CORRELATION HEATMAP
fig=figure('Color','w','Position',[60 60 1140 940],'Visible','off');
plot_heatmap(gca,cohortCorr,param,[-1 1], ...
    sprintf('Population FIM parameter correlation | %s | n = %d',aggLabel,nCorr), ...
    'FIM parameter correlation',diverging_map(256));
export_figure(fig,outputDir,'01_Main_Population_FIM_Correlation',figureDPI);
close(fig);

%% 7. MAIN MANUSCRIPT FIGURE 02: IDENTIFIABILITY SUMMARY
% Panel A: strong pairwise dependence frequency.
% Panel B: patient-specific FIM 95%% half-widths.
fig=figure('Color','w','Position',[80 80 1650 700],'Visible','off');
ax1=subplot(1,2,1);
plot_heatmap(ax1,strongFrequency,param,[0 1], ...
    sprintf('A  Frequency of strong pairwise dependence | |r| \geq %.2f | n = %d', ...
        strongThreshold,nCorr), ...
    'Fraction of patients',sequential_map(256));

ax2=subplot(1,2,2);
plot_patient_boxes(ax2,fimHalf,shortLabels,true);
ylabel(ax2,'Patient-specific FIM 95% half-width','FontWeight','bold');
title(ax2,sprintf('B  Local uncertainty of integrated lambdas (n = %d)',nLambda), ...
      'FontSize',13,'FontWeight','bold');
set(ax2,'YScale','log');
export_figure(fig,outputDir,'02_Main_Identifiability_Summary',figureDPI);
close(fig);

%% 8. SUPPLEMENTARY FIGURES
% S01: variability in correlations across patients.
fig=figure('Color','w','Position',[60 60 1140 940],'Visible','off');
plot_heatmap(gca,correlationIQR,param,[0 2], ...
    sprintf('Between-patient variability of FIM correlations | IQR | n = %d',nCorr), ...
    'Correlation IQR',sequential_map(256));
export_figure(fig,outputDir,'S01_Supplement_Correlation_IQR',figureDPI);
close(fig);

% S02: integrated lambda estimates and half-widths.
fig=figure('Color','w','Position',[80 80 1620 710],'Visible','off');
ax1=subplot(1,2,1);
plot_patient_boxes(ax1,lambdaHat,shortLabels,false);
ylabel(ax1,'Integrated lambda (model units)','FontWeight','bold');
title(ax1,sprintf('A  Patient-level integrated lambda estimates (n = %d)',nLambda), ...
      'FontSize',13,'FontWeight','bold');
yline(ax1,0,':','Color',[.48 .48 .48],'LineWidth',1);

ax2=subplot(1,2,2);
plot_patient_boxes(ax2,fimHalf,shortLabels,true);
ylabel(ax2,'Patient-specific FIM 95% half-width','FontWeight','bold');
title(ax2,sprintf('B  Patient-level FIM uncertainty (n = %d)',nLambda), ...
      'FontSize',13,'FontWeight','bold');
set(ax2,'YScale','log');
annotation(fig,'textbox',[.10 .005 .80 .035], ...
    'String','Dots: individual patients  |  Filled box: patient IQR  |  Center line: patient median', ...
    'HorizontalAlignment','center','EdgeColor','none','FontSize',10);
export_figure(fig,outputDir,'S02_Supplement_Lambda_Estimates_and_FIM_HalfWidths',figureDPI);
close(fig);

% S03: compact dot-interval summary.
fig=figure('Color','w','Position',[60 60 1260 730],'Visible','off');
ax=axes(fig);hold(ax,'on');
for j=1:nParam
    if ~isfinite(medianLambda(j)),continue;end
    if isfinite(q1Lambda(j)) && isfinite(q3Lambda(j))
        plot(ax,[j j],[q1Lambda(j) q3Lambda(j)],'-', ...
             'Color',[.19 .48 .74],'LineWidth',11);
    end
    if isfinite(medianHalf(j)) && medianHalf(j)>0
        x=j+.17;
        y=medianLambda(j)+[-medianHalf(j) medianHalf(j)];
        plot(ax,[x x],y,'-','Color',[.82 .35 .17],'LineWidth',1.9);
        plot(ax,x+[-.07 .07],[y(1) y(1)],'-','Color',[.82 .35 .17],'LineWidth',1.4);
        plot(ax,x+[-.07 .07],[y(2) y(2)],'-','Color',[.82 .35 .17],'LineWidth',1.4);
    end
    plot(ax,j,medianLambda(j),'ko','MarkerFaceColor',[.12 .33 .59], ...
         'MarkerSize',8,'LineWidth',1.2);
end
set(ax,'XTick',1:nParam,'XTickLabel',shortLabels,'FontSize',13, ...
    'FontWeight','bold','LineWidth',1.1);
xlim(ax,[.55 nParam+.5]);
xlabel(ax,'Cell population','FontWeight','bold');
ylabel(ax,'Integrated lambda (model units)','FontWeight','bold');
title(ax,sprintf('Compact cohort summary of integrated lambdas (n = %d)',nLambda), ...
      'FontWeight','bold');
text(ax,.02,.03,['Blue bar = between-patient IQR   |   Dot = patient median' ...
     '   |   Orange whisker = median PATIENT FIM half-width (not cohort CI)'], ...
     'Units','normalized','FontSize',10,'VerticalAlignment','bottom');
grid(ax,'on');box(ax,'off');
export_figure(fig,outputDir,'S03_Supplement_Lambda_Compact_IQR_and_FIM',figureDPI);
close(fig);

%% 9. EXCEL EXPORT
summaryFile=fullfile(outputDir,'Population_IntegratedLambda6_FIM_Summary.xlsx');
if exist(summaryFile,'file'),delete(summaryFile);end
matrix_to_sheet(cohortCorr,param,summaryFile,'Correlation_FisherZ');
matrix_to_sheet(correlationIQR,param,summaryFile,'Correlation_IQR');
matrix_to_sheet(strongFrequency,param,summaryFile,'Strong_Correlation_Fraction');
matrix_to_sheet(nPerPair,param,summaryFile,'Pair_Sample_Count');

PopulationLambdaSummary=table(string(param(:)),medianLambda,q1Lambda,q3Lambda, ...
    medianHalf,q1Half,q3Half,nEstimate,nHalf,'VariableNames', ...
    {'Parameter','MedianLambda','LambdaQ1','LambdaQ3','MedianFIM95HalfWidth', ...
     'FIMHalfWidthQ1','FIMHalfWidthQ3','NLambda','NFIMHalfWidth'});
writetable(PopulationLambdaSummary,summaryFile,'Sheet','Population_Lambda_Summary');

ManuscriptIdentifiabilitySummary = table( ...
    nCorr, nLambda, cohortMedianAbsCorr, cohortMaxAbsCorr, ...
    medianStrongFreq, maxStrongFreq, cohortMedianFIMHalf, cohortMaxMedianFIMHalf, ...
    'VariableNames',{'NCorrelationPatients','NLambdaPatients', ...
    'MedianAbsOffDiagonalCorrelation','MaxAbsOffDiagonalCorrelation', ...
    'MedianStrongPairFrequency','MaxStrongPairFrequency', ...
    'MedianParameterMedianFIMHalfWidth','MaxParameterMedianFIMHalfWidth'});
writetable(ManuscriptIdentifiabilitySummary,summaryFile,'Sheet','Main_Figure_Summary');

PatientQC=table(string(patientList),string(fileList),validCorr,validLambda, ...
    readMessages,'VariableNames', ...
    {'Patient','Workbook','ValidCorrelation','ValidLambda','ReadDetails'});
writetable(PatientQC,summaryFile,'Sheet','Patient_QC');

N=nCandidates*nParam;
longPid=strings(N,1);longParam=strings(N,1);
longLambda=nan(N,1);longHalf=nan(N,1);
row=0;
for i=1:nCandidates
    for j=1:nParam
        row=row+1;
        longPid(row)=string(patientList{i});
        longParam(row)=string(param{j});
        longLambda(row)=lambdaHat(i,j);
        longHalf(row)=fimHalf(i,j);
    end
end
LongData=table(longPid,longParam,longLambda,longHalf, ...
    'VariableNames',{'Patient','Parameter','IntegratedLambda','FIM95HalfWidth'});
writetable(LongData,summaryFile,'Sheet','Patient_Lambda_Long');

fprintf('\n============================================\n');
fprintf('POPULATION INTEGRATED-LAMBDA FIM COMPLETE\n');
fprintf('============================================\n');
fprintf('Unique workbooks: %d\n',nCandidates);
fprintf('Usable FIM matrices: %d\n',nCorr);
fprintf('Usable lambda tables: %d\n',nLambda);
fprintf('Figures and cohort summary: %s\n',outputDir);
disp(PopulationLambdaSummary);

%% 10. MIRROR COMPLETED OUTPUTS FROM C: TO V:
if ~isfolder(outputVDir), mkdir(outputVDir); end
localOutputs = [dir(fullfile(outputDir,'*.png')); ...
                dir(fullfile(outputDir,'*.pdf')); ...
                dir(fullfile(outputDir,'*.xlsx'))];
assert(~isempty(localOutputs),'No final outputs found locally to copy.');
copyFailures = strings(0,1);
for k=1:numel(localOutputs)
    from = fullfile(outputDir,localOutputs(k).name);
    to = fullfile(outputVDir,localOutputs(k).name);
    [ok,msg] = copyfile(from,to,'f');
    if ~ok
        copyFailures(end+1,1) = string(localOutputs(k).name) + ": " + string(msg); %#ok<AGROW>
        warning('Unable to copy output to V: %s (%s)',from,msg);
        continue;
    end
    copiedInfo=dir(to);
    if isempty(copiedInfo) || copiedInfo.bytes~=localOutputs(k).bytes
        copyFailures(end+1,1) = string(localOutputs(k).name) + ": size mismatch"; %#ok<AGROW>
    end
end
fprintf('Local results: %s\n',outputDir);
fprintf('V: results: %s\n',outputVDir);
fprintf('Output files: %d, transfer problems: %d\n', ...
    numel(localOutputs),numel(copyFailures));
if ~isempty(copyFailures)
    disp(copyFailures);
    if REQUIRE_COMPLETE_V_COPY
        error('Local analysis succeeded, but %d file(s) failed V: copy/verification.', ...
              numel(copyFailures));
    end
end

%% ========================================================================
% LOCAL FUNCTIONS
%% ========================================================================
function R=read_corr_sheet(filename,param)
    raw=readcell(filename,'Sheet','FIM_Parameter_Correlation');
    assert(size(raw,1)>=7 && size(raw,2)>=7,'Correlation sheet too small.');
    header=cellfun(@celltext,raw(1,:),'UniformOutput',false);
    cols=zeros(1,6);
    for j=1:6
        index=find(strcmpi(strtrim(header),param{j}),1);
        assert(~isempty(index),'Missing FIM column %s.',param{j});
        cols(j)=index;
    end
    R=nan(6);
    for j=1:6
        sourceRow=0;
        for r=2:size(raw,1)
            if strcmpi(celltext(raw{r,1}),param{j})
                sourceRow=r;break;
            end
        end
        assert(sourceRow>0,'Missing FIM row %s.',param{j});
        for k=1:6
            R(j,k)=cellnumber(raw{sourceRow,cols(k)});
        end
    end
    assert(all(abs(diag(R)-1)<1e-3),'Invalid correlation diagonal.');
    assert(all(isfinite(R(:))),'FIM matrix contains nonfinite cells.');
    assert(all(abs(R(:))<=1+1e-5),'FIM correlations outside [-1,1].');
    assert(max(max(abs(R-R')))<1e-3,'FIM correlation not symmetric.');
    R=(R+R')/2;
    R=max(-1,min(1,R));
    R(1:7:end)=1;
end

function [e,h]=read_lambda_sheet(filename,param)
    raw=readcell(filename,'Sheet','Integrated_Lambda_PE_FIM');
    headers=cellfun(@celltext,raw(1,:),'UniformOutput',false);
    pcol=find(strcmpi(headers,'Parameter'),1);
    ecol=find(strcmpi(headers,'Integrated_PE_Estimate'),1);
    hcol=find(strcmpi(headers,'FIM_95_HalfWidth'),1);
    assert(~isempty(pcol) && ~isempty(ecol) && ~isempty(hcol), ...
        'Expected Parameter, Integrated_PE_Estimate and FIM_95_HalfWidth.');
    e=nan(1,6);h=nan(1,6);
    for j=1:6
        found=0;
        for r=2:size(raw,1)
            if strcmpi(celltext(raw{r,pcol}),param{j})
                found=r;break;
            end
        end
        assert(found>0,'Missing parameter row %s.',param{j});
        e(j)=cellnumber(raw{found,ecol});
        h(j)=cellnumber(raw{found,hcol});
        if ~isfinite(h(j)) || h(j)<=0,h(j)=NaN;end
    end
    assert(all(isfinite(e)),'Missing/nonfinite fitted integrated lambda.');
end

function s=celltext(value)
    if ischar(value),s=strtrim(value);
    elseif isstring(value),s=strtrim(char(value));
    elseif isnumeric(value) && isscalar(value),s=num2str(value);
    else,s='';end
end

function n=cellnumber(value)
    if isnumeric(value) && isscalar(value),n=double(value);
    elseif ischar(value) || isstring(value),n=str2double(value);
    else,n=NaN;end
end

function plot_heatmap(ax,M,labels,limits,heading,cbarText,cmap)
    imagesc(ax,M,limits);
    set(ax,'Color',[.94 .94 .94]);
    colormap(ax,cmap);
    axis(ax,'square');
    set(ax,'XTick',1:6,'YTick',1:6,'XTickLabel',labels, ...
        'YTickLabel',labels,'TickLabelInterpreter','none', ...
        'FontWeight','bold','FontSize',12,'LineWidth',1.0);
    xtickangle(ax,45);
    cb=colorbar(ax);cb.Label.String=cbarText;
    cb.Label.FontWeight='bold';cb.FontSize=11;
    title(ax,heading,'FontWeight','bold','FontSize',14);
end

function cmap=diverging_map(n)
    c0=[.18 .33 .62]; c1=[.98 .98 .98]; c2=[.72 .17 .22];
    half=floor(n/2);
    cmap=[linspace(c0(1),c1(1),half)' linspace(c0(2),c1(2),half)' ...
          linspace(c0(3),c1(3),half)'; ...
          linspace(c1(1),c2(1),n-half)' linspace(c1(2),c2(2),n-half)' ...
          linspace(c1(3),c2(3),n-half)'];
end

function cmap=sequential_map(n)
    lo=[.97 .98 .98];hi=[.11 .44 .58];
    cmap=[linspace(lo(1),hi(1),n)' linspace(lo(2),hi(2),n)' ...
          linspace(lo(3),hi(3),n)'];
end

function plot_patient_boxes(ax,A,labels,positiveOnly)
    hold(ax,'on');
    for j=1:size(A,2)
        v=A(:,j);v=v(isfinite(v));
        if positiveOnly,v=v(v>0);end
        if isempty(v),continue;end
        quant=prctile(v,[10 25 50 75 90]);
        boxWidth=.26;
        patch(ax,[j-boxWidth j+boxWidth j+boxWidth j-boxWidth], ...
            [quant(2) quant(2) quant(4) quant(4)], ...
            [.77 .86 .94],'EdgeColor',[.22 .42 .62],'LineWidth',1.2);
        plot(ax,[j-boxWidth j+boxWidth],[quant(3) quant(3)],'-', ...
            'Color',[.07 .15 .23],'LineWidth',2.2);
        plot(ax,[j j],[quant(1) quant(2)],'-','Color',[.25 .38 .52],'LineWidth',1.2);
        plot(ax,[j j],[quant(4) quant(5)],'-','Color',[.25 .38 .52],'LineWidth',1.2);
        plot(ax,j+[-.09 .09],[quant(1) quant(1)],'-','Color',[.25 .38 .52]);
        plot(ax,j+[-.09 .09],[quant(5) quant(5)],'-','Color',[.25 .38 .52]);
        xJitter=j+(rand(numel(v),1)-.5)*.34;
        scatter(ax,xJitter,v,12,[.14 .34 .55],'filled', ...
           'MarkerFaceAlpha',.25,'MarkerEdgeAlpha',.25);
    end
    xlim(ax,[.5 6.5]);
    set(ax,'XTick',1:6,'XTickLabel',labels,'FontSize',11, ...
        'FontWeight','bold','LineWidth',1.0,'TickDir','out');
    grid(ax,'on');box(ax,'off');
end

function matrix_to_sheet(M,labels,outfile,sheet)
    t=array2table(M,'VariableNames',labels,'RowNames',labels);
    writetable(t,outfile,'Sheet',sheet,'WriteRowNames',true);
end

function export_figure(fig,outdir,stem,dpi)
    set(fig,'PaperPositionMode','auto');
    drawnow;
    png=fullfile(outdir,[stem '.png']);
    pdf=fullfile(outdir,[stem '.pdf']);
    if exist('exportgraphics','file')==2
        exportgraphics(fig,png,'Resolution',dpi);
        exportgraphics(fig,pdf,'ContentType','vector');
    else
        print(fig,png,'-dpng',sprintf('-r%d',dpi));
        set(fig,'Renderer','painters');
        print(fig,pdf,'-dpdf','-painters');
    end
end
