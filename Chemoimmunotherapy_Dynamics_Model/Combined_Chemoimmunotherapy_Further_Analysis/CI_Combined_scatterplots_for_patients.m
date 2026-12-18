%% ========================================================================
% COMBINED SIX-STATE INTEGRATED-LAMBDA SCATTERPLOTS: CHEMOTHERAPY + IMMUNOTHERAPY (CI)
% Reads new N***_IntegratedLambda6_Results.xlsx workbooks, NOT legacy
% *_PhaseAware_PseudoTx_Lambda6_Results.xlsx / 'Prediction' sheets.
%
% Input per patient:
%   Integrated_Lambda6_ApproachB_RunnerOnly\N***_IntegratedLambda6_Results.xlsx
%   Sheet 'Real_Time_Fit_Check': Time, <state>_Observed, <state>_Model
%   Sheet 'Perturbed_T2_Guide': CellType, Measured_T2, Guided_T2
%
% Writes everything to local C: first; optionally copies COMPLETED output
% files to the matching network V: folder. Never reads V: during plotting.
% No AMIGO2 fitting takes place. Patient files are not modified.
%% ========================================================================
clear; clc; close all;

%% 1. CONFIGURATION
localBase = ['C:\AMIGO_LOCAL\AMIGO2_R2019c\IMC_BC_Analysis\' ...
    'Chemotherapy_Immunotherapy\Identifiable_Analysis\Patients_Model_Analysis'];
remoteBase = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
    'AMIGO2_R2019c\IMC_BC_Analysis\Chemotherapy_Immunotherapy\' ...
    'Identifiable_Analysis\Patients_Model_Analysis'];

outputFolderName = 'CI_Combined_Model_Fit_Scatterplots';
MIRROR_TO_V = true;        % Remote backup is optional / best effort
EXPORT_PDF = false;       % Set true for vector copies, after PNGs are stable
PNG_DPI = 300;
SHOW_FIGURES = false;     % false minimizes graphics load for batch use
PLOT_COMBINED_THREE_PANEL = true;

% The six states are percentages of a common cell composition (sum = 100).
% Numerical ODE simulations do NOT necessarily preserve this constraint.
% For cohort AGREEMENT FIGURES ONLY, close each simulated 6-state vector
% to 100% after setting small/negative abundances to zero. Keep original
% numerical outputs in separate columns and quality-control tables.
% This is POSTPROCESSING, not an ODE/refitting correction.
NORMALIZE_FOR_PLOT = true;
COMPOSITION_TOLERANCE = 0.5; % percentage points for measured totals QC


states = {'CC','Treg','Teff','M','EC','F'};
stateColors = [ ...
    0.00 0.00 1.00; ... % CC blue
    1.00 0.00 1.00; ... % Treg magenta
    0.00 0.82 0.82; ... % Teff cyan
    0.00 0.70 0.00; ... % M green
    0.40 0.00 0.50; ... % EC purple
    1.00 0.00 0.00];    % F red

assert(isfolder(localBase),'Local results folder does not exist: %s',localBase);
outputDir=fullfile(localBase,outputFolderName);
if ~isfolder(outputDir),mkdir(outputDir);end

%% 2. LOCATE EACH PATIENT FOLDER AND ITS INTEGRATED WORKBOOK
patients=dir(localBase);
patients=patients([patients.isdir]);
patients=patients(~ismember({patients.name},{'.','..'}));
patientIDs=strings(0,1);
patientFolders=strings(0,1);
for k=1:numel(patients)
    % Both one/two underscores and the project's 'Psuedo' spelling work.
    token=regexp(patients(k).name, ...
        '^(N[0-9]+)_{1,2}Model_plus_(?:Psuedo|Pseudo)$', ...
        'tokens','once','ignorecase');
    if isempty(token),continue;end
    patientIDs(end+1,1)=string(upper(token{1})); %#ok<SAGROW>
    patientFolders(end+1,1)=string(fullfile(localBase,patients(k).name)); %#ok<SAGROW>
end
% Explicit fallback to a simple N*** patient directory, if used.
for k=1:numel(patients)
    token=regexp(patients(k).name,'^(N[0-9]+)$','tokens','once','ignorecase');
    if isempty(token),continue;end
    pid=string(upper(token{1}));
    if ~any(patientIDs==pid)
        patientIDs(end+1,1)=pid; %#ok<SAGROW>
        patientFolders(end+1,1)=string(fullfile(localBase,patients(k).name)); %#ok<SAGROW>
    end
end
assert(~isempty(patientIDs), 'No matching N*** patient folders found under %s',localBase);
[~,order]=sort(str2double(erase(patientIDs,'N')));
patientIDs=patientIDs(order);
patientFolders=patientFolders(order);

fprintf('Found %d patient result folder(s) under C:.\n',numel(patientIDs));

%% 3. IMPORT ALL SIX STATES FOR EVERY VALID PATIENT
Patient=strings(0,1); State=strings(0,1);
Measured_T1=zeros(0,1); Simulated_T1=zeros(0,1);
Measured_T2=zeros(0,1); Simulated_T2=zeros(0,1);
Perturbed_T2=zeros(0,1);
Raw_Simulated_T1=zeros(0,1);Raw_Simulated_T2=zeros(0,1);
Raw_Perturbed_T2=zeros(0,1);
qcPatient=strings(0,1);qcSeries=strings(0,1);
qcRawSum=zeros(0,1);qcPlotSum=zeros(0,1);
qcRawMin=zeros(0,1);qcRawMax=zeros(0,1);
qcNegatives=zeros(0,1);qcAbove100=zeros(0,1);
qcAdjusted=false(0,1);
logPatient=strings(0,1); logStatus=strings(0,1); logDetail=strings(0,1);

for i=1:numel(patientIDs)
    pid=char(patientIDs(i));
    patientDir=char(patientFolders(i));
    xlsx=fullfile(patientDir,'Integrated_Lambda6_ApproachB_RunnerOnly', ...
        [pid '_IntegratedLambda6_Results.xlsx']);
    logPatient(end+1,1)=string(pid); %#ok<SAGROW>
    if ~isfile(xlsx)
        logStatus(end+1,1)="Missing workbook"; %#ok<SAGROW>
        logDetail(end+1,1)=string(xlsx); %#ok<SAGROW>
        fprintf('[%d/%d] %s: workbook missing, skipping.\n',i,numel(patientIDs),pid);
        continue;
    end
    try
        fit=readtable(xlsx,'Sheet','Real_Time_Fit_Check');
        guide=readtable(xlsx,'Sheet','Perturbed_T2_Guide');

        requiredFit=[{'Time'},strcat(states,'_Observed'),strcat(states,'_Model')];
        requiredGuide={'CellType','Measured_T2','Guided_T2'};
        assert(all(ismember(requiredFit,fit.Properties.VariableNames)), ...
            'Missing columns in Real_Time_Fit_Check');
        assert(all(ismember(requiredGuide,guide.Properties.VariableNames)), ...
            'Missing columns in Perturbed_T2_Guide');
        time=double(fit.Time);
        assert(sum(abs(time-1)<1e-8)==1 && sum(abs(time-2)<1e-8)==1, ...
            'Expected exactly one measured T1 row and one T2 row');
        r1=find(abs(time-1)<1e-8,1);
        r2=find(abs(time-2)<1e-8,1);
        guideLabels=string(guide.CellType);
        assert(numel(unique(lower(guideLabels)))==numel(guideLabels), ...
            'Duplicate CellType entries in guide sheet');

        % Read all six states into temporary arrays so partial patients do
        % not contaminate the cohort if any one value is unavailable.
        m1=nan(6,1); s1=nan(6,1); m2=nan(6,1); s2=nan(6,1); g2=nan(6,1);
        for j=1:6
            state=states{j};
            m1(j)=double(fit{r1,[state '_Observed']});
            s1(j)=double(fit{r1,[state '_Model']});
            m2(j)=double(fit{r2,[state '_Observed']});
            s2(j)=double(fit{r2,[state '_Model']});
            ix=find(strcmpi(strtrim(guideLabels),state));
            assert(numel(ix)==1,'Expected exactly one %s row in guide sheet',state);
            g2(j)=double(guide{ix,'Guided_T2'});
            guideMeasured=double(guide{ix,'Measured_T2'});
            assert(abs(guideMeasured-m2(j))<0.02, ...
                'Measured T2 mismatch between workbook sheets for %s',state);
        end
        assert(all(isfinite([m1;s1;m2;s2;g2])), ...
            'One or more values are NaN/Inf');

        % Preserve original workbook values (do not overwrite source data).
        raw1=s1;raw2=s2;rawGuide=g2;
        if NORMALIZE_FOR_PLOT
            s1=close_composition(raw1,pid,'Simulated T1');
            s2=close_composition(raw2,pid,'Simulated T2');
            g2=close_composition(rawGuide,pid,'Perturbed T2');
        end
        seriesNames={'Measured T1','Measured T2','Simulated T1', ...
                     'Simulated T2','Perturbed T2'};
        rawVectors={m1,m2,raw1,raw2,rawGuide};
        plotVectors={m1,m2,s1,s2,g2};
        for q=1:numel(seriesNames)
            rv=rawVectors{q};pv=plotVectors{q};
            qcPatient(end+1,1)=string(pid); %#ok<AGROW>
            qcSeries(end+1,1)=string(seriesNames{q}); %#ok<AGROW>
            qcRawSum(end+1,1)=sum(rv); %#ok<AGROW>
            qcPlotSum(end+1,1)=sum(pv); %#ok<AGROW>
            qcRawMin(end+1,1)=min(rv); %#ok<AGROW>
            qcRawMax(end+1,1)=max(rv); %#ok<AGROW>
            qcNegatives(end+1,1)=sum(rv<0); %#ok<AGROW>
            qcAbove100(end+1,1)=sum(rv>100); %#ok<AGROW>
            qcAdjusted(end+1,1)=any(abs(rv-pv)>1e-7); %#ok<AGROW>
        end
        if abs(sum(m1)-100)>COMPOSITION_TOLERANCE || ...
           abs(sum(m2)-100)>COMPOSITION_TOLERANCE
            warning('%s: measured T1/T2 compositions do not sum to 100 (%.3f / %.3f).', ...
                pid,sum(m1),sum(m2));
        end

        Patient=[Patient;repmat(string(pid),6,1)]; %#ok<AGROW>
        State=[State;string(states(:))]; %#ok<AGROW>
        Measured_T1=[Measured_T1;m1]; %#ok<AGROW>
        Simulated_T1=[Simulated_T1;s1]; %#ok<AGROW>
        Measured_T2=[Measured_T2;m2]; %#ok<AGROW>
        Simulated_T2=[Simulated_T2;s2]; %#ok<AGROW>
        Perturbed_T2=[Perturbed_T2;g2]; %#ok<AGROW>
        Raw_Simulated_T1=[Raw_Simulated_T1;raw1]; %#ok<AGROW>
        Raw_Simulated_T2=[Raw_Simulated_T2;raw2]; %#ok<AGROW>
        Raw_Perturbed_T2=[Raw_Perturbed_T2;rawGuide]; %#ok<AGROW>
        logStatus(end+1,1)="Imported"; %#ok<SAGROW>
        logDetail(end+1,1)="Six cell populations"; %#ok<SAGROW>
        fprintf('[%d/%d] %s: imported six cell populations.\n',i,numel(patientIDs),pid);
    catch ME
        logStatus(end+1,1)="Skipped"; %#ok<SAGROW>
        logDetail(end+1,1)=string(ME.message); %#ok<SAGROW>
        warning('%s: %s',pid,ME.message);
    end
end

importLog=table(logPatient,logStatus,logDetail, ...
    'VariableNames',{'Patient','Status','Detail'});
writetable(importLog,fullfile(outputDir,'Import_Log.csv'));
assert(~isempty(Patient),'No valid patient worksheets found. See Import_Log.csv.');

T=table(Patient,State,Measured_T1,Simulated_T1,Measured_T2, ...
    Simulated_T2,Perturbed_T2,Raw_Simulated_T1,Raw_Simulated_T2,Raw_Perturbed_T2);
writetable(T,fullfile(outputDir,'Combined_Patient_Level_Data.csv'));

CompositionQC=table(qcPatient,qcSeries,qcRawSum,qcPlotSum, ...
    qcRawMin,qcRawMax,qcNegatives,qcAbove100,qcAdjusted, ...
    'VariableNames',{'Patient','Series','RawTotalPercent','PlottedTotalPercent', ...
    'RawMinimum','RawMaximum','CountBelowZero','CountAbove100','WasAdjusted'});
writetable(CompositionQC,fullfile(outputDir,'Composition_Quality_Control.csv'));
problemCount=sum(CompositionQC.CountAbove100>0 | CompositionQC.CountBelowZero>0);
adjustedCount=sum(CompositionQC.WasAdjusted);
fprintf('Composition QC: %d series out of bounds; %d normalized for plotting.\n', ...
    problemCount,adjustedCount);

%% 4. SUMMARY METRICS: ONE ROW PER PLOT + PER-CELL-STATE QC
comparisonNames={ ...
    'Measured T1 vs Simulated T1', ...
    'Measured T2 vs Simulated T2', ...
    'Measured T2 vs Perturbed T2'};
xSets={Measured_T1,Measured_T2,Measured_T2};
ySets={Simulated_T1,Simulated_T2,Perturbed_T2};
fileNames={ ...
    'Combined_Measured_T1_vs_Simulated_T1', ...
    'Combined_Measured_T2_vs_Simulated_T2', ...
    'Combined_Measured_T2_vs_Perturbed_T2'};

Metric_Comparison=strings(0,1);Metric_State=strings(0,1);
Count=zeros(0,1);Rsquared=zeros(0,1);RMSE=zeros(0,1);MAE=zeros(0,1);Bias=zeros(0,1);
for p=1:3
    for s=0:6
        if s==0
            ix=true(height(T),1);label="All six cell types";
        else
            ix=(State==states{s});label=string(states{s});
        end
        x=xSets{p}(ix);y=ySets{p}(ix);
        [r2,rmse,mae,bias,n]=calc_agreement(x,y);
        Metric_Comparison(end+1,1)=string(comparisonNames{p}); %#ok<AGROW>
        Metric_State(end+1,1)=label; %#ok<AGROW>
        Count(end+1,1)=n; %#ok<AGROW>
        Rsquared(end+1,1)=r2; %#ok<AGROW>
        RMSE(end+1,1)=rmse; %#ok<AGROW>
        MAE(end+1,1)=mae; %#ok<AGROW>
        Bias(end+1,1)=bias; %#ok<AGROW>
    end
end
Metrics=table(Metric_Comparison,Metric_State,Count,Rsquared,RMSE,MAE,Bias);
writetable(Metrics,fullfile(outputDir,'Combined_Agreement_Metrics.csv'));

% Separate raw-output agreement metrics (never conflate with normalized plots).
rawYSets={Raw_Simulated_T1,Raw_Simulated_T2,Raw_Perturbed_T2};
Raw_Rsquared=nan(3,1);Raw_RMSE=nan(3,1);Raw_MAE=nan(3,1);
Raw_Bias=nan(3,1);Raw_Count=zeros(3,1);
for p=1:3
    [Raw_Rsquared(p),Raw_RMSE(p),Raw_MAE(p),Raw_Bias(p),Raw_Count(p)]= ...
        calc_agreement(xSets{p},rawYSets{p});
end
RawMetrics=table(string(comparisonNames(:)),Raw_Count,Raw_Rsquared, ...
    Raw_RMSE,Raw_MAE,Raw_Bias, ...
    'VariableNames',{'Comparison','Count','R2_Raw','RMSE_Raw','MAE_Raw','Bias_Raw'});
writetable(RawMetrics,fullfile(outputDir,'Raw_Unnormalized_Agreement_Metrics.csv'));

%% 5. THREE PUBLICATION-STYLE INDIVIDUAL SCATTER FIGURES
if SHOW_FIGURES,vis='on';else,vis='off';end
nPatients=numel(unique(Patient));
for p=1:3
    f=figure('Color','w','Visible',vis,'Position',[70 70 1020 900]);
    ax=axes('Parent',f,'Position',[0.13 0.12 0.66 0.73]);
    draw_scatter(ax,xSets{p},ySets{p},State,states,stateColors,true);
    switch p
        case 1
            xlabel(ax,'Measured T1 (%)');ylabel(ax,'Simulated T1 (%)');
        case 2
            xlabel(ax,'Measured T2 (%)');ylabel(ax,'Simulated T2 (%)');
        case 3
            xlabel(ax,'Measured T2 (%)');ylabel(ax,'Perturbed T2 (%)');
    end
    [r2,rmse]=calc_agreement(xSets{p},ySets{p});
    title(ax,sprintf('%s (R^2 = %.3f)',comparisonNames{p},r2), ...
        'FontWeight','bold','FontSize',16);
    % R^2 and RMSE are calculated from the VALUES ACTUALLY PLOTTED.
    % Original unnormalized values remain in Combined_Patient_Level_Data.csv.
    fprintf('%s: n=%d patients, RMSE=%.3f.\n',comparisonNames{p},nPatients,rmse);
    safe_export(f,outputDir,fileNames{p},PNG_DPI,EXPORT_PDF);
    close(f);
end

%% 6. OPTIONAL 3-PANEL COMBINED FIGURE FOR THE MANUSCRIPT
if PLOT_COMBINED_THREE_PANEL
    f=figure('Color','w','Visible',vis,'Position',[50 50 1780 620]);
    lay=tiledlayout(f,1,3,'Padding','loose','TileSpacing','loose');
    shortTitles={'A | T1 agreement','B | T2 agreement','C | T2 guide perturbation'};
    for p=1:3
        ax=nexttile(lay);
        draw_scatter(ax,xSets{p},ySets{p},State,states,stateColors,false);
        if p==1, xlabel(ax,'Measured T1 (%)');ylabel(ax,'Simulated T1 (%)');end
        if p==2, xlabel(ax,'Measured T2 (%)');ylabel(ax,'Simulated T2 (%)');end
        if p==3, xlabel(ax,'Measured T2 (%)');ylabel(ax,'Perturbed T2 (%)');end
        [r2,~]=calc_agreement(xSets{p},ySets{p});
        title(ax,sprintf('%s | R^2 = %.3f',shortTitles{p},r2),'FontSize',12);
    end
    sgtitle(lay,sprintf('Chemotherapy + Immunotherapy | Integrated-lambda model agreement (n = %d patients)',nPatients), ...
        'FontWeight','bold','FontSize',17);
    safe_export(f,outputDir,'Combined_Three_Panel_Model_Agreement',PNG_DPI,EXPORT_PDF);
    close(f);
end

fprintf('\nCompleted combined plots for %d patients (%d state observations).\n', ...
    nPatients,height(T));
fprintf('Local output: %s\n',outputDir);
disp(Metrics(Metrics.Metric_State=="All six cell types",:));

%% 7. OPTIONAL COPY COMPLETED LOCAL RESULTS TO V: (NO NETWORK INPUTS)
if MIRROR_TO_V
    if ~isfolder('V:\')
        warning('V: not accessible. All results safely saved to C:.');
    else
        remoteDir=fullfile(remoteBase,outputFolderName);
        try
            if ~isfolder(remoteDir),mkdir(remoteDir);end
            entries=dir(outputDir);
            for k=1:numel(entries)
                item=entries(k);
                if item.isdir || endsWith(item.name,'.incomplete_copy'),continue;end
                src=fullfile(outputDir,item.name);
                dst=fullfile(remoteDir,item.name);
                tempDst=[dst '.incomplete_copy'];
                [ok,msg]=copyfile(src,tempDst,'f');
                assert(ok,'V: copy failed (%s): %s',item.name,msg);
                a=dir(src);b=dir(tempDst);
                assert(~isempty(b)&&a.bytes==b.bytes, ...
                    'V: copy size mismatch: %s',item.name);
                [ok,msg]=movefile(tempDst,dst,'f');
                assert(ok,'Could not finalize copy of %s: %s',item.name,msg);
            end
            fprintf('V: backup completed: %s\n',remoteDir);
        catch ME
            warning('V: backup interrupted. C: results are complete: %s',ME.message);
        end
    end
end

%% LOCAL FUNCTIONS
function [r2,rmse,mae,bias,n]=calc_agreement(x,y)
    valid=isfinite(x)&isfinite(y);
    x=double(x(valid));y=double(y(valid));n=numel(x);
    if n==0,r2=NaN;rmse=NaN;mae=NaN;bias=NaN;return;end
    error=y-x;
    rmse=sqrt(mean(error.^2));mae=mean(abs(error));bias=mean(error);
    sst=sum((x-mean(x)).^2);
    if n<2||sst<=0,r2=NaN;else,r2=1-sum(error.^2)/sst;end
end

function draw_scatter(ax,x,y,State,states,colors,showLegend)
    hold(ax,'on');
    % Exactly 0-100% for six-state compositional proportions.
    upperLim=100;
    assert(all(x(isfinite(x))>=-1e-6 & x(isfinite(x))<=100+1e-6) && ...
           all(y(isfinite(y))>=-1e-6 & y(isfinite(y))<=100+1e-6), ...
           ['Plot contains percentages outside 0-100. ', ...
            'Check Composition_Quality_Control.csv or set NORMALIZE_FOR_PLOT=true.']);
    plot(ax,[0 upperLim],[0 upperLim],'k--','LineWidth',1.5, ...
        'HandleVisibility','off');
    handles=gobjects(1,numel(states));
    for j=1:numel(states)
        keep=(State==states{j})&isfinite(x)&isfinite(y);
        handles(j)=scatter(ax,x(keep),y(keep),48,colors(j,:), ...
            'filled','MarkerFaceAlpha',0.85,'DisplayName',states{j});
    end
    xlim(ax,[0 upperLim]);ylim(ax,[0 upperLim]);axis(ax,'square');
    ticks=0:10:upperLim;xticks(ax,ticks);yticks(ax,ticks);
    set(ax,'FontName','Arial','FontSize',12,'FontWeight','bold', ...
        'LineWidth',1.2,'TickDir','out');
    grid(ax,'on');box(ax,'on');ax.GridAlpha=.18;
    if showLegend
        legend(ax,handles,states,'Location','eastoutside', ...
            'FontSize',11,'Box','off');
    end
end

function safe_export(fig,folder,name,dpi,pdfFlag)
    % No partial PNG is ever treated as completed output.
    temp=fullfile(folder,[name '_partial.png']);
    target=fullfile(folder,[name '.png']);
    exportgraphics(fig,temp,'Resolution',dpi);
    d=dir(temp);
    assert(~isempty(d)&&d.bytes>1000,'Invalid rendered PNG: %s',name);
    [ok,msg]=movefile(temp,target,'f');
    assert(ok,'PNG finalization failed for %s: %s',name,msg);
    if pdfFlag
        temp=fullfile(folder,[name '_partial.pdf']);
        target=fullfile(folder,[name '.pdf']);
        exportgraphics(fig,temp,'ContentType','vector');
        [ok,msg]=movefile(temp,target,'f');
        assert(ok,'PDF finalization failed for %s: %s',name,msg);
    end
end

%% LOCAL FUNCTION: CLOSE SIX CELL PERCENTAGES TO THE SIMPLEX
function normalized=close_composition(raw,patientID,seriesName)
    raw=double(raw(:));
    assert(numel(raw)==6 && all(isfinite(raw)), ...
        '%s %s: expected six finite values',patientID,seriesName);
    % Numerical ODE outputs can exceed 100 or become negative because the
    % state equations do not impose a shared six-population total.
    positive=max(raw,0);
    total=sum(positive);
    assert(total>1e-12, ...
        '%s %s: cannot normalize an all-zero/nonpositive composition', ...
        patientID,seriesName);
    normalized=100*positive/total;
    % Correct floating-point residual so all six states sum to 100 exactly.
    [~,peak]=max(normalized);
    normalized(peak)=normalized(peak)+(100-sum(normalized));
    normalized=max(0,min(100,normalized));
    if any(abs(normalized-raw)>1e-7)
        fprintf('%s | %s: raw sum %.3f%% -> plotted sum %.3f%%; raw range [%.3f, %.3f]%%.\n', ...
            patientID,seriesName,sum(raw),sum(normalized),min(raw),max(raw));
    end
end

