%% ========================================================================
% CHEMOIMMUNOTHERAPY MODEL DYNAMICS BY PATHOLOGICAL RESPONSE
% Place Combined_Lambda_Treatment_Response(6).xlsx beside this script.
% Master_Data supplies the Patient, Treatment and Response labels.
% The standalone stacked figures show equal-weight patient averages on a shared time grid.
%
% LOCAL SOURCE (C:) for each N***_Model_plus_Psuedo patient:
%   Integrated_Lambda6_ApproachB_RunnerOnly\N***_IntegratedLambda6_Results.xlsx
%   Worksheet: PE_Full_Dynamics (Time, CC, Treg, Teff, M, EC, F)
%
% LOCAL OUTPUT:
%   Patients_Model_Analysis\Chemoimmunotherapy_Response_Average_Dynamics_IntegratedLambda6
% OPTIONAL BACKUP: same relative directory on mapped V: drive.
%
% A stacked 100% plot is COMPOSITIONAL POSTPROCESSING, not a change to the
% original fitted ODEs. Raw trajectories and composition QC are retained.
% ========================================================================
clear; clc; close all;

%% 1. CONFIGURATION
localBase = ['C:\AMIGO_LOCAL\AMIGO2_R2019c\IMC_BC_Analysis\' ...
    'Chemotherapy_Immunotherapy\Identifiable_Analysis\Patients_Model_Analysis'];
remoteBase = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
    'AMIGO2_R2019c\IMC_BC_Analysis\Chemotherapy_Immunotherapy\' ...
    'Identifiable_Analysis\Patients_Model_Analysis'];

outputFolder = 'Chemoimmunotherapy_Response_Average_Dynamics_IntegratedLambda6';
PLOT_PER_PATIENT = false;   % Enable to also produce the original individual figures
GROUP_TIME_POINTS = 301;
MIRROR_TO_V = true;        % V: is backup only; missing network never aborts plot generation
EXPORT_PDF = false;      % Enable for vector PDF after PNG generation succeeds
PNG_DPI = 300;
SHOW_FIGURES = false;    % false reduces graphics workload in batch runs
SKIP_EXISTING_FIGURES = false;  % true to keep previously generated valid PNGs
MIN_VALID_PNG_BYTES = 1000;
NORMALIZE_TO_100 = true; % Composition adjustment for displayed STACKED plots only
NEGATIVE_TOLERANCE = 1e-6;
COMPOSITION_WARN_TOL = 0.5;   % Percentage-point deviation of raw sum from 100
SAVE_PER_PATIENT_DATA = false; % Optional CSVs with raw and displayed compositions

stateNames = {'CC','Treg','Teff','M','EC','F'};
stateColors = [ ...
    0.10 0.15 0.95; ... % CC
    0.95 0.25 0.75; ... % Treg
    0.00 0.85 0.90; ... % Teff
    0.10 0.90 0.10; ... % M
    0.35 0.15 0.45; ... % EC
    0.95 0.15 0.15];   % F

scriptDir = fileparts(mfilename('fullpath'));
labelWorkbook = fullfile(scriptDir,'Combined_Lambda_Treatment_Response.xlsx');
assert(isfile(labelWorkbook),'Response workbook not found: %s',labelWorkbook);
% The supplied workbook declares its used range as A1. Read the actual range explicitly.
labels = readtable(labelWorkbook,'Sheet','Master_Data','Range','A1:I148');
assert(all(ismember({'Patient','Treatment','Response'},labels.Properties.VariableNames)), ...
    'Master_Data must contain Patient, Treatment and Response.');
isChemoimmunotherapy = strcmpi(strtrim(string(labels.Treatment)),'Chemoimmunotherapy');
cohort = labels(isChemoimmunotherapy,:);
cohort.Patient = upper(strtrim(string(cohort.Patient)));
cohort.Response = upper(strtrim(string(cohort.Response)));
assert(all(~cellfun(@isempty,regexp(cellstr(cohort.Patient),'^N[0-9]+$','once'))), ...
    'Invalid chemoimmunotherapy patient ID in Master_Data.');
assert(numel(unique(cohort.Patient)) == height(cohort), ...
    'Duplicate chemoimmunotherapy patient IDs in Master_Data.');
assert(all(ismember(cohort.Response,["PCR","RD"])), ...
    'Chemoimmunotherapy response labels must be pCR or RD.');
assert(any(cohort.Response=="PCR") && any(cohort.Response=="RD"), ...
    'Master_Data must contain both chemoimmunotherapy response groups.');

assert(isfolder(localBase),'Local patient folder not found: %s',localBase);
outputDir = fullfile(localBase,outputFolder);
if ~isfolder(outputDir),mkdir(outputDir);end
if SHOW_FIGURES, vis='on';else,vis='off';end

%% 2. DISCOVER PATIENT DIRECTORIES (NOT RECURSIVE OLD WORKBOOKS)
d = dir(localBase);
d = d([d.isdir]);
ids = strings(0,1);
folders = strings(0,1);
for k = 1:numel(d)
    name = d(k).name;
    tok = regexp(name,'^(N[0-9]+)_{1,2}Model_plus_(?:Psuedo|Pseudo)$', ...
        'tokens','once','ignorecase');
    if isempty(tok)
        tok = regexp(name,'^(N[0-9]+)$','tokens','once','ignorecase');
    end
    if isempty(tok),continue;end
    pid = upper(string(tok{1}));
    assert(~any(ids==pid),'More than one directory matches patient %s.',char(pid));
    ids(end+1,1)=pid; %#ok<AGROW>
    folders(end+1,1)=string(fullfile(localBase,name)); %#ok<AGROW>
end
% Iterate over Excel patients so every missing result is visible in the log.
[hasFolder,folderIndex] = ismember(cohort.Patient,ids);
matchedFolders = strings(height(cohort),1);
matchedFolders(hasFolder) = folders(folderIndex(hasFolder));
ids = cohort.Patient;
folders = matchedFolders;
fprintf('Matched %d of %d Excel chemoimmunotherapy patients to result directories.\n', ...
    sum(hasFolder),height(cohort));

%% 3. READ MATCHED CHEMOIMMUNOTHERAPY TRAJECTORIES
patientTime = cell(height(cohort),1);
patientStates = cell(height(cohort),1);
logStatus = repmat("Pending",height(cohort),1);
logDetail = strings(height(cohort),1);
qcPatient=strings(0,1);
qcRows=zeros(0,1);
qcRawMin=zeros(0,1);
qcRawMax=zeros(0,1);
qcMaxSumDeviation=zeros(0,1);
qcNegativeStates=zeros(0,1);
qcOver100States=zeros(0,1);
qcCorrectedRows=zeros(0,1);
qcPlottedRows=zeros(0,1);
qcNonpositiveRows=zeros(0,1);

for i=1:numel(ids)
    pid=char(ids(i));
    if ~hasFolder(i)
        logStatus(i)="Missing patient directory";
        continue;
    end
    patientDir=char(folders(i));
    wb=fullfile(patientDir,'Integrated_Lambda6_ApproachB_RunnerOnly', ...
        [pid '_IntegratedLambda6_Results.xlsx']);
    if ~isfile(wb)
        logStatus(i)="Missing workbook";
        logDetail(i)=string(wb);
        fprintf('[%d/%d] %s: workbook not found.\n',i,numel(ids),pid);
        continue;
    end
    try
        D=readtable(wb,'Sheet','PE_Full_Dynamics');
        required=[{'Time'},stateNames];
        assert(all(ismember(required,D.Properties.VariableNames)), ...
            'Missing Time or required state columns in PE_Full_Dynamics.');
        t=double(D.Time(:));
        X=double(D{:,stateNames});
        assert(size(X,2)==6 && numel(t)==size(X,1), ...
            'Invalid time/state dimensions.');
        assert(numel(t)>=3,'At least three trajectory time points are needed.');
        assert(all(isfinite(t)) && all(isfinite(X(:))), ...
            'Nonfinite source trajectory; inspect workbook.');
        [t,order]=sort(t);
        X=X(order,:);
        [t,uniqueIdx]=unique(t,'stable');
        X=X(uniqueIdx,:);
        assert(numel(t)>=3 && t(end)>t(1), 'Invalid trajectory time axis.');

        rawSum=sum(X,2);
        clippedX=max(X,0);
        clippedSum=sum(clippedX,2);
        valid=clippedSum>0 & isfinite(clippedSum);
        discarded=sum(~valid);
        assert(sum(valid)>=3,'Fewer than three valid positive-composition rows.');
        t=t(valid);
        rawX=X(valid,:);
        rawSum=rawSum(valid);
        clippedX=clippedX(valid,:);
        clippedSum=clippedSum(valid);

        if NORMALIZE_TO_100
            Xplot=100*bsxfun(@rdivide,clippedX,clippedSum);
        else
            Xplot=rawX;
        end
        assert(all(isfinite(Xplot(:))),'Displayed compositions contain NaN/Inf.');
        % Safeguard against tiny floating-point deviations in normalized values.
        if NORMALIZE_TO_100
            Xplot(:,end)=max(0,100-sum(Xplot(:,1:end-1),2));
        end

        qcPatient(end+1,1)=string(pid); %#ok<AGROW>
        qcRows(end+1,1)=height(D); %#ok<AGROW>
        qcRawMin(end+1,1)=min(rawSum); %#ok<AGROW>
        qcRawMax(end+1,1)=max(rawSum); %#ok<AGROW>
        qcMaxSumDeviation(end+1,1)=max(abs(rawSum-100)); %#ok<AGROW>
        qcNegativeStates(end+1,1)=sum(rawX(:)<-NEGATIVE_TOLERANCE); %#ok<AGROW>
        qcOver100States(end+1,1)=sum(rawX(:)>100+NEGATIVE_TOLERANCE); %#ok<AGROW>
        qcCorrectedRows(end+1,1)=sum(abs(rawSum-100)>COMPOSITION_WARN_TOL | any(rawX < -NEGATIVE_TOLERANCE,2)); %#ok<AGROW>
        qcPlottedRows(end+1,1)=numel(t); %#ok<AGROW>
        qcNonpositiveRows(end+1,1)=discarded; %#ok<AGROW>
        if qcCorrectedRows(end)>0
            fprintf('%s: composition QC: %d time points differ > %.1f pp from 100%% (or contain negatives).\n', ...
                pid,qcCorrectedRows(end),COMPOSITION_WARN_TOL);
        end

        if SAVE_PER_PATIENT_DATA
            rawTable=array2table([t rawX], ...
                'VariableNames',[{'Time'},strcat(stateNames,'_Raw')]);
            plotTable=array2table(Xplot,'VariableNames',strcat(stateNames,'_Displayed'));
            writetable([rawTable plotTable],fullfile(outputDir,[pid '_Stacked_Trajectory_Data.csv']));
        end

        patientTime{i}=t;
        patientStates{i}=Xplot;
        logStatus(i)="Included";
        logDetail(i)=sprintf('%d valid time points',numel(t));
        if ~PLOT_PER_PATIENT
            continue;
        end

        name=[pid '_Stacked_State_Dynamics'];
        png=fullfile(outputDir,[name '.png']);
        validExisting=false;
        if isfile(png)
            metadata=dir(png);
            validExisting=metadata.bytes>=MIN_VALID_PNG_BYTES;
        end
        if SKIP_EXISTING_FIGURES && validExisting && ...
                (~EXPORT_PDF || isfile(fullfile(outputDir,[name '.pdf'])))
            logStatus(i)="Existing figure kept";
            logDetail(i)=sprintf('%d valid time points',numel(t));
            continue;
        end

        fig=figure('Visible',vis,'Color','w','Position',[100 100 1250 820]);
        ax=axes('Parent',fig,'Position',[0.09 0.17 0.72 0.70]);
        hold(ax,'on');
        h=area(ax,t,Xplot,'LineStyle','none');
        for j=1:6
            h(j).FaceColor=stateColors(j,:);
            h(j).FaceAlpha=0.90;
        end
        xlim(ax,[t(1) t(end)]);
        if NORMALIZE_TO_100
            ylim(ax,[0 100]);yticks(ax,0:20:100);
        else
            ylim(ax,[0 max(100,ceil(max(sum(Xplot,2))/10)*10)]);
        end
        ticks=[0 1 2];
        labels={'Baseline','On-treatment','Post-treatment'};
        mask=ticks>=t(1)-1e-10 & ticks<=t(end)+1e-10;
        xticks(ax,ticks(mask));xticklabels(ax,labels(mask));
        xlabel(ax,'Timepoints','FontWeight','bold','FontSize',14);
        ylabel(ax,'Cell-state composition (%)','FontWeight','bold','FontSize',14);
        title(ax,sprintf('%s | Model dynamics',pid), ...
            'FontSize',17,'FontWeight','bold','Interpreter','none');
        set(ax,'FontName','Arial','FontSize',12,'FontWeight','bold', ...
            'LineWidth',1.2,'Box','on','TickDir','out');
        grid(ax,'off'); % No dashed or dotted guide lines
        legend(ax,h,stateNames,'Location','eastoutside','FontSize',12, ...
            'FontWeight','bold','Interpreter','none');
        if NORMALIZE_TO_100
            annotation(fig,'textbox',[0.09 0.045 0.82 0.055], ...
                'String','Displayed proportions renormalized to sum to 100% at each time point; fitted ODE parameters unchanged', ...
                'EdgeColor','none','HorizontalAlignment','center','FontSize',10);
        end
        safe_figure_export(fig,outputDir,name,PNG_DPI,EXPORT_PDF);
        close(fig);
        logStatus(i)="Saved";
        logDetail(i)=sprintf('%d plotted time points',numel(t));
        fprintf('[%d/%d] %s: stacked figure saved on C:.\n',i,numel(ids),pid);
    catch ME
        close all;
        logStatus(i)="Failed";
        logDetail(i)=string(ME.message);
        warning('%s: %s',pid,ME.message);
    end
end

%% 4. LOCAL QC + FINAL LOG
included = ~cellfun('isempty',patientStates);
responseDisplay = cohort.Response;
responseDisplay(responseDisplay=="PCR") = "pCR";
logTable=table(ids,responseDisplay,included,logStatus,logDetail, ...
    'VariableNames',{'Patient','Response','IncludedInMean','Status','Detail'});
writetable(logTable,fullfile(outputDir,'Stacked_Import_Log.csv'));
qc=table(qcPatient,qcRows,qcRawMin,qcRawMax,qcMaxSumDeviation, ...
    qcNegativeStates,qcOver100States,qcCorrectedRows,qcPlottedRows,qcNonpositiveRows, ...
    'VariableNames',{'Patient','InputTimeRows','MinRawCompositionSum', ...
    'MaxRawCompositionSum','MaxAbsoluteSumDeviationFrom100', ...
    'NegativeStateValues','StateValuesOver100','RowsRequiringCompositionCorrection', ...
    'PlottedTimeRows','DiscardedNonpositiveRows'});
writetable(qc,fullfile(outputDir,'Stacked_Composition_QC.csv'));
%% 5. AVERAGE THE PATIENT TRAJECTORIES AND EXPORT A FIGURE FOR EACH RESPONSE GROUP
groupNames = ["pCR","RD"];
nExpected = zeros(1,2);
nIncluded = zeros(1,2);
for g = 1:2
    inGroup = responseDisplay==groupNames(g);
    nExpected(g) = sum(inGroup);
    nIncluded(g) = sum(inGroup & included);
    fprintf('%s: %d of %d Excel patients included in the mean.\n', ...
        char(groupNames(g)),nIncluded(g),nExpected(g));
end
if any(~included)
    warning('%d Excel chemoimmunotherapy patients have no usable trajectory. See %s.', ...
        sum(~included),fullfile(outputDir,'Stacked_Import_Log.csv'));
end
assert(all(nIncluded>0),'Both response groups need at least one valid trajectory.');

% Use the overlapping time interval so every patient contributes at every time.
firstTime = max(cellfun(@(t) t(1),patientTime(included)));
lastTime = min(cellfun(@(t) t(end),patientTime(included)));
assert(lastTime>firstTime,'Matched patient trajectories have no common time interval.');
visitTimes = [0 1 2];
visitLabels = {'Baseline','On-treatment','Post-treatment'};
inRange = visitTimes>=firstTime & visitTimes<=lastTime;
commonTime = unique([linspace(firstTime,lastTime,GROUP_TIME_POINTS),visitTimes(inRange)]).';

meanTables = cell(2,1);
groupMeans = cell(2,1);
maxStack = 100;
for g = 1:2
    groupIndices = find(included & responseDisplay==groupNames(g));
    groupSum = zeros(numel(commonTime),numel(stateNames));
    for i = groupIndices.'
        groupSum = groupSum + interp1(patientTime{i},patientStates{i},commonTime,'linear');
    end
    groupMean = groupSum / nIncluded(g);
    groupMeans{g} = groupMean;
    meanTables{g} = [table(commonTime,repmat(groupNames(g),numel(commonTime),1), ...
        repmat(nIncluded(g),numel(commonTime),1), ...
        'VariableNames',{'Time','Response','NPatients'}), ...
        array2table(groupMean,'VariableNames',stateNames)];
    maxStack = max(maxStack,max(sum(groupMean,2)));

end

for g = 1:2
    fig = figure('Visible',vis,'Color','w','Position',[100 100 960 620]);
    ax = axes('Parent',fig,'Position',[0.13 0.15 0.70 0.74]);
    h = area(ax,commonTime,groupMeans{g},'LineStyle','none');
    for j = 1:numel(stateNames)
        h(j).FaceColor = stateColors(j,:);
        h(j).FaceAlpha = 0.90;
    end
    xlim(ax,[firstTime lastTime]);
    xticks(ax,visitTimes(inRange));
    xticklabels(ax,visitLabels(inRange));
    if ~any(inRange)
        xticks(ax,'auto');
    end
    xtickangle(ax,0);
    xlabel(ax,'Model time','FontWeight','bold');
    ylabel(ax,'Mean cell-state composition (%)','FontWeight','bold');
    title(ax,sprintf('Chemoimmunotherapy | %s (n = %d)',char(groupNames(g)),nIncluded(g)), ...
        'FontSize',16,'FontWeight','bold');
    set(ax,'FontName','Arial','FontSize',12,'FontWeight','bold', ...
        'LineWidth',1.2,'Box','on','TickDir','out');
    grid(ax,'off');
    ylim(ax,[0 ceil(maxStack/10)*10]);
    if NORMALIZE_TO_100
        ylim(ax,[0 100]);
        yticks(ax,0:20:100);
    end
    legend(ax,h,stateNames,'Location','eastoutside','Interpreter','none', ...
        'FontWeight','bold');
    name = ['Chemoimmunotherapy_Response_Average_Dynamics_' char(groupNames(g))];
    safe_figure_export(fig,outputDir,name,PNG_DPI,EXPORT_PDF);
    if ~SHOW_FIGURES
        close(fig);
    end
end
writetable(vertcat(meanTables{:}),fullfile(outputDir,'Chemoimmunotherapy_Response_Mean_Trajectories.csv'));
fprintf('LOCAL output: %s\n',outputDir);

%% 6. BEST-EFFORT COPY OF COMPLETED LOCAL FILES TO V:
if MIRROR_TO_V
    if ~isfolder('V:\')
        warning('Mapped V: is not available. Local results are safe on C:.');
    else
        remoteDir=fullfile(remoteBase,outputFolder);
        try
            if ~isfolder(remoteDir),mkdir(remoteDir);end
            listing=dir(outputDir);
            for k=1:numel(listing)
                item=listing(k);
                if item.isdir || contains(item.name,'_partial.') || ...
                        endsWith(item.name,'.incomplete_copy')
                    continue;
                end
                src=fullfile(outputDir,item.name);
                dst=fullfile(remoteDir,item.name);
                tempDst=[dst '.incomplete_copy'];
                % Skip unchanged backups to reduce V: traffic and disconnection risk.
                if isfile(dst)
                    original=dir(src);existing=dir(dst);
                    if original.bytes==existing.bytes,continue;end
                end
                [ok,msg]=copyfile(src,tempDst,'f');
                assert(ok,'Failed to copy %s: %s',item.name,msg);
                a=dir(src);b=dir(tempDst);
                assert(~isempty(b) && a.bytes==b.bytes, ...
                    'Remote copy size verification failed for %s',item.name);
                [ok,msg]=movefile(tempDst,dst,'f');
                assert(ok,'Failed to finalize remote file %s: %s',item.name,msg);
            end
            fprintf('V: backup completed: %s\n',remoteDir);
        catch ME
            warning('V: backup deferred; all C: outputs remain intact: %s',ME.message);
        end
    end
end

%% LOCAL HELPER
function safe_figure_export(fig,folder,name,dpi,pdfFlag)
    pngTmp=fullfile(folder,[name '_partial.png']);
    png=fullfile(folder,[name '.png']);
    if exist('exportgraphics','file')
        exportgraphics(fig,pngTmp,'Resolution',dpi);
    else
        print(fig,pngTmp,'-dpng',sprintf('-r%d',dpi));
    end
    z=dir(pngTmp);
    assert(~isempty(z) && z.bytes>=1000,'Incomplete PNG: %s',name);
    [ok,msg]=movefile(pngTmp,png,'f');
    assert(ok,'PNG publish failed: %s',msg);
    if pdfFlag
        pdfTmp=fullfile(folder,[name '_partial.pdf']);
        pdf=fullfile(folder,[name '.pdf']);
        if exist('exportgraphics','file')
            exportgraphics(fig,pdfTmp,'ContentType','vector');
        else
            print(fig,pdfTmp,'-dpdf','-painters','-bestfit');
        end
        [ok,msg]=movefile(pdfTmp,pdf,'f');
        assert(ok,'PDF publish failed: %s',msg);
    end
end
