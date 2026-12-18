%% ========================================================================
% STACKED PATIENT MODEL DYNAMICS | NO Tx LINE | NO GRID LINES
% Updated from Patient_Stalked_Model_dynamics_plot.m
%
% LOCAL SOURCE (C:) for each N***_Model_plus_Psuedo patient:
%   Integrated_Lambda6_ApproachB_RunnerOnly\N***_IntegratedLambda6_Results.xlsx
%   Worksheet: PE_Full_Dynamics (Time, CC, Treg, Teff, M, EC, F)
%
% LOCAL OUTPUT:
%   Patients_Model_Analysis\Stacked_State_Dynamics_All_Patients_IntegratedLambda6
% OPTIONAL BACKUP: same relative directory on mapped V: drive.
%
% A stacked 100% plot is COMPOSITIONAL POSTPROCESSING, not a change to the
% original fitted ODEs. Raw trajectories and composition QC are retained.
% ========================================================================
clear; clc; close all;

%% 1. CONFIGURATION
localBase = ['C:\AMIGO_LOCAL\AMIGO2_R2019c\IMC_BC_Analysis\' ...
    'Chemotherapy\Identifiability_Analysis_for_T0_T1\Patients_Model_Analysis'];
remoteBase = ['V:\dkmarri\Mathematical_Model\AMIGO2_R2019c\' ...
    'AMIGO2_R2019c\IMC_BC_Analysis\Chemotherapy\' ...
    'Identifiability_Analysis_for_T0_T1\Patients_Model_Analysis'];

outputFolder = 'Stacked_State_Dynamics_All_Patients_IntegratedLambda6';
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
assert(~isempty(ids),'No N*** patient result directories in %s.',localBase);
[~,order]=sort(str2double(erase(ids,'N')));
ids=ids(order);folders=folders(order);
fprintf('Discovered %d chemotherapy patient directories on C:.\n',numel(ids));

%% 3. READ NEW INTEGRATED-LAMBDA WORKBOOKS, PRODUCE EACH STACKED FIGURE
logPatient=strings(0,1);
logStatus=strings(0,1);
logDetail=strings(0,1);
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
    patientDir=char(folders(i));
    wb=fullfile(patientDir,'Integrated_Lambda6_ApproachB_RunnerOnly', ...
        [pid '_IntegratedLambda6_Results.xlsx']);
    logPatient(end+1,1)=string(pid); %#ok<AGROW>
    if ~isfile(wb)
        logStatus(end+1,1)="Missing workbook"; %#ok<AGROW>
        logDetail(end+1,1)=string(wb); %#ok<AGROW>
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

        name=[pid '_Stacked_State_Dynamics'];
        png=fullfile(outputDir,[name '.png']);
        validExisting=false;
        if isfile(png)
            metadata=dir(png);
            validExisting=metadata.bytes>=MIN_VALID_PNG_BYTES;
        end
        if SKIP_EXISTING_FIGURES && validExisting && ...
                (~EXPORT_PDF || isfile(fullfile(outputDir,[name '.pdf'])))
            logStatus(end+1,1)="Existing figure kept"; %#ok<AGROW>
            logDetail(end+1,1)=sprintf('%d valid time points',numel(t)); %#ok<AGROW>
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
        logStatus(end+1,1)="Saved"; %#ok<AGROW>
        logDetail(end+1,1)=sprintf('%d plotted time points',numel(t)); %#ok<AGROW>
        fprintf('[%d/%d] %s: stacked figure saved on C:.\n',i,numel(ids),pid);
    catch ME
        close all;
        logStatus(end+1,1)="Failed"; %#ok<AGROW>
        logDetail(end+1,1)=string(ME.message); %#ok<AGROW>
        warning('%s: %s',pid,ME.message);
    end
    % Save progress after each patient so an unexpected crash does not erase log.
    logTable=table(logPatient,logStatus,logDetail, ...
        'VariableNames',{'Patient','Status','Detail'});
    writetable(logTable,fullfile(outputDir,'Stacked_Import_Log.csv'));
end

%% 4. LOCAL QC + FINAL LOG
logTable=table(logPatient,logStatus,logDetail, ...
    'VariableNames',{'Patient','Status','Detail'});
writetable(logTable,fullfile(outputDir,'Stacked_Import_Log.csv'));
qc=table(qcPatient,qcRows,qcRawMin,qcRawMax,qcMaxSumDeviation, ...
    qcNegativeStates,qcOver100States,qcCorrectedRows,qcPlottedRows,qcNonpositiveRows, ...
    'VariableNames',{'Patient','InputTimeRows','MinRawCompositionSum', ...
    'MaxRawCompositionSum','MaxAbsoluteSumDeviationFrom100', ...
    'NegativeStateValues','StateValuesOver100','RowsRequiringCompositionCorrection', ...
    'PlottedTimeRows','DiscardedNonpositiveRows'});
writetable(qc,fullfile(outputDir,'Stacked_Composition_QC.csv'));
fprintf('\nSaved/kept %d patient figures; failed %d; missing workbooks %d.\n', ...
    sum(ismember(logTable.Status,["Saved","Existing figure kept"])), ...
    sum(logTable.Status=="Failed"),sum(logTable.Status=="Missing workbook"));
fprintf('LOCAL output: %s\n',outputDir);

%% 5. BEST-EFFORT COPY OF COMPLETED LOCAL FILES TO V:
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
    exportgraphics(fig,pngTmp,'Resolution',dpi);
    z=dir(pngTmp);
    assert(~isempty(z) && z.bytes>=1000,'Incomplete PNG: %s',name);
    [ok,msg]=movefile(pngTmp,png,'f');
    assert(ok,'PNG publish failed: %s',msg);
    if pdfFlag
        pdfTmp=fullfile(folder,[name '_partial.pdf']);
        pdf=fullfile(folder,[name '.pdf']);
        exportgraphics(fig,pdfTmp,'ContentType','vector');
        [ok,msg]=movefile(pdfTmp,pdf,'f');
        assert(ok,'PDF publish failed: %s',msg);
    end
end
