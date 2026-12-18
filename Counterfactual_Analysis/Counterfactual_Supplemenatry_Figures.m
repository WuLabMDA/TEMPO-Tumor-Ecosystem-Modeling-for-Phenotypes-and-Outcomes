%% TEMPO | SUPPLEMENTARY FIGURES ONLY - NO REOPTIMIZATION
% This entry point reads an ALREADY COMPLETED counterfactual run.
% Set completedRunFolder to that run's exact path. No patient fitting or
% counterfactual fmincon calls occur. All results are generated from saved O.
% Requires MATLAB with the same graphics support as the primary script.
clc;
close all;
completedRunFolder = 'C:\AMIGO_LOCAL\AMIGO2_R2019c\IMC_BC_Analysis\Counterfactual_Analysis\IntegratedLambda_FourRule_TwoScenarios_20261116_140735993';
assert(isfolder(completedRunFolder), ...
    'Set completedRunFolder to an EXISTING completed analysis run.');
matFile=fullfile(completedRunFolder,'Counterfactual_Population.mat');
validatedFile=fullfile(completedRunFolder,'Validated_Patient_Models.mat');
assert(isfile(matFile) && isfile(validatedFile), ...
    'Completed-run MAT and validated-patient MAT files are both required.');
a=load(matFile,'O','reference','cfg','report','optimizationReport','pairedTable');
b=load(validatedFile,'D');
required={'O','reference','cfg','report','optimizationReport','pairedTable'};
assert(all(isfield(a,required)) && isfield(b,'D'), ...
    'Missing saved fields. Use a fully completed original counterfactual run.');
O=a.O;reference=a.reference;cfg=a.cfg;report=a.report;
optimizationReport=a.optimizationReport;pairedTable=a.pairedTable;D=b.D;
assert(~isempty(O) && ~isempty(D),'No results available to plot.');
cfg.supplementaryDPI = 450;
cfg.makePosthocThresholdAudit = true;
fprintf('Supplementary export only; %d returned patient-scenario cases.\n',numel(O));
plot_manuscript_supplementary(O,reference,D,report, ...
    optimizationReport,pairedTable,cfg,completedRunFolder);
fprintf('Supplementary figures saved in %s\n', ...
    fullfile(completedRunFolder,'Supplementary_Figures'));

%% LOCAL FUNCTIONS
%% ========================================================================
% MANUSCRIPT SUPPLEMENT: standalone, patient-grounded PNG + vector PDF
% Supplementary_Figures/S1...S8. No parameter fitting or optimization.
% ========================================================================
function plot_manuscript_supplementary(O,reference,D,report,attempts,P,cfg,runDir)
    folder=fullfile(runDir,'Supplementary_Figures');
    ensure_output_folder(folder);
    plotCfg=cfg; plotCfg.figureDPI=cfg.supplementaryDPI;
    palette=scenario_palette();
    sg=zeros(numel(O),1);
    for i=1:numel(O)
        sg(i)=supp_group(O(i).Treatment,O(i).Scenario);
    end
    success=logical([O.MeetsCriteria]') & logical([O.SearchConverged]');
    % Folder structure is stable and ordered to correspond to figure legends.
    for j=1:8
        ensure_output_folder(fullfile(folder,sprintf('S%d',j)));
    end
    fid=fopen(fullfile(folder,'SUPPLEMENTARY_FIGURE_GUIDE.txt'),'w');
    assert(fid>=0,'Cannot create supplementary figure guide.');
    fprintf(fid,['Supplementary figure collection (each panel separate, PNG and vector PDF)\n' ...
        'S1 Cross-treatment individual trajectory proximity and cancer endpoint\n' ...
        'S2 Four six-cell patient examples; original RD, candidate, fixed pCR donor\n' ...
        'S3 Within-patient targeting overlap and paired perturbation burden\n' ...
        'S4 Frequency, magnitude and direction of selected integrated-lambda shifts\n' ...
        'S5 Four-rule audit, all-attempt outcomes and nonbinding cell diagnostics\n' ...
        'S6 Cohort exclusions and shared pCR reference calibration\n' ...
        'S7 Exploratory consensus-phenotype feasibility (if labels available)\n' ...
        'S8 FIXED-CANDIDATE threshold reassessment (NO reoptimization)\n' ...
        'C = chemotherapy; CI = chemoimmunotherapy.\n' ...
        'All patient models and treatments remain unchanged across targets.\n' ...
        'Four rules: donor neighborhood, no distance worsening, >=10%% CC T2\n' ...
        ' reduction, no CC T1-T2 AUC increase. Solver convergence also required.\n' ...
        'Six-cell level/slope diagnostics are never acceptance conditions.\n' ...
        'Candidate changes are to integrated theta; fixed phase contrasts remain.\n' ...
        'Relative states are percentages and not absolute cancer burden.\n' ...
        'All success denominators: attempted eligible RD cases (including failures).\n' ...
        'No prospective, causal or clinical pCR conversion inference is supported.\n']);
    fclose(fid);
    fprintf('\nExporting autonomous supplementary panels to: %s\n',folder);
    % Per-panel isolation: one unsuccessful graphic cannot suppress others.
    jobs={@()supp_S1(O,sg,palette,plotCfg,folder), ...
          @()supp_S2(O,sg,success,reference,palette,plotCfg,folder), ...
          @()supp_S3(P,palette,plotCfg,folder), ...
          @()supp_S4(O,sg,success,palette,plotCfg,folder), ...
          @()supp_S5(O,sg,success,attempts,palette,plotCfg,folder), ...
          @()supp_S6(D,report,reference,palette,plotCfg,folder), ...
          @()supp_S7(O,D,attempts,palette,plotCfg,folder), ...
          @()supp_S8(O,sg,reference,attempts,palette,plotCfg,folder)};
    for j=1:numel(jobs)
        try
            jobs{j}();
            fprintf(' Supplementary S%d: exported or documented.\n',j);
        catch ME
            warning('S%d supplementary figure failed: %s',j,ME.message);
            fn=fullfile(folder,sprintf('S%d',j),'EXPORT_ERROR.txt');
            fid=fopen(fn,'w');
            if fid>=0
                fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));
                fclose(fid);
            end
            close all;
        end
    end
end

function g=supp_group(arm,scenario)
    g=1+2*(string(arm)=="CI")+(string(scenario)=="Cross");
end

function supp_look(ax)
    set(ax,'FontName','Arial','FontSize',12,'LineWidth',1.05, ...
        'XColor',[.12 .14 .17],'YColor',[.12 .14 .17]);
    grid(ax,'on');box(ax,'off');
    ax.GridAlpha=.11;
end

function supp_export(f,folder,stem,cfg)
    set(f,'Color','w');
    export_cf_v2(f,folder,stem,cfg);
end

function supp_S1(O,sg,pal,cfg,root)
    folder=fullfile(root,'S1');
    A=O(sg==2 | sg==4); % cross-treatment only; within is Fig. 7C,D.
    if isempty(A),return;end
    arms=string({A.Treatment})'; ids=string({A.Patient})';
    order=[find(arms=="C");find(arms=="CI")];
    A=A(order); n=numel(A);
    ids=string({A.Patient})'; arms=string({A.Treatment})';
    lab=cellstr(ids+" ("+arms+")");
    orig=[A.DistanceOriginal]'./[A.TargetRadius]';
    cand=[A.DistanceCF]'./[A.TargetRadius]';
    cap=min(cfg.maxPlotDistanceRatio,max(1.5, ...
        empirical_quantile([orig;cand],cfg.plotDistancePercentile)));
    f=figure('Color','w','Position',[60 40 1080 max(760,19*n+140)]);
    ax=axes('Parent',f);hold(ax,'on');
    for j=1:n
        plot(ax,[min(orig(j),cap) min(cand(j),cap)],[j j],'-', ...
            'Color',[.78 .80 .82],'HandleVisibility','off');
    end
    h0=scatter(ax,min(orig,cap),1:n,34,pal(1,:),'filled');
    h1=scatter(ax,min(cand,cap),1:n,40,pal(2,:),'filled');
    hb=xline(ax,1,'--','Color',[.1 .43 .30],'LineWidth',1.5);
    for j=find(orig>cap | cand>cap)'
        text(ax,cap*.98,j,'>','HorizontalAlignment','right','FontSize',10);
    end
    xlim(ax,[0 cap*1.04]);ylim(ax,[.5 n+.5]);
    set(ax,'YDir','reverse','YTick',1:n,'YTickLabel',lab);
    xlabel(ax,sprintf('Trajectory distance / shared pCR radius (display capped at %.2f)',cap));
    title(ax,'S1A | Cross-treatment reference proximity');
    legend(ax,[h0 h1 hb],{'Original RD','Counterfactual candidate','Neighborhood boundary'}, ...
        'Location','southoutside','Orientation','horizontal');
    supp_look(ax);supp_export(f,folder,'S1A_Cross_Treatment_Proximity',cfg);

    orig=[A.CancerEndpointOriginal]';cand=[A.CancerEndpointCF]';
    limit=[A.CancerEndpointLimit]';
    f=figure('Color','w','Position',[60 40 1080 max(760,19*n+140)]);
    ax=axes('Parent',f);hold(ax,'on');
    for j=1:n
        plot(ax,[orig(j) cand(j)],[j j],'-','Color',[.78 .80 .82], ...
            'HandleVisibility','off');
    end
    h0=scatter(ax,orig,1:n,34,pal(1,:),'filled');
    h1=scatter(ax,cand,1:n,40,pal(2,:),'filled');
    hl=scatter(ax,limit,1:n,80,[.10 .45 .32],'|','LineWidth',2.2);
    xlim(ax,[0 max([orig;cand;limit;1])*1.08]);ylim(ax,[.5 n+.5]);
    set(ax,'YDir','reverse','YTick',1:n,'YTickLabel',lab);
    xlabel(ax,'Cancer-cell state at T2 (modeled percentage units)');
    title(ax,'S1B | Cross-treatment cancer-cell endpoint');
    legend(ax,[h0 h1 hl],{'Original RD','Counterfactual candidate','Patient-specific 10% reduction limit'}, ...
        'Location','southoutside','Orientation','horizontal');
    supp_look(ax);supp_export(f,folder,'S1B_Cross_Treatment_Cancer_Endpoint',cfg);
end

function supp_S2(O,sg,success,ref,pal,cfg,root) %#ok<INUSD>
    folder=fullfile(root,'S2');
    stateNames={'Cancer cells','Regulatory T cells','Effector T cells', ...
        'Macrophages','Endothelial cells','Fibroblasts'};
    chosen=table();
    for arm=["C","CI"]
        % Choose a MEDIAN-burden patient successful in both scenarios.
        % Avoid showcasing the easiest or most extreme successful case.
        idx=find(string({O.Treatment})==arm);
        uniqueIDs=unique(string({O(idx).Patient}),'stable');
        eligibleIDs=strings(0,1);scores=zeros(0,1);
        for id=uniqueIDs
            w=idx(find(string({O(idx).Patient})==id & ...
                string({O(idx).Scenario})=="Within",1));
            c=idx(find(string({O(idx).Patient})==id & ...
                string({O(idx).Scenario})=="Cross",1));
            if isempty(w)||isempty(c),continue;end
            if success(w)&&success(c)
                eligibleIDs(end+1,1)=id; %#ok<AGROW>
                scores(end+1,1)=O(w).PerturbationBurden+O(c).PerturbationBurden; %#ok<AGROW>
            end
        end
        best="";
        if ~isempty(scores)
            [~,ii]=min(abs(scores-median(scores)));best=eligibleIDs(ii);
        end
        for scenario=["Within","Cross"]
            j=find(string({O.Treatment})==arm & ...
                string({O.Scenario})==scenario & string({O.Patient})==best,1);
            if isempty(j)
                ix=find(string({O.Treatment})==arm & ...
                    string({O.Scenario})==scenario & success(:)');
                if isempty(ix)
                    ix=find(string({O.Treatment})==arm & ...
                        string({O.Scenario})==scenario);
                end
                if isempty(ix),continue;end
                burdens=[O(ix).PerturbationBurden];
                [~,k]=min(abs(burdens-median(burdens)));j=ix(k);
            end
            A=O(j);R=ref.(char(A.TargetTreatment));kdonor=A.TargetDonorIndex;
            f=figure('Color','w','Position',[60 60 1320 840]);
            tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
            for k=1:6
                ax=nexttile;hold(ax,'on');
                t=R.displayTimes(:);
                band=fill(ax,[t;flipud(t)], ...
                    [R.q25(:,k);flipud(R.q75(:,k))],[.89 .93 .89], ...
                    'EdgeColor','none');
                hd=plot(ax,t,R.display(:,k,kdonor),'-','Color',[.1 .42 .3], ...
                    'LineWidth',2.0);
                h0=plot(ax,A.Time,A.StatesOriginal(:,k),'-','Color',pal(1,:), ...
                    'LineWidth',2.0);
                h1=plot(ax,A.Time,A.StatesCF(:,k),'--','Color',pal(2,:), ...
                    'LineWidth',2.1);
                xline(ax,1,':','Color',[.6 .6 .6],'HandleVisibility','off');
                set(ax,'XTick',[0 1 2],'XTickLabel',{'T0','T1','T2'});
                xlim(ax,[0 2]);ylabel(ax,'Modeled cell state (%)');
                title(ax,stateNames{k});supp_look(ax);
                if k==1
                    legend(ax,[h0 h1 hd band],{'Original RD', ...
                        'Counterfactual','Fixed pCR donor','pCR cohort IQR'}, ...
                        'FontSize',8,'Location','best');
                end
            end
            armLabel='Chemotherapy';if arm=="CI",armLabel='Chemoimmunotherapy';end
            state='All rules + converged';
            if ~success(j),state='Criteria not established';end
            sgtitle(sprintf('%s | RD %s | %s-target donor %s | %s', ...
                armLabel,char(A.Patient),char(scenario),char(A.TargetPCRPatient),state));
            tag=char("S2_"+arm+"_"+scenario+"_"+A.Patient+"_Six_Cell_Trajectories");
            supp_export(f,folder,tag,cfg);
            chosen=[chosen;table(string(arm),string(scenario),string(A.Patient), ...
                string(A.TargetPCRPatient),success(j), ...
                'VariableNames',{'Arm','Scenario','RDPatient','PCRDonor','SuccessAndConverged'})]; %#ok<AGROW>
        end
    end
    if ~isempty(chosen),writetable(chosen,fullfile(folder,'S2_Representative_Patients.csv'));end
end

function supp_S3(P,pal,cfg,root)
    folder=fullfile(root,'S3');
    cats=["Both successful","Within only","Cross only", ...
        "Neither successful","Missing scenario result"];
    armNames=["C","CI"];
    counts=zeros(2,numel(cats));
    for a=1:2
        for k=1:numel(cats)
            counts(a,k)=sum(P.Treatment==armNames(a) & P.Category==cats(k));
        end
    end
    f=figure('Color','w','Position',[60 60 1000 600]);
    ax=axes('Parent',f);b=bar(ax,counts,'stacked','BarWidth',.7);
    colors=[.11 .45 .35;.31 .50 .78;.79 .46 .24;.64 .68 .73;.89 .30 .28];
    for k=1:numel(b),b(k).FaceColor=colors(k,:);end
    set(ax,'XTick',1:2,'XTickLabel',{'Chemotherapy','Chemoimmunotherapy'});
    ylabel(ax,'Eligible RD patients');title(ax,'S3A | Within-patient targeting feasibility');
    legend(ax,cellstr(cats),'Location','southoutside','NumColumns',3);
    for a=1:2
        text(ax,a,sum(counts(a,:))+.4,sprintf('n=%d',sum(counts(a,:))), ...
            'HorizontalAlignment','center');
    end
    ylim(ax,[0 max(sum(counts,2))*1.16]);supp_look(ax);
    supp_export(f,folder,'S3A_Paired_Scenario_Outcomes',cfg);

    f=figure('Color','w','Position',[60 60 1100 550]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    for a=1:2
        ax=nexttile;hold(ax,'on');
        Q=P(P.Treatment==armNames(a) & P.Category=="Both successful",:);
        for j=1:height(Q)
            plot(ax,[1 2],[Q.WithinBurden(j) Q.CrossBurden(j)],'-o', ...
                'Color',pal(1+2*(a-1),:),'MarkerSize',4, ...
                'MarkerFaceColor',pal(1+2*(a-1),:));
        end
        set(ax,'XTick',[1 2],'XTickLabel',{'Within','Cross'});
        xlim(ax,[.75 2.25]);ylabel(ax,'Normalized perturbation burden');
        title(ax,sprintf('%s | both successful (n=%d)',char(armNames(a)),height(Q)));
        if height(Q)==0
            text(ax,1.5,.5,'No qualifying pairs','HorizontalAlignment','center');
        end
        supp_look(ax);
    end
    sgtitle('S3B | Same-patient changes in perturbation burden');
    supp_export(f,folder,'S3B_Paired_Perturbation_Burden',cfg);
end

function supp_S4(O,sg,success,pal,cfg,root) %#ok<INUSD>
    folder=fullfile(root,'S4');
    f0=nan(4,6);mag=nan(4,6);signedMean=nan(4,6);n=zeros(4,1);
    for g=1:4
        Q=O(find(sg==g & success));n(g)=numel(Q);
        if isempty(Q),continue;end
        v=zeros(numel(Q),6);
        for j=1:numel(Q)
            v(j,Q(j).SelectedIndices)=Q(j).NormalizedPerturbation;
        end
        f0(g,:)=100*mean(abs(v)>1e-4,1);
        mag(g,:)=mean(abs(v),1);
        signedMean(g,:)=mean(v,1);
    end
    colLabels={'CC','Treg','Teff','M','EC','F'};
    rowLabels=supp_group_names(n);
    captions={'Frequency of nonzero shifts among successful patients (%)', ...
        'Mean absolute normalized integrated-lambda shift', ...
        'Mean signed normalized integrated-lambda shift'};
    vals={f0,mag,signedMean};
    stems={'S4A_Lambda_Perturbation_Frequency', ...
        'S4B_Lambda_Absolute_Magnitude','S4C_Lambda_Signed_Magnitude'};
    for m=1:3
        f=figure('Color','w','Position',[60 60 1000 550]);
        ax=axes('Parent',f);
        M=vals{m};
        h=imagesc(ax,M);set(h,'AlphaData',double(isfinite(M)));
        if m==3
            mm=max(abs(M(isfinite(M))));if isempty(mm)||mm==0,mm=1;end
            caxis(ax,[-mm mm]);colormap(ax,supp_diverging(256));
        else
            if m==1,mm=100;
            else,mm=max(M(isfinite(M)));if isempty(mm)||mm==0,mm=1;end
            end
            caxis(ax,[0 mm]);colormap(ax,parula(256));
        end
        colorbar(ax);
        set(ax,'XTick',1:6,'XTickLabel',colLabels, ...
            'YTick',1:4,'YTickLabel',cellstr(rowLabels), ...
            'FontSize',12,'FontWeight','bold');
        xlabel(ax,'Integrated net-growth parameter (lambda)');
        ylabel(ax,'Treatment and pCR reference scenario');
        title(ax,['S4' char('A'+m-1) ' | ' captions{m}]);
        for r=1:4
            for c=1:6
                if ~isfinite(M(r,c)),continue;end
                fmt='%.3f';if m==1,fmt='%.1f';end
                text(ax,c,r,sprintf(fmt,M(r,c)), ...
                    'HorizontalAlignment','center','FontSize',10, ...
                    'Color',supp_heat_label(M(r,c),m,mm));
            end
        end
        supp_export(f,folder,stems{m},cfg);
    end
    T=table(string(supp_group_names(n)),n, ...
        'VariableNames',{'Scenario','SuccessfulConvergedN'});
    writetable(T,fullfile(folder,'S4_Successful_Cohort_Sizes.csv'));
end

function col=supp_heat_label(v,m,mm)
    if m==1
        useWhite=v>=65;
    elseif m==2
        useWhite=v>=.72*mm;
    else
        useWhite=abs(v)>=.65*mm;
    end
    col=[.09 .11 .14];if useWhite,col=[1 1 1];end
end

function cmap=supp_diverging(n)
    white=[1 1 1];blue=[.19 .39 .66];red=[.76 .25 .25];
    a=round(n/2);b=n-a;
    cmap=[blue+(white-blue).*linspace(0,1,a)'; ...
          white+(red-white).*linspace(0,1,b)'];
end

function lab=supp_group_names(n)
    lab=["C within","C cross","CI within","CI cross"]';
    if nargin>0
        for g=1:4,lab(g)=lab(g)+"  (n="+string(n(g))+")";end
    end
end

function supp_S5(O,sg,success,attempts,pal,cfg,root) %#ok<INUSD>
    folder=fullfile(root,'S5');
    scenarios=["C within","C cross","CI within","CI cross"];
    count=zeros(4,4);denom=zeros(4,1);stat=zeros(4,4);
    for g=1:4
        arm="C";if g>=3,arm="CI";end
        scenario="Within";if mod(g,2)==0,scenario="Cross";end
        denom(g)=sum(attempts.Treatment==arm & attempts.Scenario==scenario);
        ix=find(sg==g);Q=O(ix);
        if ~isempty(Q)
            cv=vertcat(Q.ConstraintValues);
            count(g,:)=sum(cv<=cfg.constraintTolerance,1);
            stat(g,1)=sum(success(ix));
            stat(g,2)=sum([Q.MeetsCriteria]' & ~[Q.SearchConverged]');
            stat(g,3)=sum(~[Q.MeetsCriteria]');
        end
        stat(g,4)=denom(g)-numel(Q); % missing run outputs
    end
    f=figure('Color','w','Position',[60 60 1180 600]);
    ax=axes('Parent',f); b=bar(ax,100*count./max(denom,1),'grouped');
    clr=[.19 .44 .66;.32 .61 .61;.67 .52 .34;.56 .33 .64];
    for k=1:4,b(k).FaceColor=clr(k,:);end
    set(ax,'XTick',1:4,'XTickLabel',cellstr(scenarios));
    ylabel(ax,'Individual rule satisfied / all RD attempts (%)');ylim(ax,[0 109]);
    title(ax,'S5A | Individual four-rule acceptance audit');
    legend(ax,{'Donor neighborhood','Distance nonworsening', ...
        'Cancer T2 reduction','No cancer AUC increase'}, ...
        'Location','southoutside','NumColumns',2);
    supp_look(ax);supp_export(f,folder,'S5A_Four_Acceptance_Rules',cfg);

    f=figure('Color','w','Position',[60 60 1070 600]);
    ax=axes('Parent',f);b=bar(ax,stat,'stacked','BarWidth',.75);
    cols=[.11 .45 .35;.52 .67 .78;.79 .48 .28;.72 .26 .26];
    for j=1:4,b(j).FaceColor=cols(j,:);end
    set(ax,'XTick',1:4,'XTickLabel',cellstr(scenarios));
    ylabel(ax,'RD patients attempted');
    title(ax,'S5B | Optimizer outcome accounting');
    legend(ax,{'Feasible + converged','Feasible, not converged', ...
        'No feasible candidate found','Failed / no result'}, ...
        'Location','southoutside','NumColumns',2);
    ylim(ax,[0 max(denom)*1.18]);
    for j=1:4
        text(ax,j,denom(j)+.4,sprintf('n=%d',denom(j)), ...
            'HorizontalAlignment','center');
    end
    supp_look(ax);supp_export(f,folder,'S5B_Optimizer_Outcomes',cfg);

    diagnostic=nan(4,6);shape=nan(4,6);n=zeros(4,1);
    for g=1:4
        Q=O(find(sg==g & success));n(g)=numel(Q);
        if isempty(Q),continue;end
        diagnostic(g,:)=100*mean(vertcat(Q.PassLevel),1);
        shape(g,:)=100*mean(vertcat(Q.PassShape),1);
    end
    for h=1:2
        val=diagnostic;catName='level';if h==2,val=shape;catName='slope';end
        f=figure('Color','w','Position',[60 60 930 530]);
        ax=axes('Parent',f);hh=imagesc(ax,val,[0 100]);
        set(hh,'AlphaData',double(isfinite(val)));colormap(ax,parula(256));
        colorbar(ax);
        set(ax,'XTick',1:6,'XTickLabel',cfg.states, ...
            'YTick',1:4,'YTickLabel',cellstr(supp_group_names(n)));
        xlabel(ax,'Cell population');ylabel(ax,'Target scenario');
        title(ax,sprintf('S5%c | Six-cell %s diagnostic pass rate (NOT enforced)', ...
            char('B'+h),catName));
        for j=1:4
            for k=1:6
                if ~isfinite(val(j,k)),continue;end
                color=[.08 .11 .14];if val(j,k)>=70,color=[1 1 1];end
                text(ax,k,j,sprintf('%.0f%%',val(j,k)), ...
                    'HorizontalAlignment','center','Color',color);
            end
        end
        stem='S5C_Cell_Level_Diagnostics';
        if h==2,stem='S5D_Cell_Slope_Diagnostics';end
        supp_export(f,folder,stem,cfg);
    end
    T=array2table([denom count stat], ...
        'VariableNames',{'Attempted','R1_Neighborhood','R2_NoWorsening', ...
        'R3_CancerEndpoint','R4_NoAUCIncrease','SuccessConverged', ...
        'FeasibleUnconverged','NoFeasibleFound','NoResult'});
    T.Scenario=scenarios(:);
    writetable(T,fullfile(folder,'S5_All_Attempt_Rule_Audit.csv'));
end

function supp_S6(D,report,ref,pal,cfg,root) %#ok<INUSD>
    folder=fullfile(root,'S6');
    arms=["C","C","CI","CI"]';types=["PCR","RD","PCR","RD"]';
    total=zeros(4,1);loaded=zeros(4,1);excluded=zeros(4,1);
    for j=1:4
        sel=report.Treatment==arms(j) & report.Response==types(j);
        total(j)=sum(sel);loaded(j)=sum(sel & report.Status=="Loaded");
        excluded(j)=sum(sel & report.Status=="Excluded");
    end
    f=figure('Color','w','Position',[60 60 1050 540]);
    ax=axes('Parent',f);b=bar(ax,[loaded excluded],'stacked','BarWidth',.68);
    b(1).FaceColor=[.15 .48 .44];b(2).FaceColor=[.78 .30 .30];
    set(ax,'XTick',1:4,'XTickLabel',{'C pCR','C RD','CI pCR','CI RD'});
    ylabel(ax,'Patients');title(ax,'S6A | Retrospective counterfactual cohort eligibility');
    legend(ax,{'Eligible models','Excluded after validation'},'Location','southoutside');
    for j=1:4
        text(ax,j,total(j)+.3,sprintf('%d/%d retained',loaded(j),total(j)), ...
            'HorizontalAlignment','center');
    end
    ylim(ax,[0 max(total)*1.22]);supp_look(ax);
    supp_export(f,folder,'S6A_Patient_Eligibility',cfg);
    writetable(table(arms,types,total,loaded,excluded), ...
        fullfile(folder,'S6_Eligibility_Counts.csv'));

    ra=[ref.C.looNearestDistance(:)./ref.C.radius; ...
        ref.CI.looNearestDistance(:)./ref.CI.radius];
    ya=[ones(ref.C.n,1);2*ones(ref.CI.n,1)];
    f=figure('Color','w','Position',[60 60 1000 550]);
    ax=axes('Parent',f);hold(ax,'on');
    for a=1:2
        vals=ra(ya==a);
        jx=.14*linspace(-1,1,numel(vals))';
        scatter(ax,a+jx,vals,45,pal(1+2*(a-1),:),'filled', ...
            'MarkerFaceAlpha',.76);
        plot(ax,[a-.22 a+.22],[median(vals) median(vals)],'-', ...
            'Color',[.14 .14 .14],'LineWidth',2.5);
    end
    yline(ax,1,'--','Shared 90th-percentile radius', ...
        'Color',[.15 .40 .27],'LineWidth',1.7);
    set(ax,'XTick',[1 2],'XTickLabel', ...
        {sprintf('Chemotherapy pCR (n=%d)',ref.C.n), ...
         sprintf('Chemoimmunotherapy pCR (n=%d)',ref.CI.n)});
    xlim(ax,[.55 2.45]);
    ylabel(ax,'pCR leave-one-out nearest distance / common radius');
    title(ax,'S6B | Shared pCR neighborhood reference calibration');
    supp_look(ax);supp_export(f,folder,'S6B_PCR_Neighbor_Calibration',cfg);
end

function supp_S7(O,D,attempts,pal,cfg,root) %#ok<INUSD>
    folder=fullfile(root,'S7');
    rd=D([D.response]=="RD");
    ids=string({rd.pid})';cl=string({rd.cluster})';
    missing=ismissing(cl) | cl=="Unassigned" | cl=="" | lower(cl)=="nan";
    if all(missing)
        supp_note(folder,'S7_UNAVAILABLE.txt', ...
            'No patient-keyed consensus clusters loaded; no labels were inferred.');
        return;
    end
    if any(missing)
        supp_note(folder,'S7_PARTIAL_CLUSTER_COVERAGE.txt', ...
            sprintf('%d of %d RD patients lack cluster labels; plots use assigned labels only.', ...
            sum(missing),numel(rd)));
    end
    clusters=unique(cl(~missing),'stable');
    if numel(clusters)<2
        supp_note(folder,'S7_UNAVAILABLE.txt', ...
            'Fewer than two valid consensus phenotypes; analysis omitted.');
        return;
    end
    denom=zeros(numel(clusters),4);successN=zeros(numel(clusters),4);
    for j=1:height(attempts)
        g=supp_group(attempts.Treatment(j),attempts.Scenario(j));
        ix=find(ids==string(attempts.Patient(j)),1);
        if isempty(ix)||missing(ix),continue;end
        r=find(clusters==cl(ix),1);
        denom(r,g)=denom(r,g)+1;
        outIdx=find(string({O.Patient})==string(attempts.Patient(j)) & ...
            string({O.Scenario})==string(attempts.Scenario(j)),1);
        if ~isempty(outIdx)
            successN(r,g)=successN(r,g)+ ...
                (O(outIdx).MeetsCriteria && O(outIdx).SearchConverged);
        end
    end
    pct=100*successN./max(denom,1);pct(denom==0)=NaN;
    f=figure('Color','w','Position',[60 60 1020 max(500,85*numel(clusters)+150)]);
    ax=axes('Parent',f);hh=imagesc(ax,pct,[0 100]);
    set(hh,'AlphaData',double(isfinite(pct)));colormap(ax,parula(256));
    cb=colorbar(ax);cb.Label.String='Feasible and converged / attempted (%)';
    set(ax,'XTick',1:4,'XTickLabel',{'C within','C cross','CI within','CI cross'}, ...
        'YTick',1:numel(clusters),'YTickLabel',cellstr(clusters));
    xlabel(ax,'Target scenario');ylabel(ax,'Consensus phenotype');
    title(ax,'S7 | Exploratory dynamical-phenotype counterfactual feasibility');
    for r=1:numel(clusters)
        for g=1:4
            if denom(r,g)==0,continue;end
            color=[.1 .1 .1];if pct(r,g)>=65,color=[1 1 1];end
            text(ax,g,r,sprintf('%d/%d',successN(r,g),denom(r,g)), ...
                'HorizontalAlignment','center','FontWeight','bold','Color',color);
        end
    end
    supp_export(f,folder,'S7_Cluster_Specific_Counterfactual_Feasibility',cfg);
    T=table();
    for r=1:numel(clusters)
        for g=1:4
            T=[T;table(clusters(r),string(g),denom(r,g),successN(r,g),pct(r,g), ...
                'VariableNames',{'Cluster','ScenarioIndex','Attempted','Successful','Percent'})]; %#ok<AGROW>
        end
    end
    writetable(T,fullfile(folder,'S7_Cluster_Attempt_Audit.csv'));
end

function supp_S8(O,sg,ref,attempts,pal,cfg,root) %#ok<INUSD>
    folder=fullfile(root,'S8');
    if ~cfg.makePosthocThresholdAudit
        supp_note(folder,'S8_DISABLED.txt','Fixed-candidate threshold audit disabled in configuration.');
        return;
    end
    pool=[ref.C.looNearestDistance(:);ref.CI.looNearestDistance(:)];
    pct=[.80 .90 .95];red=[.05 .10 .15];
    vals=zeros(numel(pct),numel(red),4);n=zeros(4,1);
    for g=1:4
        arm="C";if g>=3,arm="CI";end
        scen="Within";if mod(g,2)==0,scen="Cross";end
        n(g)=sum(attempts.Treatment==arm & attempts.Scenario==scen);
        Q=O(sg==g);
        for a=1:numel(pct)
            radius=max(empirical_quantile(pool,pct(a)),cfg.referenceRadiusFloor);
            for b=1:numel(red)
                successes=0;
                for j=1:numel(Q)
                    A=Q(j);if ~A.SearchConverged,continue;end
                    tol=cfg.constraintTolerance;
                    ok1=(A.DistanceCF-radius)/max(radius,cfg.metricDenominatorFloor)<=tol;
                    ok2=(A.DistanceCF-A.DistanceOriginal)/ ...
                        max(A.DistanceOriginal,cfg.metricDenominatorFloor)<=tol;
                    ok3=(A.CancerEndpointCF-(1-red(b))*A.CancerEndpointOriginal)/ ...
                        max(abs(A.CancerEndpointOriginal),cfg.metricDenominatorFloor)<=tol;
                    ok4=(A.CancerAUCCF-A.CancerAUCOriginal)/ ...
                        max(abs(A.CancerAUCOriginal),cfg.metricDenominatorFloor)<=tol;
                    successes=successes+(ok1 && ok2 && ok3 && ok4);
                end
                vals(a,b,g)=100*successes/max(n(g),1);
            end
        end
    end
    for g=1:4
        f=figure('Color','w','Position',[60 60 810 560]);
        ax=axes('Parent',f);imagesc(ax,vals(:,:,g),[0 100]);
        colormap(ax,parula(256));cb=colorbar(ax);
        cb.Label.String='Fixed candidates passing thresholds / RD attempts (%)';
        set(ax,'XTick',1:3,'XTickLabel',{'5%','10%','15%'}, ...
            'YTick',1:3,'YTickLabel',{'80th','90th','95th'});
        xlabel(ax,'Required post-treatment cancer-cell reduction');
        ylabel(ax,'Shared pCR radius quantile');
        lab={'C within','C cross','CI within','CI cross'};
        title(ax,sprintf('S8 | %s (n=%d): fixed-candidate reassessment',lab{g},n(g)));
        for a=1:3
            for b=1:3
                color=[.1 .1 .1];if vals(a,b,g)>=65,color=[1 1 1];end
                text(ax,b,a,sprintf('%.1f%%',vals(a,b,g)), ...
                    'Color',color,'FontWeight','bold','HorizontalAlignment','center');
            end
        end
        supp_export(f,folder,sprintf('S8_%s_Posthoc_Threshold_Audit', ...
            strrep(lab{g},' ','_')),cfg);
    end
    supp_note(folder,'S8_CRITICAL_INTERPRETATION.txt', ...
        ['These figures re-evaluate existing optimized candidates under altered ' ...
        'neighborhood quantiles and cancer endpoint requirements. NO reoptimization ' ...
        'or different donor selection occurs. Results are post hoc threshold ' ...
        'diagnostics, NOT re-estimated counterfactual success rates or a robustness ' ...
        'analysis of the perturbation bound (which requires full optimization).']);
    T=table();labels=["C within","C cross","CI within","CI cross"];
    for g=1:4
        for a=1:3
            for b=1:3
                T=[T;table(labels(g),pct(a),red(b),n(g),vals(a,b,g), ...
                    'VariableNames',{'Scenario','RadiusQuantile','CancerReductionRule','Attempted','FixedCandidatePassPct'})]; %#ok<AGROW>
            end
        end
    end
    writetable(T,fullfile(folder,'S8_Posthoc_Threshold_Audit.csv'));
end

function supp_note(folder,name,message)
    fid=fopen(fullfile(folder,name),'w');
    if fid>=0,fprintf(fid,'%s\n',message);fclose(fid);end
end



function q=empirical_quantile(x,p)
% Linear interpolation of sorted samples; no Statistics Toolbox required.
    x=sort(x(isfinite(x)));
    assert(~isempty(x),'No finite values for quantile.');
    h=1+(numel(x)-1)*p;
    a=floor(h); b=ceil(h);
    q=x(a)+(h-a)*(x(b)-x(a));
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

function pal=scenario_palette()
    pal=[0 .447 .741;.850 .325 .098;.929 .694 .125;.494 .184 .556];
end

function ensure_output_folder(folder)
    if ~isfolder(folder)
        [ok,msg]=mkdir(folder);
        assert(ok,'Cannot create output folder %s: %s',folder,msg);
    end
end
