function Report=export_BallBeam_Metrics(S,out)
% EXPORT_BALLBEAM_METRICS Calculate the results tables from recorded histories.
% Copyright (c) 2026 Jasem Tamimi
% Department of Mechanical Engineering, Palestine Polytechnic University
%
% Report=export_BallBeam_Metrics(StudyAll,folder) writes CSV, MAT, Excel
% and LaTeX tables. Use a complete 8-by-6 native study. Each reported time
% is measured on the machine that ran the study, never on the replot host.
% The original 48 columns lead the extended table. Undefined numerical
% quantities use NaN. See METRICS.md for timing, signs and integration rules.

    if nargin<2 || isempty(out),out=S.CFG.study.outputFolder;end
    if ~isfolder(out),mkdir(out);end
    folder=fullfile(out,'Tables');
    if ~isfolder(folder),mkdir(folder);end
    assert(isequal(size(S.Results),[8 6]) && isequal(S.ScenarioIndices(:),(1:8).'), ...
        'A complete 8-by-6 study in scenario order is required.');
    modes={'Frozen','NonFrozen','ScheduledLQI','NonScheduledLQI', ...
        'UnoptimizedScheduledSMC','OptimizedScheduledSMC'};
    assert(isequal(S.ControllerModes(:),modes(:)),'Unexpected controller order.');
    assert(isfield(S,'AllMetrics') && height(S.AllMetrics)==48, ...
        'The native StudyAll.AllMetrics table of 48 runs is required.');
    variant=identify_variant(S);
    T=S.AllMetrics;
    C=S.CFG; h=C.mpc.Ts; lim=C.lim;
    names={'Frozen NMPC','Updated-contact NMPC','Scheduled LQI','Fixed LQI', ...
        'Untuned scheduled SMC','Optimized scheduled SMC'};
    T.Variant=repmat(string(variant),48,1);
    T.DisplayName=repmat(string(names(:)),8,1);
    T.Mode=repmat(string(modes(:)),8,1);
    if isfield(S,'SMCComparison'),pair=S.SMCComparison;else,pair=table();end
    if isfield(C.smc,'inputFeasibilityTolerance'),tol=C.smc.inputFeasibilityTolerance;else,tol=1e-5;end
    if isfield(C.smc,'lookupRange'),domain=C.smc.lookupRange;else,domain=[.02 .58];end
    chunks=cell(48,1);
    for i=1:8
        ref=S.Results{i,1};
        for j=1:6
            row=6*(i-1)+j; R=S.Results{i,j};
            assert(strcmp(R.mode,modes{j}) && T.ScenarioNumber(row)==i && ...
                strcmp(string(T.Controller(row)),string(R.name)),'Metrics order differs from the stored histories.');
            t=R.t(:); K=numel(t)-1;
            assert(K==250 && isequal(size(R.X),[14 K+1]) && all(isfinite(R.X(:))) && ...
                max(abs(t-ref.t(:)))<1e-10 && max(abs(diff(t)-h))<1e-10 && ...
                max(abs(R.sref(:)-ref.sref(:)))<1e-10 && max(abs(R.dsref(:)-ref.dsref(:)))<1e-10, ...
                'Unexpected state, time or reference samples in S%d, controller %d.',i,j);
            x=R.X(7,:).';v=R.X(14,:).';e=1e3*(x-R.sref(:));ev=v-R.dsref(:);
            assert(abs(sqrt(mean(e.^2))-T.RMSE_mm(row))<1e-7,'RMSE disagrees with the saved trajectory.');
            u=R.U(:);raw=R.Uraw(:);prev=[R.u0;u(1:end-1)];du=u-prev;
            % The actuator sees the last applied torque, even after a clipped request.
            dr=raw-prev;gap=raw-u;tm=1e3*R.controlTime(:);st=1e3*R.solveTime(:);
            assert(all([numel(raw) numel(u) numel(tm) numel(st)]==K) && ...
                all(isfinite([u;raw;tm;prev])) && all(tm>=0),'Invalid input or timing log.');
            assert(max(abs(u))<=lim.u_max+tol && max(abs(du))<=lim.du_max+tol, ...
                'Recorded applied torque exceeds tolerance in S%d, controller %d.',i,j);
            if j==6 && strcmp(variant,'constrained')
                assert(isequal(raw,u),'A constrained SMC command was changed in S%d.',i);
            end
            E=R.metrics.VibrationEnergy(:);
            assert(numel(E)==K+1 && all(isfinite(E)),'Invalid moving-baseline energy record.');
            A=struct();
            A.MAE_mm=mean(abs(e)); A.IAE_mm_s=trapz(t,abs(e));
            A.ISE_mm2_s=trapz(t,e.^2); A.ITAE_mm_s2=trapz(t,t.*abs(e));
            A.VelocityRMSE_mps=sqrt(mean(ev.^2));
            A.FinalSpeed_mps=v(end); A.SettledByEnd=isfinite(T.SettlingTime_s(row));
            A.FinalTheta1_rad=R.X(1,end); A.RMSTheta1_rad=sqrt(mean(R.X(1,:).^2));
            A.MeanEnergyProxy_J=mean(E);A.EnergyProxyIntegral_J_s=trapz(t,E);
            A.FinalEnergyProxy_J=E(end);
            A.InitialTorque_Nm=R.u0;A.TorqueRMS_Nm=sqrt(mean(u.^2));
            A.IncrementRMS_Nm=sqrt(mean(du.^2)); A.TorqueTV_Nm=sum(abs(du));
            A.TorqueSquaredIntegral_Nm2_s=h*sum(u.^2);A.AbsTorqueIntegral_Nm_s=h*sum(abs(u));
            A.PeakRequestIncrement_Nm=max(abs(dr));
            A.PeakRequestGap_Nm=max(abs(gap));
            A.TorqueActiveSamples=sum(abs(u)>=lim.u_max-1e-6);
            A.RateActiveSamples=sum(abs(du)>=lim.du_max-1e-6);
            A.ChangedCommands=sum(abs(gap)>1e-9);
            A.RateUtilization_pct=100*max(abs(du))/lim.du_max;
            A.MinAppliedTorqueSlack_Nm=lim.u_max-max(abs(u));
            A.MinAppliedRateSlack_Nm=lim.du_max-max(abs(du));
            A.RawMagnitudeExcess_Nm=max(0,max(abs(raw))-lim.u_max);
            A.RawIncrementExcess_Nm=max(0,max(abs(dr))-lim.du_max);
            A.AppliedMagnitudeExcess_Nm=max(0,-A.MinAppliedTorqueSlack_Nm);
            A.AppliedIncrementExcess_Nm=max(0,-A.MinAppliedRateSlack_Nm);
            A.RequestMagnitudeViolations=sum(abs(raw)>lim.u_max+tol);
            A.RequestIncrementViolations=sum(abs(dr)>lim.du_max+tol);
            A.AppliedMagnitudeViolations=sum(abs(u)>lim.u_max+tol);
            A.AppliedIncrementViolations=sum(abs(du)>lim.du_max+tol);
            A.FeasibilityTolerance_Nm=tol;
            A.SampledDomainExits=sum(x(2:end)<domain(1)-tol | x(2:end)>domain(2)+tol);
            A.SampledSpeedViolations=sum(abs(v(2:end))>lim.ds_max+tol);
            A.MinSampledPosition_m=min(x);A.MaxSampledPosition_m=max(x);
            A.MedianControl_ms=median(tm);A.StdControl_ms=std(tm);
            A.TotalControl_s=sum(tm)/1e3;A.ControlDeadlineMisses=sum(tm>1e3*h);
            A.MedianSolve_ms=NaN;A.StdSolve_ms=NaN;A.TotalSolve_s=NaN;A.SolveDeadlineMisses=NaN;
            A.FailedSolverUpdates=NaN;A.MeanRecordedIterations=NaN;A.MaxRecordedIterations=NaN;
            A.TotalRecordedIterations=NaN;A.CompletedSecondPasses=NaN;
            if j<=2
                assert(all(isfinite(st)) && all(st>=0),'Missing NMPC solver times.');
                A.MedianSolve_ms=median(st);A.StdSolve_ms=std(st);
                A.TotalSolve_s=sum(st)/1e3;A.SolveDeadlineMisses=sum(st>1e3*h);
                A.FailedSolverUpdates=sum(~R.success(:));
                iter=R.iterations(isfinite(R.iterations));
                if ~isempty(iter)
                    A.MeanRecordedIterations=mean(iter);A.MaxRecordedIterations=max(iter);
                    A.TotalRecordedIterations=sum(iter);
                end
                if j==2,A.CompletedSecondPasses=sum(contains(string(R.status(:)),'(2-pass)'));end
            end
            A.MaxAbsIntegral_m_s=NaN;A.IntegralBoundSamples=NaN;
            A.PeakSurface=NaN;A.MaxAbsBetaError=NaN;A.MinKoverPhi=NaN;
            A.RMSFrozenResidual=NaN;A.PeakScheduledResidual=NaN;
            if isfield(R,'smc')
                A.MaxAbsIntegral_m_s=max(abs(R.eta));
                A.IntegralBoundSamples=sum(abs(R.eta(2:end))>=C.smc.etaLimit-1e-10);
                A.PeakSurface=max(abs(R.smc.S));A.MaxAbsBetaError=max(abs(R.smc.beta-1));
                A.MinKoverPhi=min(R.smc.k./R.smc.phi);
                A.RMSFrozenResidual=sqrt(mean(R.smc.reachingResidual.^2));
                if isfield(R.smc,'scheduledResidual')
                    A.PeakScheduledResidual=max(abs(R.smc.scheduledResidual));
                end
            end
            if row==1,extras=repmat(A,48,1);end
            extras(row)=A;
            % One row per interval, including the terminal state at the final end time.
            chunks{row}=table(repmat(i,K,1),repmat(string(R.mode),K,1),(0:K-1).', ...
                t(1:K),t(2:end),R.sref(1:K).',x(1:K),x(2:end),e(1:K),e(2:end), ...
                v(1:K),R.dsref(1:K).',R.X(1,1:K).',E(1:K),prev,raw,u,dr,du,gap,tm,st,...
                R.iterations(:),R.positionProjection(:),string(R.status(:)), ...
                'VariableNames',{'Scenario','Mode','k','t_s','NextTime_s','Reference_m', ...
                'Position_m','NextPosition_m','Error_mm','NextError_mm','Velocity_mps', ...
                'ReferenceVelocity_mps','LeftRotation_rad','EnergyProxy_J', ...
                'PreviousApplied_Nm','Requested_Nm','Applied_Nm','RequestIncrement_Nm', ...
                'AppliedIncrement_Nm','RequestMinusApplied_Nm','Control_ms','Solve_ms', ...
                'Iterations','PositionProjected','Status'});
        end
    end
    T=[T struct2table(extras)];
    [summary,contrast]=compare_runs(T);
    Report=struct('OutputFolder',out,'Variant',variant,'Metrics',T, ...
        'Summary',summary,'SMCComparison',pair,'Comparisons',contrast);
    writetable(T,fullfile(folder,'AllMetrics.csv'));
    writetable(summary,fullfile(folder,'Summary.csv'));
    writetable(contrast,fullfile(folder,'OptimizedVsBenchmarks.csv'));
    if ~isempty(pair),writetable(pair,fullfile(folder,'SMCPair.csv'));end
    writetable(vertcat(chunks{:}),fullfile(folder,'SampleLog.csv'));
    studyFile=fullfile(folder,'Metrics.mat');
    book=fullfile(folder,'Metrics.xlsx');
    Report.ExcelFile='';
    try
        writetable(T,book,'Sheet','AllMetrics');
        writetable(summary,book,'Sheet','Summary');
        writetable(contrast,book,'Sheet','OptimizedVsBenchmarks');
        if ~isempty(pair),writetable(pair,book,'Sheet','SMCPair');end
        Report.ExcelFile=book;
    catch ME
        warning('BeamSMC:Excel','Excel export incomplete. The CSV tables are available. %s',ME.message);
    end
    write_tex(T,summary,folder,variant);
    if strcmp(variant,'v2')
        src=fullfile(fileparts(mfilename('fullpath')),'Reference','V2_reported_metrics.csv');
        if isfile(src)
            B=readtable(src);
            assert(height(B)==48 && all(B.ScenarioNumber==T.ScenarioNumber) && ...
                all(string(B.Controller)==string(T.Controller)),'V2 comparison order mismatch.');
            D=T(:,{'ScenarioNumber','Mode','RMSE_mm','PeakTorque_Nm','ActuatorClipped_pct'});
            D.ReportedRMSE_mm=B.RMSE_mm;
            D.RMSEDifference_mm=T.RMSE_mm-B.RMSE_mm;
            D.PeakTorqueDifference_Nm=T.PeakTorque_Nm-B.PeakTorque_Nm;
            D.ClipDifference_points=T.ActuatorClipped_pct-B.ActuatorClipped_pct;
            writetable(D,fullfile(folder,'ComparisonWithReportedV2.csv'));
            Report.ComparisonWithReportedV2=D;
        end
    end
    save(studyFile,'Report');
end

function name=identify_variant(S)
% Preserve an explicit label for a legacy study whose origin is uncertain.
    name='unclassified';
    if isfield(S,'Variant') && ismember(string(S.Variant),["v2","constrained"])
        name=char(S.Variant);
    end
    if isfield(S,'SMCParameters') && isfield(S.SMCParameters,'nodeParameters')
        A=load(fullfile(fileparts(mfilename('fullpath')),'ScheduledSMC_Data.mat'));
        x=S.SMCParameters.nodeParameters;
        if isequal(size(x),[16 13])
            if max(abs(x(:)-A.v2(:)))<1e-12
                assert(~strcmp(name,'constrained'),'The V2 schedule has a conflicting direct label.');
                name='v2';
            elseif max(abs(x(:)-A.constrained(:)))<1e-12
                assert(~strcmp(name,'v2'),'The direct schedule has a conflicting V2 label.');
                name='constrained';
            else
                name='unclassified';
            end
        end
    end
end

function [summary,contrast]=compare_runs(T)
% No weighted overall ranking. Each of the eight scenarios has equal weight.
    line=0;
    for j=1:6
        A=T(j:6:end,:);
        B=table(A.DisplayName(1),mean(A.RMSE_mm),max(A.RMSE_mm),mean(A.IAE_mm_s), ...
            max(A.PeakTorque_Nm),max(A.PeakTorqueIncrement_Nm),mean(A.TorqueTV_Nm), ...
            mean(A.MeanControl_ms),mean(A.ControlDeadlineMiss_pct),sum(A.ChangedCommands), ...
            sum(A.PositionProjections),sum(A.Fallbacks), ...
            'VariableNames',{'Controller','MeanRMSE_mm','WorstRMSE_mm','MeanIAE_mm_s', ...
            'PeakTorque_Nm','PeakIncrement_Nm','MeanTV_Nm','MeanControl_ms', ...
            'DeadlineMiss_pct','ChangedCommands','PositionProjections','Fallbacks'});
        if j==1,rows=cell(6,1);end
        rows{j}=B;
    end
    summary=vertcat(rows{:});
    pairs=cell(40,1);
    for i=1:8
        D=T(6*i,:);
        for j=1:5
            B=T(6*(i-1)+j,:);line=line+1;
            a=NaN;b=NaN;
            if B.RMSE_mm>0,a=100*(1-D.RMSE_mm/B.RMSE_mm);end
            if D.MeanControl_ms>0,b=B.MeanControl_ms/D.MeanControl_ms;end
            pairs{line}=table(i,B.DisplayName,D.RMSE_mm,B.RMSE_mm,a, ...
                D.MeanControl_ms,B.MeanControl_ms,b, ...
                D.PeakTorque_Nm-B.PeakTorque_Nm,D.TorqueTV_Nm-B.TorqueTV_Nm, ...
                'VariableNames',{'ScenarioNumber','Benchmark','OptimizedRMSE_mm','BenchmarkRMSE_mm', ...
                'RMSEImprovement_pct','OptimizedControl_ms','BenchmarkControl_ms', ...
                'TimeRatioBenchmarkToOptimized','DeltaPeakTorque_Nm','DeltaTV_Nm'});
        end
    end
    contrast=vertcat(pairs{:});
end

function write_tex(T,B,folder,variant)
% Short, native LaTeX tables. No scaling and no vertical rules.
    f=fopen(fullfile(folder,'ManuscriptTables.tex'),'wt');
    assert(f>=0,'Cannot create the LaTeX tables.');closer=onCleanup(@()fclose(f)); %#ok<NASGU>
    put=@(s) fprintf(f,'%s\n',s);
    tag=lower(variant);displayTag=tag;
    if strcmp(tag,'v2'),displayTag='V2';end
    put('% Requires booktabs. Each row in the summary has eight scenarios.');
    put('\begin{table}[tbp]\centering\small');
    put(['\caption{Controller performance over eight scenarios (' displayTag ' study). ' ...
        'Times refer to complete online updates.}\label{tab:bb-' tag '-summary}']);
    put('\begin{tabular}{@{}lrrrrr@{}}\toprule');
    put('Controller & Mean RMSE & Peak $|u|$ & Peak $|\Delta u|$ & Time & Misses \\');
    put(' & (mm) & (N\,m) & (N\,m) & (ms) & (\%) \\\midrule');
    short={'Frozen NMPC','Updated NMPC','Scheduled LQI','Fixed LQI','Untuned SMC','Optimized SMC'};
    for j=1:6
        put([short{j} sprintf(' & %.3f & %.4f & %.8f & %.4g & %.2f ',B.MeanRMSE_mm(j), ...
            B.PeakTorque_Nm(j),B.PeakIncrement_Nm(j),B.MeanControl_ms(j),B.DeadlineMiss_pct(j)) '\\']);
    end
    put('\bottomrule\end{tabular}\end{table}');
    vars={'RMSE_mm','MeanControl_ms','PeakRequestIncrement_Nm','ActuatorClipped_pct'};
    labels={'Position RMSE (mm)','Mean online time per sample (ms)', ...
        'Peak absolute requested increment relative to the previous applied torque (N\,m)', ...
        'Commands modified by actuator limiting (\%)'};
    for v=1:numel(vars)
        put('\begin{table}[tbp]\centering\small');
        put(['\caption{' labels{v} ' for the ' displayTag ' study.}\label{tab:bb-' tag '-' num2str(v) '}']);
        put('\begin{tabular}{@{}lrrrrrr@{}}\toprule');
        put('Case & Frozen & Updated & Scheduled & Fixed & Untuned & Optimized \\');
        put(' & NMPC & NMPC & LQI & LQI & SMC & SMC \\\midrule');
        y=T.(vars{v});
        for i=1:8
            put(['S' num2str(i) sprintf(' & %.5g',y(6*(i-1)+(1:6))) ' \\']);
        end
        put('\bottomrule\end{tabular}\end{table}');
    end
end
