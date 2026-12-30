function [StudyAll,Figures,Report] = run_ScheduledSMC(action,source)
% RUN_SCHEDULEDSMC Run the study and produce the journal figures and tables.
% Copyright (c) 2026 Jasem Tamimi
% Department of Mechanical Engineering, Palestine Polytechnic University
%
%   run_ScheduledSMC                       % direct SMC, 8 x 6 comparisons
%   run_ScheduledSMC('v2')                 % historical implementation
%   run_ScheduledSMC('both')               % two independent studies
%   run_ScheduledSMC('verify')             % direct SMC only, no comparisons
%   run_ScheduledSMC('replot',matFile)     % regenerate from a saved StudyAll
%   run_ScheduledSMC('replot',StudyAll)    % use a structure in memory
%
% Use the directory containing this file as the current MATLAB folder.
% New runs are stored in Results/<action>/<timestamp>. A replot creates
% its own output folder to preserve the original files. No offline fitting
% is performed. For 'both' each output has fields constrained and v2.
% With no output arguments the three outputs appear in the base workspace.
% No figures belonging to other work are closed.

    if nargin<1 || isempty(action),action='constrained';end
    action=validatestring(action,{'constrained','v2','both','replot','verify'});
    if nargin>1 && ~strcmp(action,'replot')
        error('Only replot accepts a second argument.');
    end
    if strcmp(action,'both')
        [S1,F1,T1]=run_ScheduledSMC('constrained');
        [S2,F2,T2]=run_ScheduledSMC('v2');
        StudyAll=struct('constrained',S1,'v2',S2);
        Figures=struct('constrained',F1,'v2',F2);
        Report=struct('constrained',T1,'v2',T2);
    else
        root=fileparts(mfilename('fullpath'));
        target=fullfile(root,'Results',action,datestr(now,'yyyymmdd_HHMMSS_FFF'));
        if strcmp(action,'replot')
            assert(nargin==2,'Supply the full path to StudyAll.mat or the StudyAll structure.');
            if isstruct(source)
                StudyAll=source;
            else
                a=load(char(source),'StudyAll');
                assert(isfield(a,'StudyAll'),'Expected a MAT file with a StudyAll variable.');
                StudyAll=a.StudyAll;
            end
            assert(isfield(StudyAll,'Results'),'Select one study at a time.');
            StudyAll.ReplotFolder=target;
        else
            StudyAll=BallBeam_ScheduledSMC_Study(action,target);
        end
        if strcmp(action,'verify')
            Figures=gobjects(0);
            Report=struct('OutputFolder',target,'Metrics',StudyAll.AllMetrics);
            disp(Report.Metrics(:,{'ScenarioNumber','RMSE_mm','PeakTorque_Nm', ...
                'PeakTorqueIncrement_Nm','MinimumRawRateSlack_Nm','ActuatorClipped_pct'}));
        else
            % All native time histories have already been saved at this point.
            [Figures,Report]=plot_BallBeam_EightScenario_SixControllers(StudyAll);
        end
        fprintf('\nResults saved in %s\n',Report.OutputFolder);
    end
    if nargout==0
        assignin('base','StudyAll',StudyAll);
        assignin('base','Figures',Figures);
        assignin('base','Report',Report);
    end
end
