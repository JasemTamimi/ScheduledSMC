function StudyAll = BallBeam_ScheduledSMC_Study(variant,outputFolder)
% BALLBEAM_SCHEDULEDSMC_STUDY Simulate the coupled beam and ball.
% Copyright (c) 2026 Jasem Tamimi
% Department of Mechanical Engineering, Palestine Polytechnic University
%
% StudyAll = BallBeam_ScheduledSMC_Study('constrained',outputFolder)
% StudyAll = BallBeam_ScheduledSMC_Study('v2',outputFolder)
% Use run_ScheduledSMC for the complete comparison and publication exports.
% 'verify' runs the eight direct SMC cases with no NMPC or LQI dependencies.
%
% The reference, plant, initial condition and actuator bounds agree across
% controllers within each scenario. The comparison uses nominal timing.
% Online computation is measured separately from the ODE integration.
% The optimized SMC is evaluated using a stored design. Only the two NMPC
% controllers solve online programs. No code path starts an offline design.
%
% Output Results{i,j} stores 251 states and 250 held inputs for case i,
% controller j. The six positions q are followed by s, six velocities dq
% and ds. q interleaves rotations [rad] and transverse displacements [m].
% Uraw is requested torque [N m], U is applied torque, u0 is the preceding
% applied torque. The external S6 pulse only enters the simulated plant.
%
% Data record ScheduledSMC_Data.mat contains the 113-point affine model,
% the 13-knot tables and the offline solution. See Reference/README.md.

    if nargin<1 || isempty(variant),variant='constrained';end
    variant=validatestring(variant,{'constrained','v2','verify'});
    verifyOnly=strcmp(variant,'verify');
    if nargin<2 || isempty(outputFolder)
        outputFolder=fullfile(pwd,'Results',variant,datestr(now,'yyyymmdd_HHMMSS_FFF'));
    end
    if ~isfolder(outputFolder),mkdir(outputFolder);end
    assert(~isfile(fullfile(outputFolder,'StudyAll.mat')) && ...
        ~isfile(fullfile(outputFolder,'StudyCheckpoint.mat')), ...
        'Choose a fresh output folder to preserve the earlier study.');
    CFG=default_configuration();
    CFG.study=struct('outputFolder',char(outputFolder),'scenarioIndices',1:8, ...
        'makePlots',false,'isOptimization',false);
    CFG.smc.direct=~strcmp(variant,'v2');
    CFG.smc.rho=.8;CFG.smc.k0=.001;CFG.smc.phi0=.01;
    CFG.smc.scale=[.05;.01;.05;.01;.05;.05;.2;1;.1;1;.1;1;1;.2;.2];
    CFG.smc.fixedIndex=8;CFG.smc.freeIndices=setdiff(1:15,8,'stable');
    CFG.smc.etaLimit=.5;CFG.smc.rawClipTolerance=1e-9;
    CFG.smc.designGrid=[.06 .10 .15 .20 .23 .25 .27 .30 .35 .40 .45 .50 .54];
    CFG.smc.lookupRange=[.02 .58];CFG.smc.baselineMode='bounded';
    CFG.smc.sgrid=unique(round([linspace(.02,.58,113),CFG.smc.designGrid]*1e12)/1e12);
    CFG.smc.inputFeasibilityTolerance=1e-5;
    controllerModes={'Frozen','NonFrozen','ScheduledLQI','NonScheduledLQI', ...
        'UnoptimizedScheduledSMC','OptimizedScheduledSMC'};
    backend='Not used';
    if verifyOnly
        controllerModes=controllerModes(6);
    else
        assert(available_study_function('lqr') && available_study_function('dlqr'), ...
            'The comparison requires Control System Toolbox (lqr and dlqr).');
        try
            import casadi.*
            SX.sym('casadi_installation_check');
            backend=char(CasadiMeta.version());
        catch ME
            error('BeamSMC:Dependency','Add CasADi for MATLAB with IPOPT to the path. %s',ME.message);
        end
    end
    CFG.study.controllerModes=controllerModes;
    [Kb,Mb,Cb]=assemble_reduced_beam(CFG.p);
    Cases=define_scenarios(CFG);
    SMC=prepare_smc(CFG,Kb,Mb,Cb);
    NativeAlgebra=check_smc_implementation(CFG,SMC,Kb,Mb,Cb);
    indices=1:8;
    StudyAll=struct('CFG',CFG,'Scenarios',Cases,'ScenarioIndices',indices, ...
        'ControllerModes',{controllerModes},'SMCParameters',SMC.parameters, ...
        'Results',{cell(numel(indices),numel(controllerModes))}, ...
        'MetricsTable',{cell(numel(indices),1)},'VerificationBackend', ...
        'native MATLAB runtime; independent reference checks are documented separately');
    StudyAll.FormatVersion='ScheduledSMC-1.0';
    StudyAll.Variant=variant;
    StudyAll.RunMode='compare';
    if verifyOnly,StudyAll.RunMode='verify';StudyAll.Variant='constrained';end
    StudyAll.ParameterSource=SMC.parameterSource;
    StudyAll.NativeAlgebraAudit=NativeAlgebra;
    StudyAll.TrimAudit=SMC.TrimAudit;
    StudyAll.CompleteSixControllerStudy=false;
    StudyAll.SMCParameterLimitMatch=SMC.limitMatch;
    StudyAll.Runtime=struct('MATLABVersion',version,'Computer',computer, ...
        'CasADiVersion',backend, ...
        'ActuationDelayModel','Nominal grid; measured computation delay is not applied');
    fprintf('\nBall-beam comparison: %d cases, %d controllers, Ts=%.3f s\n', ...
        numel(indices),numel(controllerModes),CFG.mpc.Ts);
    fprintf('Shared actuator: |u|<=%.4g Nm; |Delta u|<=%.4g Nm/sample.\n', ...
        CFG.lim.u_max,CFG.lim.du_max);
    fprintf('SMC parameter source: %s\n',SMC.parameterSource);
    % Same case-specific initial state, disturbance and nonlinear plant are
    % used across all selected controllers. Controller models stay nominal.
    for ii=1:numel(indices)
        is=indices(ii); C=Cases(is); CaseCFG=CFG;
        CaseCFG.traj.s0=C.s0; CaseCFG.traj.sf=C.sf;
        CaseCFG.traj.Tmove=C.Tmove; CaseCFG.traj.mode=C.reference_mode;
        CaseCFG.plant.p=CFG.p; CaseCFG.plant.p.E=CFG.p.E*C.E_scale;
        CaseCFG.disturb=C.disturb;
        [Kplant,Mplant,Cplant]=assemble_reduced_beam(CaseCFG.plant.p);
        Results=cell(1,numel(controllerModes));
        fprintf('\n=== S%d %s: %.3f -> %.3f m, Tmove %.2f s ===\n', ...
            is,C.name,C.s0,C.sf,C.Tmove);
        for ic=1:numel(controllerModes)
            controllerMode=controllerModes{ic};
            name=controller_display_name(controllerMode);
            if CFG.smc.direct && strcmp(controllerMode,'OptimizedScheduledSMC')
                name='Optimized scheduled SMC';
            end
            fprintf('Running %s\n',name);
            switch controllerMode
                case {'UnoptimizedScheduledSMC','OptimizedScheduledSMC'}
                    R=simulate_smc(CaseCFG,SMC,Kplant,Mplant,Cplant,controllerMode);
                case {'ScheduledLQI','NonScheduledLQI'}
                    LQI=build_scheduled_lqi(CaseCFG,Kb,Mb,Cb);
                    R=simulate_lqi(CaseCFG,LQI,Kplant,Mplant,Cplant,controllerMode);
                otherwise
                    NMPC=build_nmpc(CaseCFG,Kb,Mb,Cb,controllerMode); seed=[];
                    kf=find(strcmp(controllerModes(1:ic-1),'Frozen'),1);
                    if strcmp(controllerMode,'NonFrozen')&&~isempty(kf), seed=Results{kf}; end
                    R=simulate_nmpc(CaseCFG,NMPC,Kb,Mb,Cb, ...
                        Kplant,Mplant,Cplant,controllerMode,seed);
            end
            % Keep raw physical arrays and canonical mode identifiers. The
            % paper plotter reads these directly; do not convert X to mm.
            R.mode=controllerMode; R.name=name;
            R.metrics=compute_metrics(R,CaseCFG,Kplant,Mplant);
            Results{ic}=R; print_controller_summary(R,CaseCFG);
            % Keep each completed controller if a later simulation/export fails.
            StudyAll.Results{ii,ic}=R;
            % Write a completed replacement before retiring the previous checkpoint.
            checkpoint=fullfile(outputFolder,'StudyCheckpoint.mat');
            tmp=fullfile(outputFolder,'BuildingCheckpoint.mat');
            save(tmp,'StudyAll','-v7');
            movefile(tmp,checkpoint,'f');
        end
        MetricsTable=add_scenario_columns(build_metrics_table(Results),C,is);
        StudyAll.Results(ii,:)=Results; StudyAll.MetricsTable{ii}=MetricsTable;
    end
    %% Audit the plotting interface, aggregate metrics and save final results
    StudyAll.PlotContractAudit=validate_study_plot_contract(StudyAll);
    StudyAll.CompleteSixControllerStudy=StudyAll.PlotContractAudit.CompleteSixControllerStudy;
    StudyAll.AllMetrics=vertcat(StudyAll.MetricsTable{:});
    StudyAll.SMCComparison=smc_pairwise_table(StudyAll.AllMetrics);
    if CFG.smc.direct
        for i=1:8
            optimized=StudyAll.Results{i,end};
            assert(isequal(optimized.U,optimized.Uraw),'A direct SMC torque was modified.');
        end
    end
    assert(verifyOnly || StudyAll.CompleteSixControllerStudy,'Incomplete controller study.');
    save(fullfile(outputFolder,'StudyAll.mat'),'StudyAll','-v7.3');
    if isfile(checkpoint),delete(checkpoint);end
    writetable(StudyAll.AllMetrics,fullfile(outputFolder,'OriginalMetrics.csv'));
    writetable(StudyAll.TrimAudit,fullfile(outputFolder,'TrimAudit.csv'));
    if ~verifyOnly,writetable(StudyAll.SMCComparison,fullfile(outputFolder,'SMCComparison.csv'));end
    if CFG.smc.direct
        % Keep the independent values separate from the new MATLAB measurements.
        src=fullfile(fileparts(mfilename('fullpath')),'Reference','DirectSMC_IndependentReplay.csv');
        if isfile(src)
            reference=readtable(src);
            audit=StudyAll.AllMetrics(numel(controllerModes):numel(controllerModes):end, ...
                {'ScenarioNumber','RMSE_mm','PeakTorque_Nm','PeakTorqueIncrement_Nm','ActuatorClipped_pct'});
            audit.IndependentRMSE_mm=reference.RMSE_mm;
            audit.Difference_mm=audit.RMSE_mm-audit.IndependentRMSE_mm;
            writetable(audit,fullfile(outputFolder,'DirectSMC_CrossCheck.csv'));
        end
    end
end

function CFG=default_configuration()
% Physical model, controller weights, sampling and solver settings.
% All numbers here are nominal. S7 changes only the plant E in the case loop.
% Model state q=[theta1,w2,theta2,w3,theta3,theta4]' has 6 DOFs. This file is
% dimensioned for ne=3; extending element count requires controller changes.
% Ts and N set the SAMPLE period and NMPC horizon; Tsim sets run duration.
% Changing model/Ts requires a rebuilt SMC table and offline retuning.
% Changing weights changes the comparator definition; retain/report the edit.
    % Geometry/material: L,b,h [m], E [Pa], rho [kg/m^3]. Derived A,I,rhoA
    % are recalculated here. Do not change active_indices independently.
    p.L=0.60; p.ne=3; p.le=p.L/p.ne;
    p.E=2.0e11; p.rho=7850; p.b=0.020; p.h=0.0015;
    p.A=p.b*p.h; p.I=p.b*p.h^3/12; p.rhoA=p.rho*p.A;
    p.mb=0.11098; p.Rb=0.01; p.Ib=(2/5)*p.mb*p.Rb^2; p.g=9.80665;
    p.active_indices=[2 3 4 5 6 8];
    p.nq=numel(p.active_indices);
    p.alpha=1.5; p.beta=0.05;
    p.reg_M=1e-8; p.reg_eq=1e-8; p.s_eps=1e-4;
    CFG.p=p;

    CFG.traj.s0=0.30;
    CFG.traj.sf=0.50;
    CFG.traj.Tmove=3.0;
    % Experiment duration [s]. Keep long enough for all three S8 legs.
    % Each scenario overrides s0/sf/Tmove through define_scenarios.
    CFG.sim.Tsim=10.0;

    % Sampling [s], horizon [stages], contact transition width epsS [m].
    % N*Ts=0.6 s at defaults. Ts also defines the SMC sampled lookup.
    CFG.mpc.Ts=0.04;
    CFG.mpc.N=15;
    CFG.num.epsS=1e-3;

    CFG.lim.u_max=4.0;
    CFG.lim.du_max=0.35;
    CFG.lim.ds_max=1.0;
    CFG.lim.s_min=p.s_eps;
    CFG.lim.s_max=p.L-p.s_eps;

    % NMPC running weights: q mixed rad/m, dq mixed rad/s and m/s;
    % s [m], ds [m/s], torque deviation [N*m], increment [N*m/sample].
    CFG.W.Qq=diag([20 2.0e4 20 2.0e4 20 20]);
    CFG.W.Qdq=diag([0.05 10 0.05 10 0.05 0.05]);
    CFG.W.s=2.0e4; CFG.W.ds=1.5e3;
    CFG.W.u=0.20; CFG.W.du=1.00;
    CFG.Wf.Qq=8*CFG.W.Qq;
    CFG.Wf.Qdq=4*CFG.W.Qdq;
    CFG.Wf.s=10*CFG.W.s;
    CFG.Wf.ds=5*CFG.W.ds;

    CFG.opti.expand=true;
    CFG.opti.print_time=false;
    CFG.ipopt.print_level=0;
    CFG.ipopt.sb='yes';
    CFG.ipopt.max_iter=100;
    CFG.ipopt.max_cpu_time=15;
    CFG.ipopt.mu_strategy='adaptive';
    CFG.ipopt.hessian_approximation='limited-memory';
    CFG.ipopt.tol=1e-4;
    CFG.ipopt.acceptable_tol=2e-3;
    CFG.ipopt.acceptable_iter=8;
    CFG.ipopt.warm_start_init_point='yes';
    CFG.ipopt.warm_start_bound_push=1e-4;
    CFG.ipopt.warm_start_mult_bound_push=1e-4;
    CFG.ipopt.warm_start_slack_bound_push=1e-4;

    % LQI design. Q follows [q(6);s;dq(6);ds;integral(error)].
    % Raising R penalizes raw effort but does not impose a hard inequality.
    % Both LQI controllers use these identical weights/integrator settings.
    CFG.lqi.Ns=40;
    CFG.lqi.fixed_s=CFG.traj.s0;
    CFG.lqi.grid_min=0.05;
    CFG.lqi.grid_max=0.55;
    CFG.lqi.Q=diag([1 1 1 1 1 1 15000 1 1 1 1 1 1 8000 1200]);
    CFG.lqi.R=100;
    CFG.lqi.int_clamp=0.5;
    CFG.lqi.int_leak=0.05;
    CFG.lqi.e_hold=0.002;
    CFG.lqi.aw_guard=0.90;

    CFG.log.progress_every=10;
    CFG.metrics.settle_band_fraction=0.02;
    CFG.metrics.settle_speed=0.005;
end


function Cases=define_scenarios(CFG)
% Eight scenarios in a fixed order for all combined plots.
% s0/sf in m, Tmove in s, disturbance amplitude in N*m. The reference is a
% cubic position profile with zero endpoint velocity. Repeat mode has three
% alternating legs. E_scale multiplies the simulated plant only.
% Keep case indices/identifiers consistent with the existing eight-panel plot.
% Changing targets, speeds or perturbations requires fresh controller replay;
% old acceptance flags do not certify the edited scenario set.
    base=struct('id','','name','','s0',0.30,'sf',0.50, ...
        'Tmove',CFG.traj.Tmove,'reference_mode','single', ...
        'E_scale',1, ...
        'disturb',struct('amplitude',0,'start',4.50,'stop',4.70));
    Cases=repmat(base,8,1);
    Cases(1).id='nominal'; Cases(1).name='Nominal boundary crossing';
    Cases(2).id='within_element'; Cases(2).name='Within one element';
    Cases(2).sf=0.35;
    Cases(3).id='reverse'; Cases(3).name='Reverse boundary crossing';
    Cases(3).sf=0.10;
    Cases(4).id='two_boundaries'; Cases(4).name='Long two-boundary move';
    Cases(4).s0=0.10;
    Cases(5).id='fast'; Cases(5).name='Faster nominal move';
    Cases(5).Tmove=1.50;
    Cases(6).id='disturbance'; Cases(6).name='Unmodeled torque pulse';
    Cases(6).disturb.amplitude=0.25; % N m, plant only
    Cases(7).id='stiffness_mismatch'; Cases(7).name='15 percent lower plant E';
    Cases(7).E_scale=0.85; % predictor and controllers retain nominal E
    Cases(8).id='repeated_boundary';
    Cases(8).name='Repeated 0.40 m boundary crossing';
    Cases(8).s0=0.35; Cases(8).sf=0.45;
    Cases(8).Tmove=2.00; Cases(8).reference_mode='repeat';
end



function signature=smc_signature(CFG)
% Deployment identity: physical model, sampled SMC, limits and state scaling.
    p=CFG.p;
    signature=[4;p.L;p.ne;p.E;p.rho;p.b;p.h;p.mb;p.Rb;p.g;p.alpha;p.beta; ...
        p.reg_M;p.reg_eq;p.s_eps;CFG.mpc.Ts;CFG.sim.Tsim;CFG.smc.rho; ...
        CFG.smc.k0;CFG.smc.phi0;CFG.smc.scale; ...
        double(strcmp(CFG.smc.baselineMode,'equilibrium')); ...
        CFG.smc.lookupRange(:);CFG.smc.designGrid(:);CFG.smc.etaLimit; ...
        CFG.lim.u_max;CFG.lim.du_max;CFG.smc.fixedIndex; ...
        p.Ib;p.le;p.A;p.I;p.rhoA;p.nq;p.active_indices(:); ...
        CFG.lim.ds_max;CFG.lim.s_min;CFG.lim.s_max];
end


function SMC=prepare_smc(CFG,Kb,Mb,Cb)
% Load one identified design. The numerical settings must match the stored
% plant, sample period, scales, grids, actuator limits and surface pivot.
    dataFile=fullfile(fileparts(mfilename('fullpath')),'ScheduledSMC_Data.mat');
    assert(isfile(dataFile),'The companion ScheduledSMC_Data.mat is missing.');
    A=load(dataFile);
    key=smc_signature(CFG);
    assert(isequal(size(key),size(A.parameterKey)) && ...
        all(abs(key-A.parameterKey)<=1e-11*max(1,abs(key))) && ...
        isequal(A.grid,CFG.smc.sgrid) && isequal(A.knots,CFG.smc.designGrid), ...
        'BeamSMC:Settings','Plant or sample settings differ from the stored design.');
    verify_array(A.lookup,[286 113],A.check_lookup);
    verify_array(A.constrained,[16 13],A.check_constrained);
    verify_array(A.initial,[16 13],A.check_initial);
    verify_array(A.v2,[16 13],A.check_v2);
    P=struct('nodePositions',A.knots,'u_max',4,'du_max',.35,'accepted',true);
    if CFG.smc.direct
        % The shaped profiles are fixed before the final three-variable NLP.
        % Reconstruct the accepted knot table independently of its stored copy.
        recon=[A.delta(1)*(1+A.initial(1:14,:))-1; ...
            A.initial(15,:)+A.delta(2);A.initial(16,:)+A.delta(3)];
        assert(max(abs(recon(:)-A.constrained(:)))<1e-12 && ...
            A.audit(3)<=CFG.smc.inputFeasibilityTolerance,'Invalid offline refinement record.');
        P.nodeParameters=A.constrained;
        P.OfflineNLP=struct('delta',A.delta,'iterations',A.audit(1), ...
            'objective',A.audit(2),'violation',A.audit(3),'objectiveCases',[1:5 8], ...
            'constraintCases',[1:5 7 8],'solver','SLSQP');
        P.application='Direct command, with runtime feasibility assertion';
        desc='embedded constrained design (direct SMC torque)';
        lookup=A.lookup;
    else
        % The V2 comparison computes the original nominal dlqr seed in MATLAB.
        % The tuned table is already complete and is never fitted at startup.
        T=build_smc_seed_table(CFG,Kb,Mb,Cb);
        lookup=T.data;
        P.nodeParameters=A.v2;
        P.application='V2 magnitude and increment limiter';
        desc='embedded Python/CasADi-verified GRID design';
    end
    assert(all(isfinite(lookup(:))) && min(abs(lookup(248,:)))>.1, ...
        'The dependent surface entry cannot be normalized reliably.');
    SMC=struct('sgrid',A.grid,'scale',CFG.smc.scale,'parameters',P, ...
        'parameterSource',desc,'hasDesign',true,'limitMatch',true, ...
        'TrimAudit',gridwise_trim_audit(CFG,Kb));
    SMC.pp=spline(A.grid,lookup);
    SMC.nodePP=gridwise_parameter_pp(A.knots,P.nodeParameters,A.grid);
end

function verify_array(x,sz,expected)
% Numerical consistency checks detect damaged or swapped arrays.
    v=x(:);checks=[sum(v),v.'*v,v.'*sin((1:numel(v)).')];
    assert(isequal(size(x),sz) && all(isfinite(v)) && ...
        all(abs(checks-expected)<=1e-9*max(1,abs(expected))), ...
        'ScheduledSMC_Data.mat is incomplete or inconsistent.');
end

function T=build_smc_seed_table(CFG,Kb,Mb,Cb)
% Fine table: yb(15), Ad(:)(225), Bd(15), dd(15), lambda_seed(15), ub(1).
% Bounded mode uses ub=0 and RETAINS affine drift. Equilibrium mode uses an
% audited state/input pair and increment input u-ub. All data are nominal.
    import casadi.*
    y=SX.sym('seed_y',15);u=SX.sym('seed_u');r=SX.sym('seed_r');
    f=smc_augmented_rhs(y,u,r,CFG,Kb,Mb,Cb);
    L=Function('grid_model_linearization',{y,u,r},{jacobian(f,y),jacobian(f,u),f});
    ss=CFG.smc.sgrid;data=zeros(286,numel(ss));
    Q=diag([ones(1,6),15000,ones(1,6),8000,1200].*(CFG.smc.scale.').^2);
    for j=1:numel(ss)
        if strcmp(CFG.smc.baselineMode,'equilibrium')
            [qb,ub]=gridwise_exact_trim(ss(j),Kb,CFG.p);
        else
            qb=bounded_beam_baseline(ss(j),Kb,CFG.p);ub=0;
        end
        yb=[qb;ss(j);zeros(8,1)]./CFG.smc.scale;
        [A,B,f0]=L(yb,ub,ss(j));
        mat=zeros(17);mat(1:15,1:15)=full(A);mat(1:15,16)=full(B);mat(1:15,17)=full(f0);
        disc=expm(CFG.mpc.Ts*mat);
        Ad=disc(1:15,1:15);Bd=disc(1:15,16);dd=disc(1:15,17);
        [~,P]=dlqr(Ad,Bd,Q,100);c=(Bd.'*P).';c=c/(c.'*Bd);
        data(:,j)=[yb;Ad(:);Bd;dd;c;ub];
    end
    T=struct('sgrid',ss,'data',data,'signature',smc_signature(CFG),'schema_version',2);
end


function qb=bounded_beam_baseline(s,Kb,p)
% Return q_b(s) [rad/m mixed beam coordinates], a regularized least-squares
% reference minimizing ||K*q+mb*g*N'||^2+|B*q|^2+mu*||q||^2.
% It remains bounded through the ill-conditioned physical trim region but
% does NOT create a feasible equilibrium there. mu is unrelated to lambda.
% Regularized least-squares beam reference. It stays finite when the exact
% rest-equilibrium torque/slope equations become singular inside the span.
    [N,B,~]=get_interpolation_numeric(s,p);
    mu=max(p.reg_eq,1e-10*norm(Kb,'fro'));
    qb=(Kb.'*Kb+B.'*B+mu*eye(p.nq))\(-Kb.'*p.mb*p.g*N.');
end


function f=smc_augmented_rhs(y,u,r,CFG,Kb,Mb,Cb)
% CasADi augmented scaled dynamics: y=[q;s;dq;ds;eta]./scale, eta_dot=s-r.
% Input u is torque [N*m], r position [m]. Output ydot has 15 components.
% Used to build the nominal lookup/Jacobians; nonlinear replay uses plant_step.
    p=CFG.p; physical=y.*CFG.smc.scale;
    q=physical(1:6);s=physical(7);dq=physical(8:13);ds=physical(14);
    [N,B,D]=smc_symbolic_interpolation(s,p);
    acc=ball_beam_accel_casadi(q,dq,ds,u,N,B,D,Kb,Mb,Cb,p);
    f=vertcat(dq,ds,acc,s-r)./CFG.smc.scale;
end


function [N,B,D]=smc_symbolic_interpolation(s,p)
% Exact piecewise cubic Hermite N/B/D rows, reduced to active beam DOFs.
% N*q is deflection, B*q slope, D*q curvature. Independent symbolic arrays
% avoid SX handle aliasing. These exact rows are used for the SMC plant model.
% EXACT piecewise Hermite plant rows; independent SX handles are essential.
    import casadi.*
    N=SX.zeros(1,p.nq);B=SX.zeros(1,p.nq);D=SX.zeros(1,p.nq);
    for e=1:p.ne
        [Ne,Be,De]=symbolic_element_rows(s,e,p);
        if e==1, cond=s<=p.le;
        elseif e==p.ne, cond=s>(e-1)*p.le;
        else, cond=(s>(e-1)*p.le)&(s<=e*p.le);
        end
        N=N+if_else(cond,Ne,0);B=B+if_else(cond,Be,0);D=D+if_else(cond,De,0);
    end
end


function [u,d]=scheduled_smc_sample(y,r,rnext,tuned,CFG,SMC)
% ONLINE: measured-position lookup, PCHIP local parameters, matrix products.
% No online NLP, Riccati solve, matrix exponential or numerical plant integral.
    s=y(7)*SMC.scale(7);ss=min(max(s,SMC.sgrid(1)),SMC.sgrid(end));
    data=ppval(SMC.pp,ss);
    if tuned
        assert(SMC.hasDesign,'No accepted grid design is loaded.');a=ppval(SMC.nodePP,ss);
    else,a=zeros(16,1);end
    [u,S,beta,k,phi,lambda,pred]=smc_law_from_data(y,r,rnext,a,data,CFG);
    d=struct('S',S,'beta',beta,'k',k,'phi',phi,'lambda',lambda, ...
        'predictedDriftSurface',pred,'inputBias',data(286),'scheduleClamped',s~=ss, ...
        'parameterGuard',ss<CFG.smc.designGrid(1)||ss>CFG.smc.designGrid(end));
end


function [u,S,beta,k,phi,lambda,pred]=smc_law_from_data(y,r,rnext,a,data,CFG)
% Sixteen LOCAL parameters: a(1:14) surface multipliers, a(15)=log(k/k0),
% a(16)=log(phi/phi0). There are NO analytic position-slope coefficients.
% Reconstruct the dependent surface coefficient AFTER interpolation, so
% lambda'*Bd=1 also between knots. Input is absolute ub+delta-u.
    yb=data(1:15);Ad=reshape(data(16:240),15,15);Bd=data(241:255);
    dd=data(256:270);c0=data(271:285);ub=data(286);
    free=CFG.smc.freeIndices;fixed=CFG.smc.fixedIndex;
    lambda=c0.*0;lambda(free)=c0(free).*(1+a(1:14));
    lambda(fixed)=(1-lambda(free).'*Bd(free))/Bd(fixed);
    k=CFG.smc.k0*exp(a(15));phi=CFG.smc.phi0*exp(a(16));
    yr=vertcat(yb(1:6),r/CFG.smc.scale(7),yb(8:15));
    yrnext=vertcat(yb(1:6),rnext/CFG.smc.scale(7),yb(8:15));
    yp=yb+Ad*(y-yb)+dd;
    shift=CFG.mpc.Ts*(yb(7)*CFG.smc.scale(7)-r)/CFG.smc.scale(15);
    yp=vertcat(yp(1:14),yp(15)+shift);
    S=lambda.'*(y-yr);pred=lambda.'*(yp-yrnext);beta=lambda.'*Bd;
    u=ub+(CFG.smc.rho*S-k*tanh(S/phi)-pred)/beta;
end

function R=simulate_smc(CFG,SMC,Kplant,Mplant,Cplant,mode)
% The constrained design applies the optimized torque directly. The V2
% optimized controller and the common untuned SMC use the original limiter.
% In both designs, the integral state uses the same bounded Euler update.
% The recorded reaching residual uses the frozen surface at the previous
% sample. The final diagnostic uses the updated surface at the next sample.
    nq=CFG.p.nq;nx=14;Ts=CFG.mpc.Ts;Ksim=round(CFG.sim.Tsim/Ts);
    t=(0:Ksim)*Ts;
    [q0,u0]=equilibrium_at_s(CFG.traj.s0,Kplant,CFG.plant.p);
    x=[q0;CFG.traj.s0;zeros(nq+1,1)];eta=0;uprev=saturate(u0,CFG.lim.u_max);
    tuned=strcmp(mode,'OptimizedScheduledSMC');
    if tuned,w=SMC.parameters.nodeParameters;else,w=zeros(16,numel(CFG.smc.designGrid));end
    Xlog=nan(nx,Ksim+1);Xlog(:,1)=x;Ulog=nan(1,Ksim);
    rawlog=nan(1,Ksim);etaLog=nan(1,Ksim+1);etaLog(1)=eta;
    sref=nan(1,Ksim+1);dsref=sref;controlTime=nan(1,Ksim);
    surface=nan(1,Ksim);beta=surface;klog=surface;philog=surface;
    reachingResidual=surface;clipped=false(1,Ksim);scheduleClamped=clipped;
    projection=false(1,Ksim);preprojection=nan(1,Ksim);minInter=nan(1,Ksim);maxInter=minInter;
    maxInterSpeed=minInter;peakBeam=minInter;parameterGuard=false(1,Ksim);
    odeOpts=odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',Ts/5);
    for kk=1:Ksim
        tc=tic;
        [sref(kk),dsref(kk)]=reference_scalar(t(kk),CFG);
        [rn,~]=reference_scalar(t(kk+1),CFG);
        y=[x;eta]./SMC.scale;
        [raw,d]=scheduled_smc_sample(y,sref(kk),rn,tuned,CFG,SMC);
        assert(isfinite(raw)&&abs(d.beta-1)<1e-8,'BeamSMC:ControlLaw','Non-finite or non-normalized SMC command.');
        if tuned && CFG.smc.direct
            violation=max([0,abs(raw)-CFG.lim.u_max,abs(raw-uprev)-CFG.lim.du_max]);
            assert(violation<=CFG.smc.inputFeasibilityTolerance, ...
                'GridSMC:RawInputInfeasible', ...
                'Optimized SMC violates raw input bounds at step %d, t=%.6g s: u=%.9g, du=%.9g, violation=%.3g. No clipping applied.', ...
                kk,t(kk),raw,raw-uprev,violation);
            u=raw;
        else
            u=saturate(min(max(raw,uprev-CFG.lim.du_max),uprev+CFG.lim.du_max),CFG.lim.u_max);
        end
        clipped(kk)=abs(u-raw)>CFG.smc.rawClipTolerance;
        etaNext=eta+Ts*(x(7)-sref(kk));
        etaNext=min(max(etaNext,-CFG.smc.etaLimit),CFG.smc.etaLimit);
        controlTime(kk)=toc(tc); % excludes numerical plant simulation
        [xn,pdiag]=plant_step(x,u,Ts,Kplant,Mplant,Cplant,CFG.plant.p, ...
            odeOpts,t(kk),CFG.disturb);
        preprojection(kk)=xn(7);
        projection(kk)=xn(7)<CFG.lim.s_min||xn(7)>CFG.lim.s_max;
        xn=enforce_position_boundary(xn,7,14,CFG.lim);
        yn=[xn;etaNext]./SMC.scale;
        % Actual next-state surface in the SAME frozen coordinates/lambda.
        % This is a residual test, not an assertion of perfect reaching.
        ss=min(max(x(7),SMC.sgrid(1)),SMC.sgrid(end));
        bd=ppval(SMC.pp,ss);
        frozenRef=[bd(1:6);rn/SMC.scale(7);zeros(8,1)];
        Snext=d.lambda.'*(yn-frozenRef);
        reachingResidual(kk)=Snext-(CFG.smc.rho*d.S-d.k*tanh(d.S/d.phi));
        Xlog(:,kk+1)=xn;Ulog(kk)=u;rawlog(kk)=raw;etaLog(kk+1)=etaNext;
        surface(kk)=d.S;beta(kk)=d.beta;klog(kk)=d.k;philog(kk)=d.phi;
        scheduleClamped(kk)=d.scheduleClamped;parameterGuard(kk)=d.parameterGuard;
        minInter(kk)=pdiag.minPosition;maxInter(kk)=pdiag.maxPosition;
        maxInterSpeed(kk)=pdiag.peakSpeed;peakBeam(kk)=pdiag.peakAbsBeamCoordinate;
        x=xn;eta=etaNext;uprev=u;
    end
    [sref(end),dsref(end)]=reference_scalar(t(end),CFG);
    nl=nan(1,Ksim);fl=false(1,Ksim);
    R=pack_result(t,Xlog,Ulog,sref,dsref,nl,nl,true(1,Ksim),fl,fl, ...
        repmat("SMC explicit feedback",1,Ksim),cell(1,Ksim),cell(1,Ksim));
    R.controlTime=controlTime;R.Uraw=rawlog;R.eta=etaLog;R.u0=saturate(u0,CFG.lim.u_max);
    R.positionProjection=projection;R.preprojectionPosition=preprojection;
    R.minInterPosition=minInter;R.maxInterPosition=maxInter;R.peakInterSpeed=maxInterSpeed;
    R.peakInterBeamCoordinate=peakBeam;
    R.smc=struct('w',w,'S',surface,'beta',beta,'k',klog,'phi',philog, ...
        'reachingResidual',reachingResidual,'actuatorClipped',clipped, ...
        'scheduleClamped',scheduleClamped,'parameterLimitMatch',SMC.limitMatch,'parameterGuard',parameterGuard, ...
        'parameterization','16 local parameters per knot; PCHIP');
    % Re-evaluate the terminal surface outside the measured controller time.
    [~,last]=scheduled_smc_sample([x;eta]./SMC.scale,sref(end),sref(end),tuned,CFG,SMC);
    R.smc.scheduledResidual=[surface(2:end),last.S] - ...
        (CFG.smc.rho*surface-klog.*tanh(surface./philog));
end


function J=smc_trajectory_objective(R,CFG)
% Report the same sampled performance functional for every controller.
% This retrospective score excludes parameter regularization.
    e=R.X(7,:)-R.sref;ev=R.X(14,:)-R.dsref;
    du=diff([R.u0 R.U]);
    J=CFG.mpc.Ts*sum(1e4*e(1:end-1).^2+100*ev(1:end-1).^2+.2*R.U.^2+du.^2)/1000 ...
        +1000*e(end)^2+10*R.X(14,end)^2;
end


function V=check_smc_implementation(CFG,SMC,Kb,Mb,Cb) %#ok<INUSD>
% Algebraic/geometry checks only; report separately from nonlinear validation.
% At each dense query the dependent surface entry is reconstructed, not
% interpolated, and the affine identity includes the input bias ub.
    p=CFG.p;nodes=(0:p.ne).'*p.le;qfull=zeros(8,1);
    qfull(1:2:end)=nodes.*(p.L-nodes);qfull(2:2:end)=p.L-2*nodes;
    q=qfull(p.active_indices);geometry=0;identity=0;normalization=0;ratio=0;
    for s=linspace(SMC.sgrid(1),SMC.sgrid(end),1001)
        [N,B,D]=get_interpolation_numeric(s,p);
        geometry=max(geometry,max(abs([N*q-s*(p.L-s),B*q-(p.L-2*s),D*q+2])));
        data=ppval(SMC.pp,s);y=data(1:15);y(15)=.01;
        for tuned=[false,SMC.hasDesign]
            [raw,d]=scheduled_smc_sample(y,s,s+.001,tuned,CFG,SMC);
            identity=max(identity,abs(d.predictedDriftSurface+d.beta*(raw-d.inputBias)- ...
                (CFG.smc.rho*d.S-d.k*tanh(d.S/d.phi))));
            normalization=max(normalization,abs(d.beta-1));ratio=max(ratio,d.k/d.phi);
        end
    end
    passed=geometry<1e-10&&identity<1e-8&&normalization<1e-10;
    V=struct('HermitePolynomialResidual',geometry,'AffineReachingResidual',identity, ...
        'InputNormalizationResidual',normalization,'MaximumKoverPhi',ratio, ...
        'AlgebraPassed',passed,'OptimizedGridPresent',SMC.hasDesign, ...
        'StateCount',14,'IntegralStates',1,'ParametersPerNode',16, ...
        'NumberOfDesignNodes',numel(CFG.smc.designGrid),'NativeMATLABAlgebraChecksExecuted',true);
    assert(passed,'GridSMC:AlgebraFailed','Geometry, normalization, or sampled reaching check failed.');
end


function T=smc_pairwise_table(M)
% Compare tuned SMC with the same unoptimized scheduled family by scenario.
% Positive improvement percentages favor tuned SMC; losses in other metrics
% are retained. The pair does not isolate the benefit of scheduling itself.
% Positive percentage means improvement of optimized over the SAME seed.
% Torque effort and terminal error are retained even when they worsen.
    ids=unique(M.ScenarioNumber,'stable');rows=cell(0,1);
    for is=ids.'
        A=M(M.ScenarioNumber==is&M.Controller=="Unoptimized scheduled SMC",:);
        B=M(M.ScenarioNumber==is&(M.Controller=="Gridwise tuned SMC" | M.Controller=="Optimized scheduled SMC"),:);
        if isempty(A)||isempty(B),continue;end
        denom=max(A.RMSE_mm,eps);
        rows{end+1}=table(is,A.ScenarioID,100*(1-B.RMSE_mm/denom), ...
            A.RMSE_mm,B.RMSE_mm,A.FinalError_mm,B.FinalError_mm, ...
            A.PeakTorque_Nm,B.PeakTorque_Nm,A.ActuatorClipped_pct,B.ActuatorClipped_pct, ...
            'VariableNames',{'ScenarioNumber','ScenarioID','RMSE_Improvement_pct', ...
            'SeedRMSE_mm','OptimizedRMSE_mm','SeedFinalError_mm','OptimizedFinalError_mm', ...
            'SeedPeakTorque_Nm','OptimizedPeakTorque_Nm','SeedClipped_pct','OptimizedClipped_pct'}); %#ok<AGROW>
    end
    if isempty(rows),T=table();else,T=vertcat(rows{:});end
end


function [Kb,Mb,Cb]=assemble_reduced_beam(p)
% Assemble cubic-Hermite Euler--Bernoulli element stiffness/mass matrices.
% Apply simple-support displacement constraints via active_indices; rotations
% remain free. Output Kb [stiffness], Mb [mass], Cb=alpha*Mb+beta*Kb.
    nfull=2*(p.ne+1); Kfull=zeros(nfull); Mfull=zeros(nfull); l=p.le;
    ke=(p.E*p.I/l^3)*[12 6*l -12 6*l;6*l 4*l^2 -6*l 2*l^2; ...
        -12 -6*l 12 -6*l;6*l 2*l^2 -6*l 4*l^2];
    me=(p.rhoA*l/420)*[156 22*l 54 -13*l;22*l 4*l^2 13*l -3*l^2; ...
        54 13*l 156 -22*l;-13*l -3*l^2 -22*l 4*l^2];
    for e=1:p.ne
        ix=(2*e-1):(2*e+2);
        Kfull(ix,ix)=Kfull(ix,ix)+ke;
        Mfull(ix,ix)=Mfull(ix,ix)+me;
    end
    a=p.active_indices;
    Kb=Kfull(a,a); Mb=Mfull(a,a);
    Cb=p.alpha*Mb+p.beta*Kb;
end

%% ========================================================================
% NMPC CONSTRUCTION
% =========================================================================

function M=build_nmpc(CFG,Kb,Mb,Cb,mode)
% Construct one constrained CasADi Opti problem for Frozen or NonFrozen.
% Physical state dimension 14; implicit-midpoint prediction, horizon N.
% Both impose amplitude/rate, position and ball-speed inequalities explicitly.
% Frozen has one numeric N/B/D row triplet; NonFrozen has one per stage.
% Those numeric rows remain constant DURING each solve. simulate_nmpc updates
% the schedule and can perform a second solve. This is not a full symbolic
% moving-contact function inside this NLP. Weights are defined in default_configuration.
    import casadi.*
    p=CFG.p; nq=p.nq; nx=2*(nq+1); N=CFG.mpc.N; Ts=CFG.mpc.Ts;

    x=SX.sym(['x_' mode],nx,1); u=SX.sym(['u_' mode],1,1);
    q=x(1:nq); s=x(nq+1); dq=x(nq+2:2*nq+1); ds=x(end);
    Np=SX.sym(['Nbar_' mode],1,nq);
    Bp=SX.sym(['Bbar_' mode],1,nq);
    Dp=SX.sym(['Dbar_' mode],1,nq);

    af=ball_beam_accel_casadi(q,dq,ds,u,Np,Bp,Dp,Kb,Mb,Cb,p);
    fFrozen=Function(['rhsFrozen_' mode],{x,u,Np,Bp,Dp},{vertcat(dq,ds,af)});

    opti=Opti(); X=opti.variable(nx,N+1); U=opti.variable(1,N);
    x0p=opti.parameter(nx,1); uprevp=opti.parameter(1,1);
    srefp=opti.parameter(1,N+1); dsrefp=opti.parameter(1,N+1);
    qrefp=opti.parameter(nq,N+1); urefp=opti.parameter(1,N);
    if strcmp(mode,'NonFrozen'), nsched=N; else, nsched=1; end
    Nbarp=opti.parameter(nsched,nq);
    Bbarp=opti.parameter(nsched,nq);
    Dbarp=opti.parameter(nsched,nq);

    opti.subject_to(X(:,1)==x0p);
    for k=1:N
        xm=0.5*(X(:,k)+X(:,k+1));
        if strcmp(mode,'NonFrozen')
            fm=fFrozen(xm,U(k),Nbarp(k,:),Bbarp(k,:),Dbarp(k,:));
        else
            fm=fFrozen(xm,U(k),Nbarp,Bbarp,Dbarp);
        end
        opti.subject_to(X(:,k+1)==X(:,k)+Ts*fm);
    end

    sidx=nq+1; dqidx=(nq+2):(2*nq+1); dsidx=nx;
    opti.subject_to(U>=-CFG.lim.u_max); opti.subject_to(U<=CFG.lim.u_max);
    opti.subject_to(X(sidx,:)>=CFG.lim.s_min); opti.subject_to(X(sidx,:)<=CFG.lim.s_max);
    opti.subject_to(X(dsidx,:)>=-CFG.lim.ds_max); opti.subject_to(X(dsidx,:)<=CFG.lim.ds_max);
    opti.subject_to(U(1)-uprevp>=-CFG.lim.du_max);
    opti.subject_to(U(1)-uprevp<= CFG.lim.du_max);
    for k=2:N
        opti.subject_to(U(k)-U(k-1)>=-CFG.lim.du_max);
        opti.subject_to(U(k)-U(k-1)<= CFG.lim.du_max);
    end

    J=0;
    for k=1:N
        eq=X(1:nq,k)-qrefp(:,k); edq=X(dqidx,k);
        es=X(sidx,k)-srefp(k); eds=X(dsidx,k)-dsrefp(k);
        eu=U(k)-urefp(k);
        if k==1, du=U(k)-uprevp; else, du=U(k)-U(k-1); end
        J=J+eq.'*CFG.W.Qq*eq+edq.'*CFG.W.Qdq*edq+ ...
            CFG.W.s*es^2+CFG.W.ds*eds^2+CFG.W.u*eu^2+CFG.W.du*du^2;
    end
    eq=X(1:nq,N+1)-qrefp(:,N+1); edq=X(dqidx,N+1);
    es=X(sidx,N+1)-srefp(N+1); eds=X(dsidx,N+1)-dsrefp(N+1);
    J=J+eq.'*CFG.Wf.Qq*eq+edq.'*CFG.Wf.Qdq*edq+ ...
        CFG.Wf.s*es^2+CFG.Wf.ds*eds^2;
    opti.minimize(J);
    ipoptOptions=CFG.ipopt;
    if strcmp(mode,'NonFrozen')
        ipoptOptions.max_iter=120;
        ipoptOptions.max_cpu_time=15;
    end
    opti.solver('ipopt',CFG.opti,ipoptOptions);

    M=struct('opti',opti,'X',X,'U',U,'x0p',x0p,'uprevp',uprevp, ...
        'srefp',srefp,'dsrefp',dsrefp,'qrefp',qrefp,'urefp',urefp, ...
        'Nbarp',Nbarp,'Bbarp',Bbarp,'Dbarp',Dbarp,'nx',nx,'nq',nq);
    M.idx.q=1:nq; M.idx.s=sidx; M.idx.dq=dqidx; M.idx.ds=dsidx;
end


function acc=ball_beam_accel_casadi(q,dq,ds,u,Nb,Bb,Db,Kb,Mb,Cb,p)
% Nominal nonlinear acceleration vector [ddq(6);dds] from supplied contact rows.
% Includes moving-contact inertia, convective terms, Rayleigh damping,
% elasticity and gravity; u acts as a left-boundary torque. Mass regularization
% is retained from the original study. Used by predictor/SMC setup graphs.
    import casadi.*
    nq=p.nq; K=DM(Kb); MM=DM(Mb); C=DM(Cb);
    slope=Bb*q; slopeVel=Bb*dq; curvature=Db*q;
    Mqq=MM+p.mb*(Nb.'*Nb); Mqs=p.mb*Nb.'*slope;
    Mss=p.mb+p.Ib/p.Rb^2+p.mb*slope^2;
    Msys=[Mqq Mqs;Mqs.' Mss]+p.reg_M*SX.eye(nq+1);
    Cq=C*dq+2*p.mb*Nb.'*slopeVel*ds+p.mb*Nb.'*curvature*ds^2;
    Cs=2*p.mb*slope*slopeVel*ds+p.mb*slope*curvature*ds^2;
    Gq=K*q+p.mb*p.g*Nb.'; Gs=p.mb*p.g*slope;
    tau=vertcat(u,SX.zeros(nq,1));
    acc=solve(Msys,tau-vertcat(Cq,Cs)-vertcat(Gq,Gs));
end


function [Nr,Br,Dr]=symbolic_element_rows(s,e,p)
% Cubic Hermite element rows for deflection/slope/curvature at position s.
% Assemble into global DOFs then reduce by active_indices. Separate SX handles
% are essential: assigning multiple symbolic arrays from one handle is unsafe.
    import casadi.*
    l=p.le; xi=(s-(e-1)*l)/l;
    N=[1-3*xi^2+2*xi^3,l*(xi-2*xi^2+xi^3),3*xi^2-2*xi^3,l*(-xi^2+xi^3)];
    B=[(-6*xi+6*xi^2)/l,1-4*xi+3*xi^2,(6*xi-6*xi^2)/l,-2*xi+3*xi^2];
    D=[(-6+12*xi)/l^2,(-4+6*xi)/l,(6-12*xi)/l^2,(-2+6*xi)/l];
    nf=SX.zeros(1,2*(p.ne+1));
    bf=SX.zeros(1,2*(p.ne+1));
    df=SX.zeros(1,2*(p.ne+1)); % independent symbolic objects
    ix=(2*e-1):(2*e+2); nf(:,ix)=N; bf(:,ix)=B; df(:,ix)=D;
    Nr=nf(:,p.active_indices); Br=bf(:,p.active_indices); Dr=df(:,p.active_indices);
end

%% ========================================================================
% NMPC CLOSED LOOP
% =========================================================================

function R=simulate_nmpc(CFG,M,Kb,Mb,Cb,Kplant,Mplant,Cplant,mode,seed)
% Nonlinear sampled closed loop for a previously built NMPC problem.
% Each step updates references, contact rows and warm starts; a cold retry is
% attempted on solver failure, then the previous applied input is the fallback.
% NonFrozen may initialize its first guess from the already-run Frozen record;
% subsequent shifted warm starts take precedence. Preserve/report this order
% for fairness and timing. A correction solve updates the numeric contact rows.
% solveTime includes attempts/refinement; controlTime additionally includes
% reference preparation/actuator handling. Neither delays simulated actuation.
    p=CFG.p; nq=p.nq; N=CFG.mpc.N; Ts=CFG.mpc.Ts;
    Ksim=round(CFG.sim.Tsim/Ts); t=(0:Ksim)*Ts;
    [q0,u0]=equilibrium_at_s(CFG.traj.s0,Kplant,CFG.plant.p);
    x=[q0;CFG.traj.s0;zeros(nq,1);0]; uprev=saturate(u0,CFG.lim.u_max);

    Xlog=nan(M.nx,Ksim+1); Xlog(:,1)=x; Ulog=nan(1,Ksim);
    srefLog=nan(1,Ksim+1); dsrefLog=nan(1,Ksim+1);
    solveTime=nan(1,Ksim); iterations=nan(1,Ksim);
    success=false(1,Ksim); cold=false(1,Ksim); fallback=false(1,Ksim);
    status=strings(1,Ksim); Xpred=cell(1,Ksim); Upred=cell(1,Ksim);
    Xws=[]; Uws=[]; lamg=[];
    controlTime=nan(1,Ksim);rawlog=nan(1,Ksim);projection=false(1,Ksim);
    minInter=nan(1,Ksim);maxInter=minInter;maxInterSpeed=minInter;
    odeOpts=odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',Ts/5);

    for kk=1:Ksim
        controlClock=tic;
        [sref,dsref]=reference_horizon(t(kk),CFG,N,Ts);
        [qref,uref]=equilibrium_reference_horizon(sref,Kb,p);
        srefLog(kk)=sref(1); dsrefLog(kk)=dsref(1);
        M.opti.set_value(M.x0p,x); M.opti.set_value(M.uprevp,uprev);
        M.opti.set_value(M.srefp,sref); M.opti.set_value(M.dsrefp,dsref);
        M.opti.set_value(M.qrefp,qref); M.opti.set_value(M.urefp,uref(1:N));
        if strcmp(mode,'Frozen')
            [Nb,Bb,Db]=get_interpolation_smooth_numeric(x(M.idx.s),p,CFG.num.epsS);
            M.opti.set_value(M.Nbarp,Nb); M.opti.set_value(M.Bbarp,Bb); M.opti.set_value(M.Dbarp,Db);
        end

        Xguess=[qref;sref;zeros(nq,N+1);dsref]; Uguess=uref(1:N);
        if strcmp(mode,'NonFrozen')&&~isempty(seed)&&kk<=numel(seed.Xpred)
            Xseed=seed.Xpred{kk}; Useed=seed.Upred{kk};
            if ~isempty(Xseed)&&~isempty(Useed)&&all(size(Xseed)==size(Xguess))&&all(size(Useed)==size(Uguess)) ...
                    &&all(isfinite(Xseed(:)))&&all(isfinite(Useed(:)))
                Xguess=Xseed; Xguess(:,1)=x; Uguess=Useed;
            end
        end
        if isempty(Xws)
            M.opti.set_initial(M.X,Xguess); M.opti.set_initial(M.U,Uguess);
            Xschedule=Xguess;
        else
            M.opti.set_initial(M.X,Xws); M.opti.set_initial(M.U,Uws);
            Xschedule=Xws;
            try
                if ~isempty(lamg)
                    M.opti.set_initial(M.opti.lam_g,lamg);
                end
            catch
            end
        end
        if strcmp(mode,'NonFrozen')
            [Ntraj,Btraj,Dtraj]=prediction_interpolation_schedule(Xschedule,M.idx.s,p,CFG.num.epsS,N);
            M.opti.set_value(M.Nbarp,Ntraj);
            M.opti.set_value(M.Bbarp,Btraj);
            M.opti.set_value(M.Dbarp,Dtraj);
        end

        solved=false; sol=[]; elapsed=0;
        for attempt=1:2
            ts=tic;
            try
                sol=M.opti.solve(); elapsed=elapsed+toc(ts); solved=true;
                if attempt==2, cold(kk)=true; end
                break;
            catch ME
                elapsed=elapsed+toc(ts);
                if attempt==1
                    cold(kk)=true; Xws=[]; Uws=[]; lamg=[];
                    M.opti.set_initial(M.X,Xguess); M.opti.set_initial(M.U,Uguess);
                    if strcmp(mode,'NonFrozen')
                        [Ntraj,Btraj,Dtraj]=prediction_interpolation_schedule(Xguess,M.idx.s,p,CFG.num.epsS,N);
                        M.opti.set_value(M.Nbarp,Ntraj);
                        M.opti.set_value(M.Bbarp,Btraj);
                        M.opti.set_value(M.Dbarp,Dtraj);
                    end
                else
                    status(kk)="failed: "+string(ME.message);
                end
            end
        end
        solveTime(kk)=elapsed;
        if solved
            st=M.opti.stats();
            if isfield(st,'return_status'), status(kk)=string(st.return_status); end
            if isfield(st,'iter_count'), iterations(kk)=st.iter_count; end
            Xopt=sol.value(M.X); Uopt=sol.value(M.U);
            success(kk)=all(isfinite(Xopt(:)))&&all(isfinite(Uopt(:)));
            try
                lamg=sol.value(M.opti.lam_g);
            catch
                lamg=[];
            end
            % One correction pass makes the stagewise schedule consistent
            % with the trajectory just predicted.  The first feasible pass
            % is retained if this optional refinement does not converge.
            if strcmp(mode,'NonFrozen')&&success(kk)
                [Ntraj,Btraj,Dtraj]=prediction_interpolation_schedule(Xopt,M.idx.s,p,CFG.num.epsS,N);
                M.opti.set_value(M.Nbarp,Ntraj);
                M.opti.set_value(M.Bbarp,Btraj);
                M.opti.set_value(M.Dbarp,Dtraj);
                M.opti.set_initial(M.X,Xopt); M.opti.set_initial(M.U,Uopt);
                try
                    if ~isempty(lamg), M.opti.set_initial(M.opti.lam_g,lamg); end
                    ts=tic; sol2=M.opti.solve(); solveTime(kk)=solveTime(kk)+toc(ts);
                    X2=sol2.value(M.X); U2=sol2.value(M.U);
                    if all(isfinite(X2(:)))&&all(isfinite(U2(:)))
                        Xopt=X2; Uopt=U2; sol=sol2;
                        st2=M.opti.stats();
                        if isfield(st2,'return_status'), status(kk)=string(st2.return_status)+" (2-pass)"; end
                        if isfield(st2,'iter_count'), iterations(kk)=iterations(kk)+st2.iter_count; end
                        try, lamg=sol2.value(M.opti.lam_g); catch, lamg=[]; end
                    end
                catch
                    solveTime(kk)=solveTime(kk)+toc(ts);
                    status(kk)=status(kk)+" (1-pass; refinement skipped)";
                end
            end
        else
            Xopt=Xguess; Uopt=Uguess; fallback(kk)=true;
        end
        if solved&&success(kk), u=Uopt(1); else, u=uprev; fallback(kk)=true; end
        rawlog(kk)=u;
        u=min(max(u,uprev-CFG.lim.du_max),uprev+CFG.lim.du_max);
        u=saturate(u,CFG.lim.u_max);
        Ulog(kk)=u; Xpred{kk}=Xopt; Upred{kk}=Uopt;
        controlTime(kk)=toc(controlClock);
        [x,pdiag]=plant_step(x,u,Ts,Kplant,Mplant,Cplant,CFG.plant.p, ...
            odeOpts,t(kk),CFG.disturb);
        projection(kk)=x(M.idx.s)<CFG.lim.s_min||x(M.idx.s)>CFG.lim.s_max;
        minInter(kk)=pdiag.minPosition;maxInter(kk)=pdiag.maxPosition;maxInterSpeed(kk)=pdiag.peakSpeed;
        [x]=enforce_position_boundary(x,M.idx.s,M.idx.ds,CFG.lim);
        Xlog(:,kk+1)=x; uprev=u;
        if solved&&success(kk)
            Xws=[Xopt(:,2:end),Xopt(:,end)]; Uws=[Uopt(:,2:end),Uopt(:,end)];
        else
            Xws=[]; Uws=[];
        end
        if kk==1||mod(kk,CFG.log.progress_every)==0||kk==Ksim
            fprintf('%-18s step %3d/%3d | s=%7.4f | solve=%7.1f ms | %s\n', ...
                controller_display_name(mode),kk,Ksim,x(M.idx.s),1e3*solveTime(kk),status(kk));
        end
    end
    [srefLog(end),dsrefLog(end)]=reference_scalar(t(end),CFG);
    R=pack_result(t,Xlog,Ulog,srefLog,dsrefLog,solveTime,iterations,success,cold,fallback,status,Xpred,Upred);
    R.controlTime=controlTime;R.Uraw=rawlog;R.u0=saturate(u0,CFG.lim.u_max);
    R.positionProjection=projection;R.minInterPosition=minInter;
    R.maxInterPosition=maxInter;R.peakInterSpeed=maxInterSpeed;
end

%% ========================================================================
% SCHEDULED AND NON-SCHEDULED LQI
% =========================================================================

function LQI=build_scheduled_lqi(CFG,Kb,Mb,Cb)
% OFFLINE LQI setup: continuous augmented LQR gains on a 40-position grid and
% a fixed gain at fixed_s=0.30 m. Scheduling interpolates K/qeq/ueq by pchip.
% Q and R penalize deviations/input but do not impose torque inequalities.
% Regularized trim calculations near the internal singularity are retained;
% do not treat their interpolation as proof of equilibrium feasibility.
    p=CFG.p; nq=p.nq;
    smin=CFG.lqi.grid_min;
    smax=CFG.lqi.grid_max;
    sgrid=linspace(smin,smax,CFG.lqi.Ns);
    Kgrid=nan(CFG.lqi.Ns,2*(nq+1)+1);
    qeqgrid=nan(CFG.lqi.Ns,nq); ueqgrid=nan(CFG.lqi.Ns,1);
    for i=1:numel(sgrid)
        [qeq,ueq]=equilibrium_at_s(sgrid(i),Kb,p);
        [Aaug,Baug]=linearize_augmented(sgrid(i),qeq,Kb,Mb,Cb,p);
        Kgrid(i,:)=lqr(Aaug,Baug,CFG.lqi.Q,CFG.lqi.R);
        qeqgrid(i,:)=qeq.'; ueqgrid(i)=ueq;
    end
    sfixed=min(max(CFG.lqi.fixed_s,p.s_eps),p.L-p.s_eps);
    [qfixed,ufixed]=equilibrium_at_s(sfixed,Kb,p);
    [Afixed,Bfixed]=linearize_augmented(sfixed,qfixed,Kb,Mb,Cb,p);
    Kfixed=lqr(Afixed,Bfixed,CFG.lqi.Q,CFG.lqi.R);
    LQI=struct('sgrid',sgrid,'Kgrid',Kgrid,'qeqgrid',qeqgrid,'ueqgrid',ueqgrid, ...
        'fixed_s',sfixed,'Kfixed',Kfixed,'qfixed',qfixed,'ufixed',ufixed);
end


function R=simulate_lqi(CFG,LQI,Kplant,Mplant,Cplant,mode)
% Sampled direct LQI feedback on the same nonlinear plant and hard actuator.
% Both LQI variants use the same integral clamp/leak/guard and error deadband.
% The integral is held near rest and leaks under clipping/near saturation.
% Record raw demand as Uraw separately from applied U; clipping is intentional.
% No online optimization is performed; solveTime remains NaN, not zero.
    p=CFG.p; nq=p.nq; nx=2*(nq+1); Ts=CFG.mpc.Ts;
    Ksim=round(CFG.sim.Tsim/Ts); t=(0:Ksim)*Ts;
    [q0,u0]=equilibrium_at_s(CFG.traj.s0,Kplant,CFG.plant.p);
    x=[q0;CFG.traj.s0;zeros(nq,1);0]; xi=0;
    uprev=saturate(u0,CFG.lim.u_max);
    odeOpts=odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',Ts/5);
    Xlog=nan(nx,Ksim+1); Xlog(:,1)=x; Ulog=nan(1,Ksim);
    srefLog=nan(1,Ksim+1); dsrefLog=nan(1,Ksim+1);
    controlTime=nan(1,Ksim);rawlog=nan(1,Ksim);projection=false(1,Ksim);
    minInter=nan(1,Ksim);maxInter=minInter;maxInterSpeed=minInter;
    for kk=1:Ksim
        controlClock=tic;
        [srefLog(kk),dsrefLog(kk)]=reference_scalar(t(kk),CFG);
        udes=lqi_control(t(kk),[x;xi],CFG,LQI,mode);rawlog(kk)=udes;
        u=saturate(min(max(udes,uprev-CFG.lim.du_max), ...
            uprev+CFG.lim.du_max),CFG.lim.u_max);
        Ulog(kk)=u;
        e=x(nq+1)-srefLog(kk);
        if abs(e)<CFG.lqi.e_hold&&abs(x(end))<1e-3
            xidot=0;
        elseif abs(u)>=CFG.lqi.aw_guard*CFG.lim.u_max || ...
                abs(udes-u)>1e-10
            xidot=-CFG.lqi.int_leak*xi;
        else
            xidot=e-CFG.lqi.int_leak*xi;
        end
        xi=min(max(xi+Ts*xidot,-CFG.lqi.int_clamp),CFG.lqi.int_clamp);
        controlTime(kk)=toc(controlClock);
        [x,pdiag]=plant_step(x,u,Ts,Kplant,Mplant,Cplant,CFG.plant.p, ...
            odeOpts,t(kk),CFG.disturb);
        projection(kk)=x(nq+1)<CFG.lim.s_min||x(nq+1)>CFG.lim.s_max;
        minInter(kk)=pdiag.minPosition;maxInter(kk)=pdiag.maxPosition;maxInterSpeed(kk)=pdiag.peakSpeed;
        x=enforce_position_boundary(x,nq+1,nx,CFG.lim);
        Xlog(:,kk+1)=x; uprev=u;
    end
    [srefLog(end),dsrefLog(end)]=reference_scalar(t(end),CFG);
    fprintf('%-18s completed | final s=%7.4f\n',controller_display_name(mode),Xlog(nq+1,end));
    nanlog=nan(1,Ksim); falselog=false(1,Ksim); truelog=true(1,Ksim);
    R=pack_result(t,Xlog,Ulog,srefLog,dsrefLog,nanlog,nanlog,truelog,falselog,falselog, ...
        repmat("not applicable",1,Ksim),cell(1,Ksim),cell(1,Ksim));
    R.controlTime=controlTime;R.Uraw=rawlog;R.u0=saturate(u0,CFG.lim.u_max);
    R.positionProjection=projection;R.minInterPosition=minInter;
    R.maxInterPosition=maxInter;R.peakInterSpeed=maxInterSpeed;
end


function u=lqi_control(t,z,CFG,LQI,mode)
% Return RAW torque u_eq-K*(z-zref); hard limits are applied by the caller.
% ScheduledLQI uses measured ball position to interpolate gain/rest references;
% NonScheduledLQI keeps K/qeq/ueq at fixed_s. Reference position is time varying,
% but reference velocities in this inherited LQI law are set to zero.
    nq=CFG.p.nq; nx=2*(nq+1); x=z(1:nx);
    [sref,~]=reference_scalar(t,CFG);
    if strcmp(mode,'ScheduledLQI')
        ss=min(max(x(nq+1),LQI.sgrid(1)),LQI.sgrid(end));
        qeq=interp1(LQI.sgrid,LQI.qeqgrid,ss,'pchip').';
        ueq=interp1(LQI.sgrid,LQI.ueqgrid,ss,'pchip');
        K=interp1(LQI.sgrid,LQI.Kgrid,ss,'pchip');
    else
        qeq=LQI.qfixed; ueq=LQI.ufixed; K=LQI.Kfixed;
    end
    zc=z; zc(end)=min(max(z(end),-CFG.lqi.int_clamp),CFG.lqi.int_clamp);
    zref=[qeq;sref;zeros(nq+1,1);0];
    u=ueq-K*(zc-zref); % raw command; common actuator applies the bounds
end


function [Aaug,Baug]=linearize_augmented(s0,qeq,Kb,Mb,Cb,p)
% Construct the original small-motion augmented plant used by the LQI design.
% At supplied s0/qeq, combine beam/ball inertia, stiffness/gravity and damping.
% Add one integral state with derivative ball-position error for lqr setup.
    [Nb,Bb,Db]=get_interpolation_numeric(s0,p); nq=p.nq;
    M0=[Mb+p.mb*(Nb.'*Nb),p.mb*(Nb.'*(Bb*qeq)); ...
        (p.mb*(Nb.'*(Bb*qeq))).',p.mb+p.Ib/p.Rb^2+p.mb*(Bb*qeq)^2]+p.reg_M*eye(nq+1);
    K0=[Kb,p.mb*p.g*Bb.';p.mb*p.g*Bb,p.mb*p.g*(Db*qeq)];
    C0=[Cb,zeros(nq,1);zeros(1,nq+1)];
    A=[zeros(nq+1),eye(nq+1);-M0\K0,-M0\C0];
    B=[zeros(nq+1,1);M0\[1;zeros(nq,1)]];
    Cxi=[zeros(1,nq),1,zeros(1,nq+1)];
    Aaug=[A,zeros(2*(nq+1),1);Cxi,0];
    Baug=[B;0];
end

%% ========================================================================
% SHARED NONLINEAR PLANT, EQUILIBRIUM, AND REFERENCE
% =========================================================================

function [xnext,diagnostic]=plant_step(x,u,Ts,Kb,Mb,Cb,p,opts,t0,disturb)
% SHARED plant integration for every controller over one ZOH sample.
% Split at disturbance pulse edges, integrate each constant-input subinterval
% with ode15s, and record inter-sample extrema at returned solver nodes.
% External disturbance is added AFTER actuator limiting; it is not actuator
% torque demand. Extrema are sampled diagnostics, not analytic bounds.
% The torque pulse is constant on each open subinterval. Splitting exactly
% at 4.50/4.70 s avoids integrating across its discontinuities. All six
% controllers call this SAME nonlinear ode15s plant and boundary treatment.
    breaks=[t0 t0+Ts];
    if disturb.start>t0+1e-12&&disturb.start<t0+Ts-1e-12,breaks(end+1)=disturb.start;end
    if disturb.stop>t0+1e-12&&disturb.stop<t0+Ts-1e-12,breaks(end+1)=disturb.stop;end
    breaks=sort(breaks);xnext=x;
    diagnostic=struct('minPosition',x(p.nq+1),'maxPosition',x(p.nq+1), ...
        'peakSpeed',abs(x(end)),'peakAbsBeamCoordinate',max(abs(x(1:p.nq))));
    quiet=struct('amplitude',0,'start',Inf,'stop',Inf);
    for j=1:numel(breaks)-1
        midpoint=.5*(breaks(j)+breaks(j+1));applied=u;
        if midpoint>=disturb.start&&midpoint<disturb.stop,applied=applied+disturb.amplitude;end
        [~,xx]=ode15s(@(~,z)plant_rhs(z,applied,Kb,Mb,Cb,p,0,quiet), ...
            [breaks(j) breaks(j+1)],xnext,opts);
        xnext=xx(end,:).';
        diagnostic.minPosition=min(diagnostic.minPosition,min(xx(:,p.nq+1)));
        diagnostic.maxPosition=max(diagnostic.maxPosition,max(xx(:,p.nq+1)));
        diagnostic.peakSpeed=max(diagnostic.peakSpeed,max(abs(xx(:,end))));
        diagnostic.peakAbsBeamCoordinate=max(diagnostic.peakAbsBeamCoordinate,max(max(abs(xx(:,1:p.nq)))));
    end
end


function dx=plant_rhs(x,u,Kb,Mb,Cb,p,t,disturb)
% Physical 14-state nonlinear plant derivative [dq;ds;ddq;dds].
% Contact interpolation position is clipped to the beam's interior endpoints
% to evaluate the model. The separate post-step state projection is logged.
% All controllers use the same model/regularization and scenario plant E.
    nq=p.nq; q=x(1:nq); s=x(nq+1); dq=x(nq+2:2*nq+1); ds=x(end);
    s=min(max(s,p.s_eps),p.L-p.s_eps);
    [Nb,Bb,Db]=get_interpolation_numeric(s,p);
    slope=Bb*q; slopeVel=Bb*dq; curvature=Db*q;
    Mqq=Mb+p.mb*(Nb.'*Nb); Mqs=p.mb*Nb.'*slope;
    Mss=p.mb+p.Ib/p.Rb^2+p.mb*slope^2;
    Msys=[Mqq Mqs;Mqs.' Mss]+p.reg_M*eye(nq+1);
    Cq=Cb*dq+2*p.mb*Nb.'*slopeVel*ds+p.mb*Nb.'*curvature*ds^2;
    Cs=2*p.mb*slope*slopeVel*ds+p.mb*slope*curvature*ds^2;
    Gq=Kb*q+p.mb*p.g*Nb.'; Gs=p.mb*p.g*slope;
    applied=u;
    if t>=disturb.start && t<disturb.stop
        applied=applied+disturb.amplitude;
    end
    acc=Msys\([applied;zeros(nq,1)]-[Cq;Cs]-[Gq;Gs]);
    dx=[dq;ds;acc];
end


function x=enforce_position_boundary(x,sidx,dsidx,lim)
% Numerical post-step end-stop projection, retained and counted in results.
% Clamp s and cancel outward ds. This intervention is not a controller success
% or a validated physical contact-impact model; report its count explicitly.
    x(sidx)=min(max(x(sidx),lim.s_min),lim.s_max);
    if x(sidx)<=lim.s_min&&x(dsidx)<0, x(dsidx)=0; end
    if x(sidx)>=lim.s_max&&x(dsidx)>0, x(dsidx)=0; end
end


function [sref,dsref]=reference_horizon(t0,CFG,N,Ts)
% Known position/speed reference at N+1 sample times for the NMPC horizon.
% Uses the same reference_scalar as all other controllers; no plant simulation.
    sref=zeros(1,N+1); dsref=zeros(1,N+1);
    for j=0:N, [sref(j+1),dsref(j+1)]=reference_scalar(t0+j*Ts,CFG); end
end


function [sref,dsref]=reference_scalar(t,CFG)
% Common prescribed reference [m,m/s] at physical time t [s].
% Single move: cubic smoothstep, then hold. Repeat: three alternating cubic
% legs, then hold at sf. Position and speed are continuous at the leg joins.
    s0=CFG.traj.s0; sf=CFG.traj.sf; T=CFG.traj.Tmove;
    if strcmp(CFG.traj.mode,'repeat')
        % Three smooth two-second legs: 0.35 -> 0.45 -> 0.35 -> 0.45 m.
        % The reference and its first derivative are continuous at joins.
        if t>=3*T, sref=sf; dsref=0; return; end
        leg=max(0,floor(t/T));
        tau=max(0,min((t-leg*T)/T,1));
        if mod(leg,2)==0, a=s0; b=sf; else, a=sf; b=s0; end
        h=3*tau^2-2*tau^3; dh=(6*tau-6*tau^2)/T;
        sref=a+(b-a)*h; dsref=(b-a)*dh;
        return;
    end
    if T<=0||t>=T, sref=sf; dsref=0; return; end
    tau=max(0,min(t/T,1)); h=3*tau^2-2*tau^3; dh=(6*tau-6*tau^2)/T;
    sref=s0+(sf-s0)*h; dsref=(sf-s0)*dh;
end


function [qref,uref]=equilibrium_reference_horizon(sref,Kb,p)
% Apply the inherited regularized rest-reference calculation at each NMPC
% reference position. This is a tracking-cost reference, not a feasibility
% certificate for the full target sequence or the resulting transient.
    qref=zeros(p.nq,numel(sref)); uref=zeros(1,numel(sref));
    for j=1:numel(sref), [qref(:,j),uref(j)]=equilibrium_at_s(sref(j),Kb,p); end
end


function [qeq,ueq]=equilibrium_at_s(s,Kb,p)
% Inherited REGULARIZED static beam/zero-slope balance for qeq and ueq.
% The underlying exact rest family becomes singular near 0.25359 m. Adding
% reg_eq keeps the numeric solve defined but does not prove physical rest
% feasibility. The SMC lookup instead uses the bounded q_b(s) reference.
    s=min(max(s,p.s_eps),p.L-p.s_eps); [Nb,Bb,~]=get_interpolation_numeric(s,p);
    Bu=[1;zeros(p.nq-1,1)]; Aeq=[Kb,-Bu;Bb,0]; beq=[-p.mb*p.g*Nb.';0];
    xu=(Aeq+p.reg_eq*eye(p.nq+1))\beq; qeq=xu(1:p.nq); ueq=xu(end);
end


function [Nb,Bb,Db]=get_interpolation_numeric(s,p)
% Exact piecewise Hermite N/B/D rows at position s for the physical plant.
% Element index is bounded; N*q=deflection, B*q=slope, D*q=curvature.
    e=max(1,min(ceil(s/p.le),p.ne)); xi=(s-(e-1)*p.le)/p.le; l=p.le;
    N=[1-3*xi^2+2*xi^3,l*(xi-2*xi^2+xi^3),3*xi^2-2*xi^3,l*(-xi^2+xi^3)];
    B=[(-6*xi+6*xi^2)/l,1-4*xi+3*xi^2,(6*xi-6*xi^2)/l,-2*xi+3*xi^2];
    D=[(-6+12*xi)/l^2,(-4+6*xi)/l,(6-12*xi)/l^2,(-2+6*xi)/l];
    nf=zeros(1,2*(p.ne+1)); bf=nf; df=nf; ix=(2*e-1):(2*e+2);
    nf(ix)=N; bf(ix)=B; df(ix)=D;
    Nb=nf(p.active_indices); Bb=bf(p.active_indices); Db=df(p.active_indices);
end


function [Nb,Bb,Db]=get_interpolation_smooth_numeric(s,p,epsS)
% Numeric smooth element blending for the NMPC predictor's contact schedule.
% epsS [m] controls transition width. The physical plant retains exact rows;
% the resulting prediction/plant mismatch is part of the comparison.
% Differentiable element blending used by every NMPC prediction model.
% The exact piecewise interpolation remains in the nonlinear plant.
    Nb=zeros(1,p.nq); Bb=Nb; Db=Nb; wsum=0;
    for e=1:p.ne
        xa=(e-1)*p.le; xb=e*p.le;
        we=0.5*(tanh((s-xa)/epsS)+1)*0.5*(tanh((xb-s)/epsS)+1);
        [Ne,Be,De]=numeric_element_rows(s,e,p);
        Nb=Nb+we*Ne; Bb=Bb+we*Be; Db=Db+we*De; wsum=wsum+we;
    end
    Nb=Nb/(wsum+1e-12); Bb=Bb/(wsum+1e-12); Db=Db/(wsum+1e-12);
end


function [Ntraj,Btraj,Dtraj]=prediction_interpolation_schedule(Xpred,sidx,p,epsS,N)
% Build one numeric N/B/D triplet per predicted stage from midpoint ball
% positions. Midpoints match the implicit-midpoint transcription. These rows
% are passed as parameters and held constant inside the ensuing NLP solve.
% Stagewise interpolation schedule for the stagewise updated NMPC.
% Midpoint positions match the implicit-midpoint dynamics transcription.
    Ntraj=zeros(N,p.nq); Btraj=Ntraj; Dtraj=Ntraj;
    for k=1:N
        smid=0.5*(Xpred(sidx,k)+Xpred(sidx,k+1));
        smid=min(max(smid,p.s_eps),p.L-p.s_eps);
        [Ntraj(k,:),Btraj(k,:),Dtraj(k,:)]=get_interpolation_smooth_numeric(smid,p,epsS);
    end
end


function [Nr,Br,Dr]=numeric_element_rows(s,e,p)
% Numeric version of one Hermite element's rows, reduced to the six active
% beam coordinates. Used by the numeric smooth predictor interpolation.
    l=p.le; xi=(s-(e-1)*l)/l;
    N=[1-3*xi^2+2*xi^3,l*(xi-2*xi^2+xi^3),3*xi^2-2*xi^3,l*(-xi^2+xi^3)];
    B=[(-6*xi+6*xi^2)/l,1-4*xi+3*xi^2,(6*xi-6*xi^2)/l,-2*xi+3*xi^2];
    D=[(-6+12*xi)/l^2,(-4+6*xi)/l,(6-12*xi)/l^2,(-2+6*xi)/l];
    nf=zeros(1,2*(p.ne+1)); bf=nf; df=nf; ix=(2*e-1):(2*e+2);
    nf(ix)=N; bf(ix)=B; df(ix)=D;
    Nr=nf(p.active_indices); Br=bf(p.active_indices); Dr=df(p.active_indices);
end

% SATURATE Common symmetric amplitude limiter. Rate limiting is done by
% each simulator using the previous APPLIED input before this amplitude map.

function u=saturate(u,umax), u=min(max(u,-umax),umax); end


function R=pack_result(t,X,U,sref,dsref,solveTime,iterations,success,cold,fallback,status,Xpred,Upred)
% Shared plot-compatible record constructor. No hidden unit conversion.
% t: K+1 seconds; X:14-by-(K+1) physical states; U:1-by-K applied N*m.
% sref/dsref: K+1 samples; timing/status/predictions: K control intervals.
% Each simulator adds Uraw, u0, controlTime, metrics and domain diagnostics.
    R=struct('t',t,'X',X,'U',U,'sref',sref,'dsref',dsref, ...
        'solveTime',solveTime,'iterations',iterations,'success',success, ...
        'coldRestart',cold,'fallback',fallback,'status',status, ...
        'Xpred',{Xpred},'Upred',{Upred});
end

%% ========================================================================
% METRICS AND TABLES
% =========================================================================

function C=compute_metrics(R,CFG,Kb,Mb)
% Compute physical tracking/actuator/timing metrics from actual replay arrays.
% Tracking errors are converted to mm in table columns, not in X/sref.
% VibrationEnergy is a backward-compatible field name for a KINETIC+STRAIN
% proxy about bounded moving q_b(s), not a measured/exact vibration energy.
% Tail energy uses the final 10% of saved samples. Amplitude and rate activity
% are reported separately. NMPC timings compare with Ts without adding delay.
% Whole-run overshoot is not a reliable repeated-move metric for S8; use the
% max absolute tracking error retained by the paper plotter.
    p=CFG.p; nq=p.nq; e=R.X(nq+1,:)-R.sref;
    D=CFG.traj.sf-CFG.traj.s0;
    C.RMSE_mm=1e3*sqrt(mean(e.^2));
    C.MaxAbsError_mm=1e3*max(abs(e));
    if D>=0, ov=max(0,max(R.X(nq+1,:))-CFG.traj.sf); else, ov=max(0,CFG.traj.sf-min(R.X(nq+1,:))); end
    C.Overshoot_mm=1e3*ov;
    C.PeakSpeed_mps=max(abs(R.X(end,:)));
    C.PeakTorque_Nm=max(abs(R.U));
    C.PeakTheta1_rad=max(abs(R.X(1,:)));
    C.FinalError_mm=1e3*(R.X(nq+1,end)-CFG.traj.sf);
    C.SettlingTime_s=settling_time(R,CFG);
    E=zeros(size(R.t)); % bounded moving-baseline energy PROXY, not measured vibration energy
    for k=1:numel(R.t)
        q=R.X(1:nq,k); dq=R.X(nq+2:2*nq+1,k);
        qb=bounded_beam_baseline(R.X(nq+1,k),Kb,p);
        E(k)=0.5*dq.'*Mb*dq+0.5*(q-qb).'*Kb*(q-qb);
    end
    Rtail=max(1,round(0.9*numel(E))):numel(E);
    C.PeakVibrationEnergy_J=max(E);
    C.ResidualEnergy_J=mean(E(Rtail));
    finite=R.solveTime(isfinite(R.solveTime));
    if isempty(finite)
        C.MeanSolve_ms=NaN; C.P95Solve_ms=NaN; C.MaxSolve_ms=NaN;
        C.DeadlineMiss_pct=NaN;
    else
        C.MeanSolve_ms=1e3*mean(finite);
        C.P95Solve_ms=1e3*percentile_no_toolbox(finite,95);
        C.MaxSolve_ms=1e3*max(finite);
        C.DeadlineMiss_pct=100*mean(finite>CFG.mpc.Ts);
    end
    if isempty(finite)
        C.Success_pct=NaN; % solver status does not apply to LQI
    else
        C.Success_pct=100*mean(R.success);
    end
    C.ColdRestarts=sum(R.coldRestart); C.Fallbacks=sum(R.fallback);
    C.VibrationEnergy=E; % retained field name for backwards-compatible plotting
    C.EnergyProxyDefinition='Kinetic plus strain energy about bounded moving q_b(s); not an exact vibration energy';
    C.PeakRawTorque_Nm=max(abs(R.Uraw));C.PeakTorqueIncrement_Nm=max(abs(diff([R.u0 R.U])));
    C.TorqueUtilization_pct=100*C.PeakTorque_Nm/CFG.lim.u_max;
    C.TorqueActive_pct=100*mean(abs(R.U)>=CFG.lim.u_max-1e-6);
    C.RateActive_pct=100*mean(abs(diff([R.u0 R.U]))>=CFG.lim.du_max-1e-6);
    C.ActuatorClipped_pct=100*mean(abs(R.Uraw-R.U)>CFG.smc.rawClipTolerance);
    C.PositionProjections=sum(R.positionProjection);
    C.MinimumInterPosition_m=min(R.minInterPosition);C.MaximumInterPosition_m=max(R.maxInterPosition);
    C.PeakInterSpeed_mps=max(R.peakInterSpeed);
    C.MinimumRawTorqueSlack_Nm=min(CFG.lim.u_max-abs(R.Uraw));
    C.MinimumRawRateSlack_Nm=min(CFG.lim.du_max-abs(R.Uraw-[R.u0 R.U(1:end-1)]));
    C.ParameterGuards=NaN;C.ScheduleClamps=NaN;C.MaxNonlinearReachingResidual=NaN;C.MaxKoverPhi=NaN;
    if isfield(R,'smc')
        C.ScheduleClamps=sum(R.smc.scheduleClamped);
        C.ParameterGuards=sum(R.smc.parameterGuard);
        C.MaxNonlinearReachingResidual=max(abs(R.smc.reachingResidual));
        C.MaxKoverPhi=max(R.smc.k./R.smc.phi);
    end
    C.MeanControl_ms=1e3*mean(R.controlTime);C.P95Control_ms=1e3*percentile_no_toolbox(R.controlTime,95);
    C.MaxControl_ms=1e3*max(R.controlTime);C.ControlDeadlineMiss_pct=100*mean(R.controlTime>CFG.mpc.Ts);
    C.SampledDesignObjective=smc_trajectory_objective(R,CFG);
end


function ts=settling_time(R,CFG)
% First saved time after which position stays within the final-target band
% AND speed stays below settle_speed. NaN means not settled in this run.
% This final-target definition should not be interpreted as legwise S8 settling.
    band=max(CFG.metrics.settle_band_fraction*abs(CFG.traj.sf-CFG.traj.s0),1e-4);
    good=abs(R.X(CFG.p.nq+1,:)-CFG.traj.sf)<=band & abs(R.X(end,:))<=CFG.metrics.settle_speed;
    ts=NaN;
    for k=1:numel(good)
        if all(good(k:end)), ts=R.t(k); return; end
    end
end


function y=percentile_no_toolbox(x,pct)
% Linear interpolation between sorted samples, avoiding Statistics Toolbox.
% Callers supply nonempty numeric vectors; timing units are unchanged here.
    x=sort(x(:)); pos=1+(numel(x)-1)*pct/100;
    lo=floor(pos); hi=ceil(pos);
    if lo==hi, y=x(lo); else, y=x(lo)+(pos-lo)*(x(hi)-x(lo)); end
end


function T=build_metrics_table(Results)
% One row per selected controller. Preserve the legacy metric names required
% by downstream code and add actuator/domain/timing diagnostics explicitly.
% Historical energy table headers are renamed to clarify the baseline proxy.
    n=numel(Results); Controller=strings(n,1);
    RMSE_mm=zeros(n,1); MaxAbsError_mm=zeros(n,1); Overshoot_mm=zeros(n,1);
    SettlingTime_s=zeros(n,1); PeakSpeed_mps=zeros(n,1); PeakTorque_Nm=zeros(n,1);
    PeakTheta1_rad=zeros(n,1); FinalError_mm=zeros(n,1);
    PeakVibrationEnergy_J=zeros(n,1); ResidualEnergy_J=zeros(n,1);
    MeanSolve_ms=zeros(n,1); P95Solve_ms=zeros(n,1); MaxSolve_ms=zeros(n,1);
    DeadlineMiss_pct=zeros(n,1);
    Success_pct=zeros(n,1); ColdRestarts=zeros(n,1); Fallbacks=zeros(n,1);
    for i=1:n
        C=Results{i}.metrics; Controller(i)=string(Results{i}.name);
        RMSE_mm(i)=C.RMSE_mm; MaxAbsError_mm(i)=C.MaxAbsError_mm; Overshoot_mm(i)=C.Overshoot_mm;
        SettlingTime_s(i)=C.SettlingTime_s; PeakSpeed_mps(i)=C.PeakSpeed_mps;
        PeakTorque_Nm(i)=C.PeakTorque_Nm; PeakTheta1_rad(i)=C.PeakTheta1_rad;
        FinalError_mm(i)=C.FinalError_mm; PeakVibrationEnergy_J(i)=C.PeakVibrationEnergy_J;
        ResidualEnergy_J(i)=C.ResidualEnergy_J; MeanSolve_ms(i)=C.MeanSolve_ms;
        P95Solve_ms(i)=C.P95Solve_ms; MaxSolve_ms(i)=C.MaxSolve_ms;
        DeadlineMiss_pct(i)=C.DeadlineMiss_pct;
        Success_pct(i)=C.Success_pct; ColdRestarts(i)=C.ColdRestarts; Fallbacks(i)=C.Fallbacks;
    end
    T=table(Controller,RMSE_mm,MaxAbsError_mm,Overshoot_mm,SettlingTime_s, ...
        PeakSpeed_mps,PeakTorque_Nm,PeakTheta1_rad,FinalError_mm, ...
        PeakVibrationEnergy_J,ResidualEnergy_J,MeanSolve_ms,P95Solve_ms, ...
        MaxSolve_ms,DeadlineMiss_pct,Success_pct,ColdRestarts,Fallbacks);
    % Rename historical energy columns so the physical interpretation is
    % explicit. Identical reference construction is used for all controllers.
    headers=T.Properties.VariableNames;
    headers{strcmp(headers,'PeakVibrationEnergy_J')}='PeakBaselineEnergyProxy_J';
    headers{strcmp(headers,'ResidualEnergy_J')}='TailBaselineEnergyProxy_J';
    T.Properties.VariableNames=headers;
    extra={'PeakRawTorque_Nm','PeakTorqueIncrement_Nm','TorqueUtilization_pct', ...
        'TorqueActive_pct','RateActive_pct','ActuatorClipped_pct','PositionProjections', ...
        'ScheduleClamps','ParameterGuards','MinimumInterPosition_m','MaximumInterPosition_m','PeakInterSpeed_mps', ...
        'MinimumRawTorqueSlack_Nm','MinimumRawRateSlack_Nm', ...
        'MaxNonlinearReachingResidual','MaxKoverPhi','MeanControl_ms','P95Control_ms', ...
        'MaxControl_ms','ControlDeadlineMiss_pct','SampledDesignObjective'};
    for j=1:numel(extra)
        values=nan(n,1);
        for i=1:n,values(i)=Results{i}.metrics.(extra{j});end
        T.(extra{j})=values;
    end
end


function T=add_scenario_columns(T,C,index)
% Prefix each controller row with scenario identity, reference, stiffness and
% disturbance settings. The raw StudyAll also retains the complete CFG/Cases.
    n=height(T);
    prefix=table(repmat(index,n,1),repmat(string(C.id),n,1), ...
        repmat(string(C.name),n,1),repmat(C.s0,n,1), ...
        repmat(C.sf,n,1),repmat(C.Tmove,n,1), ...
        repmat(string(C.reference_mode),n,1), ...
        repmat(C.E_scale,n,1),repmat(C.disturb.amplitude,n,1), ...
        'VariableNames',{'ScenarioNumber','ScenarioID','ScenarioName', ...
        'Start_m','Target_m','MoveTime_s','ReferenceMode', ...
        'PlantEscale','Disturbance_Nm'});
    T=[prefix T];
end


function print_controller_summary(R,CFG)
% Console summary of tracking, applied amplitude, clipping, projections and
% measured timing. Values reflect this replay, not an offline surrogate run.
    C=R.metrics;
    fprintf('%s: RMSE=%.3f mm | overshoot=%.3f mm | peak u=%.3f N m\n', ...
        R.name,C.RMSE_mm,C.Overshoot_mm,C.PeakTorque_Nm);
    fprintf('  final error %+.3f mm | command clips %.1f%% | position projections %d | online mean %.3g ms\n', ...
        C.FinalError_mm,C.ActuatorClipped_pct,C.PositionProjections,C.MeanControl_ms);
    if isfinite(C.MeanSolve_ms)
        fprintf('  solve mean/p95/max = %.1f / %.1f / %.1f ms (Ts=%.1f ms), deadline misses %.1f%%, success %.1f%%\n', ...
            C.MeanSolve_ms,C.P95Solve_ms,C.MaxSolve_ms,1e3*CFG.mpc.Ts, ...
            C.DeadlineMiss_pct,C.Success_pct);
    end
end


function name=controller_display_name(mode)
% Human-readable labels. Canonical identifiers remain in R.mode and
% StudyAll.ControllerModes so the existing paper plotter maps all six correctly.
    switch mode
        case 'Frozen', name='Frozen NMPC';
        case 'NonFrozen', name='Stagewise updated NMPC';
        case 'ScheduledLQI', name='Scheduled LQI';
        case 'NonScheduledLQI', name='Non-scheduled LQI';
        case 'UnoptimizedScheduledSMC', name='Unoptimized scheduled SMC';
        case 'OptimizedScheduledSMC', name='Gridwise tuned SMC';
        otherwise, name=mode;
    end
end


function tf=available_study_function(name)
% Recognize ordinary M-files, P-code, MEX and built-ins without inferring a
% MATLAB release from exist(...,'file')==2. No function is executed here.
    tf=any(exist(name,'file')==[2 3 6])||exist(name,'builtin')==5;
end


function A=validate_study_plot_contract(S)
% Check the SAME physical-array interface expected by the existing plotter.
% This validates actual recorded arrays; it does not fabricate missing runs.
% Partial runs are allowed here and clearly flagged, but the paper plotter
% requires all 48 by default. Applied amplitude/rate bounds are checked too.
    modes={'Frozen','NonFrozen','ScheduledLQI','NonScheduledLQI', ...
        'UnoptimizedScheduledSMC','OptimizedScheduledSMC'};
    assert(isequal(size(S.Results),[numel(S.ScenarioIndices),numel(S.ControllerModes)]), ...
        'BeamSMC:PlotContract','Results dimensions disagree with study metadata.');
    count=0;
    for ii=1:numel(S.ScenarioIndices)
        ref=[];
        for ic=1:numel(S.ControllerModes)
            R=S.Results{ii,ic};
            assert(isstruct(R)&&isscalar(R),'BeamSMC:PlotContract','A selected run is missing.');
            nt=numel(R.t); nk=nt-1;
            assert(nt>=2&&isequal(size(R.X),[14 nt])&&all(isfinite(R.X(:)))&& ...
                numel(R.U)==nk&&numel(R.sref)==nt&&numel(R.dsref)==nt, ...
                'BeamSMC:PlotContract','Invalid physical state/input/reference arrays.');
            assert(all(isfinite([R.t(:);R.U(:);R.sref(:);R.dsref(:)]))&& ...
                max(abs(diff(R.t)-S.CFG.mpc.Ts))<1e-8, ...
                'BeamSMC:PlotContract','Invalid values or inconsistent sample grid.');
            assert(strcmp(R.mode,S.ControllerModes{ic})&& ...
                numel(R.controlTime)==nk&&numel(R.solveTime)==nk, ...
                'BeamSMC:PlotContract','Controller identity/timing arrays are inconsistent.');
            assert(isscalar(R.u0)&&isfinite(R.u0)&&numel(R.Uraw)==nk&& ...
                isfield(R.metrics,'EnergyProxyDefinition')&& ...
                numel(R.metrics.VibrationEnergy)==nt, ...
                'BeamSMC:PlotContract','Initial torque, raw input or energy metadata are absent.');
            assert(max(abs(R.U))<=S.CFG.lim.u_max+S.CFG.smc.inputFeasibilityTolerance&& ...
                max(abs(diff([R.u0 R.U])))<=S.CFG.lim.du_max+S.CFG.smc.inputFeasibilityTolerance, ...
                'BeamSMC:ActuatorAudit','Recorded applied torque violates a shared actuator bound.');
            if isempty(ref)
                ref=R;
            else
                assert(isequal(size(ref.t),size(R.t))&&max(abs(ref.t-R.t))<1e-8&& ...
                    max(abs(ref.sref-R.sref))<1e-8&&max(abs(ref.dsref-R.dsref))<1e-8, ...
                    'BeamSMC:PlotContract','Compared controllers use different grids/references.');
            end
            count=count+1;
        end
    end
    complete=numel(S.ScenarioIndices)==8&&all(ismember(1:8,S.ScenarioIndices))&& ...
        numel(S.ControllerModes)==6&&all(ismember(modes,S.ControllerModes))&&count==48;
    A=struct('Passed',true,'RecordedRuns',count, ...
        'CompleteSixControllerStudy',complete, ...
        'Definition','Physical-array dimensions, common grids/references, and applied actuator limits');
end

function [q,u,condition]=gridwise_exact_trim(s,Kb,p)
% Exact STATIC solve, with no ridge added to its rows. Singular points are
% reported by the audit; this function must not be used to hide infeasibility.
    [N,B,~]=get_interpolation_numeric(s,p);b=[1;zeros(p.nq-1,1)];
    M=[Kb,-b;B,0];condition=rcond(M);
    if condition<1e-13,q=nan(p.nq,1);u=NaN;return;end
    z=M\[-p.mb*p.g*N.';0];q=z(1:p.nq);u=z(end);
end


function T=gridwise_trim_audit(CFG,Kb)
% A dense diagnostic grid plus all model/design knots; finite samples are not
% a continuum certificate. The signed denominator identifies trim poles.
    p=CFG.p;ss=unique([linspace(CFG.smc.lookupRange(1),CFG.smc.lookupRange(2),1001), ...
        CFG.smc.sgrid,CFG.smc.designGrid]);
    n=numel(ss);U=nan(n,1);Cond=U;Residual=U;Slope=U;Den=U;ok=false(n,1);
    b=[1;zeros(p.nq-1,1)];
    for j=1:n
        [N,B,~]=get_interpolation_numeric(ss(j),p);
        Den(j)=B*(Kb\b);[q,u,Cond(j)]=gridwise_exact_trim(ss(j),Kb,p);U(j)=u;
        if all(isfinite(q))&&isfinite(u)
            Residual(j)=norm(Kb*q+p.mb*p.g*N.'-b*u,inf);
            Slope(j)=abs(B*q);
            ok(j)=Residual(j)<1e-7&&Slope(j)<1e-8&&abs(u)<=CFG.lim.u_max;
        end
    end
    % Do not call a range feasible when a denominator sign change lies between
    % samples; mark its two neighboring samples as unsuitable grid guards.
    k=find(Den(1:end-1).*Den(2:end)<0);ok(unique([k;k+1]))=false;
    T=table(ss(:),U,Cond,Residual,Slope,Den,ok,'VariableNames', ...
        {'Position_m','HoldingTorque_Nm','ReciprocalCondition','ForceResidual', ...
         'ContactSlopeResidual','TrimDenominator','FeasibleRest'});
end


function pp=gridwise_parameter_pp(knots,A,domain)
% PCHIP of the 16 LOCAL parameter vectors. Constant endpoint guards cover the
% fine model domain; they are not additional optimized knots. No extrapolation.
    x=knots(:).';
    if x(1)>domain(1),x=[domain(1),x];A=[A(:,1),A];end
    if x(end)<domain(end),x=[x,domain(end)];A=[A,A(:,end)];end
    pp=pchip(x,A);
end


