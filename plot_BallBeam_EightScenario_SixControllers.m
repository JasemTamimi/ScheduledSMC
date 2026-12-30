function [Figures,Report]=plot_BallBeam_EightScenario_SixControllers(StudyAll,Options)
% PLOT_BALLBEAM_EIGHTSCENARIO_SIXCONTROLLERS Seven combined journal figures.
% Copyright (c) 2026 Jasem Tamimi
% Department of Mechanical Engineering, Palestine Polytechnic University
%
% [Figures,Report]=plot_BallBeam_EightScenario_SixControllers(StudyAll)
% accepts the completed MATLAB structure or a MAT path containing StudyAll.
% Each figure has eight panels in the fixed order S1,...,S8. There are no
% per-case figures. Metrics and plots use the same time and input records.
%
% Options.OutputFolder  target directory (the current run by default)
% Options.Visible       'on' or 'off'
% Options.Formats       e.g. {'pdf','eps','jpeg','png','fig'}
% Options.DPI           raster resolution in dots/inch (default 600)
% Options.Compile       invoke pdflatex if available (default true)
%
% The paper size is explicit. No screen capture, exportgraphics, toolbox
% plot functions or post-processing of the simulated histories is required.

    if nargin<2,Options=struct();end
    if ~isstruct(StudyAll)
        tmp=load(char(StudyAll),'StudyAll');StudyAll=tmp.StudyAll;
        StudyAll.ReplotFolder=fullfile(pwd,'Results','replot',datestr(now,'yyyymmdd_HHMMSS_FFF'));
    end
    if isfield(StudyAll,'ReplotFolder')
        out=StudyAll.ReplotFolder;
    elseif isfield(StudyAll,'FormatVersion') && strcmp(StudyAll.FormatVersion,'ScheduledSMC-1.0')
        out=StudyAll.CFG.study.outputFolder;
    else
        out=fullfile(pwd,'Results','replot',datestr(now,'yyyymmdd_HHMMSS_FFF'));
    end
    O=struct('OutputFolder',out,'Visible','on', ...
        'Formats',{{'pdf','eps','jpeg','png','fig'}},'DPI',600,'Compile',true);
    keys=fieldnames(Options);
    for j=1:numel(keys)
        assert(isfield(O,keys{j}),'Unknown plot option %s.',keys{j});
        O.(keys{j})=Options.(keys{j});
    end
    O.Visible=validatestring(O.Visible,{'on','off'});
    validateattributes(O.DPI,{'numeric'},{'integer','scalar','positive','finite'});
    O.Formats=cellstr(lower(string(O.Formats)));
    assert(all(ismember(O.Formats,{'pdf','eps','jpeg','png','fig'})) && ...
        ismember('pdf',O.Formats),'Include PDF for the LaTeX book and use the documented formats.');
    out=char(O.OutputFolder);
    if ~isfolder(out),mkdir(out);end
    [ok,attr]=fileattrib(out);assert(ok,'Output folder is inaccessible.');out=attr.Name;
    Report=export_BallBeam_Metrics(StudyAll,out);
    dirFig=out; % Figures share the manuscript directory.
    if ~isfolder(dirFig),mkdir(dirFig);end
    [keys,titles,labels,captions]=contents_list();
    % S6 timing comes from the same record as the dotted markers.
    pulse=StudyAll.Scenarios(6).disturb;
    interval=sprintf(' In S6, vertical dotted lines mark the torque pulse from %.2f to %.2f~s.', ...
        pulse.start,pulse.stop);
    for i=1:numel(keys),captions{i}=[captions{i} interval];end
    Report.FigureCaptions=captions;
    Figures=gobjects(1,numel(keys));
    files=cell(numel(keys),numel(O.Formats)); issues={};
    for k=1:numel(keys)
        fprintf('Combined figure %02d/%02d  %s\n',k,numel(keys),titles{k});
        f=draw_sheet(StudyAll,k,titles{k},labels{k},O);
        Figures(k)=f;drawnow;
        for j=1:numel(O.Formats)
            fmt=O.Formats{j};path=fullfile(dirFig,[keys{k} '.' fmt]);
            try
                switch fmt
                    case 'pdf',print(f,path,'-dpdf','-painters');
                    case 'eps',print(f,path,'-depsc2','-painters');
                    case 'fig',savefig(f,path);
                    case 'jpeg',print(f,path,'-djpeg','-painters',sprintf('-r%d',O.DPI));
                    case 'png',print(f,path,'-dpng','-painters',sprintf('-r%d',O.DPI));
                end
                assert(isfile(path),'The graphics backend did not create the target.');
                files{k,j}=path;
            catch ME
                issues{end+1}=sprintf('%s / %s: %s',keys{k},fmt,ME.message); %#ok<AGROW>
                warning('BeamSMC:FigureExport','%s',issues{end});
            end
        end
    end
    Report.FigureFolder=dirFig;
    Report.FigureNames=keys;Report.Formats=O.Formats;Report.Files=files;
    Report.ExportIssues=issues;
    Report.FiguresTeX=fullfile(out,'ManuscriptFigures.tex');
    Report.TablesTeX=fullfile(out,'Tables','ManuscriptTables.tex');
    write_book(out,keys,captions,Report.Variant);
    ok=all(~cellfun(@isempty,files(:,strcmp(O.Formats,'pdf'))));
    Report.BookPDF='';Report.BookStatus='Compilation disabled';
    if O.Compile && ok
        [Report.BookPDF,Report.BookStatus]=compile_book(out);
    elseif ~ok
        Report.BookStatus='One or more vector PDFs were missing. Replot from StudyAll.mat.';
    end
    save(fullfile(out,'Report.mat'),'Report');
    fprintf('LaTeX collection: %s\n',Report.BookStatus);
end

function [keys,titles,y,c]=contents_list()
    keys={'Fig01_Position','Fig02_Error','Fig03_Velocity','Fig04_Torque', ...
        'Fig05_Increment','Fig06_Rotation','Fig07_Energy'};
    titles={'Ball position','Signed position tracking error','Ball velocity', ...
        'Applied actuator torque','Applied torque increment','Left-support rotation', ...
        'Moving-baseline energy proxy'};
    y={'$s$ (m)','$s-r$ (mm)','$\dot{s}$ (m/s)','$u$ (N m)', ...
        '$\Delta u$ (N m)','$\theta_1$ (rad)','$E_b$ (J)'};
    c={'Ball position and prescribed reference (black dashed curve) in the eight scenarios. The repeated motion in S8 contains three successive moves.', ...
       'Signed position error $s-r$ in millimetres. A tracking lag produces a negative error during forward travel and a positive error during reverse travel. Vertical scales vary by scenario.', ...
       'Ball velocity and reference velocity (black dashed curve). Each panel uses the observed range. The speed bound is $\pm 1$~m/s.', ...
       'Applied actuator torque under the $\pm 4$~N\,m bound. The disturbance in S6 is external to the actuator command.', ...
       'Applied torque increments. The preceding holding torque enters the first difference. The bounds are $\pm 0.35$~N\,m per sample.', ...
       'Rotation of the actuated left support in radians.', ...
       'Beam kinetic and strain energy proxy relative to the moving baseline. Values below $10^{-8}$~J are displayed at the plotting floor only.'};
end

function f=draw_sheet(S,key,heading,yl,O)
% Fixed positions avoid release-specific tiled-layout and legend behavior.
    w=23;h=24.3;
    f=figure('Name',heading,'NumberTitle','off','Color','w','Visible',O.Visible, ...
        'Units','centimeters','Position',[.8 .8 w h],'Renderer','painters', ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPositionMode','manual','PaperPosition',[0 0 w h],'InvertHardcopy','off');
    sty=styles();
    txt={'Nominal crossing','Within one element','Reverse crossing', ...
         'Two-boundary move','Faster move','Torque pulse','15% lower stiffness','Repeated crossing'};
    move={'0.30 to 0.50 m','0.30 to 0.35 m','0.30 to 0.10 m','0.10 to 0.50 m', ...
        '0.30 to 0.50 m','0.30 to 0.50 m','0.30 to 0.50 m','0.35 / 0.45 / 0.35 / 0.45 m'};
    % The window name is retained. LaTeX supplies the printed caption.
    panelHeight=.160; rowPitch=.222; firstBottom=.803;
    for i=1:8
        row=floor((i-1)/2);col=mod(i-1,2);
        rect=[.099+.498*col firstBottom-rowPitch*row .380 panelHeight];
        ax=axes('Parent',f,'Units','normalized','Position',rect);
        hold(ax,'on');
        set(ax,'FontName','Times New Roman','FontSize',10.5,'TickDir','out', ...
            'TickLength',[.010 .010],'Box','on','LineWidth',.65,'Layer','top', ...
            'XColor',[.17 .19 .21],'YColor',[.17 .19 .21], ...
            'GridColor',[.86 .88 .90],'GridAlpha',1,'MinorGridAlpha',1, ...
            'XGrid','on','YGrid','on');
        title(ax,sprintf('S%d  %s  |  %s',i,txt{i},move{i}), ...
            'Interpreter','none','FontSize',10,'FontWeight','bold');
        ylabel(ax,yl,'Interpreter','latex','FontSize',11);
        time_panel(ax,S.Results(i,:),key,i,sty,S.CFG,S.Scenarios(i));
        if row==3,xlabel(ax,'Time (s)','FontSize',11);end
    end
    shared_key(f,sty);
end

function A=styles()
    A.colors=[.02 .40 .68;.86 .33 .08;.71 .48 .01;.50 .22 .57;.00 .49 .39;.71 .05 .16];
    A.line={'-','--','-.',':','--','-'};
    A.width=[1.20 1.20 1.17 1.40 1.27 1.60];
    A.name={'Frozen NMPC','Updated-contact NMPC','Scheduled LQI', ...
        'Fixed LQI','Unoptimized scheduled SMC','Optimized scheduled SMC'};
end

function time_panel(ax,results,key,idx,sty,C,scen)
    t=results{1}.t(:);n=numel(t)-1; xr=[t(1) t(end)];
    hasRef=ismember(key,[1 3]);step=ismember(key,[4 5]);
    ids=1:6;
    data=cell(1,numel(ids));allY=[];
    for h=1:numel(ids)
        R=results{ids(h)};
        switch key
            case 1,y=R.X(7,:).';
            case 2,y=1000*(R.X(7,:).'-R.sref(:));
            case 3,y=R.X(14,:).';
            case 4,y=R.U(:);
            case 5,y=diff([R.u0;R.U(:)]);
            case 6,y=R.X(1,:).';
            case 7,y=max(1e-8,R.metrics.VibrationEnergy(:));
        end
        if step,assert(numel(y)==n);y=[y;y(end)];end
        data{h}=y;allY=[allY;y(isfinite(y))]; %#ok<AGROW>
    end
    if hasRef
        if key==1,ref=results{1}.sref(:);else,ref=results{1}.dsref(:);end
        allY=[allY;ref];
    end
    guides=[];
    switch key
        case 3,guides=C.lim.ds_max*[-1 1];
        case 4,guides=C.lim.u_max*[-1 1];
        case 5,guides=C.lim.du_max*[-1 1];
    end
    if key==7
        set(ax,'YScale','log');
        z=[allY;guides(:)];z=z(z>0);
        assert(~isempty(z),'No positive values for the logarithmic plot.');
        yr=[min(z)/1.55 max(z)*1.65];
    else
        if key==2,allY=[allY;0];end
        low=min(allY);high=max(allY);pad=.10*max(high-low,1e-6);
        yr=[low-pad high+pad];
    end
    set(ax,'XLim',xr,'XTick',0:2:10,'YLim',yr);
    if idx==6
        for xx=[scen.disturb.start scen.disturb.stop]
            plot(ax,[xx xx],yr,':','Color',[.43 .45 .46],'LineWidth',.84);
        end
    end
    for z=guides
        if z>yr(1) && z<yr(2)
            plot(ax,xr,[z z],'--','Color',[.32 .34 .36],'LineWidth',.86);
        end
    end
    if key==2,plot(ax,xr,[0 0],'-','Color',[.52 .54 .57],'LineWidth',.68);end
    for h=1:numel(ids)
        j=ids(h);y=data{h};ls=sty.line{j};lw=sty.width(j);
        if step
            stairs(ax,t,y,'LineStyle',ls,'LineWidth',lw,'Color',sty.colors(j,:));
        else
            plot(ax,t,y,'LineStyle',ls,'LineWidth',lw,'Color',sty.colors(j,:));
        end
    end
    if hasRef,plot(ax,t,ref,'k--','LineWidth',1.02);end
end

function shared_key(f,s)
% Shared two-row legend. Explanatory notes belong in the caption.
    ax=axes('Parent',f,'Units','normalized','Position',[.016 .003 .968 .068], ...
        'XLim',[0 1],'YLim',[0 1],'Visible','off');
    hold(ax,'on');
    for j=1:6
        x=.012+mod(j-1,3)/3; y=.748-.48*floor((j-1)/3);
        plot(ax,[x x+.047],[y y],'LineStyle',s.line{j}, ...
            'LineWidth',s.width(j),'Color',s.colors(j,:));
        text(ax,x+.056,y,s.name{j},'Interpreter','none', ...
            'FontName','Times New Roman','FontSize',10.5,'VerticalAlignment','middle');
    end
end

function write_book(out,keys,caps,tag)
% Extension-free figure paths allow PDF and EPS from the same LaTeX fragment.
    f=fopen(fullfile(out,'ManuscriptFigures.tex'),'wt');
    assert(f>=0,'Unable to write ManuscriptFigures.tex.');guard=onCleanup(@()fclose(f));
    put=@(s)fprintf(f,'%s\n',s);
    put('% Requires graphicx. Set \BBFigureRoot before input for another folder.');
    put('\providecommand{\BBFigureRoot}{.}');
    put('\providecommand{\BBPageBreak}{}');
    for j=1:numel(keys)
        put('\begin{figure}[tbp]\centering');
        put(['\includegraphics[width=\linewidth,height=.81\textheight,keepaspectratio]{\BBFigureRoot' ...
            '/' keys{j} '}']);
        put(['\caption{' caps{j} '}\label{fig:bb-' tag '-' num2str(j) '}']);
        put('\end{figure}\BBPageBreak');
    end
    clear guard
    f=fopen(fullfile(out,'FigureBook.tex'),'wt');
    assert(f>=0,'Unable to write FigureBook.tex.');guard=onCleanup(@()fclose(f)); %#ok<NASGU>
    put=@(s)fprintf(f,'%s\n',s);
    put('\documentclass[10pt,a4paper]{article}');
    put('\usepackage[margin=16mm]{geometry}\usepackage{graphicx,booktabs}');
    put('\usepackage[T1]{fontenc}\usepackage{lmodern}');
    put('\pdfinfo{/Author (Jasem Tamimi) /Title (Ball and beam controller comparison)}');
    put('\newcommand{\BBPageBreak}{\clearpage}');
    put('\begin{document}\input{ManuscriptFigures.tex}\clearpage');
    put('\input{Tables/ManuscriptTables.tex}\clearpage\end{document}');
end

function [path,msg]=compile_book(out)
% Fixed command, fixed input filename. The calling folder is always restored.
    path='';original=pwd;back=onCleanup(@()cd(original)); %#ok<NASGU>
    cd(out);
    [rc,~]=system('pdflatex --version');
    if rc~=0
        msg='pdflatex unavailable. Compile FigureBook.tex in the results folder.';
        return
    end
    [rc,txt]=system('pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error FigureBook.tex');
    fid=fopen('FigureBook-build.txt','wt');
    if fid>=0,fprintf(fid,'%s',txt);fclose(fid);end
    if rc==0 && isfile('FigureBook.pdf')
        path=fullfile(out,'FigureBook.pdf');msg=path;
    else
        msg='Compilation failed. See FigureBook-build.txt and FigureBook.log.';
        warning('BeamSMC:LaTeX','%s',msg);
    end
end
