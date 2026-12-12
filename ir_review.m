function fig = ir_review(experiments,cfg)
% Interactive review of the fitted ir.Experiment objects.
if nargin<2, cfg = struct(); end
defaults = ir_config();
for name = {'residualOffsetPercent','yLimitPercent','fullSpectrumOffsetPercent'}
    field = name{1};
    if ~isfield(cfg,field), cfg.(field) = defaults.(field); end
    validateattributes(cfg.(field),{'numeric'},{'scalar','real','finite','nonnegative'},mfilename,field);
end
validateattributes(cfg.yLimitPercent,{'numeric'},{'positive'},mfilename,'yLimitPercent');
residualFraction = double(cfg.residualOffsetPercent)/100;
yLimitFraction = double(cfg.yLimitPercent)/100;
fullOffsetFraction = double(cfg.fullSpectrumOffsetPercent)/100;
if ~isfield(cfg,'colors'), cfg.colors = defaults.colors; end
for name = fieldnames(defaults.colors)'
    field = name{1};
    if ~isfield(cfg.colors,field), cfg.colors.(field) = defaults.colors.(field); end
    validateattributes(cfg.colors.(field),{'numeric'},{'size',[1 3],'real','>=',0,'<=',1},mfilename,field);
end
version = strtrim(fileread(fullfile(fileparts(mfilename('fullpath')),'VERSION')));
fig = uifigure('Name',['Коррекция ИК-спектров · v' version], ...
    'Position',[60 60 1180 760],'Visible','off','CloseRequestFcn',@closeMain);
movegui(fig,'center');
outer = uigridlayout(fig,[7 1]);
outer.Padding = [14 12 14 12]; outer.RowSpacing = 6;
outer.RowHeight = {36,32,'1x',24,160,40,28}; outer.Scrollable = 'on';
selectors = uigridlayout(outer,[1 4]); selectors.Padding = [0 0 0 0];
selectors.ColumnWidth = {'fit','2x','fit','1x'};
uilabel(selectors,'Text','Эксперимент');
names = cell(size(experiments));
for i=1:numel(experiments)
    [~,stem,ext] = fileparts(experiments{i}.Path);
    names{i} = sprintf('%d · %s%s',i,stem,ext);
end
expMenu = uidropdown(selectors,'Items',names,'ItemsData',1:numel(names), ...
    'Value',1,'ValueChangedFcn',@switchView,'Tag','experiment');
uilabel(selectors,'Text','Метод');
methodMenu = uidropdown(selectors,'Items',{experiments{1}.Defs.name}, ...
    'ItemsData',1:numel(experiments{1}.Defs),'Value',1, ...
    'ValueChangedFcn',@switchView,'Tag','method');
axisBar = uigridlayout(outer,[1 4]); axisBar.Padding = [0 0 0 0];
axisBar.ColumnWidth = {'fit',230,'fit','fit'};
uilabel(axisBar,'Text','Шкала референса');
axisMenu = uidropdown(axisBar,'Items',{'Линейное преобразование','Сдвиги по окнам'}, ...
    'ItemsData',{'linear','shifts'},'Tag','axisMode', ...
    'ValueChangedFcn',@(src,~) changeAxis(src.Value,false));
toShifts = uibutton(axisBar,'Text','Пересчитать в сдвиги','Tag','toShifts', ...
    'ButtonPushedFcn',@(~,~) changeAxis('shifts',true));
toLinear = uibutton(axisBar,'Text','Пересчитать в линейную шкалу','Tag','toLinear', ...
    'ButtonPushedFcn',@(~,~) changeAxis('linear',true));
plotGrid = uigridlayout(outer,[2 1]); plotGrid.Padding = [0 0 0 0];
plotGrid.RowHeight = {22,'1x'};
key = uigridlayout(outer,[1 4]); key.Padding = [8 0 0 0];
key.ColumnWidth = {'fit','fit','fit','fit'}; key.ColumnSpacing = 20;
colors = [cfg.colors.measured;cfg.colors.model;cfg.colors.residual;cfg.colors.masked];
labels = {'━ Эксперимент − фон','┄ Модель примеси','━ Разность со сдвигом','· Исключено из подгонки'};
measuredKey = uilabel(key,'Text',labels{1},'FontColor',colors(1,:));
for i=2:4, uilabel(key,'Text',labels{i},'FontColor',colors(i,:)); end
params = uigridlayout(outer,[1 8]); params.Padding = [4 0 4 0];
params.ColumnWidth = {200,120,128,100,72,72,72,72}; params.RowSpacing = 3;
actions = uigridlayout(outer,[1 6]); actions.Padding = [0 2 0 2];
actions.ColumnWidth = {'fit','fit','fit','fit','fit','fit'};
fitButton = uibutton(actions,'Text','Запустить фиттинг','ButtonPushedFcn',@doFit,'Tag','refit');
uibutton(actions,'Text','Сбросить','ButtonPushedFcn',@resetParams);
uibutton(actions,'Text','Текущие → исходные','ButtonPushedFcn',@adoptParams);
uibutton(actions,'Text','Полный спектр','ButtonPushedFcn',@showFull);
uibutton(actions,'Text','Сохранить текущий','ButtonPushedFcn',@saveOne);
uibutton(actions,'Text','Сохранить все','ButtonPushedFcn',@saveAll);
status = uilabel(outer,'Text','','FontColor',[0.22 0.26 0.29]);
expIndex = 1; ex = experiments{expIndex}; k = 1;
axesList = gobjects(0); curves = gobjects(0);
savedLimits = cell(numel(experiments),numel(ex.Defs));
fields = gobjects(0); anchors = gobjects(0); checks = gobjects(0); regionChecks = gobjects(0);
fullFig = []; fullAxes = []; fullCurves = gobjects(0);
switchView(); fig.Visible = 'on';

    function switchView(~,~)
        next = experiments{expMenu.Value};
        try
            next.prepareStage(methodMenu.Value);
        catch err
            expMenu.Value = expIndex; methodMenu.Value = k;
            uialert(fig,err.message,'Не удалось открыть метод','Interpreter','none'); return
        end
        if ~isempty(axesList), savedLimits{expIndex,k} = bandLimits(); end
        expIndex = expMenu.Value; ex = experiments{expIndex}; k = methodMenu.Value; d = ex.Defs(k);
        axisBar.Visible = matlab.lang.OnOffSwitchState(d.gas);
        if d.gas
            outer.RowHeight{2} = 32;
            axisMenu.Value = d.mode;
            toShifts.Enable = matlab.lang.OnOffSwitchState(strcmp(d.mode,'linear'));
            toLinear.Enable = matlab.lang.OnOffSwitchState(strcmp(d.mode,'shifts') && size(d.fit,1)>1);
        else
            outer.RowHeight{2} = 0;
        end
        if d.gas || d.iceCubicBaseline, measuredKey.Text = labels{1}; else, measuredKey.Text = '━ Эксперимент'; end
        delete(plotGrid.Children); delete(params.Children);
        count = size(d.fit,1); plotGrid.ColumnWidth = repmat({'1x'},1,count);
        axesList = gobjects(1,count); curves = gobjects(count,4); regionChecks = gobjects(1,count);
        [~,order] = sort(d.fit(:,2),'descend');
        for col=1:count
            j = order(col);
            options = uigridlayout(plotGrid,[1 2]); place(options,1,col);
            options.Padding = [0 0 0 0]; options.ColumnWidth = {'fit','fit'};
            regionChecks(j) = uicheckbox(options,'Text','Включать в фиттинг','Tag','includeBand', ...
                'UserData',j,'Value',ex.Stages(k).included(j),'ValueChangedFcn',@(src,~) include(j,src.Value));
            uicheckbox(options,'Text','Использовать маску','Tag','enableMask', ...
                'UserData',j,'Value',ex.Stages(k).maskEnabled(j), ...
                'ValueChangedFcn',@(src,~) toggleMask(j,src.Value));
            ax = uiaxes(plotGrid,'Tag','fitBand'); place(ax,2,col);
            ax.XDir = 'reverse'; ax.Box = 'on'; ax.XGrid = 'on'; ax.YGrid = 'on';
            xlabel(ax,'Волновое число, см⁻¹');
            if col==1, ylabel(ax,'Поглощение'); end
            title(ax,sprintf('%g–%g см⁻¹',d.fit(j,:)));
            hold(ax,'on'); xlim(ax,d.fit(j,:)); axesList(j) = ax;
            curves(j,1) = plot(ax,NaN,NaN,'Color',colors(1,:),'LineWidth',1.2,'Tag','measured');
            curves(j,2) = plot(ax,NaN,NaN,'--','Color',colors(2,:),'LineWidth',1.4,'Tag','impurity');
            curves(j,3) = plot(ax,NaN,NaN,'Color',colors(3,:),'Tag','residual');
            curves(j,4) = plot(ax,NaN,NaN,'.','Color',colors(4,:),'MarkerSize',5,'Tag','excluded');
        end
        n = numel(d.start); params.RowHeight = [{24},repmat({30},1,n)];
        outer.RowHeight{5} = 27+33*n;
        heads = {'Параметр','Исходное','Текущее','Варьировать','− круп.','− мал.','+ мал.','+ круп.'};
        for col=1:numel(heads)
            h = uilabel(params,'Text',heads{col},'FontWeight','bold'); place(h,1,col);
            if col==4, h.HorizontalAlignment = 'center'; end
        end
        varyGrid = uigridlayout(params,[n 3]); place(varyGrid,[2 n+1],4);
        varyGrid.Padding = [0 0 0 0]; varyGrid.ColumnSpacing = 0;
        varyGrid.RowHeight = params.RowHeight(2:end); varyGrid.RowSpacing = params.RowSpacing;
        varyGrid.ColumnWidth = {'1x',18,'1x'};
        fields = gobjects(1,n); anchors = gobjects(1,n); checks = gobjects(1,n);
        for iParam=1:n
            row = iParam+1; limits = [d.lower(iParam) d.upper(iParam)];
            place(uilabel(params,'Text',d.labels{iParam}),row,1);
            anchors(iParam) = uilabel(params,'Tag','anchorParam'); place(anchors(iParam),row,2);
            displayFormat = '%.9g';
            if strcmp(d.mode,'linear') && iParam==3, displayFormat = '%.6e'; end
            h = uieditfield(params,'numeric','Limits',limits,'Value',ex.Stages(k).current(iParam), ...
                'ValueDisplayFormat',displayFormat,'ValueChangedFcn',@(src,~) change(iParam,src.Value));
            fields(iParam) = h; place(h,row,3);
            h = uicheckbox(varyGrid,'Text','','Tag','varyParam','ValueChangedFcn',@(src,~) vary(iParam,src.Value));
            checks(iParam) = h; place(h,iParam,2);
            steps = [-d.coarse(iParam) -d.fine(iParam) d.fine(iParam) d.coarse(iParam)];
            cols = 5:8; captions = {'−−','−','+','++'};
            for b=1:4
                h = uibutton(params,'Text',captions{b}, ...
                    'Tooltip',sprintf('%+g',steps(b)), ...
                    'ButtonPushedFcn',@(~,~) step(iParam,steps(b)));
                place(h,row,cols(b));
            end

        end
        limits = savedLimits{expIndex,k};
        if isempty(limits), refresh(true); else, refresh(false,limits); end
    end
    function limits = bandLimits()
        limits = [vertcat(axesList.XLim),vertcat(axesList.YLim)];
    end
    function refresh(scaleAfterFit,limits)
        if nargin<2, limits = bandLimits(); end
        s = ex.Stages(k); views = ex.view(k); used = 0; total = 0;
        coefficientSign = sign(s.current(1));
        if ~ex.Defs(k).gas
            % Both ice coefficients are nonnegative; either may be zero.
            coefficientSign = sign(sum(s.current));
        end
        for j=1:numel(views)
            v = views(j); modelSpan = max(v.model)-min(v.model);
            shownResidual = v.residual - coefficientSign*residualFraction*modelSpan;
            values = {v.measured,v.model,shownResidual};
            for lineIdx=1:3
                set(curves(j,lineIdx),'XData',v.x,'YData',values{lineIdx});
            end
            set(curves(j,4),'XData',v.x(~v.keep),'YData',shownResidual(~v.keep));
            if scaleAfterFit
                scale = modelSpan;
                if scale==0
                    scale = max(abs(v.measured));
                    if scale==0, scale = 1; end
                end
                limits(j,3:4) = [-1 1]*(yLimitFraction*scale);
            end
            set(axesList(j),'XLim',limits(j,1:2),'YLim',limits(j,3:4));
            if s.included(j), used = used+nnz(v.keep); end
            total = total+numel(v.keep);
        end
        for j=1:numel(s.current)
            anchors(j).Text = sprintf(fields(j).ValueDisplayFormat,s.anchor(j));
            fields(j).Value = s.current(j);
            checks(j).Value = s.free(j);
            if strcmp(ex.Defs(k).mode,'shifts') && j>2
                checks(j).Enable = matlab.lang.OnOffSwitchState(s.included(j-2));
            end
        end
        fitButton.Enable = matlab.lang.OnOffSwitchState(any(s.free) && any(s.included));
        status.Text = sprintf('В подгонке %d из %d точек.',used,total);
        if s.stale
            status.Text = [status.Text '  Предыдущий этап изменён. Подгонка обновит маску и отмеченные параметры.'];
        end
        updateFull();
    end
    function change(i,value)
        ex.edit(k,i,value); refresh(false);
    end
    function step(i,delta)
        d = ex.Defs(k); value = ex.Stages(k).current(i)+delta;
        change(i,min(d.upper(i),max(d.lower(i),value)));
    end
    function vary(i,enabled)
        ex.vary(k,i,enabled);
        s = ex.Stages(k); fitButton.Enable = matlab.lang.OnOffSwitchState(any(s.free) && any(s.included));
    end
    function include(j,enabled)
        ex.includeBand(k,j,enabled); refresh(false);
    end
    function toggleMask(j,enabled)
        ex.enableMask(k,j,enabled); refresh(false);
    end
    function changeAxis(mode,convert)
        try
            deviation = ex.setAxisMode(k,mode,convert);
        catch err
            axisMenu.Value = ex.Defs(k).mode;
            uialert(fig,err.message,'Не удалось изменить шкалу','Interpreter','none'); return
        end
        switchView();
        if convert && deviation>1e-10
            status.Text = sprintf('%s  Макс. отклонение при пересчёте по опорным точкам %.5g см⁻¹.', ...
                status.Text,deviation);
        end
    end
    function resetParams(~,~)
        ex.reset(k); refresh(false);
    end
    function adoptParams(~,~)
        ex.adopt(k); refresh(false);
    end
    function doFit(~,~)
        busy = uiprogressdlg(fig,'Title','Подгонка','Message',ex.Defs(k).name,'Indeterminate','on');
        cleanup = onCleanup(@() delete(busy));
        try
            ex.refit(k); refresh(true);
        catch err
            clear cleanup; uialert(fig,err.message,'Не удалось выполнить подгонку','Interpreter','none');
        end
    end
    function showFull(~,~)
        if isempty(fullFig) || ~isvalid(fullFig)
            fullFig = uifigure('Name','Полный спектр','Position',[110 110 940 510]);
            panel = uigridlayout(fullFig,[1 1]); fullAxes = uiaxes(panel); hold(fullAxes,'on');
            fullAxes.XDir = 'reverse'; fullAxes.Box = 'on'; grid(fullAxes,'on');
            xlabel(fullAxes,'Волновое число, см⁻¹'); ylabel(fullAxes,'Поглощение');
            fullCurves(1) = plot(fullAxes,NaN,NaN,'Color',cfg.colors.fullOriginal,'DisplayName','Исходный');
            caption = 'После коррекции';
            if fullOffsetFraction>0
                caption = sprintf('%s (вниз на %g %% размаха)',caption,cfg.fullSpectrumOffsetPercent);
            end
            fullCurves(2) = plot(fullAxes,NaN,NaN,'Color',cfg.colors.fullResult,'DisplayName',caption,'Tag','corrected');
            legend(fullAxes,'show');
        else
            figure(fullFig);
        end
        updateFull();
    end
    function updateFull()
        if isempty(fullFig) || ~isvalid(fullFig), return; end
        title(fullAxes,names{expMenu.Value},'Interpreter','none');
        set(fullCurves(1),'XData',ex.X,'YData',ex.Raw);
        offset = fullOffsetFraction*(max(ex.Raw)-min(ex.Raw));
        set(fullCurves(2),'XData',ex.X,'YData',ex.corrected()-offset);
    end
    function saveOne(button,~)
        start = fullfile(fileparts(ex.Path),ir.outputName(ex.Path));
        [file,folder] = uiputfile('*.txt','Сохранить скорректированный спектр',start);
        restoreEditor(button);
        if isequal(file,0), return; end
        path = fullfile(folder,file);
        % A manually selected destination must not replace any loaded input.
        for j=1:numel(experiments)
            [found,info] = fileattrib(experiments{j}.Path);
            if found && strcmpi(info.Name,path)
                uialert(fig,'Выберите имя, отличное от входного файла.','Сохранение'); return
            end
        end
        try
            ir.saveSpectrum(ex,path); status.Text = ['Сохранено: ' path];
        catch err
            uialert(fig,err.message,'Ошибка записи','Interpreter','none');
        end
    end
    function saveAll(button,~)
        folder = uigetdir(fileparts(ex.Path),'Куда сохранить скорректированные спектры?');
        restoreEditor(button);
        if isequal(folder,0), return; end
        paths = ir.batchNames(experiments,folder);
        for j=1:numel(paths)
            try
                ir.saveSpectrum(experiments{j},paths{j});
            catch err
                uialert(fig,sprintf('Записано %d из %d.\n%s',j-1,numel(paths),err.message), ...
                    'Ошибка записи','Interpreter','none'); return
            end
        end
        status.Text = sprintf('Сохранено спектров: %d.  %s',numel(paths),folder);
    end
    function restoreEditor(button)
        % A native desktop dialog can return keyboard focus to the MATLAB IDE.
        drawnow nocallbacks;
        figure(fig);
        focus(button);
    end
    function closeMain(~,~)
        if ~isempty(fullFig) && isvalid(fullFig), delete(fullFig); end
        delete(fig);
    end
end

function place(control,row,col)
control.Layout.Row = row; control.Layout.Column = col;
end
