function fig = ir_correct(cfg,paths)
% IR_CORRECT Select experiments, run all fits, then open the review window.
% ir_correct() or fig = ir_correct(cfg,{'scan.0','scan.1'}).
if nargin<1 || isempty(cfg), cfg = ir_config(); end
fig = [];
if nargin<2
    folder = char(cfg.initialDir);
    if ~isfolder(folder), error('ir:initialDir','Начальная папка не найдена: %s',folder); end
    if ~endsWith(folder,filesep), folder = [folder filesep]; end
    [names,folder] = uigetfile({ ...
        '*.txt;*.dpt;*.dat;*.0;*.1;*.2;*.3;*.4;*.5;*.6;*.7;*.8;*.9','ИК-спектры'; ...
        '*.*','Все файлы (включая OPUS с любым числовым расширением)'}, ...
        'Выберите экспериментальные спектры',folder,'MultiSelect','on');
    if isequal(names,0), return; end
    paths = fullfile(folder,cellstr(string(names)));
end
paths = cellstr(string(paths));
if isempty(paths), return; end
for name = {'esfit','LASLS_CL','findpeaks'}
    if isempty(which(name{1}))
        error('ir:dependency','Не найдена функция %s. Проверьте раздел «Установка» в README.',name{1});
    end
end
defs = ir.definitions(cfg); refs = ir.readRefs(cfg);
progress = waitbar(0,'Подготовка спектров…','Name','Автоматическая подгонка');
cleanup = onCleanup(@() closeIfOpen(progress));
experiments = {}; failures = {};
for i=1:numel(paths)
    if ~isgraphics(progress), break; end
    [~,stem,ext] = fileparts(paths{i});
    waitbar((i-1)/numel(paths),progress,sprintf('%d / %d   %s%s',i,numel(paths),stem,ext));
    drawnow;
    try
        data = ir.readSpectrum(paths{i},cfg.opusReader);
        ex = ir.Experiment(paths{i},data,defs,refs);
        experiments{end+1} = ex; %#ok<AGROW>
    catch err
        failures{end+1} = sprintf('%s%s — %s',stem,ext,err.message); %#ok<AGROW>
    end
end
clear cleanup
if isempty(experiments)
    if ~isempty(failures), error('ir:batch','%s',strjoin(failures,newline)); end
    return
end
fig = ir_review(experiments,cfg);
if ~isempty(failures)
    uialert(fig,strjoin(failures,newline),'Пропущенные файлы','Icon','warning','Interpreter','none');
end
end

function closeIfOpen(h)
if isgraphics(h), delete(h); end
end
