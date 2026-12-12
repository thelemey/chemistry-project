function d = configureAxis(d,mode)
% Use the same parameter order for the editor, optimizer and model.
params = d.params;
if ~d.gas
    d.labels = {'Лёд криостата','Лёд детектора'};
    values = [params.cryostat; params.detector];
elseif strcmp(mode,'linear')
    d.labels = {'Коэффициент','FWHM, см⁻¹','Относительное растяжение','Свободный член, см⁻¹'};
    values = [params.amplitude; params.fwhm; params.stretch; params.offset];
elseif strcmp(mode,'shifts')
    labels = arrayfun(@(k) sprintf('Сдвиг %g–%g, см⁻¹',d.fit(k,:)), ...
        1:size(d.fit,1),'UniformOutput',false);
    d.labels = [{'Коэффициент','FWHM, см⁻¹'},labels];
    values = [params.amplitude; params.fwhm; params.shifts];
else
    error('ir:axisMode','Неизвестный режим шкалы X.');
end
if ~isequal(size(values),[numel(d.labels),5]) || ~isreal(values) || any(~isfinite(values(:))) || ...
        any(values(:,2)>=values(:,3) | values(:,1)<values(:,2) | values(:,1)>values(:,3)) || ...
        any(values(:,4)<=0 | values(:,5)<values(:,4))
    error('ir:params','%s: проверьте старт, границы и шаги параметров.',d.name);
end
if d.gas && (values(2,2)<=0 || (strcmp(mode,'linear') && values(3,2)<=-1))
    error('ir:params','%s: FWHM и множитель шкалы должны быть положительными.',d.name);
end
d.mode = char(mode);
d.start = values(:,1)';
d.lower = values(:,2)';
d.upper = values(:,3)';
d.fine = values(:,4)';
d.coarse = values(:,5)';
d.free = true(size(d.start));
if d.gas, d.free(2) = false; end
end
