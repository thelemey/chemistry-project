function data = readSpectrum(path, opusReader)
% Preserve experimental row order, including descending OPUS axes.
if ~isfile(path), error('ir:file','Файл не найден: %s',path); end
[~,~,ext] = fileparts(path);
if ~isempty(regexp(ext,'^\.\d+$','once'))
    if ~isfile(opusReader), error('ir:opus','Не найден считыватель OPUS: %s',opusReader); end
    [x,y] = pyrunfile(opusReader,["W_np" "A_np"],file_path=string(path));
    x = double(x); y = double(y);
    data = [x(:),y(:)];
else
    data = readmatrix(path,'FileType','text');
end
if ~isreal(data) || size(data,2) ~= 2 || size(data,1) < 2 || any(~isfinite(data(:)))
    error('ir:format','%s: ожидаются два конечных числовых столбца (см⁻¹ и поглощение).',path);
end
dx = diff(data(:,1));
if ~(all(dx>0) || all(dx<0))
    error('ir:axis','%s: шкала должна быть строго монотонной, без повторов.',path);
end
end
