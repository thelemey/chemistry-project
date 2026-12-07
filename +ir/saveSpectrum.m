function saveSpectrum(ex,path)
% Write a complete two-column file before replacing a user-selected target.
folder = fileparts(path);
if isempty(folder), folder = pwd; end
temp = [tempname(folder) '.txt'];
cleanup = onCleanup(@() discard(temp));
[fid,msg] = fopen(temp,'wt');
if fid<0, error('ir:write','%s',msg); end
try
    fprintf(fid,'%.17g\t%.17g\n',[ex.X, ex.corrected()]');
    [msg,code] = ferror(fid);
    if code~=0, error('ir:write','%s',msg); end
catch err
    fclose(fid); rethrow(err);
end
if fclose(fid)~=0, error('ir:write','Не удалось завершить запись %s.',path); end
[ok,msg] = movefile(temp,path,'f');
if ~ok, error('ir:write','%s',msg); end
end

function discard(path)
if isfile(path), delete(path); end
end
