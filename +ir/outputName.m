function name = outputName(path)
[~,stem,ext] = fileparts(path);
if ~isempty(regexp(ext,'^\.\d+$','once')), stem = [stem ext]; end
name = [stem '_AW_AM_I_corr.txt'];
end
