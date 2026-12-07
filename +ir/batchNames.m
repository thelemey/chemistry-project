function paths = batchNames(experiments,folder)
% Preserve existing files and disambiguate equal basenames within the batch.
paths = cell(size(experiments));
for i=1:numel(experiments)
    name = ir.outputName(experiments{i}.Path);
    [~,stem,ext] = fileparts(name);
    path = fullfile(folder,name); suffix = 2;
    while isfile(path) || isfolder(path) || any(strcmpi(path,paths(1:i-1)))
        path = fullfile(folder,sprintf('%s_%d%s',stem,suffix,ext));
        suffix = suffix+1;
    end
    paths{i} = path;
end
end
