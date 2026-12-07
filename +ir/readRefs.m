function refs = readRefs(cfg)
files = [{cfg.waterRef, cfg.methaneRef}, cfg.iceRefs(:)'];
if numel(files) ~= 4, error('ir:refs','Нужны два газовых и два ледяных референса.'); end
values = cell(size(files));
for k = 1:numel(files)
    values{k} = sortrows(ir.readSpectrum(files{k},cfg.opusReader),1);
end
refs = {values(1), values(2), values(3:4)};
end
