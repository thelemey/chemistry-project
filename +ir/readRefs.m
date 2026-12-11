function refs = readRefs(cfg)
files = [{cfg.waterRef, cfg.methaneRef}, cfg.iceRefs(:)'];
if numel(files) ~= 4, error('ir:refs','Нужны два газовых и два ледяных референса.'); end
values = cell(size(files));
for k = 1:numel(files)
    values{k} = sortrows(ir.readSpectrum(files{k},cfg.opusReader),1);
end
if ~isfield(cfg,'co2Ref')
    defaults = ir_config(); cfg.co2Ref = defaults.co2Ref;
end
co2 = {};
refs = {values(1), values(2), values(3:4), @readCO2};
    function result = readCO2()
        % Share one read between all experiments; a missing file can be added later.
        if isempty(co2), co2 = {sortrows(ir.readSpectrum(cfg.co2Ref,cfg.opusReader),1)}; end
        result = co2;
    end
end
