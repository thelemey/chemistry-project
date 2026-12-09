function defs = definitions(cfg)
defs(1) = gas('Вода', cfg.waterFit, cfg.waterApply);
defs(2) = gas('Метан', cfg.methaneFit, cfg.methaneApply);
defs(3) = struct('name','Лёд', 'gas',false, 'fit',cfg.iceFit, 'apply',[-Inf Inf], ...
    'labels',{{'Лёд криостата','Лёд детектора'}}, 'start',[1 1], ...
    'lower',[0 0], 'upper',[2 2], 'fine',[0.005 0.005], 'coarse',[0.05 0.05]);
for d = defs
    f = d.fit; a = d.apply;
    if isempty(f) || size(f,2) ~= 2 || ~isequal(size(f),size(a)) || ...
            any(~isfinite(f(:))) || any(isnan(a(:))) || any(f(:,1) >= f(:,2)) || ...
            any(a(:,1) > f(:,1) | a(:,2) < f(:,2))
        error('ir:ranges','%s: проверьте границы и число пар диапазонов.',d.name);
    end
    ordered = sortrows(a);
    if any(ordered(2:end,1) <= ordered(1:end-1,2))
        error('ir:ranges','%s: окна вычитания перекрываются.',d.name);
    end
end
if ~isfield(cfg,'peaks')  % configurations saved before v1.2
    defaults = ir_config(); cfg.peaks = defaults.peaks;
end
settings = cfg.peaks;
for name = {'ratio','minSNR','widthUnit'}
    validateattributes(settings.(name{1}),{'numeric'},{'scalar','real','finite','positive'});
end
if ~isempty(settings.heightUnit)
    validateattributes(settings.heightUnit,{'numeric'},{'scalar','real','finite','positive'});
end
validateattributes(settings.localP,{'numeric'},{'scalar','real','>',0,'<',0.5});
validateattributes(settings.localLambda,{'numeric'},{'scalar','real','finite','>=',100});
[defs.peaks] = deal(settings);
defs(3).iceCubicBaseline = false;
if isfield(cfg,'iceCubicBaseline')
    validateattributes(cfg.iceCubicBaseline,{'logical','numeric'},{'scalar','binary'});
    defs(3).iceCubicBaseline = logical(cfg.iceCubicBaseline);
end
end

function d = gas(name, fit, apply)
n = size(fit,1);
shifts = arrayfun(@(k) sprintf('Сдвиг %g–%g, см⁻¹',fit(k,:)),1:n,'UniformOutput',false);
d = struct('name',name, 'gas',true, 'fit',fit, 'apply',apply, ...
    'labels',{{'Коэффициент','FWHM, см⁻¹',shifts{:}}}, ...
    'start',[1 1.35 zeros(1,n)], 'lower',[-300 1.25 -ones(1,n)], ...
    'upper',[300 1.40 ones(1,n)], 'fine',[0.05 0.001 0.005*ones(1,n)], ...
    'coarse',[2.5 0.01 0.25*ones(1,n)]);
end
