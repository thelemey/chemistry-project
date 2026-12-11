function defs = definitions(cfg)
defaults = ir_config();
% Accept configuration structures saved before the optional CO2 method.
for field = {'water','methane','ice','co2','co2Fit','co2Apply','peaks','iceCubicBaseline'}
    key = field{1};
    if ~isfield(cfg,key), cfg.(key) = defaults.(key); end
end
if ~isfield(cfg.peaks,'sigmaWindow'), cfg.peaks.sigmaWindow = defaults.peaks.sigmaWindow; end
if ~isfield(cfg,'baseline')
    cfg.baseline = defaults.baseline;
    if isfield(cfg.peaks,'localP'), cfg.baseline.peakP = cfg.peaks.localP; end
    if isfield(cfg.peaks,'localLambda'), cfg.baseline.peakLambda = cfg.peaks.localLambda; end
end
for field = {'ratio','minSNR','widthUnit','sigmaWindow'}
    validateattributes(cfg.peaks.(field{1}),{'numeric'},{'scalar','real','finite','positive'});
end
if ~isempty(cfg.peaks.heightUnit)
    validateattributes(cfg.peaks.heightUnit,{'numeric'},{'scalar','real','finite','positive'});
end
for field = {'p','peakP'}
    validateattributes(cfg.baseline.(field{1}),{'numeric'},{'scalar','real','>',0,'<',1});
end
for field = {'lambda','peakLambda'}
    validateattributes(cfg.baseline.(field{1}),{'numeric'},{'scalar','real','positive','finite'});
end
validateattributes(cfg.iceCubicBaseline,{'logical','numeric'},{'scalar','binary'});

defs(1) = gas('Вода',cfg.waterFit,cfg.waterApply,cfg.water,true);
defs(2) = gas('Метан',cfg.methaneFit,cfg.methaneApply,cfg.methane,true);
defs(3) = stage('Лёд',cfg.iceFit,[-Inf Inf],false,true, ...
    {'Лёд криостата','Лёд детектора'},[cfg.ice.cryostat; cfg.ice.detector]);
defs(4) = gas('CO₂',cfg.co2Fit,cfg.co2Apply,cfg.co2,false);
[defs.peaks] = deal(cfg.peaks);
[defs.baseline] = deal(cfg.baseline);
defs(3).iceCubicBaseline = logical(cfg.iceCubicBaseline);
end

function d = gas(name,fit,apply,params,automatic)
d = stage(name,fit,apply,true,automatic,{'Коэффициент','FWHM, см⁻¹','Масштаб шкалы'}, ...
    [params.amplitude; params.fwhm; params.axisScale]);
if any(d.lower(2:3)<=0)
    error('ir:params','%s: FWHM и масштаб шкалы должны быть положительными.',name);
end
end

function d = stage(name,fit,apply,isGas,automatic,labels,values)
n = size(fit,1);
if n==0 || size(fit,2)~=2 || size(apply,2)~=2 || size(apply,1)<n || ...
        any(~isfinite(fit(:))) || any(isnan(apply(:))) || any(fit(:,1)>=fit(:,2)) || ...
        any(apply(:,1)>=apply(:,2)) || any(apply(1:n,1)>fit(:,1) | apply(1:n,2)<fit(:,2))
    error('ir:ranges','%s: проверьте границы и число пар диапазонов.',name);
end
ordered = sortrows(apply);
if any(ordered(2:end,1)<=ordered(1:end-1,2))
    error('ir:ranges','%s: окна вычитания перекрываются.',name);
end
if ~isequal(size(values),[numel(labels),5]) || ~isreal(values) || any(~isfinite(values(:))) || ...
        any(values(:,2)>=values(:,3) | values(:,1)<values(:,2) | values(:,1)>values(:,3)) || ...
        any(values(:,4)<=0 | values(:,5)<values(:,4))
    error('ir:params','%s: проверьте старт, границы и шаги параметров.',name);
end
free = true(1,numel(labels));
if isGas, free(2) = false; end
d = struct('name',name,'gas',isGas,'automatic',automatic,'fit',fit,'apply',apply, ...
    'labels',{labels},'start',values(:,1)','lower',values(:,2)','upper',values(:,3)', ...
    'fine',values(:,4)','coarse',values(:,5)','free',free);
end
