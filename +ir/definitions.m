function defs = definitions(cfg)
defaults = ir_config();
% Accept configuration structures saved before the optional CO2 method.
for field = {'water','methane','ice','co2','co2Fit','co2Apply','peaks','iceCubicBaseline','axisMode','esfitMethod'}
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

methods = cfg.esfitMethod;
if ~isstruct(methods)
    methods = struct('gas',methods,'ice',methods);
end
allowed = {'simplex','levmar','lsqnonlin','montecarlo','genetic','grid','swarm'};
for key = {'gas','ice'}
    value = methods.(key{1});
    if ~(ischar(value) || (isstring(value) && isscalar(value))) || ~any(strcmp(value,allowed))
        error('ir:method','Укажите метод esfit из списка %s.',strjoin(allowed,', '));
    end
end
if ~(ischar(cfg.axisMode) || (isstring(cfg.axisMode) && isscalar(cfg.axisMode))) || ~any(strcmp(cfg.axisMode,{'linear','shifts'}))
    error('ir:axisMode','Задайте cfg.axisMode как ''linear'' или ''shifts''.');
end
defs(1) = gas('Вода',cfg.waterFit,cfg.waterApply,cfg.water,defaults.water,true,cfg.axisMode);
defs(2) = gas('Метан',cfg.methaneFit,cfg.methaneApply,cfg.methane,defaults.methane,true,cfg.axisMode);
ice = stage('Лёд',cfg.iceFit,[-Inf Inf],false,true,cfg.ice);
defs(3) = ir.configureAxis(ice,'ice');
defs(4) = gas('CO₂',cfg.co2Fit,cfg.co2Apply,cfg.co2,defaults.co2,false,cfg.axisMode);
[defs.peaks] = deal(cfg.peaks);
[defs.baseline] = deal(cfg.baseline);
[defs.esfitMethod] = deal(char(methods.gas));
defs(3).esfitMethod = char(methods.ice);
defs(3).iceCubicBaseline = logical(cfg.iceCubicBaseline);
end

function d = gas(name,fit,apply,params,defaults,automatic,mode)
if ~isfield(params,'stretch') && isfield(params,'axisScale')
    params.stretch = params.axisScale;
    params.stretch(1:3) = params.stretch(1:3)-1;
end
for field = {'stretch','offset','pivots','shifts'}
    key = field{1};
    if ~isfield(params,key), params.(key) = defaults.(key); end
end
n = size(fit,1);
if size(params.shifts,1)==1
    params.shifts = repmat(params.shifts,n,1);
elseif size(params.shifts,1)<n
    error('ir:params','%s: задайте сдвиг для каждого окна или одну общую строку.',name);
end
if numel(params.pivots)<n
    error('ir:params','%s: задайте опорное число для каждого окна.',name);
end
params.shifts = params.shifts(1:n,:);
params.pivots = reshape(params.pivots(1:n),1,[]);
validateattributes(params.pivots,{'numeric'},{'real','finite','vector'});
if numel(unique(params.pivots))~=n
    error('ir:params','%s: опорные числа должны различаться.',name);
end
d = stage(name,fit,apply,true,automatic,params);
d = ir.configureAxis(d,mode);
end

function d = stage(name,fit,apply,isGas,automatic,params)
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
d = struct('name',name,'gas',isGas,'automatic',automatic,'fit',fit,'apply',apply, ...
    'params',params,'mode','','labels',{{}},'start',[],'lower',[],'upper',[], ...
    'fine',[],'coarse',[],'free',[]);
end
