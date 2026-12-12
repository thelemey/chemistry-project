function p = optimize(y,bands,d,start,free,keep)
% esfit sees only enabled parameters and unmasked data. Normalize each free
% coordinate; point its initial simplex step into the allowed interval.
p = start;
if ~any(free), return; end
active = find(free);
lo = d.lower(active); span = d.upper(active)-lo;
q0 = (start(active)-lo)./span;
reverse = q0>0.5;
q0(reverse) = 1-q0(reverse);
raw = cell(size(bands));
noiseScale = cell(size(bands));
for k=1:numel(bands)
    if nnz(keep{k}) < 5
        band = bands(k);
        [~,~,res] = ir.fitView(y,band,start,d,true(size(band.x)));
        error('ir:mask',['%s: в окне %g–%g см⁻¹ осталось %d из %d точек. ' ...
            'Размах остатка до маскирования %g. Проверьте пороги и полуширину маски (%g σ).'], ...
            d.name,band.x(1),band.x(end),nnz(keep{k}),numel(band.x),max(res)-min(res),d.peaks.sigmaWindow);
    end
    v = y(bands(k).indices);
    raw{k} = v(keep{k});
    noiseScale{k} = diff(raw{k});
end
target = vertcat(raw{:});
if numel(target)<=numel(active), error('ir:mask','Недостаточно точек для подбора.'); end
if ~d.gas && d.iceCubicBaseline && numel(target)<4*numel(bands)+numel(active)
    error('ir:mask','Недостаточно точек для одновременного подбора льда и кубического фона.');
end
scale = max([max(abs(vertcat(noiseScale{:}))),eps(max(1,max(abs(target))))]);
opt = struct('AutoScale','none','BaseLine',[],'Verbosity',0, ...
    'CalculateUncertainties',0,'OutArg',[1 1],'Method',[d.esfitMethod ' fcn'],'TolFun',1e-7);
if strcmp(d.esfitMethod,'lsqnonlin') && isempty(which('lsqnonlin'))
    error('ir:dependency','Для lsqnonlin нужен Optimization Toolbox. Проверьте cfg.esfitMethod в ir_config.m.');
end
fit = esfit(target/scale,@predict,q0(:),zeros(numel(active),1),ones(numel(active),1),opt);
p = unpack(fit.pfit);
if any(~isfinite(p)), error('ir:fit','%s: esfit вернул неконечные параметры.',d.name); end

    function pars = unpack(q)
        q = min(1,max(0,q(:)'));
        q(reverse) = 1-q(reverse);
        pars = start;
        pars(active) = lo+span.*q;
    end
    function predicted = predict(q)
        pars = unpack(q);
        values = cell(size(bands));
        for j=1:numel(bands)
            [~,component,~,baseline] = ir.fitView(y,bands(j),pars,d,keep{j});
            v = component+baseline;  % esfit compares to the original stage input
            values{j} = v(keep{j});
        end
        predicted = vertcat(values{:})/scale;
    end
end
