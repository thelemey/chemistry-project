function [bands,extra] = prepare(x, d, refs)
% Fit in ascending order inside each physical window. Scatter corrections
% back to original row indices when exporting either axis orientation.
bands = struct('indices',{},'x',{},'apply',{},'model',{});
for k = 1:size(d.fit,1)
    idx = find(x>=d.fit(k,1) & x<=d.fit(k,2));
    if numel(idx)<6
        error('ir:coverage','%s: нужно минимум 6 точек в окне %g–%g см⁻¹.',d.name,d.fit(k,1),d.fit(k,2));
    end
    [q,order] = sort(x(idx));
    a = find(x>=d.apply(k,1) & x<=d.apply(k,2));
    if d.gas
        ref = refs{1};
        if ref(1,1)>q(1) || ref(end,1)<q(end) || nnz(ref(:,1)>=q(1) & ref(:,1)<=q(end))<2
            error('ir:refCoverage','%s: референс не покрывает окно %g–%g см⁻¹.',d.name,d.fit(k,1),d.fit(k,2));
        end
        model = ir.gasBand(ref,d.apply(k,:),d,k);
    else
        ice = cell(1,2);
        for j=1:2
            ref = refs{j};
            if ref(end,1)<q(1) || ref(1,1)>q(end)
                error('ir:refCoverage','Ледяной референс %d вне рабочего окна.',j);
            end
            ice{j} = griddedInterpolant(ref(:,1),ref(:,2),'linear','none');
        end
        model = @(p,w) iceModel(p,w,ice);
    end
    bands(k) = struct('indices',idx(order),'x',q,'apply',a,'model',model);
end
extra = struct('apply',{},'model',{});
for k=size(d.fit,1)+1:size(d.apply,1)
    limits = d.apply(k,:);
    idx = find(x>=limits(1) & x<=limits(2));
    if isempty(idx), continue; end
    ref = refs{1};
    if min(x(idx))<ref(1,1) || max(x(idx))>ref(end,1)
        error('ir:refCoverage','%s: референс не покрывает точки окна вычитания %g–%g см⁻¹.',d.name,limits(1),limits(2));
    end
    % An application-only interval uses the closest working band's shift.
    [~,nearest] = min(abs(d.params.pivots-mean(limits)));
    model = ir.gasBand(ref,limits,d,nearest);
    extra(end+1) = struct('apply',idx,'model',model); %#ok<AGROW>
end
end

function v = iceModel(p,x,refs)
v = zeros(size(x));
for j=1:2
    r = refs{j}(x); r(isnan(r)) = 0;
    v = v + p(j)*r;
end
end
