function bands = prepare(x, d, refs)
% Fit in ascending order inside each physical window. Scatter corrections
% back to original row indices when exporting either axis orientation.
bands = struct('indices',{},'x',{},'apply',{},'model',{});
for k = 1:size(d.fit,1)
    idx = find(x>=d.fit(k,1) & x<=d.fit(k,2));
    if numel(idx)<6
        error('ir:coverage','%s: нужно минимум 6 точек в окне %g–%g см⁻¹.',d.name,d.fit(k,:));
    end
    [q,order] = sort(x(idx));
    a = find(x>=d.apply(k,1) & x<=d.apply(k,2));
    if d.gas
        ref = refs{1};
        if ref(1,1)>q(1) || ref(end,1)<q(end) || nnz(ref(:,1)>=q(1) & ref(:,1)<=q(end))<2
            error('ir:refCoverage','%s: референс не покрывает окно %g–%g см⁻¹.',d.name,d.fit(k,:));
        end
        model = ir.gasBand(ref,d.apply(k,:),d.upper(2),d.upper(2+k),2+k);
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
end

function v = iceModel(p,x,refs)
v = zeros(size(x));
for j=1:2
    r = refs{j}(x); r(isnan(r)) = 0;
    v = v + p(j)*r;
end
end
