classdef Experiment < handle
    % Independent fit/edit state for a single acquisition. Stage inputs are
    % always derived from raw data and the live upstream parameters.
    properties (SetAccess=private)
        Path
        X
        Raw
        Defs
        Stages
        HalfWidth
    end
    methods
        function obj = Experiment(path,data,defs,refs,halfWidth)
            obj.Path = path; obj.X = data(:,1); obj.Raw = data(:,2);
            obj.Defs = defs; obj.HalfWidth = halfWidth;
            for k=1:numel(defs)
                d = defs(k);
                bands = ir.prepare(obj.X,d,refs{k});
                allPoints = arrayfun(@(b) true(size(b.x)),bands,'UniformOutput',false);
                free = true(size(d.start));
                preFree = free;
                if d.gas, preFree(2) = false; end
                y = obj.inputFor(k);
                pre = ir.optimize(y,bands,d,d.start,preFree,allPoints);
                keep = obj.buildMask(y,bands,d,pre,allPoints);
                auto = ir.optimize(y,bands,d,pre,free,keep);
                stage = struct('bands',bands,'current',auto,'anchor',auto, ...
                    'free',free,'mask',{keep},'stale',false);
                if k==1, obj.Stages = stage; else, obj.Stages(k) = stage; end
            end
        end
        function y = inputFor(obj,k)
            y = obj.Raw;
            for j=1:k-1
                s = obj.Stages(j);
                for band = s.bands
                    idx = band.apply;
                    y(idx) = y(idx)-band.model(s.current,obj.X(idx));
                end
            end
        end
        function y = corrected(obj)
            y = obj.inputFor(numel(obj.Stages)+1);
        end
        function views = view(obj,k)
            s = obj.Stages(k); y = obj.inputFor(k);
            views = struct('x',{},'measured',{},'model',{},'residual',{},'keep',{});
            for j=1:numel(s.bands)
                band = s.bands(j);
                [a,m,r] = ir.fitView(y,band,s.current,obj.Defs(k).gas,s.mask{j});
                views(j) = struct('x',band.x,'measured',a,'model',m,'residual',r,'keep',s.mask{j});
            end
        end
        function edit(obj,k,i,value)
            d = obj.Defs(k);
            validateattributes(value,{'numeric'},{'real','finite','scalar','>=',d.lower(i),'<=',d.upper(i)});
            p = obj.Stages(k).current; p(i) = value;
            obj.setCurrent(k,p);
            obj.Stages(k).free(i) = false;
        end
        function vary(obj,k,i,enabled)
            obj.Stages(k).free(i) = logical(enabled);
        end
        function reset(obj,k)
            obj.setCurrent(k,obj.Stages(k).anchor);
            obj.Stages(k).free(:) = true;
        end
        function adopt(obj,k)
            obj.Stages(k).anchor = obj.Stages(k).current;
        end
        function refit(obj,k)
            s = obj.Stages(k); d = obj.Defs(k); y = obj.inputFor(k);
            if ~any(s.free), return; end
            keep = s.mask;
            if s.stale
                allPoints = arrayfun(@(b) true(size(b.x)),s.bands,'UniformOutput',false);
                keep = obj.buildMask(y,s.bands,d,s.current,allPoints);
            end
            p = ir.optimize(y,s.bands,d,s.current,s.free,keep);
            obj.setCurrent(k,p);
            obj.Stages(k).mask = keep;
            obj.Stages(k).stale = false;
        end
    end
    methods (Access=private)
        function keep = buildMask(obj,y,bands,d,p,allPoints)
            keep = cell(size(bands));
            for j=1:numel(bands)
                [~,~,r] = ir.fitView(y,bands(j),p,d.gas,allPoints{j});
                keep{j} = ir.peakMask(r,obj.HalfWidth);
            end
        end
        function setCurrent(obj,k,p)
            if isequal(obj.Stages(k).current,p), return; end
            obj.Stages(k).current = p;
            for j=k+1:numel(obj.Stages), obj.Stages(j).stale = true; end
        end
    end
end
