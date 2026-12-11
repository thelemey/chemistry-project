classdef Experiment < handle
    % Independent fit/edit state for a single acquisition. Stage inputs are
    % always derived from raw data and the live upstream parameters.
    properties (SetAccess=private)
        Path
        X
        Raw
        Defs
        Stages
    end
    properties (Access=private)
        Refs
    end
    methods
        function obj = Experiment(path,data,defs,refs,~)
            obj.Path = path; obj.X = data(:,1); obj.Raw = data(:,2);
            obj.Defs = defs; obj.Refs = refs;
            for k=1:numel(defs)
                d = defs(k);
                s = struct('bands',[],'extra',[],'current',d.start,'anchor',d.start, ...
                    'free',d.free,'included',true(1,size(d.fit,1)),'mask',{{}}, ...
                    'needsPrefit',true,'stale',false);
                if k==1, obj.Stages = s; else, obj.Stages(k) = s; end
                if d.automatic
                    obj.refit(k);
                    obj.adopt(k);
                elseif d.start(1)~=0
                    obj.prepareStage(k);
                end
            end
        end
        function prepareStage(obj,k)
            if ~isempty(obj.Stages(k).bands), return; end
            if k>numel(obj.Refs) || isempty(obj.Refs{k})
                error('ir:refs','%s: добавьте референс, указанный в ir_config.m.',obj.Defs(k).name);
            end
            refs = obj.Refs{k};
            if isa(refs,'function_handle'), refs = refs(); end
            [bands,extra] = ir.prepare(obj.X,obj.Defs(k),refs);
            obj.Stages(k).bands = bands;
            obj.Stages(k).extra = extra;
            obj.Stages(k).mask = arrayfun(@(b) true(size(b.x)),bands,'UniformOutput',false);
        end
        function y = inputFor(obj,k)
            y = obj.Raw;
            for j=1:k-1
                s = obj.Stages(j);
                if obj.Defs(j).gas && s.current(1)==0, continue; end
                for band = s.bands
                    idx = band.apply;
                    y(idx) = y(idx)-band.model(s.current,obj.X(idx));
                end
                for band = s.extra
                    idx = band.apply;
                    y(idx) = y(idx)-band.model(s.current,obj.X(idx));
                end
            end
        end
        function y = corrected(obj)
            y = obj.inputFor(numel(obj.Stages)+1);
        end
        function views = view(obj,k)
            obj.prepareStage(k);
            s = obj.Stages(k); y = obj.inputFor(k);
            views = struct('x',{},'measured',{},'model',{},'residual',{},'keep',{});
            for j=1:numel(s.bands)
                band = s.bands(j);
                [a,m,r] = ir.fitView(y,band,s.current,obj.Defs(k),s.mask{j});
                views(j) = struct('x',band.x,'measured',a,'model',m,'residual',r,'keep',s.mask{j});
            end
        end
        function edit(obj,k,i,value)
            d = obj.Defs(k);
            validateattributes(value,{'numeric'},{'real','finite','scalar','>=',d.lower(i),'<=',d.upper(i)});
            obj.prepareStage(k);
            p = obj.Stages(k).current; p(i) = value;
            obj.setCurrent(k,p);
            obj.Stages(k).free(i) = false;
        end
        function vary(obj,k,i,enabled)
            obj.Stages(k).free(i) = logical(enabled);
        end
        function includeBand(obj,k,j,enabled)
            obj.Stages(k).included(j) = logical(enabled);
        end
        function reset(obj,k)
            obj.setCurrent(k,obj.Stages(k).anchor);
            obj.Stages(k).free = obj.Defs(k).free;
        end
        function adopt(obj,k)
            obj.Stages(k).anchor = obj.Stages(k).current;
        end
        function refit(obj,k)
            obj.prepareStage(k);
            s = obj.Stages(k); d = obj.Defs(k); y = obj.inputFor(k);
            if ~any(s.free) || ~any(s.included), return; end
            keep = s.mask;
            start = s.current;
            if s.needsPrefit || s.stale
                allPoints = arrayfun(@(b) true(size(b.x)),s.bands,'UniformOutput',false);
                if s.needsPrefit
                    start = ir.optimize(y,s.bands(s.included),d,start,s.free,allPoints(s.included));
                end
                keep = obj.buildMask(y,s.bands,d,start,allPoints);
            end
            p = ir.optimize(y,s.bands(s.included),d,start,s.free,keep(s.included));
            obj.setCurrent(k,p);
            obj.Stages(k).mask = keep;
            obj.Stages(k).needsPrefit = false;
            obj.Stages(k).stale = false;
        end
    end
    methods (Access=private)
        function keep = buildMask(~,y,bands,d,p,allPoints)
            keep = cell(size(bands));
            for j=1:numel(bands)
                [~,~,r] = ir.fitView(y,bands(j),p,d,allPoints{j});
                % Width is fixed during the preliminary gas fit. Its mismatch
                % can leave a narrow positive peak and two weaker shoulders.
                widthEffect = zeros(size(r));
                if d.gas
                    for width = [d.lower(2),d.upper(2)]
                        trial = p; trial(2) = width;
                        [~,~,trialResidual] = ir.fitView(y,bands(j),trial,d,allPoints{j});
                        widthEffect = max(widthEffect,abs(trialResidual-r));
                    end
                end
                keep{j} = ir.peakMask(bands(j).x,r,d.peaks,widthEffect,max(abs(y(bands(j).indices))));
            end
        end
        function setCurrent(obj,k,p)
            if isequal(obj.Stages(k).current,p), return; end
            obj.Stages(k).current = p;
            for j=k+1:numel(obj.Stages), obj.Stages(j).stale = true; end
        end
    end
end
