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
                enabled = true(1,size(d.fit,1));
                s = struct('bands',[],'extra',[],'current',d.start,'anchor',d.start, ...
                    'free',d.free,'included',enabled,'mask',{{}},'maskEnabled',enabled, ...
                    'alternate',[], ...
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
            [bands,extra] = ir.prepare(obj.X,obj.Defs(k),obj.references(k));
            obj.Stages(k).bands = bands;
            obj.Stages(k).extra = extra;
            obj.Stages(k).mask = obj.allPoints(bands);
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
            keep = obj.effectiveMask(s);
            views = struct('x',{},'measured',{},'model',{},'residual',{},'keep',{});
            for j=1:numel(s.bands)
                band = s.bands(j);
                [a,m,r] = ir.fitView(y,band,s.current,obj.Defs(k),keep{j});
                views(j) = struct('x',band.x,'measured',a,'model',m,'residual',r,'keep',keep{j});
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
            if strcmp(obj.Defs(k).mode,'shifts') && i>2 && ~obj.Stages(k).included(i-2)
                enabled = false;
            end
            obj.Stages(k).free(i) = logical(enabled);
        end
        function includeBand(obj,k,j,enabled)
            obj.Stages(k).included(j) = logical(enabled);
            if ~enabled && strcmp(obj.Defs(k).mode,'shifts')
                obj.Stages(k).free(2+j) = false;
            end
        end
        function enableMask(obj,k,j,enabled)
            obj.Stages(k).maskEnabled(j) = logical(enabled);
        end
        function maxError = setAxisMode(obj,k,mode,convert)
            % A plain switch restores the other calibration. Only an explicit
            % conversion overwrites its current values, leaving its anchor intact.
            if nargin<4, convert = false; end
            maxError = 0;
            d = obj.Defs(k);
            if ~d.gas || strcmp(d.mode,mode), return; end
            target = ir.configureAxis(d,mode);
            s = obj.Stages(k);
            next = s.alternate;
            if isempty(next)
                next = struct('current',target.start(3:end),'anchor',target.start(3:end), ...
                    'free',target.free(3:end));
            end
            if convert
                [next.current,maxError] = ir.convertAxis(s.current,target);
            end
            [s.bands,s.extra] = ir.prepare(obj.X,target,obj.references(k));
            if isempty(s.mask)
                s.mask = obj.allPoints(s.bands);
            end
            s.alternate = struct('current',s.current(3:end),'anchor',s.anchor(3:end), ...
                'free',s.free(3:end));
            s.current = [s.current(1:2) next.current];
            s.anchor = [s.anchor(1:2) next.anchor];
            s.free = [s.free(1:2) next.free];
            if strcmp(target.mode,'shifts'), s.free(3:end) = s.free(3:end) & s.included; end
            obj.Defs(k) = target;
            obj.Stages(k) = s;
            obj.invalidateFollowing(k);
        end
        function reset(obj,k)
            obj.setCurrent(k,obj.Stages(k).anchor);
            obj.Stages(k).free = obj.Defs(k).free;
            if strcmp(obj.Defs(k).mode,'shifts')
                obj.Stages(k).free(3:end) = obj.Stages(k).included;
            end
        end
        function adopt(obj,k)
            obj.Stages(k).anchor = obj.Stages(k).current;
        end
        function refit(obj,k)
            obj.prepareStage(k);
            s = obj.Stages(k); d = obj.Defs(k); y = obj.inputFor(k);
            if ~any(s.free) || ~any(s.included), return; end
            start = s.current;
            if s.needsPrefit || s.stale
                allPoints = obj.allPoints(s.bands);
                if s.needsPrefit
                    start = ir.optimize(y,s.bands(s.included),d,start,s.free,allPoints(s.included));
                end
                s.mask = obj.buildMask(y,s.bands,d,start,allPoints);
            end
            keep = obj.effectiveMask(s);
            p = ir.optimize(y,s.bands(s.included),d,start,s.free,keep(s.included));
            obj.setCurrent(k,p);
            obj.Stages(k).mask = s.mask;
            obj.Stages(k).needsPrefit = false;
            obj.Stages(k).stale = false;
        end
    end
    methods (Access=private)
        function refs = references(obj,k)
            if k>numel(obj.Refs) || isempty(obj.Refs{k})
                error('ir:refs','%s: добавьте референс, указанный в ir_config.m.',obj.Defs(k).name);
            end
            refs = obj.Refs{k};
            if isa(refs,'function_handle'), refs = refs(); end
        end
        function keep = allPoints(~,bands)
            keep = arrayfun(@(b) true(size(b.x)),bands,'UniformOutput',false);
        end
        function keep = effectiveMask(~,s)
            keep = s.mask;
            for j=find(~s.maskEnabled)
                keep{j}(:) = true;
            end
        end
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
            obj.invalidateFollowing(k);
        end
        function invalidateFollowing(obj,k)
            for j=k+1:numel(obj.Stages), obj.Stages(j).stale = true; end
        end
    end
end
