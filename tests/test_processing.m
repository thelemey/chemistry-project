function tests = test_processing
tests = functiontests(localfunctions);
end

function setupOnce(t)
root = fileparts(fileparts(mfilename('fullpath')));
t.applyFixture(matlab.unittest.fixtures.PathFixture(root));
cfg = ir_config();
cfg.waterFit = [12 28;44 60]; cfg.waterApply = [9 31;41 63];
cfg.methaneFit = [74 90;112 128]; cfg.methaneApply = [71 93;109 131];
cfg.iceFit = [145 195];
t.TestData.defs = ir.definitions(cfg);
x = (0:0.1:200)'; xr = (0:0.025:200)';
w = 0.18; f = 1.25; widened = hypot(w,f); axisScale = 1.00016;
water = line(xr,20,w)+0.75*line(xr,52,w);
methane = line(xr,82,w)+0.6*line(xr,120,w);
a = 3*w/widened*(line(x/axisScale,20,widened)+0.75*line(x/axisScale,52,widened));
b = -2*w/widened*(line(x/0.99985,82,widened)+0.6*line(x/0.99985,120,widened));
ice1 = line(x,160,6); ice2 = line(x,182,9);
t.TestData.refs = {{[xr water]},{[xr methane]},{[x ice1],[x ice2]}};
t.TestData.base = (0.1+0.0004*x).*(x<140); % known gas baseline, zero in the ice fit window
t.TestData.data = [x,t.TestData.base+a+b+0.6*ice1+1.25*ice2];
t.TestData.water = [3 f axisScale-1 0];
end

function v = line(x,center,width)
v = exp(-4*log(2)*((x-center)/width).^2);
end

function testGasShapeAndBoundaries(t)
x = t.TestData.data(:,1); d = t.TestData.defs(1); refs = t.TestData.refs{1};
b = ir.prepare(x,d,refs); p = t.TestData.water;
got = zeros(size(x));
for j=1:2
    idx = b(j).apply;
    got(idx) = b(j).model(p,x(idx));
end
w = 0.18; f = hypot(p(2),w);
expected = p(1)*w/f*(line(x/(1+p(3)),20,f)+0.75*line(x/(1+p(3)),52,f));
verifyEqual(t,got,expected,'AbsTol',1e-4);
verifyEqual(t,got(x<9 | (x>31 & x<41) | x>63),zeros(nnz(x<9 | (x>31 & x<41) | x>63),1));
end

function testIceRetainsBackground(t)
data = t.TestData.data; x = data(:,1); d = t.TestData.defs(3);
d.iceCubicBaseline = false;
b = ir.prepare(x,d,t.TestData.refs{3}); q = b.x; n = numel(q);
f = 0.3 + ((q-170)/35).^3;
y = zeros(size(x)); y(b.indices) = f+b.model([0.6 1.25],q);
[measured,model,res,base] = ir.fitView(y,b,[0.6 1.25],d,true(n,1));
verifyEqual(t,base,zeros(n,1)); verifyEqual(t,res,f,'AbsTol',1e-12);
verifyEqual(t,measured,y(b.indices)); verifyEqual(t,model,b.model([0.6 1.25],q));
R = [b.model([1 0],q) b.model([0 1],q)]; expected = R\measured;
p = ir.optimize(y,b,d,d.start,[true true],{true(n,1)});
verifyEqual(t,p,expected','AbsTol',1e-3);
end

function testPeakAndThirdWaterBand(t)
x = (0:0.1:55)'; cfg = ir_config(); settings = cfg.peaks; settings.heightUnit = 1;
r = 12*line(x,10,2) + 9*line(x,35,3);
keep = ir.peakMask(x,r,settings);
verifyEqual(t,~keep,abs(x-10)<=5*2/sqrt(8*log(2)));
settings.sigmaWindow = 2;
verifyEqual(t,~ir.peakMask(x,r,settings),abs(x-10)<=2*2/sqrt(8*log(2)));
settings.heightUnit = 2; verifyTrue(t,all(ir.peakMask(x,r,settings)));

cfg = ir_config(); cfg.waterFit(end+1,:)=[450 700]; cfg.waterApply(end+1,:)=[450 700];
d = ir.definitions(cfg); verifyNumElements(t,d(1).start,4);
verifyEqual(t,d(1).lower(3:4),[-2e-4 -0.5]); verifyEqual(t,d(1).upper(3:4),[2e-4 0.5]);
cfg.waterApply(end,:)=[450 1500]; verifyError(t,@() ir.definitions(cfg),'ir:ranges');
end

function testBatchStateAndRefit(t)
defs = t.TestData.defs; data = flipud(t.TestData.data);
e = ir.Experiment('scan.0',data,defs,t.TestData.refs);
verifyEqual(t,e.X,data(:,1));
verifyEqual(t,e.Stages(1).current,t.TestData.water,'AbsTol',0.035);
verifyEqual(t,e.Stages(2).current,[-2 1.25 -1.5e-4 0],'AbsTol',0.035);
verifyEqual(t,e.Stages(3).current,[0.6 1.25],'AbsTol',0.015);
verifyEqual(t,e.corrected(),flipud(t.TestData.base),'AbsTol',0.008);
for j=1:2
    band = e.Stages(1).bands(j); [~,peak] = max(band.model(t.TestData.water,band.x));
    verifyTrue(t,e.Stages(1).mask{j}(peak));
end
originalAnchor = e.Stages(1).anchor;
e.edit(1,3,1.7e-4); verifyFalse(t,e.Stages(1).free(3));
verifyTrue(t,e.Stages(2).stale); verifyTrue(t,e.Stages(3).stale);
e.refit(1); verifyEqual(t,e.Stages(1).current(3),1.7e-4);
verifyEqual(t,e.Stages(1).anchor,originalAnchor);
e.adopt(1); saved = e.Stages(1).current;
e.edit(1,1,1); e.reset(1); verifyEqual(t,e.Stages(1).current,saved);
verifyEqual(t,e.Stages(1).free,[true false true true]);
before = e.corrected(); e.edit(3,1,0); after = e.corrected();
verifyGreaterThan(t,norm(after-before),0.1);
verifyEqual(t,e.inputFor(1),data(:,2)); e.refit(2); verifyFalse(t,e.Stages(2).stale);
end

function testReviewAndExport(t)
folder = tempname; mkdir(folder); t.addTeardown(@() rmdir(folder,'s'));
cfg = ir_config(); defs = t.TestData.defs;
cfg.waterFit = defs(1).fit; cfg.waterApply = defs(1).apply;
cfg.methaneFit = defs(2).fit; cfg.methaneApply = defs(2).apply;
cfg.iceFit = defs(3).fit;
cfg.colors.measured = [0.1 0.2 0.9]; cfg.colors.model = [0.8 0.1 0.3];
cfg.colors.residual = [0.1 0.6 0.1]; cfg.colors.masked = [0.15 0.15 0.15];
cfg.colors.fullOriginal = [0.3 0.4 0.9]; cfg.colors.fullResult = [1 0.3 0.7];
cfg.residualOffsetPercent = 12.5; cfg.yLimitPercent = 80; cfg.fullSpectrumOffsetPercent = 7.5;
cfg.waterRef = fullfile(folder,'water.txt'); cfg.methaneRef = fullfile(folder,'methane.txt');
cfg.iceRefs = {fullfile(folder,'ice1.txt'),fullfile(folder,'ice2.txt')};
refs = t.TestData.refs;
writematrix(refs{1}{1},cfg.waterRef); writematrix(refs{2}{1},cfg.methaneRef);
for j=1:2, writematrix(refs{3}{j},cfg.iceRefs{j}); end
paths = {fullfile(folder,'first.dpt'),fullfile(folder,'second.dat')};
writematrix(t.TestData.data,paths{1},'FileType','text');
writematrix(flipud(t.TestData.data),paths{2},'FileType','text');
f = ir_correct(cfg,paths); t.addTeardown(@() close(f));
for ax = reshape(bandsInOrder(f),1,[])
    model = findobj(ax,'Tag','impurity'); measured = findobj(ax,'Tag','measured');
    residual = findobj(ax,'Tag','residual'); span = max(model.YData)-min(model.YData);
    verifyEqual(t,measured.Color,cfg.colors.measured); verifyEqual(t,model.Color,cfg.colors.model);
    verifyEqual(t,residual.Color,cfg.colors.residual); dots = findobj(ax,'Tag','excluded');
    verifyEqual(t,dots.Color,cfg.colors.masked);
    verifyEqual(t,ax.YLim,[-0.8 0.8]*span,'AbsTol',1e-12);
    verifyEqual(t,residual.YData,measured.YData-model.YData-0.125*span,'AbsTol',1e-12);
end
m = findobj(f,'Tag','method'); expMenu = findobj(f,'Tag','experiment');
fields = findobj(f,'Type','uinumericeditfield'); verifyNumElements(t,fields,4);
stretch = fields(arrayfun(@(h) h.Layout.Row==4,fields)); verifyNumElements(t,stretch,1);
anchors = findobj(f,'Tag','anchorParam'); verifyNumElements(t,anchors,4);
anchor = anchors(arrayfun(@(h) h.Layout.Row==stretch.Layout.Row,anchors));
verifyEqual(t,stretch.ValueDisplayFormat,'%.6e');
verifyTrue(t,contains(anchor.Text,'e'));
original = stretch.Value; verifyEqual(t,str2double(anchor.Text),original,'AbsTol',1e-6);
stretch.Value = 1e-4; stretch.ValueChangedFcn(stretch,[]);
verifyEqual(t,str2double(anchor.Text),original,'AbsTol',1e-6);
checks = findobj(f,'Tag','varyParam'); verifyEqual(t,sum([checks.Value]),2);
fitButton = findobj(f,'Tag','refit'); fitButton.ButtonPushedFcn(fitButton,[]);
verifyEqual(t,stretch.Value,1e-4);
row = stretch.Layout.Row;
verifyEmpty(t,findobj(f,'Type','uislider'));
verifyEqual(t,anchor.Layout.Column,2); verifyEqual(t,stretch.Layout.Column,3);
drawnow;
verifyEqual(t,checks(1).Parent.Layout.Column,4);
for check = reshape(checks,1,[])
    pos = check.Position;
    verifyEqual(t,pos(1)+pos(3)/2,check.Parent.Position(3)/2,'AbsTol',2);
end
plus = findobj(f,'Text','++'); plus = plus(arrayfun(@(h) isequal(h.Layout.Row,row),plus));
plus.ButtonPushedFcn(plus,[]); verifyEqual(t,stretch.Value,1.25e-4,'AbsTol',1e-12);
adopt = findobj(f,'Text','Текущие → исходные'); adopt.ButtonPushedFcn(adopt,[]);
verifyEqual(t,str2double(anchor.Text),1.25e-4,'AbsTol',1e-7);
stretch.Value = -1e-4; stretch.ValueChangedFcn(stretch,[]);
reset = findobj(f,'Text','Сбросить'); reset.ButtonPushedFcn(reset,[]);
verifyEqual(t,stretch.Value,1.25e-4,'AbsTol',1e-12); verifyEqual(t,sum([checks.Value]),3);
expMenu.Value = 2; expMenu.ValueChangedFcn(expMenu,[]);
checks = findobj(f,'Tag','varyParam'); verifyEqual(t,sum([checks.Value]),3);
m.Value = 3; m.ValueChangedFcn(m,[]);
verifyNumElements(t,findobj(f,'Type','uinumericeditfield'),2);
fullButton = findobj(f,'Text','Полный спектр'); fullButton.ButtonPushedFcn(fullButton,[]);
full = findall(groot,'Type','figure','Name','Полный спектр'); verifyNotEmpty(t,full);
verifyEqual(t,numel(findobj(full(1),'Type','line')),2);
ex = ir.Experiment(paths{2},ir.readSpectrum(paths{2},''),defs,ir.readRefs(cfg));
curve = findobj(full(1),'Tag','corrected');
originalCurve = findobj(full(1),'DisplayName','Исходный');
verifyEqual(t,originalCurve.Color,cfg.colors.fullOriginal); verifyEqual(t,curve.Color,cfg.colors.fullResult);
verifyTrue(t,contains(curve.DisplayName,'7.5 %'));
verifyEqual(t,curve.YData(:),ex.corrected()-0.075*(max(ex.Raw)-min(ex.Raw)),'AbsTol',1e-12);
dest = fullfile(folder,'result.txt'); ir.saveSpectrum(ex,dest);
readback = ir.readSpectrum(dest,''); verifyEqual(t,readback,[ex.X,ex.corrected()],'AbsTol',1e-14);
verifyEqual(t,ir.outputName('run.1'),'run.1_AW_AM_I_corr.txt');
pathsOut = ir.batchNames({ex,ex},folder); verifyNotEqual(t,pathsOut{1},pathsOut{2});
ir.saveSpectrum(ex,pathsOut{1}); next = ir.batchNames({ex},folder); verifyEqual(t,next{1},pathsOut{2});
end

function testDemo(t)
f = ir_demo(); t.addTeardown(@() close(f));
m = findobj(f,'Tag','experiment'); verifyNumElements(t,m.Items,2);
m.Value = 2; m.ValueChangedFcn(m,[]);
axesList = findall(f,'Tag','fitBand'); verifyNumElements(t,axesList,2);
limits = vertcat(axesList.XLim); verifyEqual(t,sortrows(limits),[1400 2000;3500 4000]);
end

function testIndependentViewsAndDisplayOffsets(t)
data = t.TestData.data; defs = t.TestData.defs; refs = t.TestData.refs;
% A sample peak much taller than the gas line must not set the fit scale.
data(:,2) = data(:,2) + 10*line(data(:,1),25,0.3);
ex = ir.Experiment('strong_sample.dpt',data,defs,refs);
% A positive offset in the ice reference distinguishes max(abs(model)) from its span.
refs{3}{1}(:,2) = refs{3}{1}(:,2)+0.4;
other = ir.Experiment('other.dpt',t.TestData.data,defs,refs);
other.edit(3,1,0.6); other.edit(3,2,1.25);
other.edit(1,1,0);
f = ir_review({ex,other}); t.addTeardown(@() close(f));
axesList = bandsInOrder(f); verifyBandDisplay(t,axesList,ex.view(1),1);
zoom = [19 22 -0.08 0.18; 49 53 -0.04 0.12];
otherY = axesList(2).YLim;
set(axesList(1),'XLim',zoom(1,1:2),'YLim',zoom(1,3:4));
verifyEqual(t,[axesList(2).XLim axesList(2).YLim],[defs(1).fit(2,:) otherY]);
set(axesList(2),'XLim',zoom(2,1:2),'YLim',zoom(2,3:4));
% A manual amplitude edit redraws every curve while preserving both windows.
buttons = findobj(f,'Text','+'); plus = buttons(arrayfun(@(b) b.Layout.Row==2,buttons));
plus.ButtonPushedFcn(plus,[]);
verifyEqual(t,[vertcat(axesList.XLim) vertcat(axesList.YLim)],zoom);
m = findobj(f,'Tag','method'); m.Value = 2; m.ValueChangedFcn(m,[]);
verifyBandDisplay(t,bandsInOrder(f),ex.view(2),-1);
m.Value = 1; m.ValueChangedFcn(m,[]);
axesList = bandsInOrder(f); verifyEqual(t,[vertcat(axesList.XLim) vertcat(axesList.YLim)],zoom);
selector = findobj(f,'Tag','experiment'); selector.Value = 2; selector.ValueChangedFcn(selector,[]);
axesList = bandsInOrder(f); verifyEqual(t,vertcat(axesList.XLim),defs(1).fit);
verifyBandDisplay(t,axesList,other.view(1),0);
m.Value = 3; m.ValueChangedFcn(m,[]); ice = other.view(3);
verifyGreaterThan(t,min(ice.model),0.2);
verifyBandDisplay(t,bandsInOrder(f),ice,1);
m.Value = 1; m.ValueChangedFcn(m,[]);
selector.Value = 1; selector.ValueChangedFcn(selector,[]);
axesList = bandsInOrder(f); verifyEqual(t,[vertcat(axesList.XLim) vertcat(axesList.YLim)],zoom);
fit = findobj(f,'Tag','refit'); fit.ButtonPushedFcn(fit,[]);
verifyEqual(t,vertcat(axesList.XLim),zoom(:,1:2));
verifyBandDisplay(t,axesList,ex.view(1),1);
fullButton = findobj(f,'Text','Полный спектр'); fullButton.ButtonPushedFcn(fullButton,[]);
full = findall(groot,'Type','figure','Name','Полный спектр');
curve = findobj(full(1),'Tag','corrected');
verifyEqual(t,curve.YData(:),ex.corrected()-0.05*(max(ex.Raw)-min(ex.Raw)),'AbsTol',1e-12);
selector.Value = 2; selector.ValueChangedFcn(selector,[]);
verifyEqual(t,curve.YData(:),other.corrected()-0.05*(max(other.Raw)-min(other.Raw)),'AbsTol',1e-12);
end

function axesList = bandsInOrder(f)
axesList = findall(f,'Tag','fitBand');
[~,order] = sort(arrayfun(@(ax) ax.XLim(1),axesList)); axesList = axesList(order);
end

function verifyBandDisplay(t,axesList,views,coefficientSign)
for j=1:numel(views)
    v = views(j); scale = max(v.model)-min(v.model);
    if scale==0
        scale = max(abs(v.measured));
        if scale==0, scale = 1; end
    end
    measured = findobj(axesList(j),'Tag','measured'); impurity = findobj(axesList(j),'Tag','impurity');
    verifyEqual(t,measured.YData(:),v.measured,'AbsTol',1e-12);
    verifyEqual(t,impurity.YData(:),v.model,'AbsTol',1e-12);
    verifyEqual(t,axesList(j).YLim,[-1.5 1.5]*scale,'AbsTol',1e-12);
    expected = v.residual-coefficientSign*0.2*(max(v.model)-min(v.model));
    curve = findobj(axesList(j),'Tag','residual'); dots = findobj(axesList(j),'Tag','excluded');
    verifyEqual(t,curve.YData(:),expected,'AbsTol',1e-12);
    verifyEqual(t,dots.YData(:),expected(~v.keep),'AbsTol',1e-12);
end
end

function testGasModelProtectsBaselineAtSamplePeak(t)
x = t.TestData.data(:,1); d = t.TestData.defs(1); bands = ir.prepare(x,d,t.TestData.refs{1});
b = bands(1); q = b.x; p = t.TestData.water; truth = 0.1+0.001*q;
gas = b.model(p,q); y = zeros(size(x)); y(b.indices) = truth+gas+8*line(q,25,0.55);
allPoints = true(size(q)); [~,~,r,preBase] = ir.fitView(y,b,p,d,allPoints);
keep = ir.peakMask(q,r,d.peaks); verifyFalse(t,keep(q==25));
[measured,model,res,base] = ir.fitView(y,b,p,d,keep);
verifyEqual(t,measured,y(b.indices)-base); verifyEqual(t,model,gas);
verifyEqual(t,res,measured-model);
verifyLessThan(t,abs(base(q==25)-truth(q==25)),0.1*abs(preBase(q==25)-truth(q==25)));
end

function testExcludeBand(t)
defs = t.TestData.defs; data = t.TestData.data; x = data(:,1);
first = x>=74 & x<=90; data(first,2) = data(first,2)-2*line(x(first),82-0.18,1.33);
e = ir.Experiment('two-bands.txt',data,defs,t.TestData.refs);
f = ir_review({e}); t.addTeardown(@() close(f));
m = findobj(f,'Tag','method'); m.Value = 2; m.ValueChangedFcn(m,[]);
regions = findobj(f,'Tag','includeBand'); [~,order] = sort([regions.UserData]); regions = regions(order);
verifyTrue(t,all([regions.Value])); before = e.corrected();
ax = bandsInOrder(f); residual = findobj(ax(1),'Tag','residual'); drawn = residual.YData;
regions(1).Value = false; regions(1).ValueChangedFcn(regions(1),[]);
verifyEqual(t,e.corrected(),before); verifyEqual(t,residual.YData,drawn);
verifyEqual(t,e.Stages(2).included,[false true]); verifyTrue(t,e.Stages(2).free(3));
params = findobj(f,'Tag','varyParam'); shift1 = params(arrayfun(@(h) h.Layout.Row==3,params));
verifyEqual(t,shift1.Enable,matlab.lang.OnOffSwitchState.on);
e.reset(2); verifyTrue(t,e.Stages(2).free(3));
s = e.Stages(2); expected = ir.optimize(e.inputFor(2),s.bands(2),defs(2),s.current,s.free,s.mask(2));
fit = findobj(f,'Tag','refit'); fit.ButtonPushedFcn(fit,[]);
verifyEqual(t,e.Stages(2).current,expected,'AbsTol',1e-6);
verifyTrue(t,e.Stages(2).free(3));
regions(2).Value = false; regions(2).ValueChangedFcn(regions(2),[]);
verifyEqual(t,fit.Enable,matlab.lang.OnOffSwitchState.off);
regions(1).Value = true; regions(1).ValueChangedFcn(regions(1),[]);
verifyEqual(t,shift1.Enable,matlab.lang.OnOffSwitchState.on); verifyTrue(t,shift1.Value);
m.Value = 3; m.ValueChangedFcn(m,[]); iceRegion = findobj(f,'Tag','includeBand');
iceRegion.Value = false; iceRegion.ValueChangedFcn(iceRegion,[]);
verifyEqual(t,fit.Enable,matlab.lang.OnOffSwitchState.off);
m.Value = 2; m.ValueChangedFcn(m,[]);
verifyEqual(t,e.Stages(2).included,[true false]); verifyNumElements(t,bandsInOrder(f),2);
end

function testSaveDialogsReturnToReview(t)
% Substitute only the OS pickers; exercise the real callbacks and TXT writers.
folder = tempname; mkdir(folder); t.addTeardown(@() rmdir(folder,'s'));
writelines(["function [file,folder] = uiputfile(varargin)", ...
    "s = getappdata(groot,'irSaveDialogTest'); figure(s.other);", ...
    "file = s.file; folder = s.folder;", "end"],fullfile(folder,'uiputfile.m'));
writelines(["function folder = uigetdir(varargin)", ...
    "s = getappdata(groot,'irSaveDialogTest'); figure(s.other); folder = s.folder;", ...
    "end"],fullfile(folder,'uigetdir.m'));
t.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
e = ir.Experiment('example.txt',t.TestData.data,t.TestData.defs,t.TestData.refs);
f = ir_review({e}); f.HandleVisibility = 'on'; t.addTeardown(@() close(f));
other = figure('Name','Test dialog owner'); t.addTeardown(@() close(other));
s = struct('other',other,'folder',folder,'file','one.txt');
setappdata(groot,'irSaveDialogTest',s); t.addTeardown(@() rmappdata(groot,'irSaveDialogTest'));
single = findobj(f,'Text','Сохранить текущий'); bulk = findobj(f,'Text','Сохранить все');
single.ButtonPushedFcn(single,[]); verifyTrue(t,isfile(fullfile(folder,s.file)));
verifyEqual(t,get(groot,'CurrentFigure'),f);
bulk.ButtonPushedFcn(bulk,[]); verifyTrue(t,isfile(fullfile(folder,ir.outputName(e.Path))));
verifyEqual(t,get(groot,'CurrentFigure'),f);
s.file = 0; s.folder = 0; setappdata(groot,'irSaveDialogTest',s);
single.ButtonPushedFcn(single,[]); verifyEqual(t,get(groot,'CurrentFigure'),f);
bulk.ButtonPushedFcn(bulk,[]); verifyEqual(t,get(groot,'CurrentFigure'),f);
end

function testIceCoefficientsOnRaisedBackground(t)
cfg = ir_config(); cfg.iceFit = t.TestData.defs(3).fit;
x = t.TestData.data(:,1); known = [0.6 1.25];
u = (x-mean(cfg.iceFit))/25;
background = 2+0.15*u-0.1*u.^2+0.08*u.^3;
refs = t.TestData.refs{3}; defaults = ir.definitions(cfg);
verifyTrue(t,cfg.iceCubicBaseline); verifyTrue(t,defaults(3).iceCubicBaseline);
legacy = ir.definitions(rmfield(cfg,'iceCubicBaseline')); verifyTrue(t,legacy(3).iceCubicBaseline);
cfg.iceCubicBaseline = false; d = ir.definitions(cfg); d = d(3);
b = ir.prepare(x,d,refs); ice = b.model(known,x);
y = ice+background; keep = true(size(b.x));
% A large positive continuum drives the bounded raw-data fit to the corner.
p = ir.optimize(y,b,d,d.start,[true true],{keep});
verifyEqual(t,p,[2 2],'AbsTol',1e-4);
d = defaults(3);
% A masked sample peak should change neither the recovered background nor the ice.
peak = abs(b.x-170)<0.6; y(b.indices(peak)) = y(b.indices(peak))+6; keep(peak) = false;
p = ir.optimize(y,b,d,p,[true true],{keep});
verifyEqual(t,p,known,'AbsTol',1e-3);
[a,m,r,base] = ir.fitView(y,b,known,d,keep);
verifyEqual(t,base,background(b.indices),'AbsTol',1e-11);
verifyEqual(t,a,y(b.indices)-base); verifyEqual(t,m,ice(b.indices));
verifyEqual(t,r(keep),zeros(nnz(keep),1),'AbsTol',1e-11);
% Full processing uses the default cubic baseline at both fit stages and exports only the ice removal.
input = t.TestData.data;
input(b.indices,2) = input(b.indices,2)+background(b.indices);
allDefs = t.TestData.defs; allDefs(3) = d;
e = ir.Experiment('ice_with_continuum.txt',input,allDefs,t.TestData.refs);
verifyEqual(t,e.Stages(3).current,known,'AbsTol',0.003);
corrected = e.corrected(); verifyEqual(t,corrected(b.indices),background(b.indices),'AbsTol',0.003);
end

function testZeroDisplayOffsets(t)
e = ir.Experiment('zero_offsets.txt',t.TestData.data,t.TestData.defs,t.TestData.refs);
% A partial configuration inherits the default Y window; zero disables offsets.
cfg = struct('residualOffsetPercent',0,'fullSpectrumOffsetPercent',0);
f = ir_review({e},cfg); t.addTeardown(@() close(f));
bands = bandsInOrder(f); views = e.view(1);
for j=1:numel(bands)
    residual = findobj(bands(j),'Tag','residual');
    verifyEqual(t,residual.YData(:),views(j).residual,'AbsTol',1e-12);
    verifyEqual(t,bands(j).YLim,[-1.5 1.5]*(max(views(j).model)-min(views(j).model)),'AbsTol',1e-12);
end
button = findobj(f,'Text','Полный спектр'); button.ButtonPushedFcn(button,[]);
full = findall(groot,'Type','figure','Name','Полный спектр'); curve = findobj(full(1),'Tag','corrected');
verifyEqual(t,curve.YData(:),e.corrected()); verifyFalse(t,contains(curve.DisplayName,'%'));
end

function testCO2AndInteractiveWidth(t)
% Three disjoint application windows, with an independent sample feature in
% the third window. Only the first two may contribute to fitting the gas.
cfg = ir_config(); allDefs = ir.definitions(cfg); d = allDefs(4);
verifyEqual(t,allDefs(3).fit,[2900 3800]);
verifyFalse(t,d.automatic); verifyEqual(t,d.start,[0 1.25 0 0]);
x = (570:0.2:3810)'; xr = (570:0.05:3810)';
centers = [650 2350 3650]; width = 0.25; trueWidth = 1.35; stretch = 1.2e-4; offset = -0.14;
ref = zeros(size(xr)); y = zeros(size(x));
for center = centers
    ref = ref+line(xr,center,width);
    y = y-2*width/hypot(width,trueWidth)*line((x-offset)/(1+stretch),center,hypot(width,trueWidth));
end
data = [x y + 3*line(x,3650,2)];
folder = tempname; mkdir(folder); t.addTeardown(@() rmdir(folder,'s'));
cfg.waterRef = fullfile(folder,'blank.txt'); cfg.methaneRef = cfg.waterRef;
cfg.iceRefs = {cfg.waterRef,cfg.waterRef}; cfg.co2Ref = fullfile(folder,'CO2_25T.txt');
writematrix([x([1 end]),[0;0]],cfg.waterRef);
refs = ir.readRefs(cfg);
ex = ir.Experiment('co2.txt',data,d,refs(4));
verifyEqual(t,ex.corrected(),data(:,2)); verifyEmpty(t,ex.Stages(1).bands);
verifyError(t,@() ex.prepareStage(1),'ir:file');
writematrix(flipud([xr ref]),cfg.co2Ref);
fig = ir_review({ex},cfg); t.addTeardown(@() close(fig));
verifyNumElements(t,bandsInOrder(fig),2); verifyEqual(t,ex.corrected(),data(:,2));
checks = findobj(fig,'Tag','varyParam'); widthCheck = checks(arrayfun(@(c) c.Layout.Row==2,checks));
verifyFalse(t,widthCheck.Value);
widthCheck.Value = true; widthCheck.ValueChangedFcn(widthCheck,[]);
button = findobj(fig,'Tag','refit'); button.ButtonPushedFcn(button,[]);
verifyEqual(t,ex.Stages(1).current(1:2),[-2 trueWidth],'AbsTol',0.005);
verifyEqual(t,ex.Stages(1).current(3),stretch,'AbsTol',2e-6);
verifyEqual(t,ex.Stages(1).current(4),offset,'AbsTol',0.002);
final = ex.corrected(); inside = false(size(x));
for j=1:size(d.apply,1)
    window = x>=d.apply(j,1) & x<=d.apply(j,2);
    inside = inside | window;
    verifyEqual(t,final(window),3*line(x(window),3650,2),'AbsTol',0.001);
end
verifyEqual(t,final(~inside),data(~inside,2));
verifyEqual(t,ex.Stages(1).anchor,d.start);
saved = fullfile(folder,'corrected.txt'); ir.saveSpectrum(ex,saved);
readback = ir.readSpectrum(saved,''); verifyEqual(t,readback,[x final],'AbsTol',1e-12);
fresh = ir.Experiment('fresh_co2.txt',data,d,refs(4));
fresh.setAxisMode(1,'shifts');
verifyNumElements(t,fresh.view(1),2); verifyEqual(t,fresh.corrected(),data(:,2));
ex.setAxisMode(1,'shifts');
ex.edit(1,3,-0.4); ex.edit(1,4,0.2);
delta = ex.corrected()-data(:,2);
[~,peak] = max(delta.*(x>3500));
verifyEqual(t,x(peak),3650.2,'AbsTol',1e-6);
ex.edit(1,1,0); verifyEqual(t,ex.corrected(),data(:,2));
end

function testConfiguredParametersAndFixedAutomaticWidth(t)
cfg = ir_config(); cfg.water.fwhm = [1.12 1.1 1.4 0.002 0.025];
cfg.water.stretch = [0 -5e-4 4e-4 1e-6 2e-5];
cfg.ice.detector = [0.4 0.1 1.9 0.01 0.1];
cfg.waterFit = t.TestData.defs(1).fit; cfg.waterApply = t.TestData.defs(1).apply;
cfg.baseline.p = 0.4; cfg.baseline.lambda = 4e4; defs = ir.definitions(cfg); d = defs(1);
verifyEqual(t,d.fine(3),1e-6); verifyEqual(t,d.coarse(2),0.025);
verifyEqual(t,defs(3).start(2),0.4); verifyEqual(t,defs(3).upper(2),1.9);
e = ir.Experiment('fixed.txt',t.TestData.data,d,t.TestData.refs(1));
verifyEqual(t,e.Stages(1).current(2),1.12); verifyFalse(t,e.Stages(1).free(2));
b = e.Stages(1).bands(1); p = e.Stages(1).current; keep = true(size(b.x));
[~,~,~,base] = ir.fitView(e.Raw,b,p,d,keep);
r = e.Raw(b.indices)-b.model(p,b.x);
expected = LASLS_CL(r,[1 numel(r)],0.4,4e4,0,0,50,1e-6);
verifyEqual(t,base,expected);
end

function testAxisConversionAndLimits(t)
cfg = ir_config();
cfg.waterFit(3,:) = [420 700]; cfg.waterApply(3,:) = [420 700];
defs = ir.definitions(cfg);
source = [1 1.25 1e-4 -0.1];
pivots = {[1590 3770 450],[1306 3017],[],[668 2340]};
for k=[1 2 4]
    target = ir.configureAxis(defs(k),'shifts');
    [shifts,err] = ir.convertAxis(source,target);
    verifyEqual(t,shifts,1e-4*pivots{k}-0.1,'AbsTol',1e-12);
    verifyLessThan(t,err,1e-12);
    back = ir.convertAxis([1 1.25 shifts],defs(k));
    verifyEqual(t,back,source(3:4),'AbsTol',1e-12);
end
% Non-collinear displacements in the three water windows.
shifts = [0.18 0.30 0.01];
[back,err] = ir.convertAxis([1 1.25 shifts],defs(1));
expected = polyfit(pivots{1},shifts,1);
verifyEqual(t,back,expected,'AbsTol',1e-12);
verifyEqual(t,err,max(abs(polyval(expected,pivots{1})-shifts)),'AbsTol',1e-12);
[back,err] = ir.convertAxis([1 1.25 -1 1],defs(2));
verifyEqual(t,back,[2e-4 -0.4323],'AbsTol',1e-12); verifyGreaterThan(t,err,0.8);
[shifts,err] = ir.convertAxis([1 1.25 2e-4 0.5],ir.configureAxis(defs(1),'shifts'));
verifyEqual(t,shifts,[0.818 1 0.59],'AbsTol',1e-12); verifyEqual(t,err,0.254,'AbsTol',1e-12);
end

function testShiftsAndModeControls(t)
cfg = ir_config(); cfg.axisMode = 'shifts';
cfg.waterFit = t.TestData.defs(1).fit; cfg.waterApply = t.TestData.defs(1).apply;
cfg.water.pivots = [20 52]; cfg.water.shifts(1,1) = 0.1;
defs = ir.definitions(cfg); d = defs(1);
verifyEqual(t,d.start,[1 1.25 0.1 0]); verifyEqual(t,d.free,[true false true true]);
x = t.TestData.data(:,1); width = hypot(0.18,1.25);
y = 3*0.18/width*(line(x,20.23,width)+0.75*line(x,51.68,width));
e = ir.Experiment('shifts.txt',flipud([x y]),d,t.TestData.refs(1));
verifyEqual(t,e.Stages(1).current,[3 1.25 0.23 -0.32],'AbsTol',0.001);
verifyLessThan(t,max(abs(e.corrected())),0.001);
anchor = e.Stages(1).anchor;
f = ir_review({e},cfg); t.addTeardown(@() close(f));
menu = findobj(f,'Tag','axisMode'); verifyEqual(t,menu.Value,'shifts');
ax = bandsInOrder(f); ax(1).XLim = [18 22]; ax(1).YLim = [-0.1 0.2];
windows = findobj(f,'Tag','includeBand','UserData',1);
windows.Value = false; windows.ValueChangedFcn(windows,[]);
checks = findobj(f,'Tag','varyParam'); shift = checks(arrayfun(@(h) h.Layout.Row==3,checks));
verifyFalse(t,shift.Value); verifyEqual(t,shift.Enable,matlab.lang.OnOffSwitchState.off);
e.vary(1,3,true); verifyFalse(t,e.Stages(1).free(3));
menu.Value = 'linear'; menu.ValueChangedFcn(menu,[]);
verifyEqual(t,e.Stages(1).current(3:end),[0 0]);
verifyTrue(t,all(e.Stages(1).free(3:4)));
e.edit(1,3,1e-4); e.edit(1,4,0.1);
forward = findobj(f,'Tag','toShifts'); forward.ButtonPushedFcn(forward,[]);
verifyEqual(t,e.Stages(1).current(3:end),[0.102 0.1052],'AbsTol',1e-12);
verifyEqual(t,e.Stages(1).anchor,anchor);
verifyFalse(t,e.Stages(1).free(3)); verifyEqual(t,menu.Value,'shifts');
ax = bandsInOrder(f); verifyEqual(t,[ax(1).XLim ax(1).YLim],[18 22 -0.1 0.2]);
e.edit(1,3,0.202); e.edit(1,4,0.2052);
reverse = findobj(f,'Tag','toLinear'); reverse.ButtonPushedFcn(reverse,[]);
verifyEqual(t,e.Stages(1).current(3:4),[1e-4 0.2],'AbsTol',1e-12);
menu.Value = 'shifts'; menu.ValueChangedFcn(menu,[]);
verifyEqual(t,e.Stages(1).current(3:4),[0.202 0.2052]);
e.reset(1); verifyEqual(t,e.Stages(1).current,anchor); verifyFalse(t,e.Stages(1).free(3));
end

function testIndependentMaskControls(t)
data = t.TestData.data;
data(:,2) = data(:,2)+10*line(data(:,1),25,0.3);
d = t.TestData.defs(1);
e = ir.Experiment('peak.txt',data,d,t.TestData.refs(1));
before = e.view(1); verifyTrue(t,any(~before(1).keep));
f = ir_review({e}); t.addTeardown(@() close(f));
toggle = findobj(f,'Tag','enableMask','UserData',1);
verifyTrue(t,toggle.Value); toggle.Value = false; toggle.ValueChangedFcn(toggle,[]);
verifyEqual(t,e.Stages(1).maskEnabled,[false true]);
verifyEqual(t,e.Stages(1).included,[true true]);
after = e.view(1); verifyTrue(t,all(after(1).keep)); verifyEqual(t,after(2),before(2));
ax = bandsInOrder(f); dots = findobj(ax(1),'Tag','excluded'); verifyEmpty(t,dots.XData);
s = e.Stages(1); keep = s.mask; keep{1}(:) = true;
expected = ir.optimize(e.Raw,s.bands,d,s.current,s.free,keep);
e.refit(1); verifyEqual(t,e.Stages(1).current,expected,'AbsTol',1e-9);
toggle.Value = true; toggle.ValueChangedFcn(toggle,[]);
restored = e.view(1); verifyEqual(t,restored(1).keep,before(1).keep);
verifyEqual(t,dots.XData(:),before(1).x(~before(1).keep));
end

function testEsfitSettings(t)
cfg = ir_config();
for name = {'simplex','levmar','lsqnonlin','montecarlo','genetic','grid','swarm'}
    cfg.esfitMethod.gas = name{1};
    defs = ir.definitions(cfg);
    verifyEqual(t,{defs.esfitMethod},{name{1},name{1},'levmar',name{1}});
end
cfg.esfitMethod = 'levmar'; cfg.waterFit = t.TestData.defs(1).fit;
cfg.waterApply = t.TestData.defs(1).apply;
defs = ir.definitions(cfg);
e = ir.Experiment('levmar.txt',t.TestData.data,defs(1),t.TestData.refs(1));
verifyEqual(t,e.Stages(1).current(1),3,'AbsTol',0.005);
cfg.esfitMethod = 'lsqnonlin'; defs = ir.definitions(cfg);
runFit = @() ir.Experiment('lsq.txt',t.TestData.data,defs(1),t.TestData.refs(1));
if isempty(which('lsqnonlin'))
    verifyError(t,runFit,'ir:dependency');
else
    e = runFit();
    verifyEqual(t,e.Stages(1).current(1),3,'AbsTol',0.005);
end
cfg.esfitMethod = 'unknown'; verifyError(t,@() ir.definitions(cfg),'ir:method');
cfg = ir_config(); cfg.axisMode = 'unknown'; verifyError(t,@() ir.definitions(cfg),'ir:axisMode');
end
