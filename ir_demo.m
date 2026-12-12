function fig = ir_demo()
% Review two synthetic spectra in the standard water, methane and ice bands.
% The narrow lines of each reference and the broadened experimental lines
% are generated independently using the analytic convolution of Gaussians.
cfg = ir_config(); defs = ir.definitions(cfg);
x = (4250:-0.4:420)'; xr = (420:0.08:4250)';
wCenters = {[1492 1531 1596 1720 1835 1904],[3557 3635 3723 3820 3936]};
mCenters = {[1242 1287 1326 1365],[2842 2914 3015 3095]};
cCenters = {[620 652 675],[2281 2324 2371],[3602 3701]};
referenceWidth = 0.20;
cRef = gasLines(xr,cCenters,referenceWidth,1,0,0);
wRef = gasLines(xr,wCenters,referenceWidth,1,0,0);
mRef = gasLines(xr,mCenters,referenceWidth,1,0,0);
ice1 = gauss(xr,3240,180) + 0.15*gauss(xr,3080,95);
ice2 = gauss(xr,3400,210) + 0.24*gauss(xr,3540,115);
refs = {{[xr wRef]}, {[xr mRef]}, {[xr ice1], [xr ice2]}, {[xr cRef]}};
base = 0.12 + 0.000018*(x-2000) + 0.006*cos(x/800);
sample = 0.10*gauss(x,1660,2.2)+0.06*gauss(x,3760,2.5)+0.07*gauss(x,2950,2);
ex = cell(1,2);
for i=1:2
    width = hypot(referenceWidth,1.25);
    dilution = [1 0.14];
    water = gasLines(x,wCenters,width,0.65*dilution(i)*referenceWidth/width,1.3e-4,-0.12);
    methane = gasLines(x,mCenters,width,-0.36*dilution(i)*referenceWidth/width,-1.2e-4,0.08);
    co2 = gasLines(x,cCenters,width,0.3*referenceWidth/width,9e-5,-0.06);
    ice = interp1(xr,0.32*ice1+0.21*ice2,x,'linear',0);
    y = base+sample+water+methane+co2+ice+0.0003*sin(x*3.1+i);
    ex{i} = ir.Experiment(sprintf('demo_%d.txt',i),[x y],defs,refs);
end
fig = ir_review(ex,cfg);
end

function y = gasLines(x,centers,width,amplitude,stretch,offset)
y = zeros(size(x));
for j=1:numel(centers)
    for i=1:numel(centers{j})
        center = centers{j}(i)*(1+stretch)+offset;
        y = y + amplitude*(0.6+0.1*i)*gauss(x,center,width*(1+stretch));
    end
end
end

function y = gauss(x,center,width)
y = exp(-4*log(2)*((x-center)/width).^2);
end
