function [measured, model, residual, baseline] = fitView(y,band,p,d,keep)
% Return display curves on a common baseline, and the fitted background.
measured = y(band.indices);
model = band.model(p,band.x);
if d.gas
    % Split the band into disjoint runs so only peak regions get the local
    % asymmetry and curvature penalty. With all points kept this is the prefit.
    starts = [1; find(diff(keep)~=0)+1];
    intervals = [starts,[starts(2:end)-1;numel(keep)]];
    peak = ~keep(starts);
    pVals = repmat(d.baseline.p,size(starts)); pVals(peak) = d.baseline.peakP;
    lambda = repmat(d.baseline.lambda,size(starts)); lambda(peak) = d.baseline.peakLambda;
    baseline = LASLS_CL(measured-model,intervals,pVals,lambda,0,0,50,1e-6);
elseif d.iceCubicBaseline
    u = 2*(band.x-band.x(1))/(band.x(end)-band.x(1))-1;
    background = measured-model;
    polynomial = polyfit(u(keep),background(keep),3);
    baseline = polyval(polynomial,u);
else
    baseline = zeros(size(measured));
end
measured = measured-baseline;
residual = measured-model;
end
