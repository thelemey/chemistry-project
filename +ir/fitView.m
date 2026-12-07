function [measured, model, residual, baseline] = fitView(y, band, p, isGas, keep)
raw = y(band.indices);
model = band.model(p,band.x);
r = raw-model;
if isGas
    baseline = LASLS_CL(r,[1 numel(r)],0.5,1e5,100,0,50,1e-6);
else
    % Profile out the cubic ice baseline on the points used for fitting.
    if nnz(keep)<4, error('ir:mask','Для кубической линии льда нужны четыре точки.'); end
    u = 2*(band.x-band.x(1))/(band.x(end)-band.x(1))-1;
    polynomial = polyfit(u(keep),r(keep),3);
    baseline = polyval(polynomial,u);
end
measured = raw-baseline;
residual = measured-model;
end
