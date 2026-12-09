function keep = peakMask(x,residual,settings)
% Measure prominence and half-prominence width on the physical wavenumber axis.
% MAD of first differences estimates the per-point noise for independent noise.
delta = diff(residual);
noise = median(abs(delta-median(delta)))/(0.67448975*sqrt(2));
noise = max(noise,64*eps(max(1,max(abs(residual)))));
heightUnit = settings.heightUnit;
if isempty(heightUnit), heightUnit = noise; end
[~,centers,widths,heights] = findpeaks(residual,x,'WidthReference','halfprom', ...
    'MinPeakProminence',settings.minSNR*noise);
selected = widths>0 & heights/heightUnit >= settings.ratio*widths/settings.widthUnit;
keep = true(size(x));
for j=find(selected(:))'
    sigma = widths(j)/sqrt(8*log(2));
    keep(abs(x-centers(j))<=3*sigma) = false;
end
end
