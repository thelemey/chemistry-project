function keep = peakMask(x,residual,settings,widthEffect)
% Measure prominence and half-prominence width on the physical wavenumber axis.
% MAD of first differences estimates the per-point noise for independent noise.
if nargin<4, widthEffect = zeros(size(x)); end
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
    region = abs(x-centers(j))<=settings.sigmaWindow*sigma;
    % Prominence is a difference of two levels: each can move within the
    % FWHM sensitivity envelope. Keep identifiable gas lines in the fit.
    if heights(j)>2*max(widthEffect(region)), keep(region) = false; end
end
end
