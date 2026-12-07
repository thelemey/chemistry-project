function keep = peakMask(residual,halfWidth)
% Mask only positive, prominent sample peaks, independently in each band.
n = numel(residual);
b = LASLS_CL(residual,[1 n],0.05,1e3,100,0,50,1e-6);
frame = min(2*ceil(halfWidth/2)+1, 2*floor((n-1)/2)+1);
y = sgolayfilt(residual-b,min(3,frame-1),frame);
background = y(y <= median(y)+3*std(y));
prom = max(3*std(background),64*eps(max(1,max(abs(residual)))));
[~,peaks] = findpeaks(y,'MinPeakProminence',prom);
keep = true(n,1);
for k=1:numel(peaks)
    keep(max(1,peaks(k)-halfWidth):min(n,peaks(k)+halfWidth)) = false;
end
end
