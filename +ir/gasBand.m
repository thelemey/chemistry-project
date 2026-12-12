function signal = gasBand(reference, limits, d, bandIndex)
% Work on the actual reference grid, including a convolution and scale margin.
% Each disjoint band has its own interpolation domain and one-width cache.
x = reference(:,1); y = reference(:,2);
sigmaFactor = sqrt(8*log(2));
maxWidth = d.upper(2);
if strcmp(d.mode,'linear')
    scaleLimits = 1+[d.lower(3) d.upper(3)];
    domain = (limits(:)-[d.lower(4) d.upper(4)])./reshape(scaleLimits,1,1,2);
    inverse = @(p,q) (q-p(4))./(1+p(3));
else
    index = 2+bandIndex;
    domain = limits(:)-[d.lower(index) d.upper(index)];
    inverse = @(p,q) q-p(index);
end
pad = 4*maxWidth/sigmaFactor;
lo = min(domain(:))-pad; hi = max(domain(:))+pad;
left = find(x <= lo,1,'last');
right = find(x >= hi,1,'first');
if isempty(left), left = 1; end
if isempty(right), right = numel(x); end
x = x(left:right); y = y(left:right);
if numel(x)<2 || x(end)<lo || x(1)>hi
    error('ir:refCoverage','Референс не покрывает окно %g–%g см⁻¹.',limits(1),limits(2));
end
% A reference file may contain isolated recorded bands with a gap. Never
% interpolate a spectrum across a missing band of the reference.
dx = median(diff(x));
breaks = find(diff(x)>5*dx);
if ~isempty(breaks)
    starts = [1; breaks+1]; stops = [breaks;numel(x)];
    pieces = cell(0,1);
    for k=1:numel(starts)
        idx = starts(k):stops(k);
        if numel(idx)>=2 && x(idx(end))>=lo && x(idx(1))<=hi
            pieces{end+1} = uniformBand(x(idx),y(idx),maxWidth); %#ok<AGROW>
        end
    end
    evaluateBand = @(p,q) sumPieces(p,q,pieces);
else
    evaluateBand = uniformBand(x,y,maxWidth);
end
signal = @(p,q) evaluateBand(p,inverse(p,q));
end

function signal = uniformBand(x,y,maxWidth)
% Resample irregular spacing once. Evaluate the normalized discrete Gaussian
% by linear convolution (zero padding prevents circular wrap-around).
count = max(2,round((x(end)-x(1))/median(diff(x)))+1);
grid = linspace(x(1),x(end),count)';
y = interp1(x,y,grid,'linear');
dx = (grid(end)-grid(1))/(count-1);
factor = sqrt(8*log(2));
nfft = 2^nextpow2(count+2*ceil(4*maxWidth/(factor*dx)));
referenceFFT = fft(y,nfft);
lastWidth = NaN; interpolant = [];
signal = @evaluate;
    function out = evaluate(p,q)
        if p(2) ~= lastWidth
            sigma = p(2)/(factor*dx);
            h = ceil(4*sigma);
            kernel = exp(-0.5*((-h:h)'/sigma).^2);
            filtered = real(ifft(referenceFFT .* fft(kernel/sum(kernel),nfft)));
            interpolant = griddedInterpolant(grid,filtered(h+(1:count)),'linear','none');
            lastWidth = p(2);
        end
        out = interpolant(q);
        out(isnan(out)) = 0;
        out = p(1)*out;
    end
end

function out = sumPieces(p,q,pieces)
out = zeros(size(q));
for k=1:numel(pieces), out = out + pieces{k}(p,q); end
end
