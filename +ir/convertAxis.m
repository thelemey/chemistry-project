function [axisValues,maxError] = convertAxis(current,target)
% Fit the new calibration to the displacement at each reference pivot.
pivots = target.params.pivots(:);
lower = target.lower(3:end)';
upper = target.upper(3:end)';
if strcmp(target.mode,'shifts')
    shifts = current(3)*pivots+current(4);
    result = min(upper,max(lower,shifts));
    errorAtPivots = result-shifts;
else
    if numel(pivots)<2
        error('ir:pivots','Для вычисления растяжения и свободного члена нужны хотя бы два окна.');
    end
    shifts = current(3:end)';
    design = [pivots ones(size(pivots))];
    result = design \ shifts;
    if any(result<lower | result>upper)
        % A constrained minimum lies on an edge. On each edge solve the
        % remaining scalar least-squares problem and include its endpoints.
        slopes = [lower(1) upper(1)];
        offsets = [lower(2) upper(2)];
        intercepts = mean(shifts-pivots*slopes,1);
        gradients = (pivots'*(shifts-offsets))/(pivots'*pivots);
        candidates = [slopes gradients; intercepts offsets];
        candidates = min(upper,max(lower,candidates));
        [~,best] = min(sum((design*candidates-shifts).^2,1));
        result = candidates(:,best);
    end
    errorAtPivots = design*result-shifts;
end
maxError = max(abs(errorAtPivots));
axisValues = result';
end
