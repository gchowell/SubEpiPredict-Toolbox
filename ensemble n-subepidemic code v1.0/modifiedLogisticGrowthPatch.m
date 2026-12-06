function dx=modifiedLogisticGrowthPatch(t,x,rs1,ps1,as1,Ks1,npatches,onset_thr,flag1,activeMask)
%MODIFIEDLOGISTICGROWTHPATCH Pure derivative for one fixed-activation segment.
%   ACTIVEMASK is an explicit, immutable input during each ode15s solve.
%   This function neither reads nor changes any global activation state.
%   Threshold decisions and event restarts belong to simulateSubepidemic.
%   T and ONSET_THR remain in the interface, but do not determine activation.
%   Five of the six growth expressions are those of the supplied toolbox.
%
%   Generalized Richards (flag1 = 2) is r*x^p*(1-(x/K)^a) since fit revision
%   m4 (December 2026), as in GrowthPredict: the exponent a is on x/K. With
%   p = 1 it is the Richards model (flag1 = 4), and with a = 1 the generalized
%   logistic model (flag1 = 1). Until then it was r*x^p*(1-x/K)^a, with the
%   exponent on the whole bracket: a different curve, which is not the Richards
%   model at p = 1 and is complex for x > K with a fractional a.
%
%   Direct legacy nine-argument calls are intentionally rejected. Use
%   simulateSubepidemic for a complete asynchronous trajectory, or supply an
%   explicit tenth argument for a segment with a fixed activation mask.

if nargin<10
    error('SubEpiPredict:MissingActivationMask', ...
        'Supply an explicit activeMask, or call simulateSubepidemic.');
end
if ~((isnumeric(activeMask) || islogical(activeMask)) && ...
        isreal(activeMask) && isvector(activeMask) && ...
        numel(activeMask)==npatches && all(activeMask(:)==0 | activeMask(:)==1))
    error('SubEpiPredict:InvalidActivationMask', ...
        'activeMask must contain one zero or one for each patch.');
end

dx=zeros(npatches,1);
for j=1:npatches
    if ~activeMask(j)
        % Do not evaluate a dormant growth expression: 0*NaN is still NaN.
        continue
    end
    switch flag1
        case 0 % GGM
            dx(j)=rs1(j)*x(j).^ps1(j);
        case 1 % GLM
            dx(j)=(rs1(j)*x(j).^ps1(j))*(1-x(j)/Ks1(j));
        case 2 % Generalized Richards
            dx(j)=(rs1(j)*x(j).^ps1(j))*(1-(x(j)/Ks1(j)).^as1(j));
        case 3 % Logistic
            dx(j)=(rs1(j)*x(j))*(1-x(j)/Ks1(j));
        case 4 % Richards
            dx(j)=(rs1(j)*x(j))*(1-(x(j)/Ks1(j)).^as1(j));
        case 5 % Gompertz
            dx(j)=rs1(j)*x(j)*log(Ks1(j)/x(j));
        otherwise
            error('SubEpiPredict:InvalidModelFlag','flag1 must be an integer from 0 to 5.');
    end
end
end
