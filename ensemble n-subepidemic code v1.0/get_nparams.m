function numparams=get_nparams(method1,dist1,npatches,flag1,fixI0,onset_fixed)

% last revised: 01 June 2022

%flag 0=GGM 1=GLM 2=GRM 3=Logistic 4=RIC 5=Gompertz

numparams=0;

for j=1:npatches

    switch flag1 % model indicator

        case 0
            numparams=numparams+2;

        case 1
            numparams=numparams+3;

        case 2
            numparams=numparams+4;

        case 3
            numparams=numparams+2;

        case 4
            numparams=numparams+3;

        case 5
            numparams=numparams+2;

    end
    
end


if npatches>1 & onset_fixed==0

    numparams=numparams+1; %Cthr

end

if fixI0==0 %fix initial datum or estimated

    numparams=numparams+1;

end


% Least squares (method1 = 0) counts one parameter for the residual variance
% whatever dist1 is: the AICc of a least-squares fit is a Gaussian likelihood
% with an estimated variance, and dist1 only selects the noise of the
% bootstrap. (Until December 2026 the variance was counted only for
% dist1 = 0, so the same fit had a different AICc with dist1 = 1 or 2. As in
% GrowthPredict and QuantDiffForecast.) dist1 stays in the argument list for
% compatibility; it is not used.
if method1==0 % least squares: residual variance

    numparams=numparams+1;

elseif method1==3 | method1==4 %Neg. Binomial requires one more parameter (alpha)

    numparams=numparams+1;

elseif method1==5

    numparams=numparams+2;  %Neg. Binomial requires 2 more parameters (alpha,d)

elseif method1==6 % Laplace distribution for SAD method -- one parameter for the scale parameter

    numparams=numparams+1;

end

