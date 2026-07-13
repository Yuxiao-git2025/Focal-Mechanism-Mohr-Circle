% =========================================================================
% Fit Mohr-Coulomb strength envelope from multiple Mohr circles
% Input:
%   sigma1, sigma3
%       Principal stress pairs at failure
%       sigma1 and sigma3 can be column vectors with the same length
%
%   stressPair
%       N x 2 matrix:
%           [sigma1, sigma3]
%
% Optional name-value pairs:
%   'Method'
%       'fminsearch' or 'lsqcurvefit'
%       Default: 'fminsearch'
%
%   'InitialPhi'
%       Initial friction angle in degree
%       Default: 30
%
%   'InitialC'
%       Initial cohesion
%       Default: 0
%
% Formula:
%   C_i = (sigma_1i + sigma_3i)/2
%   R_i = |sigma_1i - sigma_3i|/2
%
%   Mohr-Coulomb envelope:
%       tau = c + sigma * tan(phi)
%
%   Tangency condition:
%       (tan(phi)*C_i + c)/sqrt(1 + tan(phi)^2) = R_i
%
% Notes:
%   The function assumes compression-positive stress convention, which is
%   common in rock mechanics and soil mechanics
% =========================================================================
function FitResult=MEC_MohrCircleFit(sigma1, sigma3, varargin)
p=inputParser;
addParameter(p, 'Method', 'fminsearch', @(x)ischar(x)||isstring(x));
addParameter(p, 'InitialPhi', 30, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'InitialC', 0, @(x)isnumeric(x)&&isscalar(x));
parse(p, varargin{:});
method=lower(char(p.Results.Method));
initialPhi=p.Results.InitialPhi;
initialC=p.Results.InitialC;

% -------------------------------------------------------------------------
% >> Parse input
% -------------------------------------------------------------------------
if nargin < 2 || isempty(sigma3)
    if isnumeric(sigma1) && size(sigma1,2) == 2 % is matrix with 2 line
        stressPair=sigma1;
        sigma1=stressPair(:,1);
        sigma3=stressPair(:,2);
    else
        error('MEC_MohrCircleFit:badInput', ...
            'Input must be sigma1, sigma3 vectors or an N x 2 matrix.');
    end
end
sigma1=sigma1(:);
sigma3=sigma3(:);
[sigma1,IDs]=sort(sigma1); % better for plot
sigma3=sigma3(IDs);

if numel(sigma1) ~= numel(sigma3)
    error('MEC_MohrCircleFit:sizeMismatch', ...
        'sigma1 and sigma3 must have the same number of elements.');
end

if numel(sigma1) < 2
    error('MEC_MohrCircleFit:notEnoughData', ...
        'At least two Mohr circles are required for fitting.');
end

% -------------------------------------------------------------------------
% >> Calculate Mohr circle centers and radii
% -------------------------------------------------------------------------
center = (sigma1 + sigma3) / 2;
radius = abs(sigma1 - sigma3) / 2;

% -------------------------------------------------------------------------
% >> Fit Mohr-Coulomb envelope tau = c + sigma*tan(phi)
% -------------------------------------------------------------------------
% Unknown vector:
%   x(1) = phi in radians
%   x(2) = c
%
% For an upper tangent line, the perpendicular distance from the center
% (center_i, 0) to the line tau = sigma*tan(phi) + c should be radius_i
Reshandle = @(x) MEC_MCResidual(x, center, radius);
param0 = [deg2rad(initialPhi), initialC];
switch method
    case 'fminsearch'
        objFun = @(x) sum(Reshandle(x).^2);
        options = optimset('Display', 'off', ...
                           'TolX', 1e-6, ...
                           'TolFun', 1e-6, ...
                           'MaxIter', 200, ...
                           'MaxFunEvals', 10000);
        paramNew = fminsearch(objFun, param0, options);
    case 'lsqcurvefit'
        if exist('lsqcurvefit', 'file') ~= 2
            error('MEC_MohrCircleFit:noOptimizationToolbox', ...
                'lsqcurvefit requires Optimization Toolbox. Use Method=''fminsearch'' instead.');
        end
        modelFun = @(x, C) MEC_MCDistanceResidualModel(x, C);
        Input = [center, radius];
        yTarget = zeros(size(center));
        options = optimoptions('lsqcurvefit', 'Display', 'off');
        paramNew = lsqcurvefit(modelFun, param0, Input, yTarget, [], [], options);
    otherwise
        error('MEC_MohrCircleFit:badMethod', ...
            'Method must be ''fminsearch'' or ''lsqcurvefit''.');
end
phiRad=paramNew(1);
cohesion=paramNew(2);
residual=Reshandle(paramNew);
slope=tan(phiRad);
sse=sum(residual.^2);
rmse=sqrt(mean(residual.^2));
% R-square-like indicator for radius fitting
sst=sum((radius - mean(radius)).^2);
if sst>eps
    R2=1-sse/sst;
else
    R2=NaN;
end

% -------------------------------------------------------------------------
% >> Pack output
% -------------------------------------------------------------------------
FitResult = struct();
FitResult.InputStressPair = [sigma1, sigma3];
FitResult.Sigma1 = sigma1;
FitResult.Sigma3 = sigma3;

FitResult.Center = center;
FitResult.Radius = radius;

FitResult.Cohesion = cohesion;
FitResult.AngleRad = phiRad;
FitResult.AngleDeg = rad2deg(phiRad);
FitResult.Slope = slope;
FitResult.Equation = sprintf('tau = %.3g + sigma * tan(%.3g deg)', ...
    cohesion, rad2deg(phiRad));

FitResult.Residual = residual;
FitResult.SSE = sse;    % The sum of squares due to error
FitResult.RMSE = rmse;  % Root mean squared error
FitResult.R2 = R2;      % Coefficient of determination
FitResult.Circle = struct();
for i = 1:numel(center)
    FitResult.Circle(i).Name = sprintf('Circle %d', i);
    FitResult.Circle(i).Center = center(i);
    FitResult.Circle(i).Radius = radius(i);
    FitResult.Circle(i).SigmaLeft = min(sigma1(i), sigma3(i));
    FitResult.Circle(i).SigmaRight = max(sigma1(i), sigma3(i));
end
end





function residual = MEC_MCResidual(x, center, radius)
% =========================================================================
% Residual of tangency condition for Mohr-Coulomb envelope
%
% Line:
%   tau = sigma*tan(phi) + c
%
% Distance from circle center (C_i, 0) to line:
%   d_i = (tan(phi)*C_i + c)/sqrt(1 + tan(phi)^2)
%
% Tangency condition:
%   d_i = R_i
% =========================================================================
phi = x(1);
c = x(2);
m = tan(phi);
distance = (m .* center + c) ./ sqrt(1 + m.^2);
residual = distance - radius;
end

function y = MEC_MCDistanceResidualModel(x, Input)
% =========================================================================
% Model function for lsqcurvefit
%
% dataMat(:,1) = center
% dataMat(:,2) = radius
%
% Output y should be zero when the line is tangent to all circles.
% =========================================================================
center = Input(:,1);
radius = Input(:,2);
y = MEC_MCResidual(x, center, radius);
end
