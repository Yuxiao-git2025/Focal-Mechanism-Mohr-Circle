% =========================================================================
% Plot multiple Mohr circles and fitted Mohr-Coulomb envelope
% Input:
%   FitResult
%       Output structure from MEC_MohrCircleFit
%
% Optional name-value pairs:
%   'unit'
%       Stress unit label. Default: 'MPa'
%
%   'Reverse'
%       Reverse y-axis or not. Default: false
%
%   'Half'
%       Plot upper half circles only. Default: true
%
%   'ShowLowerEnvelope'
%       Show lower Mohr-Coulomb envelope or not. Default: false
% =========================================================================
function fig=MEC_PlotMohrCircleFit(FitResult, varargin)
p = inputParser;
addParameter(p, 'unit', 'MPa', @(x)ischar(x)||isstring(x));
addParameter(p, 'Reverse', false, @(x)islogical(x)||ismember(x,[0,1]));
addParameter(p, 'Half', true, @(x)islogical(x)||ismember(x,[0,1]));
addParameter(p, 'ShowLowerEnvelope', false, @(x)islogical(x)||ismember(x,[0,1]));
parse(p, varargin{:});
unit = char(p.Results.unit);
Reverse = logical(p.Results.Reverse);
Half = logical(p.Results.Half);

if ~isstruct(FitResult) || ~isfield(FitResult, 'Center') || ...
        ~isfield(FitResult, 'Radius') || ~isfield(FitResult, 'Cohesion')
    error('MEC_PlotMohrCircleFit:badInput', ...
        'Input must be the result structure from MEC_MohrCircleFit.');
end
center = FitResult.Center(:);
radius = FitResult.Radius(:);
sigma1 = FitResult.Sigma1(:);
sigma3 = FitResult.Sigma3(:);

c = FitResult.Cohesion;
k = FitResult.Slope;

% -------------------------------------------------------------------------
% Prepare figure
% -------------------------------------------------------------------------
fig=figure('Color', 'w');
hold on;
yline(0, 'LineWidth', 1.5, 'Color', [.5 .5 .5], 'LineStyle', '-.', ...
    'HandleVisibility', 'off');
nCircle = numel(center);
% cols = lines(max(nCircle, 3));
cols=(slanCM('viridis',nCircle));
colormap(cols);

if Half
    theta = linspace(0, pi, 300);
else
    theta = linspace(0, 2*pi, 300);
end
hp = gobjects(nCircle, 1);
% -------------------------------------------------------------------------
% Plot Mohr circles
% -------------------------------------------------------------------------
for i = 1:nCircle
    sigma = center(i) + radius(i) .* cos(theta);
    tau = radius(i) .* sin(theta);
    hp(i) = plot(sigma, tau, 'LineWidth', 2.6, 'Color', cols(i,:));

    plot(center(i), 0, ...
        'LineWidth', .8, ...
        'Marker', 'o', ...
        'MarkerFaceColor', cols(i,:), ...
        'MarkerEdgeColor', cols(i,:), ...
        'LineStyle', 'none', ...
        'MarkerSize', 8, ...
        'HandleVisibility', 'off');

%     plot([sigma1(i), sigma3(i)], [0, 0], ...
%         's', ...
%         'MarkerFaceColor', [.1 .1 .1], ...
%         'MarkerEdgeColor', [.1 .1 .1], ...
%         'MarkerSize', 12, ...
%         'LineStyle', 'none', ...
%         'HandleVisibility', 'off');
end

% -------------------------------------------------------------------------
% Plot fitted Mohr-Coulomb envelope
% -------------------------------------------------------------------------
sigmaMin = min([sigma1; sigma3; 0]);
sigmaMax = max([sigma1; sigma3]);
sigmaRange = sigmaMax - sigmaMin;
xLine = linspace(min(0, sigmaMin-0.1*sigmaRange), sigmaMax + 0.1*sigmaRange, 5);
yLine = c + k .* xLine;
hEnv = plot(xLine, yLine, '-', 'LineWidth', 2.2,'Color',[.5 .5 .5]);
% plot(xLine, -yLine, 'k-', 'LineWidth', 2,'HandleVisibility', 'off');

fprintf('# Fitting Residual=%.2f \n',FitResult.R2);
fprintf('# Cohesion=%.2f, Angle=%.2f \n',FitResult.Cohesion,FitResult.AngleDeg);

% -------------------------------------------------------------------------
% Axis style
% -------------------------------------------------------------------------
if isempty(unit)
    xlabel('\sigma');
    ylabel('\tau');
else
    xlabel(['\sigma (', unit, ')']);
    ylabel(['\tau (', unit, ')']);
end
% if nCircle <= 6
%     legText = cell(nCircle + 1, 1);
%     for i = 1:nCircle
%         legText{i} = sprintf('Circle %d', i);
%     end
%     legText{end} = 'Mohr-Coulomb envelope';
%     legend([hp; hEnv], legText, 'Location', 'northwest', 'Box', 'off');
% else
%     legend(hEnv, {'Mohr-Coulomb envelope'}, 'Location', 'northwest', ...
%         'Box', 'off');
% end
if Reverse
    set(gca, 'YDir', 'reverse');
end
if Half
    ylim([0, max([radius; yLine(:)])*1.25]);
    set(gcf, 'Position', [200, 100, 900, 440]);
else
    maxTau = max(abs([radius; yLine(:)]));
    ylim([-maxTau, maxTau]*1.25);
    set(gcf, 'Position', [200, 100, 800, 640]);
end
xlim([min(xLine), max(xLine)]);
if exist('Fun_defaultAxes', 'file')
    Fun_defaultAxes;
end
hold off;
box off;
end
