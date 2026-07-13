% =========================================================================
% Plot 2D or 3D Mohr circles from MEC_MohrCircleCalc result
% Usage:
%   hFig=MEC_PlotMohrCircle(Result)
%   hFig=MEC_PlotMohrCircle(Result,'unit','Pa','Reverse',true)
% =========================================================================
function fig=MEC_PlotMohrCircle(Result,varargin)
p=inputParser;
addParameter(p,'unit','',@(x)ischar(x)||isstring(x));
addParameter(p,'Reverse',false,@(x)islogical(x)||ismember(x,[0,1]));
addParameter(p,'Half',false,@(x)islogical(x)||ismember(x,[0,1]));
parse(p,varargin{:});

unit=char(p.Results.unit);
Reverse=logical(p.Results.Reverse);
Half=logical(p.Results.Half);
if ~isstruct(Result) || ~isfield(Result,'Circle')
    error('MEC_PlotMohrCircle:badInput', ...
        'Input must be the result structure from MEC_MohrCircleCalc.');
end


fig=figure('Color','w');
hold on;
yline(0,'LineWidth',1.5,'Color',[.5 .5 .5],'LineStyle','-.');
nCircle=numel(Result.Circle);
theta=linspace(0,2*pi,300);
cols=[.6 .6 .6;0.0314    0.7804    0.4314;0     0     1];
hp=zeros(1);
for i=1:nCircle
    C=Result.Circle(i).Center;
    R=Result.Circle(i).Radius;
    sigma=C+R*cos(theta);
    tau=R*sin(theta);
    hp(i)=plot(sigma,tau,'LineWidth',2.5,'Color',cols(i,:));
    plot(C,0,'LineWidth',1,'Marker','o','MarkerFaceColor',cols(i,:), ...
        'MarkerEdgeColor',cols(i,:),'LineStyle','none','MarkerSize',12);
end
if length(hp)==1
    legend(hp,{'$\tau_{1}$'},'Location','northeast','FontSize',20,'Interpreter','latex', ...
        'box','off');
else
    legend(hp,{'$\tau_{1}$','$\tau_{2}$','$\tau_{3}$'},'Location','northeast','FontSize',20, ...
        'Interpreter','latex','box','off','orientation','horizontal');
end
% Mark principal stresses on the horizontal axis
principalStress=Result.PrincipalStress;
for i=1:numel(principalStress)
    plot(principalStress(i),0,'s','MarkerFaceColor','k','MarkerSize',12, ...
        'MarkerEdgeColor',[.1 .1 .1],'MarkerFaceColor',[.1 .1 .1],'HandleVisibility','off');
end

% Mark maximum shear stress for the largest circle
% if isfield(Result,'TauMax') && ~isempty(Result.TauMax)
%     [~,idxMax]=max([Result.Circle.Radius]);
%     Cmax=Result.Circle(idxMax).Center;
%     Rmax=Result.Circle(idxMax).Radius;
%     plot(Cmax,Rmax,'s','MarkerFaceColor',[0.9098    0.0627    0.4039],'MarkerSize',12);
% end

if isempty(unit)
    xlabel('\sigma');
    ylabel('\tau');
else
    xlabel(['\sigma (',unit,')']);
    ylabel(['\tau (',unit,')']);
end
% axis equal;
if Reverse
    set(gca,'YDir','reverse');
end
if exist('Fun_defaultAxes','file')
    Fun_defaultAxes;
end
if Half
    ylim([0 +inf]);
    set(gcf, 'Position', [200, 100, 1000, 440]);
else
    set(gcf, 'Position', [200, 100, 800, 640]);
end
% xlim([-inf +inf]);
hold off;
box off;

end