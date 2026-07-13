% =========================================================================
% Calculate principal stresses and Mohr circle parameters
% Input:
%   stressInput
%       For 2D:
%           1x3 vector:
%               [sigma_xx, sigma_yy, tau_xy]
%
%           or 2x2 stress tensor:
%               [sigma_xx, tau_xy;
%                tau_xy,   sigma_yy]
%
%       For 3D:
%           1x6 vector:
%               [sigma_xx, sigma_yy, sigma_zz, tau_xy, tau_xz, tau_yz]
%
%           or 3x3 stress tensor:
%               [sigma_xx, tau_xy,  tau_xz;
%                tau_xy,   sigma_yy,tau_yz;
%                tau_xz,   tau_yz,  sigma_zz]
%   Type
%       '2d' or '3d'
% Notes:
%   Compression-positive or tension-positive convention does not affect the
%   mathematical eigenvalue calculation, but it affects physical
%   interpretation
% =========================================================================
function Result=MEC_MohrCircle(Input,Type)
if nargin<2 || isempty(Type)
    Type='3d';
end
Type=lower(Type);
if ~isnumeric(Input) || ~isreal(Input)
    error('MEC_MohrCircleCalc:badInput', ...
        'Stress input must be real numeric.');
end
format short e
switch Type
    case '2d'
        Sigma=MEC_ParseStress2D(Input);
        Result=MEC_CalcMohr2D(Sigma);
    case '3d'
        Sigma=MEC_ParseStress3D(Input);
        Result=MEC_CalcMohr3D(Sigma);
    otherwise
        error('MEC_MohrCircleCalc:badSystemType', ...
            'Type must be ''2d'' or ''3d''.');
end
Result.SystemType=Type;
end









function Sigma=MEC_ParseStress2D(Input)
% =========================================================================
% Parse 2D stress input
% =========================================================================
if isequal(size(Input),[2,2])
    Sigma=Input;
elseif isvector(Input) && numel(Input)==3
    Input=Input(:).';
    sigma_xx=Input(1);
    sigma_yy=Input(2);
    tau_xy=Input(3);
    Sigma=[sigma_xx,tau_xy;
           tau_xy,  sigma_yy];
else
    error('MEC_ParseStress2D:badInput', ...
        '2D input must be [sigma_xx, sigma_yy, tau_xy] or a 2x2 tensor.');
end
Sigma=(Sigma+Sigma.')/2;
end


function Sigma=MEC_ParseStress3D(Input)
% =========================================================================
% Parse 3D stress input
% =========================================================================
if isequal(size(Input),[3,3])
    Sigma=Input;
elseif isvector(Input) && numel(Input)==6
    Input=Input(:).';
    sigma_xx=Input(1);
    sigma_yy=Input(2);
    sigma_zz=Input(3);
    tau_xy=Input(4);
    tau_xz=Input(5);
    tau_yz=Input(6);
    Sigma=[sigma_xx,tau_xy, tau_xz;
           tau_xy,  sigma_yy,tau_yz;
           tau_xz,  tau_yz,  sigma_zz];
else
    error('MEC_ParseStress3D:badInput', ...
        ['3D input must be [sigma_xx, sigma_yy, sigma_zz, ', ...
         'tau_xy, tau_xz, tau_yz] or a 3x3 tensor.']);
end
Sigma=(Sigma+Sigma.')/2;
end


function Result=MEC_CalcMohr2D(Sigma)
% =========================================================================
% Calculate 2D Mohr circle parameters
% =========================================================================
sigma_xx=Sigma(1,1);
sigma_yy=Sigma(2,2);
tau_xy=Sigma(1,2);

Center=(sigma_xx+sigma_yy)/2;
Radius=sqrt(((sigma_xx-sigma_yy)/2)^2+tau_xy^2);

sigma_1=Center+Radius;
sigma_2=Center-Radius;
tau_max=Radius;
% The principal plane angle is measured from the x plane in physical space
theta_p=0.5*atan2(2*tau_xy,sigma_xx-sigma_yy);
[V,D]=eig(Sigma);
eigVal=diag(D);
[eigValSort,idx]=sort(eigVal,'descend');
V=V(:,idx);

Result.StressTensor=Sigma;
Result.PrincipalStress=eigValSort(:).';
Result.Sigma1=sigma_1;
Result.Sigma2=sigma_2;
Result.Sigma3=[];
Result.PrincipalDirection=V;
Result.Center=Center;
Result.Radius=Radius;
Result.TauMax=tau_max;
Result.TauMax13=[];
Result.TauMax12=[];
Result.TauMax23=[];
Result.ThetaP_rad=theta_p;
Result.ThetaP_deg=rad2deg(theta_p);

Result.Circle=struct();
Result.Circle(1).Name='sigma1-sigma2';
Result.Circle(1).Center=Center;
Result.Circle(1).Radius=Radius;
Result.Circle(1).SigmaLeft=sigma_2;
Result.Circle(1).SigmaRight=sigma_1;

end

function Result=MEC_CalcMohr3D(Sigma)
% =========================================================================
% Calculate 3D Mohr circle parameters
% =========================================================================
[V,D]=eig(Sigma);
eigVal=diag(D);
% Sort principal stresses from maximum to minimum.
[eigValSort,idx]=sort(eigVal,'descend');
V=V(:,idx);

sigma_1=eigValSort(1);
sigma_2=eigValSort(2);
sigma_3=eigValSort(3);

C13=(sigma_1+sigma_3)/2;
C12=(sigma_1+sigma_2)/2;
C23=(sigma_2+sigma_3)/2;

R13=(sigma_1-sigma_3)/2;
R12=(sigma_1-sigma_2)/2;
R23=(sigma_2-sigma_3)/2;

Result.StressTensor=Sigma;
Result.PrincipalStress=eigValSort(:).';
Result.Sigma1=sigma_1;
Result.Sigma2=sigma_2;
Result.Sigma3=sigma_3;
Result.PrincipalDirection=V;

Result.Center=[C13,C12,C23];
Result.Radius=[R13,R12,R23];

Result.TauMax=R13;
Result.TauMax13=R13;
Result.TauMax12=R12;
Result.TauMax23=R23;

Result.ThetaP_rad=[];
Result.ThetaP_deg=[];

Result.Circle=struct();

Result.Circle(1).Name='sigma1-sigma3';
Result.Circle(1).Center=C13;
Result.Circle(1).Radius=R13;
Result.Circle(1).SigmaLeft=sigma_3;
Result.Circle(1).SigmaRight=sigma_1;

Result.Circle(2).Name='sigma1-sigma2';
Result.Circle(2).Center=C12;
Result.Circle(2).Radius=R12;
Result.Circle(2).SigmaLeft=sigma_2;
Result.Circle(2).SigmaRight=sigma_1;

Result.Circle(3).Name='sigma2-sigma3';
Result.Circle(3).Center=C23;
Result.Circle(3).Radius=R23;
Result.Circle(3).SigmaLeft=sigma_3;
Result.Circle(3).SigmaRight=sigma_2;

end
