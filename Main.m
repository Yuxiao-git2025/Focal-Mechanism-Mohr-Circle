% =========================================================================
% Example script for Mohr circle calculation and fitting
% Refer to:
% Malakoutian, Mohammad, and Gregory R. Miller. Mechanics of Materials: 
% Fundamentals and Applications. N.p.: n.p., 2013. Print. EBook
% =========================================================================
%% 2D stress state [sigma_xx, sigma_yy, tau_xy]
S2d=[1, 2, -0.75];
Result2D=MEC_MohrCircle(S2d,'2d');
MEC_PlotMohrCircle(Result2D,'unit','MPa');



%% 3D stress state [sigma_xx, sigma_yy, sigma_zz, tau_xy, tau_xz, tau_yz]
S3d=[1,-0.75, 0;
    -0.75,2, 0.5;
     0, 0.5, -1];
Result3D=MEC_MohrCircle(S3d,'3d');
MEC_PlotMohrCircle(Result3D,'unit','MPa','Half',true);


%% 2D Stress-Circle Fitting
% Use the obtained maximum/minimum principal stress values for fitting and 
% calculation of this section
Smax=[20,35,40,70,80];
Smin=[5,10,10,15,20];
ResultFit=MEC_MohrCircleFit(Smax, Smin);
MEC_PlotMohrCircleFit(ResultFit, 'unit', 'MPa', 'Half', true);

